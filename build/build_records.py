"""Build the NHANES records from NCHS's HTML codebooks and the XPT data files.

Usage (under the memory cap):
    python build/build_records.py

Reads build/slice.yaml (the cycles and files) and, for each cycle and file, the codebook
(data/raw/<FILE>.htm) and the data (data/raw/<FILE>.xpt). Every variable of each file is built:
the files are small. Writes metadata/releases/<release>/<table>/variables.jsonl,
metadata/derived/scale_signature.jsonl and build/report.md.

Where each field comes from (STANDARD.md §3):
- label (SAS Label), universe (Target), codes and labels with their counts: the codebook (publisher)
- value ranges: the data (the codebook's "Range of Values" is the same range, rounded)
- question text or description: the codebook's English Text and English Instructions, the question
  when the text reads as one (rule nhanes_question_or_description)
- a plain universe: rule nhanes_universe_from_target
- variable type and measure: rule nhanes_variable_kind
- which codes occur, availability counts, storage type: the data file
- missing types: rule nhanes_missing_from_labels (the codebook doesn't say which codes are missing
  values; its labels are "Refused", "Don't know", "No Lab Result" and, for '.', "Missing")
- scale signatures: the shared library's rule (pdt.derived)
- links between consecutive cycles: rule nhanes_same_name (same name, same file), with relations from the
  shared library's comparison of the two entries, and NCHS's notes on the 2021-2023 cycle

Writes metadata/links.jsonl too.
"""

import collections
import html
import json
import re
from pathlib import Path

import pandas as pd
import pyreadstat
import yaml

try:
    from pdt.derived import scale_signatures
    from pdt.diff import compare_pair, relations as link_relations
except ImportError:
    import os
    import sys
    sys.path.insert(0, str(Path(os.environ.get("PDT", Path(__file__).resolve().parents[2] / "PublicDataToolkit"))
                           / "lib"))
    from pdt.derived import scale_signatures
    from pdt.diff import compare_pair, relations as link_relations

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
META = ROOT / "metadata"
DATASET = "nhanes"
RULE_VERSION = "0.2"

# ---------------------------------------------------------------- the codebook

BLOCK = re.compile(r'<div class="pagebreak">(.*?)</div>\s*(?=<div class="pagebreak">|</div>|<div)', re.S)
TITLE = re.compile(r'<h3 class="vartitle" id="(?P<id>[^"]+)">(?P<title>.*?)</h3>', re.S)
DL = re.compile(r"<dt>(?P<key>.*?)</dt>\s*<dd[^>]*>(?P<value>.*?)</dd>", re.S)
ROW = re.compile(r"<tr>(.*?)</tr>", re.S)
CELL = re.compile(r"<td[^>]*>(.*?)</td>", re.S)


def text(fragment):
    """Tags removed, entities unescaped, line breaks from the page source joined."""
    return " ".join(html.unescape(re.sub(r"<[^>]+>", " ", fragment)).split())


def parse_codebook(path):
    """{NAME: entry} for every variable block in an NHANES HTML codebook."""
    page = path.read_text(encoding="utf-8", errors="replace")
    entries = {}
    for chunk in page.split('<div class="pagebreak">')[1:]:
        m = TITLE.search(chunk)
        if not m:
            continue
        info = {text(d.group("key")).rstrip(":").strip(): text(d.group("value")) for d in DL.finditer(chunk)}
        rows = []
        table = chunk[chunk.find("<tbody>"):chunk.find("</tbody>")]
        for r in ROW.findall(table):
            cells = [text(c) for c in CELL.findall(r)]
            if len(cells) >= 3:
                rows.append({"code": cells[0], "label": cells[1], "count": int(cells[2]) if cells[2].isdigit() else None,
                             "skip": cells[4] if len(cells) > 4 else ""})
        name = info.get("Variable Name") or m.group("id")
        entries[name.upper()] = {"name": name, "info": info, "rows": rows, "anchor": m.group("id")}
    return entries


# ---------------------------------------------------------------- rules

MISSING_LABELS = {"refused": ["refused"], "don't know": ["dk"], "missing": ["unspecified"],
                  "no lab result": ["no_answer"]}
RULE_MISSING = {"origin": "rule", "rule": "nhanes_missing_from_labels", "rule_version": RULE_VERSION,
                "note": "The codebook doesn't say which codes are missing values. Codes labeled 'Refused' and "
                        "'Don't know' (7, 9, 77, 99, 7777, 9999 ...) are typed refused and don't know; 'No Lab "
                        "Result' (a laboratory file's 0) as no answer; '.' labeled 'Missing' as missing with no "
                        "reason given, since it covers skips and nonresponse alike."}


def norm(label):
    return label.replace("’", "'").strip().lower()


def parse_printed(code):
    """The range's ends as printed."""
    lo, hi = re.fullmatch(r"(-?[\d.eE+-]+)\s+to\s+(-?[\d.eE+-]+)", code).groups()
    return code_value(lo), code_value(hi)


def code_value(code):
    if code == ".":
        return "."
    x = float(code)
    return int(x) if x.is_integer() else x


def parse_range(code):
    """(low, high) for "X to Y", each widened by half a unit of the codebook's last printed decimal,
    since the codebook rounds the ends of a range (a weight of 338363.600192 shows as 338363.6)."""
    m = re.fullmatch(r"(-?[\d.eE+-]+)\s+to\s+(-?[\d.eE+-]+)", code)
    if not m:
        return None
    def slack(s):
        return 0.5 * 10 ** -len(s.split(".")[1]) if "." in s else 0
    return (code_value(m.group(1)) - slack(m.group(1)), code_value(m.group(2)) + slack(m.group(2)))


def is_question(q):
    """Rule nhanes_question_or_description: the codebook's English Text is the question when it reads as one
    (it has a question mark, opens with a bracketed lead-in such as "[Over the last 2 weeks...]", or the
    entry has interviewer instructions). Otherwise it describes the variable: "Full sample 2 year MEC exam
    weight.", "Recode of reported race and Hispanic origin information"."""
    t = q.get("text", "")
    return "?" in t or t.startswith("[") or bool(q.get("instructions"))


DESIGN = {"SDMVSTRA", "SDMVPSU"}


def kind_of(name, rec):
    """Rule nhanes_variable_kind: (variable_type, measure) from the name and the codebook entry.
    Weights (WT...), the masked variance stratum and PSU, SEQN, recodes (the text says "Recode"),
    status and comment codes (labels ending "status", "Status Code" or "Comment"), answers (question
    text) and measurements; a variable with labeled codes and no range is categorical, one with a
    range continuous."""
    label = rec.get("label", "")
    text = " ".join(rec.get("description", "").split()) + " " + label
    if name == "SEQN":
        return None, "identifier"
    if name.startswith("WT"):
        return "weight", "weight"
    if name in DESIGN:
        return "design", "categorical"
    measure = "continuous" if rec.get("valid_range") else "categorical"
    if re.search(r"\brecode\b", text, re.I):
        return "recode", measure
    if re.search(r"(status code|status|comment)$", label.strip(), re.I) or name in ("SDDSRVYR",):
        return "administrative", measure
    if rec.get("questions"):
        return "response", measure
    return None, measure


TARGET = re.compile(r"^(Both males and females|Males only|Females only) (\d+) YEARS - (\d+) YEARS$")


def plain_universe(target):
    """Rule nhanes_universe_from_target: NCHS's Target ("Both males and females 18 YEARS - 150 YEARS")
    in plain words ("Participants aged 18 and older"); None when the Target names several groups."""
    m = TARGET.match(target or "")
    if not m:
        return None
    who = {"Both males and females": "Participants", "Males only": "Male participants",
           "Females only": "Female participants"}[m.group(1)]
    lo, hi = int(m.group(2)), int(m.group(3))
    if lo == 0 and hi >= 150:
        return f"{who} of any age"
    if hi >= 150:
        return f"{who} aged {lo} and older"
    return f"{who} aged {lo} to {hi}"


# ---------------------------------------------------------------- build

def build_record(release, table, entry, col, sources):
    info = entry["info"]
    rec = {"dataset": DATASET, "release": release, "table": table, "name": entry["name"]}
    if info.get("SAS Label"):
        rec["label"] = info["SAS Label"]
    q = {}
    if info.get("English Text"):
        q["text"] = info["English Text"]
    if info.get("English Instructions"):
        q["instructions"] = info["English Instructions"]
    if q.get("text") and is_question(q):
        rec["questions"] = [q]
    elif q.get("text"):
        rec["description"] = q["text"]
    if info.get("Target"):
        rec["universe"] = info["Target"]
        plain = plain_universe(info["Target"])
        if plain:
            rec["universe_plain"] = plain
    present = col.dropna()
    num = pd.to_numeric(present, errors="coerce")
    rec["storage_type"] = ("string" if num.isna().any() else
                           "integer" if len(num) == 0 or (num % 1 == 0).all() else "float")
    values, ranges, report = [], [], []
    for row in entry["rows"]:
        rng = parse_range(row["code"])
        if rng:
            ranges.append(rng)
            continue
        try:
            code = code_value(row["code"])
        except ValueError:
            report.append(("unparsed", f"{release}/{table} `{entry['name']}` code {row['code']!r} ({row['label']})"))
            continue
        types = MISSING_LABELS.get(norm(row["label"]))
        item = {"code": code, "label": row["label"],
                "kind": "missing" if types else "valid"}
        if types:
            item["missing_types"] = types
        if row["count"] is not None:
            item["n"] = row["count"]
        values.append(item)
    if values:
        rec["values"] = values
    if ranges:
        # The codebook's "Range of Values" is the range of the values in the data, which NCHS rounds; the
        # record takes the exact range from the data (rule nhanes_range_from_data), so a range that differs
        # between cycles isn't read as a change to the variable.
        printed = [parse_printed(row["code"]) for row in entry["rows"] if parse_range(row["code"])]
        listed_codes = {code_value(r["code"]) for r in entry["rows"] if not parse_range(r["code"])}
        nums = [x for x in pd.to_numeric(col.dropna(), errors="coerce").dropna()
                if (int(x) if float(x).is_integer() else x) not in listed_codes]
        if nums:
            lo, hi = min(nums), max(nums)
            rec["valid_range"] = {"min": int(lo) if float(lo).is_integer() else float(lo),
                                  "max": int(hi) if float(hi).is_integer() else float(hi)}
        else:
            rec["valid_range"] = {"min": min(lo for lo, _ in printed), "max": max(hi for _, hi in printed)}
    missing = {v["code"] for v in values if v["kind"] != "valid"}
    # Counts in the data, with '.' for blanks.
    counts = collections.Counter({("." if pd.isna(k) else code_value(k) if not isinstance(k, str) else k): int(v)
                                  for k, v in col.value_counts(dropna=False).items()})
    n = sum(c for code, c in counts.items() if code not in missing and code != ".")
    rec["availability"] = [{"wave": release, "n": n}] if n else []
    rec["source_location"] = {"source": sources["codebook"], "anchor": entry["anchor"]}
    fields = {"storage_type": {"origin": "rule", "rule": "storage_type_from_values", "rule_version": RULE_VERSION,
                               "source": sources["data"]},
              "availability": {"origin": "data_file", "source": sources["data"],
                               "note": "n counts the cases whose code isn't missing."}}
    if "valid_range" in rec:
        fields["valid_range"] = {"origin": "data_file", "source": sources["data"],
                                 "note": "The smallest and largest values in the data, apart from labeled codes. NCHS's "
                                         "codebook prints the same range, rounded, as \"Range of Values\"."}
    for field in ("questions", "description"):
        if field in rec:
            fields[field] = {"origin": "rule", "rule": "nhanes_question_or_description", "rule_version": RULE_VERSION,
                             "source": sources["codebook"],
                             "note": "The codebook's English Text (HTML tags removed, line breaks joined): the "
                                     "question when it reads as one, otherwise the variable's description."}
    if "universe_plain" in rec:
        fields["universe_plain"] = {"origin": "rule", "rule": "nhanes_universe_from_target", "rule_version": RULE_VERSION,
                                    "source": sources["codebook"], "note": "The codebook's Target, in plain words."}
    vtype, measure = kind_of(entry["name"].upper(), rec)
    if vtype:
        rec["variable_type"] = vtype
    rec["measure"] = measure
    kind_note = {"origin": "rule", "rule": "nhanes_variable_kind", "rule_version": RULE_VERSION, "source": sources["codebook"],
                 "note": "From the name (WT... weights, SDMVSTRA and SDMVPSU, SEQN) and the codebook entry (recode, "
                         "status or comment, question, labeled codes or a range)."}
    fields["measure"] = kind_note
    if vtype:
        fields["variable_type"] = kind_note
    rec["provenance"] = {"record": {"origin": "publisher", "source": sources["codebook"],
                                    "location": f"#{entry['anchor']}"},
                         "fields": fields}
    if missing:
        rec["provenance"]["codes"] = RULE_MISSING
    # C4: codes in the data that the codebook doesn't list (and aren't in a range).
    listed = {v["code"] for v in values}
    extra = [(c, k) for c, k in counts.items()
             if c not in listed and not (c != "." and isinstance(c, (int, float))
                                         and any(lo <= c <= hi for lo, hi in ranges))]
    if extra and entry["rows"]:
        report.append(("undocumented", f"{release}/{table} `{entry['name']}`: {len(extra)} codes not in the codebook, "
                                       f"e.g. {sorted(extra, key=str)[:5]}"))
    # C5: the codebook's counts against the data's.
    for row in entry["rows"]:
        rng = parse_range(row["code"])
        if row["count"] is None:
            continue
        if rng:
            got = sum(k for c, k in counts.items() if c != "." and isinstance(c, (int, float)) and rng[0] <= c <= rng[1]
                      and c not in listed)
        else:
            try:
                got = counts.get(code_value(row["code"]), 0)
            except ValueError:
                continue
        if got != row["count"]:
            report.append(("counts", f"{release}/{table} `{entry['name']}` {row['code']} ({row['label']}): "
                                     f"codebook {row['count']}, data {got}"))
    return rec, report


def main():
    spec = yaml.safe_load((ROOT / "build" / "slice.yaml").read_text())
    report, coverage, all_records = [], [], []
    for release, rel in spec["releases"].items():
        for table, fname in rel["files"].items():
            entries = parse_codebook(RAW / f"{fname}.htm")
            # pyreadstat, not pandas: pandas' XPORT reader turns an exact zero into 5.4e-79.
            frame, _ = pyreadstat.read_xport(str(RAW / f"{fname}.xpt"), encoding="latin1")
            cols = {c.upper(): c for c in frame.columns}
            coverage.append(f"- {release}/{table} ({fname}): {len(frame):,} rows, {len(cols)} columns, "
                            f"{len(entries)} codebook entries; in the data only: {sorted(set(cols) - set(entries))}; "
                            f"in the codebook only: {sorted(set(entries) - set(cols))}")
            sources = {"codebook": f"nhanes-{release}-{table}-codebook", "data": f"nhanes-{release}-{table}-data"}
            recs = []
            for name, entry in entries.items():
                if name not in cols:
                    continue
                rec, rep = build_record(release, table, entry, frame[cols[name]], sources)
                recs.append(rec)
                report += rep
            write_jsonl(META / "releases" / release / table / "variables.jsonl", recs)
            all_records += recs
            del frame
    write_jsonl(META / "derived" / "scale_signature.jsonl", scale_signatures(all_records, per_release=True))
    links = build_links(all_records, spec)
    write_jsonl(META / "links.jsonl", links)
    write_report(all_records, coverage, report)
    print(f"{len(all_records)} records, {len(links)} links; see build/report.md")


LINK_RULE, LINK_RULE_VERSION = "nhanes_same_name", "0.1"

# What NCHS's documentation says about a cycle or a file, attached to the links into that cycle as a
# publisher's note (the documentation comparison can't show these). Read 2026-11-29.
CYCLE_NOTES = {
    ("2017-2020", "2021-2023", None): (
        "DEMO_L", "NCHS's documentation for August 2021-August 2023: \"Data users are urged to proceed with caution "
        "before combining August 2021-August 2023 with previous cycles to calculate cross sectional health estimates or "
        "conducting trend analysis, given the 15-month period with unobserved data may include unusual patterns.\" The "
        "cycle's sample design also changed: no oversampling by race, Hispanic origin or income."),
    ("2017-2020", "2021-2023", "dpq"): (
        "DPQ_L", "NCHS: in August 2021-August 2023 \"The questions were asked at the Mobile Examination Center (MEC) "
        "using the Audio Computer-Assisted Personal Interview (ACASI) system. In previous NHANES, these questions were "
        "administered as part of the face-to-face MEC Interview.\""),
    ("2017-2020", "2021-2023", "ghb"): (
        "GHB_L", "NCHS: the laboratory instrument changed during August 2021-August 2023 (Tosoh G8 to Bio-Rad D-100); "
        "a bridging study found no substantial difference, so the results weren't adjusted."),
}


def build_links(records, spec):
    """Rule nhanes_same_name: links a variable to the variable with the same name in the same file of the next
    cycle, and compares their codebook entries with the shared library's comparison (label, question text, who is
    included, codes and their labels, range). NCHS keeps a variable's name across cycles but publishes no crosswalk;
    the shared name is the basis for the link, and every difference found is listed as a change."""
    order = list(spec["releases"])
    by = {(r["release"], r["table"], r["name"]): r for r in records}
    links = []
    for a_rel, b_rel in zip(order, order[1:]):
        for (rel, table, name), a in sorted(by.items()):
            if rel != a_rel or (b_rel, table, name) not in by:
                continue
            b = by[(b_rel, table, name)]
            relations = link_relations(compare_pair(a, b))
            ref = lambda r: {"release": r["release"], "table": table, "name": name}
            link = {"from": ref(a), "to": ref(b), "relations": relations,
                    "origin": {"origin": "rule", "rule": LINK_RULE, "rule_version": LINK_RULE_VERSION,
                               "source": f"nhanes-{b_rel}-{table}-codebook",
                               "note": f"NCHS keeps a variable's name from one cycle to the next but publishes no "
                                       f"crosswalk, so the rule links the variables with the same name in the {a_rel} "
                                       f"and {b_rel} {table.upper()} codebooks, then compares their entries (label, "
                                       "question text, who is included, codes and their labels, range). Every "
                                       "difference found is listed as a change; the shared name is the basis for the "
                                       "link, not that the entries match."}}
            notes = [CYCLE_NOTES[k] for k in ((a_rel, b_rel, None), (a_rel, b_rel, table)) if k in CYCLE_NOTES]
            if notes:
                link["note"] = " ".join(text for _, text in notes)
                link["evidence"] = [{"citation": f"NCHS, NHANES {b_rel} documentation for {doc}",
                                     "url": f"https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/{doc}.htm"}
                                    for doc, _ in notes]
            links.append(link)
    return links


def write_jsonl(path, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        for r in records:
            f.write(json.dumps(r, ensure_ascii=False) + "\n")


def write_report(records, coverage, report):
    by = collections.defaultdict(list)
    for kind, line in report:
        by[kind].append(line)
    per = collections.Counter((r["release"], r["table"]) for r in records)
    lines = ["# Build report: nhanes", "", "Generated by `build/build_records.py`. Do not edit.", "",
             *[f"- {rel}/{tab}: {n} records" for (rel, tab), n in sorted(per.items())],
             "", "## C3: coverage", "", *coverage, ""]
    for kind, title in [("undocumented", "C4: codes in the data that the codebook doesn't list"),
                        ("counts", "C5: codebook counts vs the data"),
                        ("unparsed", "Code cells the parser couldn't read")]:
        lines += [f"## {title}", "", *([f"- {x}" for x in by[kind]] or ["None."]), ""]
    (ROOT / "build" / "report.md").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
