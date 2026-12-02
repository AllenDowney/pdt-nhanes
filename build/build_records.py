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
    # Status codes and comments, the release cycle, the interview and exam status, and the interview's language,
    # proxy and interpreter items (SIA..., FIA..., MIA..., AIA...). "Marital status" and "Citizenship status" are
    # answers, not status codes.
    if (re.search(r"(status code|comment)$", label.strip(), re.I) or name in ("SDDSRVYR", "RIDSTATR")
            or re.match(r"^(SIA|FIA|MIA|AIA)", name)):
        return "administrative", measure
    if name in COMPUTED:
        return "computed", measure
    if rec.get("questions"):
        return "response", measure
    return None, measure


# Variables NCHS says it calculated, with its words (P_DEMO and DEMO_L; DEMO_I has "family" for "total annual family").
COMPUTED = {"INDFMPIR": "INDFMPIR was calculated by dividing [total annual] family (or individual) income by the "
                        "poverty guidelines specific to the survey year."}


HAND_ROLES = yaml.safe_load((Path(__file__).resolve().parent / "slice.yaml").read_text()).get("roles") or {}
ROLE_OF_TYPE = {"weight": "weight", "design": "design", "administrative": "administrative", "recode": "recode",
                "computed": "recode", "response": "answer"}
MEASURED_TABLES = {"bmx", "ghb"}


def role_of(name, table, vtype, measure, hand_roles):
    """Rule nhanes_role: the record's role (STANDARD §4.1). SEQN is the identifier; the variable type (rule
    nhanes_variable_kind) gives weight, design, administrative, recode and answer; a measurement in the body
    measures or laboratory file is observed. Anything else (demographics NCHS derives, BMI and other computed
    measures) takes its role from build/slice.yaml's roles, by hand, with NCHS's words. Returns (role, how)."""
    if name == "SEQN" or measure == "identifier":
        return "identifier", "rule"
    if vtype in ROLE_OF_TYPE:
        return ROLE_OF_TYPE[vtype], "rule"
    if name in hand_roles:
        return hand_roles[name]["role"], "hand"
    if table in MEASURED_TABLES and measure == "continuous":
        return "observed", "rule"
    return None, None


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
            # Rule nhanes_top_code: a valid code above the range whose label says "and over" or "greater than or
            # equal to" (RIDAGEYR 80, INDFMPIR 5) is the top of the range and stands for every value at or above it.
            tops = [v["code"] for v in values if v["kind"] == "valid" and isinstance(v["code"], (int, float))
                    and v["code"] > hi and TOP_CODE_LABEL.search(v.get("label") or "")]
            if tops:
                rec["valid_range"]["max"] = max(tops)
                rec["valid_range"]["top_coded"] = True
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
                                         "codebook prints the same range, rounded, as \"Range of Values\". Where "
                                         "NCHS labels a code above that range as the top code (\"80 years of age and "
                                         "over\", \"greater than or equal to 5.00\"), the range ends at that code, "
                                         "which stands for every value at or above it."}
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
    if vtype in ("computed",):
        fields["variable_type"] = {"origin": "publisher", "source": sources["codebook"],
                                   "note": f"NCHS's analytic notes for the file: \"{COMPUTED[rec["name"]]}\""}
    elif vtype:
        fields["variable_type"] = kind_note
    role, how = role_of(rec["name"], table, vtype, measure, HAND_ROLES)
    if role:
        rec["role"] = role
        fields["role"] = ({"origin": "rule", "rule": "nhanes_role", "rule_version": RULE_VERSION,
                           "source": sources["codebook"],
                           "note": "SEQN is the identifier; the variable type gives weight, design, administrative, "
                                   "recode and answer; a measurement in the body measures or laboratory file is observed."}
                          if how == "rule" else
                          {"origin": "hand", "author": "Claude (PublicDataToolkit Task 82)", "date": "2026-12-02",
                           "note": HAND_ROLES[rec["name"]]["note"]})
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
            comment_targets(recs, sources)
            write_jsonl(META / "releases" / release / table / "variables.jsonl", recs)
            all_records += recs
            del frame
    write_jsonl(META / "derived" / "scale_signature.jsonl", scale_signatures(all_records, per_release=True))
    links = build_links(all_records, spec, yaml.safe_load((ROOT / "sources.yaml").read_text())["sources"])
    write_jsonl(META / "links.jsonl", links)
    write_report(all_records, coverage, report)
    print(f"{len(all_records)} records, {len(links)} links; see build/report.md")


LINK_RULE, LINK_RULE_VERSION = "nhanes_same_name", "0.2"

# What NCHS's documentation says about a cycle or a file, attached to the links into that cycle as a
# publisher's note (the documentation comparison can't show these). Read 2026-11-29.
# Notes from NCHS's documentation on changes a codebook entry doesn't show, keyed by (from cycle, to cycle, file,
# variable names or None for every variable of the file but SEQN).
TOP_CODE_LABEL = re.compile(r"\b(and|or) (over|older|more|above)\b|greater than or equal", re.I)
DPQ_ITEMS = tuple(f"DPQ{i:03d}" for i in range(10, 110, 10))
CYCLE_NOTES = [
    ("2017-2020", "2021-2023", "dpq", DPQ_ITEMS,
     "NCHS changed how the screener was given. P_DPQ: \"The questions were asked at the Mobile Examination Center "
     "(MEC), by trained interviewers, using the Computer-Assisted Personal Interview (CAPI) system as part of the MEC "
     "interview.\" DPQ_L: \"The "
     "questions were asked at the Mobile Examination Center (MEC) using the Audio Computer-Assisted Personal Interview "
     "(ACASI) system.\" DPQ_L also restricts eligibility to participants \"able to understand and read English or "
     "Spanish\" and excludes those who needed an interpreter; P_DPQ excludes only those who needed a proxy. The "
     "codebook entries don't show either change."),
    ("2017-2020", "2021-2023", "ghb", ("LBXGH",),
     "GHB_L: the laboratory instrument changed during August 2021-August 2023, from the Tosoh G8 to the Bio-Rad D-100. "
     "In NCHS's bridging study of 201 samples, the Tosoh G8 read 2.3% higher on average (correlation 0.999). NCHS: "
     "\"No substantial differences were found between results from the two instruments\"; the 2.3% \"is below the total "
     "allowable error of 3%\", so the data \"did not have to be adjusted\". The file doesn't say which instrument "
     "measured each sample."),
    ("2015-2016", "2017-2020", "demo", ("SDMVSTRA", "SDMVPSU"),
     "Stratum numbers don't repeat across cycles: 119-133 (15 strata, PSUs 1-2) in 2015-2016 and 149-172 (24 strata, "
     "PSUs 1-3) in 2017-March 2020 (checked in the data, 2026-11-29)."),
    ("2017-2020", "2021-2023", "demo", ("SDMVSTRA", "SDMVPSU"),
     "Stratum numbers don't repeat across cycles: 149-172 (24 strata, PSUs 1-3) in 2017-March 2020 and 173-187 (15 "
     "strata, PSUs 1-2) in 2021-2023 (checked in the data, 2026-11-29). DEMO_L: \"notable design changes were made to "
     "adapt to the pandemic environment, including no person-level oversampling by race and Hispanic origin and "
     "income\"; \"person-level oversampling based on age group was added.\""),
]
SEQN_NOTE = ("SEQN numbers participants within a cycle, and no SEQN value occurs in two cycles (checked in the data, "
             "2026-11-29: 83732-93702 in 2015-2016, 109263-124822 in 2017-2020, 130378-142310 in 2021-2023). The link "
             "connects the variable, not participants: no one is followed from one cycle to the next.")


def build_links(records, spec, sources):
    """Rule nhanes_same_name: links a variable to the variable with the same name in the same file of the latest
    earlier cycle that has it, and compares their codebook entries with the shared library's comparison (label,
    question text, who is included, codes and their labels, range). NCHS keeps a variable's name across cycles but
    publishes no crosswalk; the shared name is the basis for the link, and every difference found is listed as a
    change."""
    order = list(spec["releases"])
    by = {(r["release"], r["table"], r["name"]): r for r in records}
    url = {s["id"]: s["url"] for s in sources}
    links = []
    for (b_rel, table, name), b in sorted(by.items(), key=lambda kv: (order.index(kv[0][0]), kv[0][1], kv[0][2])):
        earlier = [r for r in order[:order.index(b_rel)] if (r, table, name) in by]
        if not earlier:
            continue
        a_rel = earlier[-1]
        a = by[(a_rel, table, name)]
        relations = link_relations(compare_pair(a, b))
        ref = lambda r: {"release": r["release"], "table": table, "name": name}
        gap = order[order.index(a_rel) + 1:order.index(b_rel)]
        link = {"from": ref(a), "to": ref(b), "relations": relations,
                "origin": {"origin": "rule", "rule": LINK_RULE, "rule_version": LINK_RULE_VERSION,
                           "source": f"nhanes-{b_rel}-{table}-codebook",
                           "note": f"NCHS keeps a variable's name from one cycle to the next but publishes no "
                                   f"crosswalk, so the rule links the variables with the same name in the {a_rel} "
                                   f"and {b_rel} {table.upper()} codebooks"
                                   + (f" ({name} isn't in the {', '.join(gap)} file)" if gap else "")
                                   + ", then compares their entries (label, question text, who is included, codes "
                                   "and their labels, range). Every difference found is listed as a change; the "
                                   "shared name is the basis for the link, not that the entries match."}}
        notes = [text for f, t, tab, names, text in CYCLE_NOTES if (f, t, tab) == (a_rel, b_rel, table)
                 and name in names]
        if name == "SEQN":
            notes.append(SEQN_NOTE)
        if notes:
            link["note"] = " ".join(notes)
            link["evidence"] = [{"citation": f"NCHS, NHANES {rel} documentation of the {table.upper()} file",
                                 "url": url[f"nhanes-{rel}-{table}-codebook"]} for rel in (a_rel, b_rel)]
        links.append(link)
    return links


def comment_targets(recs, sources):
    """Rule nhanes_comment_target: a body-measures comment code BMI... ("Weight Comment") comments on the measurement
    with the same name after BMX (BMIWT on BMXWT), in the same file."""
    names = {r["name"] for r in recs}
    for r in recs:
        target = "BMX" + r["name"][3:]
        if r["name"].startswith("BMI") and (r.get("label") or "").lower().endswith("comment") and target in names:
            r["description"] = f"{r.get('description') or r['label']}: a comment on {target}, the measurement."
            r["provenance"]["fields"]["description"] = {
                "origin": "rule", "rule": "nhanes_comment_target", "rule_version": RULE_VERSION,
                "source": sources["codebook"],
                "note": "NCHS's English Text, with the measurement it comments on: the variable whose name has BMX "
                        "for BMI (BMIWT, \"Weight Comment\", and BMXWT, \"Weight (kg)\")."}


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
