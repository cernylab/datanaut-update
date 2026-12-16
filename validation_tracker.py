#!/usr/bin/env python3
"""
Which entries need a new UCQS because of their wwPDB validation report (step 4 of the
weekly update, around ucqs_scores.py).

The DNATCO list of changed entries (new and modified models) misses the reports that wwPDB
regenerates without changing the entry (e.g. 17,783 NA reports in March 2026) and the
reports that appear only after the entry (delayed on the PDB side or by a failed mirror
sync). The validation state (STATE, in the store) keeps for every NA entry the signature
(size, modification time, md5) of the validation XML and mmCIF it was scored with, and
the status of entries without a report.

  scan    compare the reports of all NA entries (metadata JSON) with STATE; the md5 is
          computed only when size or time changed. Writes
            --ids-out        entries to score: the changed entries, entries whose report
                             is new, changed or gone, and overdue entries (below);
            --no-report-ok-out
                             entries without any report released NO_REPORT_DAYS or more
                             ago: scored with the penalty values (ucqs_scores.py
                             --no-report-ok), and rescored when the report appears;
            --scan-out       the current signatures (input of record).
  record  after ucqs_scores.py: the new STATE (--state-out; the driver installs it only
          when the release is published) and the published list of entries without a
          report (--list-out):
            pending                no report yet, no UCQS (waiting up to NO_REPORT_DAYS)
            scored_without_report  overdue; UCQS from the penalty values
            no_model               no model mmCIF in the archive (e.g. integrative
                                   structures; they have no wwPDB validation report)

Usage:
  validation_tracker.py scan --entries META.json.gz --state STATE --changed IDS
      [--remove obsolete.txt] --scan-out SCAN --ids-out IDS2 --no-report-ok-out IDS3
  validation_tracker.py record --state STATE --scan SCAN --status UCQS_STATUS.csv
      --state-out NEWSTATE --list-out validation_missing.txt
Parameters: --set NAME=VALUE (see PARAMETERS).
"""

import argparse
import csv
import datetime
import gzip
import hashlib
import json
import os
import shlex
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
import pdbid as pdbid_util  # noqa: E402
from gzio import open_text, atomic_text  # noqa: E402
import params  # noqa: E402

# =============================================================================
# PARAMETERS  (placeholders {prefix} {middle} {pdb_id}; the first existing file is used)
# =============================================================================

VALIDATION_XML_TEMPLATES = [
    "/path/to/pdb/validation_reports/{middle}/{pdb_id}/{pdb_id}_validation.xml.gz",
]
VALIDATION_CIF_TEMPLATES = [
    "/path/to/pdb/validation_reports/{middle}/{pdb_id}/{pdb_id}_validation.cif.gz",
]
MODEL_CIF_TEMPLATES = [
    "/path/to/pdb/cif/{middle}/{pdb_id}.cif.gz",
]
# An entry without any validation report this many days after its release is scored
# with the penalty values (normally the report exists before the release)
NO_REPORT_DAYS = 28
# Date used as today (YYYY-MM-DD; empty = the current date), for tests
TODAY = ""

# =============================================================================

STATE_FIELDS = ["pdbid", "xml", "cif", "status", "release_date", "method", "first_missing"]
SCAN_FIELDS = ["pdbid", "xml", "cif", "has_model", "release_date", "method", "first_missing"]


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def today():
    return datetime.date.fromisoformat(TODAY) if TODAY else datetime.date.today()


def read_ids(fn):
    if not fn or not os.path.exists(fn):
        return set()
    with open_text(fn) as f:
        return {pdbid_util.display_id(line.split()[0]) for line in f if line.strip()}


def read_table(fn):
    if not fn or not os.path.exists(fn):
        return {}
    with open_text(fn) as f:
        return {r["pdbid"]: r for r in csv.DictReader(f, delimiter="\t")}


def write_table(fn, fields, rows):
    with atomic_text(fn) as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def metadata_ids(fn):
    """IDs of all entries of the metadata JSON (a list of GraphQL responses)."""
    with gzip.open(fn, "rt") if fn.endswith(".gz") else open(fn) as f:
        data = json.load(f)
    blocks = data if isinstance(data, list) else [data]
    return sorted({pdbid_util.display_id(e["rcsb_id"])
                   for b in blocks for e in b["data"]["entries"] if e})


def signature(path, old):
    """'size:mtime:md5' of a file ('' if missing); md5 reused if size and time are unchanged."""
    if path is None:
        return ""
    st = os.stat(path)
    size_time = f"{st.st_size}:{int(st.st_mtime)}"
    if old and old.rsplit(":", 1)[0] == size_time:
        return old
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return size_time + ":" + h.hexdigest()


def md5_of(sig):
    return sig.rsplit(":", 1)[1] if sig else ""


def model_info(path):
    """(release date, methods) from the header of a model mmCIF: the first revision date
    of _pdbx_audit_revision_history and _exptl.method (single values or loops)."""
    dates, methods = [], []
    with gzip.open(path, "rt", errors="replace") if path.endswith(".gz") else open(path) as f:
        loop, columns, in_rows = False, [], False
        for line in f:
            s = line.strip()
            if s.startswith("_atom_site."):
                break
            if s == "loop_":
                loop, columns, in_rows = True, [], False
                continue
            if not s or s == "#":
                loop, in_rows = False, False
                continue
            if s.startswith("_"):
                if loop and not in_rows:
                    columns.append(s.split()[0])
                    continue
                loop = False
                tag, _, value = s.partition(" ")
                value = value.strip().strip("'\"")
                if tag == "_pdbx_audit_revision_history.revision_date" and value not in ("", "?", "."):
                    dates.append(value)
                elif tag == "_exptl.method" and value:
                    methods.append(value)
                continue
            if loop and columns:
                in_rows = True
                try:
                    values = shlex.split(s)
                except ValueError:
                    continue
                row = dict(zip(columns, values))
                d = row.get("_pdbx_audit_revision_history.revision_date")
                if d and d not in ("?", "."):
                    dates.append(d)
                m = row.get("_exptl.method")
                if m:
                    methods.append(m)
    return (min(dates) if dates else ""), ";".join(methods)


def scan(args):
    state = read_table(args.state)
    changed = read_ids(args.changed)
    removed = read_ids(args.remove)
    ids = [p for p in metadata_ids(args.entries) if p not in removed]
    now = today()
    rows, report_changed, overdue, counts = [], set(), set(), {"pending": 0, "no_model": 0}
    for p in ids:
        old = state.get(p, {})
        xml = signature(pdbid_util.find_file(VALIDATION_XML_TEMPLATES, p), old.get("xml", ""))
        cif = signature(pdbid_util.find_file(VALIDATION_CIF_TEMPLATES, p), old.get("cif", ""))
        row = dict(pdbid=p, xml=xml, cif=cif, has_model="1", release_date=old.get("release_date", ""),
                   method=old.get("method", ""), first_missing="")
        if xml or cif:
            if (p not in state or md5_of(xml) != md5_of(old.get("xml", ""))
                    or md5_of(cif) != md5_of(old.get("cif", ""))):
                report_changed.add(p)
        else:
            row["first_missing"] = old.get("first_missing") or now.isoformat()
            if p in state and (old.get("xml") or old.get("cif")):
                report_changed.add(p)          # the report is gone: drop the old score
            model = pdbid_util.find_file(MODEL_CIF_TEMPLATES, p)
            if model is None:
                row["has_model"] = ""
                counts["no_model"] += 1
            else:
                if not row["release_date"] or p in changed:
                    row["release_date"], row["method"] = model_info(model)
                released = row["release_date"] or row["first_missing"]
                if (now - datetime.date.fromisoformat(released)).days >= NO_REPORT_DAYS:
                    overdue.add(p)
                else:
                    counts["pending"] += 1
        rows.append(row)
    write_table(args.scan_out, SCAN_FIELDS, rows)
    # overdue entries are scored once (and again when changed); later only when the report appears
    rescore_overdue = {p for p in overdue if state.get(p, {}).get("status") != "scored_without_report"}
    todo = changed | report_changed | rescore_overdue
    with atomic_text(args.ids_out) as f:
        f.write("".join(p + "\n" for p in sorted(todo)))
    with atomic_text(args.no_report_ok_out) as f:
        f.write("".join(p + "\n" for p in sorted(overdue)))
    log(f"validation reports of {len(ids)} entries: {len(report_changed)} new, changed or gone "
        f"({len(report_changed - changed)} not in the changed list); without a report: "
        f"{counts['pending']} pending, {len(overdue)} overdue ({len(rescore_overdue)} to score with "
        f"the penalty values), {counts['no_model']} without a model file")
    log(f"{len(todo)} entries to score ({len(changed)} changed)")


def record(args):
    state = read_table(args.state)
    scan_rows = read_table(args.scan)
    with open_text(args.status) as f:
        scored = {r["pdbid"]: r for r in csv.DictReader(f)}
    new_state, missing = [], []
    for p, s in scan_rows.items():
        old = state.get(p, {})
        r = dict(pdbid=p, xml=s["xml"], cif=s["cif"], release_date=s["release_date"], method=s["method"],
                 first_missing=s["first_missing"], status=old.get("status", ""))
        st = scored.get(p)
        if st is not None:
            r["status"] = st["status"]
            r["release_date"] = st["release_date"] or r["release_date"]
            r["method"] = st["method"] or r["method"]
            if st["status"] == "failed":
                r["xml"] = r["cif"] = ""       # not recorded: tried again next week
        if not (s["xml"] or s["cif"]):
            if not s["has_model"]:
                r["status"] = "no_model"
            elif r["status"] != "scored_without_report":
                r["status"] = "pending"
            missing.append(r)
        elif r["status"] in ("", "pending", "no_report", "no_model"):
            r["status"] = "scored" if p in scored else "report_not_scored"
        new_state.append(r)
    write_table(args.state_out, STATE_FIELDS, new_state)
    with atomic_text(args.list_out) as f:
        f.write("pdbid status release_date method first_missing\n")
        for r in missing:
            f.write(" ".join([r["pdbid"], r["status"], r["release_date"] or "?",
                              (r["method"] or "?").replace(" ", "_"), r["first_missing"]]) + "\n")
    by = {}
    for r in missing:
        by[r["status"]] = by.get(r["status"], 0) + 1
    log(f"validation state of {len(new_state)} entries -> {args.state_out}; without a report: "
        + (", ".join(f"{k} {v}" for k, v in sorted(by.items())) or "none") + f" -> {args.list_out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("scan", "record"))
    ap.add_argument("--state", required=True)
    ap.add_argument("--entries")
    ap.add_argument("--changed")
    ap.add_argument("--remove")
    ap.add_argument("--scan-out")
    ap.add_argument("--ids-out")
    ap.add_argument("--no-report-ok-out")
    ap.add_argument("--scan")
    ap.add_argument("--status")
    ap.add_argument("--state-out")
    ap.add_argument("--list-out")
    params.add_argument(ap)
    args = ap.parse_args()
    params.apply(globals(), args.set)
    need = (["entries", "scan_out", "ids_out", "no_report_ok_out"] if args.mode == "scan"
            else ["scan", "status", "state_out", "list_out"])
    for n in need:
        if not getattr(args, n):
            ap.error(f"{args.mode} needs --{n.replace('_', '-')}")
    (scan if args.mode == "scan" else record)(args)


if __name__ == "__main__":
    main()
