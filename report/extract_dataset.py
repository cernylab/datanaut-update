#!/usr/bin/env python3
"""
Per-dataset input files of the plot template (plot_dataset.R) for one list of chains,
taken from the PDB-wide tables of a data release (produced weekly by run_datasets_update.sh).

usage: extract_dataset.py NAME LIST DATA_DIR

LIST: one chain per line, "pdbid chain" (whitespace or comma separated; auth chain IDs,
classic 1abc or extended pdb_0001abcd / 0001abcd IDs; empty lines and lines starting with
# are skipped, so is a header line starting with "pdbid").

Writes, in the current directory:
  NAME_NtC_stats.csv  NAME_pairs_stats.csv  NAME_valence_stats.csv   rows of the listed chains
                                       (model 1) from ntc_stats / pairs_stats / valence_stats
  NAME_methods_stats.csv     rows of the chain classification table (N/A row if missing)
  NAME_validation_stats.csv  resolution, mean RSCC (X-ray, score_type R) or Q-score (cryo-EM, Q)
                             and fraction of unobserved residues, from ucqs.csv.gz
  NAME_UCQS_stats.csv        UCQS and its inputs, from ucqs.csv.gz
  NAME_redundant_stats.counts  for each 90%-identity sequence group (RNA and DNA cluster
                             files): the number of listed chains assigned to it (a chain
                             belongs to its lowest-numbered group), one number per line
  NAME_chains.csv            one row per listed chain: what was found, eligibility, sequence
                             group, base pairing with chains of the same entry
  NAME_list_summary.csv      counts of the above (eligibility categories, pairing, partner
                             chains not in the list)
"""

import csv
import gzip
import os
import sys
from collections import Counter, defaultdict

csv.field_size_limit(sys.maxsize)


def display_id(pdbid):
    """classic 1abc stays 1abc; pdb_0001abcd / 0001abcd -> 0001abcd; 00001abc -> 1abc"""
    p = pdbid.strip().lower()
    if p.startswith("pdb_"):
        p = p[4:]
    if len(p) == 8 and p.startswith("0000"):
        p = p[4:]
    if len(p) not in (4, 8):
        raise ValueError(p)
    return p


def open_text(fn):
    return gzip.open(fn, "rt", newline="") if fn.endswith(".gz") else open(fn, newline="")


def read_list(fn):
    chains, bad = [], 0
    for line in open(fn):
        f = line.replace(",", " ").split()
        if not f or f[0].startswith("#") or f[0].lower() == "pdbid":
            continue
        try:
            if len(f) < 2:
                raise ValueError
            chains.append((display_id(f[0]), f[1]))
        except ValueError:
            bad += 1
            print(f"(Warning) skipped line: {line.rstrip()}", file=sys.stderr)
    seen = set()
    unique = [k for k in chains if not (k in seen or seen.add(k))]
    if len(unique) < len(chains):
        print(f"(Warning) {len(chains) - len(unique)} duplicate lines ignored", file=sys.stderr)
    return unique, bad


def filter_table(fn, want, chain_col, model_col="model"):
    """rows of the wanted (pdbid, authchain), model 1, in list order"""
    rows = defaultdict(list)
    with open_text(fn) as f:
        r = csv.reader(f)
        header = next(r)
        ip, ic = header.index("pdbid"), header.index(chain_col)
        im = header.index(model_col) if model_col in header else None
        for row in r:
            if row and (row[ip], row[ic]) in want and (im is None or row[im] == "1"):
                rows[(row[ip], row[ic])].append(row)
    return header, rows


def write_rows(fn, header, chains, rows, missing_row=None):
    with open(fn, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        for k in chains:
            if k in rows:
                w.writerows(rows[k])
            elif missing_row:
                w.writerow(missing_row(k))


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    name, list_fn, data = sys.argv[1:]
    D = lambda f: os.path.join(data, f)  # noqa: E731
    chains, bad = read_list(list_fn)
    if not chains:
        sys.exit(f"no chains in {list_fn}")
    want = set(chains)
    print(f"{name}: {len(chains)} chains", file=sys.stderr)

    # --- per-chain tables (NtC, base pairs, valence) ---
    found = {}
    for tag, fn, col in (("NtC", "ntc_stats.csv.gz", "authchain"),
                         ("pairs", "pairs_stats.csv.gz", "authchain"),
                         ("valence", "valence_stats.csv.gz", "authChain")):
        header, rows = filter_table(D(fn), want, col)
        write_rows(f"{name}_{tag}_stats.csv", header, chains, rows)
        found[tag] = rows
        if tag == "pairs":
            pcol = {c: i for i, c in enumerate(header)}

    # --- chain classification / methods ---
    header, methods = filter_table(D("pdbid_chain_type_methods.csv.gz"), want, "authchain")
    na = ["N/A"] * (len(header) - 3)
    write_rows(f"{name}_methods_stats.csv", header, chains, methods,
               missing_row=lambda k: [k[0], "N/A", k[1]] + na)
    mcol = {c: i for i, c in enumerate(header)}

    # --- validation + UCQS ---
    ucqs = {}
    with open_text(D("ucqs.csv.gz")) as f:
        for r in csv.DictReader(f):
            k = (r["pdbid"], r["auth_chain"])
            if k in want:
                ucqs[k] = r
    # fit_remark e.g. "complete", "RSCC and RSR all missing", "no observed residues": without
    # fit data the UCQS inputs are penalty values (RSCC -1, resolution 100), not measurements
    def no_fit(remark):
        return "all missing" in remark or "no observed residues" in remark
    with open(f"{name}_validation_stats.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["pdbid", "model", "chain", "authchain", "resolution", "avg_score", "score_type",
                    "fraction_unobserved"])
        for k in chains:
            r = ucqs.get(k)
            if not r:
                continue
            score, stype = None, "N/A"
            if r["score_method"] == "cryo-EM" and r["Q_score"] and not no_fit(r["fit_remark"]):
                score, stype = num(r["Q_score"]), "Q"
            elif r["score_method"] == "X-ray" and r["RSCC"] and not no_fit(r["fit_remark"]):
                score, stype = num(r["RSCC"]), "R"
            ok = stype != "N/A"
            w.writerow([k[0], 1, r["label_asym_id"], k[1], r["resolution"] if ok else "N/A",
                        "%.3f" % score if ok else "N/A", stype,
                        "%.3f" % num(r["fraction_unobs"]) if ok else "N/A"])
    with open(f"{name}_UCQS_stats.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["pdbid", "authchain", "method", "polymer_type", "score_type", "score_method",
                    "resolution", "UCQS", "composite", "scale_factor", "chain_clash", "clashscore",
                    "fraction_unobs", "Q_score", "average_res_incl", "Rfree", "RSCC", "RSR", "remark"])
        for k in chains:
            r = ucqs.get(k, {})
            m = methods.get(k)
            method = m[0][mcol["method"]] if m else r.get("score_method", "")
            w.writerow([k[0], k[1], method] + [r.get(c, "") for c in (
                "polymer_type", "score_type", "score_method", "resolution", "UCQS", "composite",
                "scale_factor", "chain_clash", "clashscore_entry", "fraction_unobs", "Q_score",
                "average_res_incl", "Rfree", "RSCC", "RSR", "fit_remark")])

    # --- sequence groups (count_cluster_members.py logic, RNA and DNA cluster files) ---
    groups = defaultdict(list)
    for t in ("RNA", "DNA"):
        with open_text(D(f"clusters_{t}.csv.gz")) as f:
            for r in csv.DictReader(f):
                p = r["pdbid"].lower()
                for c in r["chains"].split("_"):
                    if (p, c.strip()) in want:
                        groups[(p, c.strip())].append((t, r["cluster/unique"], int(r["group#"])))
    assigned = {k: min(g, key=lambda x: (x[0] != "RNA", x[2])) for k, g in groups.items()}
    counts = Counter(assigned.values())
    with open(f"{name}_redundant_stats.counts", "w") as f:
        f.write("".join(f"{n}\n" for n in counts.values()))

    # --- eligibility, partners ---
    elig = {}
    with open_text(D("eligible_chains.csv.gz")) as f:
        for r in csv.DictReader(f):
            k = (r["pdbid"], r["chain"])
            if k in want:
                elig[k] = r
    partners = {}
    with open_text(D("partners.csv.gz")) as f:
        for r in csv.DictReader(f):
            k = (r["pdbid"], r["authchain"])
            if k in want and r["model"] == "1":
                partners[k] = r["partner_authchains"].split()

    # --- per-chain table + summary ---
    summary = Counter()
    with open(f"{name}_chains.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["pdbid", "authchain", "in_release", "NA_type", "method", "eligible", "reason",
                    "NtC", "pairs", "valence", "UCQS", "sequence_group", "group_members_in_list",
                    "pairing", "partner_chains", "partners_not_in_list"])
        for k in chains:
            m = methods.get(k)
            e = elig.get(k)
            if e:
                reason = "eligible" if e["eligible"] == "1" else e["reason"]
            else:
                reason = "not_in_eligibility_table"
            pr = found["pairs"].get(k)
            pairing, part, outside = "no_pairs_data", partners.get(k, []), []
            if pr:
                v = pr[0]
                same = int(v[pcol["cWW_complementary_same_chain"]]) + int(v[pcol["other_pairs_same_chain"]])
                cross = int(v[pcol["cWW_complementary_cross_chain"]]) + int(v[pcol["other_pairs_cross_chain"]])
                pairing = ("both" if same and cross else "within_chain_only" if same
                           else "with_other_chains_only" if cross else "unpaired")
                outside = [c for c in part if (k[0], c) not in want]
            g = assigned.get(k)
            u = ucqs.get(k, {})
            w.writerow([k[0], k[1], int(bool(m)), m[0][mcol["NA_type"]] if m else "",
                        m[0][mcol["method"]] if m else "", e["eligible"] if e else "", reason,
                        int(k in found["NtC"]), int(k in found["pairs"]), int(k in found["valence"]),
                        u.get("UCQS", ""), f"{g[0]}:{g[1]}:{g[2]}" if g else "",
                        counts[g] if g else "", pairing, " ".join(part), " ".join(outside)])
            summary[("chains", "listed")] += 1
            summary[("chains", "in the data release")] += bool(m)
            summary[("chains", "not in the data release (no NA chain, obsolete, wrong ID)")] += not m
            for tag, label in (("NtC", "with NtC data"), ("pairs", "with base-pair data"),
                               ("valence", "with valence data")):
                summary[("data", label)] += k in found[tag]
            summary[("data", "with UCQS")] += bool(u.get("UCQS"))
            summary[("data", "in a sequence group")] += bool(g)
            summary[("eligibility", reason)] += 1
            summary[("pairing", pairing)] += 1
            if pairing in ("both", "with_other_chains_only"):
                summary[("partners", "pairing with other chains")] += 1
                summary[("partners", "  all partner chains in the list")] += not outside
                summary[("partners", "  partner chain(s) not in the list")] += bool(outside)
    n = len(chains)
    if bad:
        summary[("chains", "unreadable lines in the list (not counted)")] = bad
    order = ["chains", "data", "eligibility", "pairing", "partners"]
    with open(f"{name}_list_summary.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["section", "item", "chains", "percent"])
        for s in order:
            for (sec, item), c in summary.items():
                if sec == s:
                    w.writerow([sec, item, c, "" if item.startswith("unreadable") else "%.1f" % (100 * c / n)])
    print(f"{name}: {summary[('chains', 'in the data release')]} of {n} chains in the data release",
          file=sys.stderr)


if __name__ == "__main__":
    main()
