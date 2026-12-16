# datanaut-update

Weekly update of the PDB-wide data behind DataNAut, the evaluation of RNA and DNA
structure datasets. After each PDB release these scripts refresh, for every entry with a
nucleic-acid polymer:

- RCSB metadata, 90%-identity sequence clusters of RNA and DNA chains;
- chain classification, NtC conformers, base pairs and valence geometry (from DNATCO);
- validation metrics and the UCQS (unified chain quality score) of all polymer chains;
- eligibility / problem-chain categories of all RNA and DNA chains;

and publish them as a dated release. The releases are read by the
[datanaut-nf](https://github.com/cernylab/datanaut-nf) Nextflow pipeline; the public releases are at
<https://datanaut.datmos.org/releases/>.

## Steps

`run_datasets_update.sh` runs one weekly update; any failing step stops the run and the
previous release stays `latest`.

| Step | Script |
|---|---|
| 1. RCSB metadata (sequences, entity types, protein clusters, resolution, dates, methods) of the changed entries; obsolete entries | `update_metadata.py` |
| 2. Sequence clusters of RNA and DNA (incremental, or `--full`) | `update_clusters.py` |
| 3. Chain classification; per-entry NtC, base pairs, valence (standalone DNATCO for entries without a DNATCO server file) | `update_entry_tables.py` (with `lib/identify_na_chains.py`, `lib/parse_ntc_conformations.py`, `lib/parse_base_pairs.py`) |
| 4. UCQS of the changed entries and of entries whose validation report is new, changed, gone or overdue; merged into the release table | `validation_tracker.py`, `ucqs_scores.py`, `release_tables.py merge-ucqs` |
| 5. Eligibility / problem-chain table | `update_eligibility.py` |
| 6. PDB-wide NtC / pairs / partners / valence tables; verified PDB RNA, DNA and hybrid chain lists | `release_tables.py aggregate` |
| 7. Sanity checks (no table may shrink by more than `MAX_SHRINK`); `RELEASE` file | `run_datasets_update.sh` |
| 8. Optional summary reports of the PDB-wide lists | `report/make_reports.sh` |

## Release contents

`RELEASES_DIR/<date>/`, with `RELEASES_DIR/latest` pointing to the newest one:

| File | Content |
|---|---|
| `rcsb_NA_graphQL.json.gz` | RCSB GraphQL records of all entries with an RNA or DNA polymer |
| `clusters_{RNA,DNA}.csv.gz` | 90%-identity sequence neighborhoods |
| `pdbid_chain_type_methods.csv.gz` | chain classification (NA type, method, completeness, DNATCO status, sequences) |
| `eligible_chains.csv.gz` | eligibility and problem-chain category of every RNA/DNA chain |
| `ucqs.csv.gz` | validation metrics and UCQS of all polymer chains |
| `ntc_stats.csv.gz`, `pairs_stats.csv.gz`, `valence_stats.csv.gz` | per-chain NtC, base-pair and valence statistics |
| `partners.csv.gz` | for chains with base pairs to other chains: partner chains and number of pairs |
| `PDB_{RNA,DNA,hybrid}_pdbid_chain.csv` | verified PDB-wide chain lists |
| `changed.txt`, `obsolete.txt` | entries processed / removed in this release |
| `validation_missing.txt` | entries without a validation report (`pending`, `scored_without_report`, `no_model`) |
| `RELEASE` | summary counts and a hash of the scripts |
| `report/` | (optional) `PDB_{RNA,DNA,hybrid}.pdf` and summary CSVs |

Logs go to `LOG_DIR/<date>/`, not into the release.

## Installation

Python 3 (tested with 3.13) with [gemmi](https://gemmi.readthedocs.io) (tested 0.7.5) and
[Biopython](https://biopython.org) >= 1.80 (tested 1.88); the scripts use only these
outside the standard library:

```sh
git clone https://github.com/cernylab/datanaut-update.git scripts
python3 -m venv venv
venv/bin/pip install -r scripts/requirements.txt
```

The standalone [DNATCO](https://github.com/cernylab/dnatco) (needs
[Node.js](https://nodejs.org) 18 or newer; tested with 22) computes the valence geometry
of every entry and the NtC assignment of entries without a DNATCO server file. Use the
prebuilt release:

```sh
TAG=v5.0.20261126      # latest: https://github.com/cernylab/dnatco/releases/latest
curl -LO https://github.com/cernylab/dnatco/releases/download/$TAG/dnatco_${TAG}_standalone.zip
mkdir -p dnatco/$TAG && unzip -q dnatco_${TAG}_standalone.zip -d dnatco/$TAG
ln -sfn $TAG dnatco/current
```

and point the `DNATCO` parameter to a wrapper such as `dnatco/dnatco.sh`:

```sh
#!/bin/sh
# absolute path of node: cron does not load nvm; extra memory for large ribosomes
exec /path/to/node --max-old-space-size=32768 /path/to/dnatco/current/dnatco/bin/dnatco.js "$@"
```

Other tools: bash, flock, gzip, rsync, curl and coreutils; for the optional reports
`Rscript` with cairo.

## Input data

| Data | Parameters | Source |
|---|---|---|
| PDB model mmCIFs | `MODEL_CIF_TEMPLATES` | wwPDB archive, `data/structures/divided/mmCIF/` |
| wwPDB validation reports (XML and mmCIF) | `VALIDATION_XML_TEMPLATES`, `VALIDATION_CIF_TEMPLATES` | wwPDB archive, `validation_reports/` |
| DNATCO extended mmCIFs (NtC classes, base pairs) | `SERVER_EXT_TEMPLATES` | `rsync.datmos.org::dnatco_extended_cif` |
| Chemical Component Dictionary | `CCD_FILE` | <https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz> |
| RCSB metadata, obsolete entries | (fetched by `update_metadata.py`) | <https://data.rcsb.org/graphql>, RCSB holdings API |
| list of changed entries | `CHANGED_IDS_FILE` | your own, see [Weekly runs](#weekly-runs) |
| excluded entries | `EXCLUDED_ENTRIES` | `data/excluded_entries.txt` of this repository |

**PDB mirror.** Only the entries with a nucleic-acid polymer are needed. Their list is
in the wwPDB file `pdb_entry_type.txt` (type `nuc` or `prot-nuc`):

```sh
PDB=/path/to/pdb
WWPDB=rsync.wwpdb.org::ftp        # port 33444; also PDBe and PDBj mirrors, see wwpdb.org
curl -sSfO https://files.wwpdb.org/pub/pdb/derived_data/pdb_entry_type.txt
awk '$2 ~ /nuc/ {print $1}' pdb_entry_type.txt > na_ids.txt
awk '{print substr($1,2,2) "/" $1 ".cif.gz"}' na_ids.txt > na_cif.txt
awk '{print substr($1,2,2) "/" $1 "/"}' na_ids.txt > na_val.txt
rsync -rlpt -z --port=33444 --files-from=na_cif.txt $WWPDB/data/structures/divided/mmCIF/ $PDB/cif/
rsync -rlpt -z --port=33444 --files-from=na_val.txt --exclude='*.pdf.gz' --exclude='*.png.gz' --exclude='*.svg.gz' \
    --exclude='*map_coef.cif.gz' $WWPDB/validation_reports/ $PDB/validation_reports/
```

(or mirror the whole `mmCIF/` and `validation_reports/` trees). The templates are then
`$PDB/cif/{middle}/{pdb_id}.cif.gz`,
`$PDB/validation_reports/{middle}/{pdb_id}/{pdb_id}_validation.xml.gz` and
`..._validation.cif.gz`.

**DNATCO extended mmCIFs.** These are the results of the DNATCO server for the whole PDB,
in the layout `<prefix>/<middle>/<id8>_dnatco_extended.cif.gz` (`0000/eh/00001ehz_...`, with a
`1ehz_...` symlink):

```sh
rsync -rlt rsync.datmos.org::dnatco_extended_cif/ /path/to/dnatco_ext/
# SERVER_EXT_TEMPLATES=/path/to/dnatco_ext/{prefix}/{middle}/{id8}_dnatco_extended.cif.gz
```

Entries without a server file get an extended mmCIF from the standalone DNATCO, which
has NtC classes but no base pairs.

## Configuration

Every data location is a parameter in the PARAMETERS block at the top of each script;
the defaults are `/path/to/...` placeholders. Parameters of `run_datasets_update.sh` can
be set in the environment; every Python step also takes `--set NAME=VALUE` overrides of
its PARAMETERS block (`lib/params.py`; lists comma-separated). Path templates use the
placeholders `{prefix}`, `{middle}`, `{pdb_id}`, `{id8}` and `{short}` (`lib/pdbid.py`),
so both classic (1abc) and extended (pdb_0001abcd) PDB IDs are handled. All scripts read
and write files ending with `.gz` compressed, on the fly (`lib/gzio.py`).

`examples/run_weekly.example.sh` puts all settings of one installation in one file (to be
called from cron); the commands below assume its variables are exported.

## Bootstrap (first release)

The first release is built from a snapshot of the RCSB metadata and the sequence clusters
of all NA entries (`BOOT_JSONS`, `BOOT_CLUSTERS`); everything else is computed. With
`na_ids.txt` from above:

```sh
mkdir -p boot
echo '[{"data":{"entries":[]}}]' > boot/empty.json
venv/bin/python3 scripts/update_metadata.py --changed na_ids.txt --json-in boot/empty.json \
    --json-out boot/rcsb_NA_graphQL.json.gz --obsolete-out boot/obsolete.txt
venv/bin/python3 scripts/update_clusters.py --full -n 16 --json boot/rcsb_NA_graphQL.json.gz \
    --clusters-out 'boot/clusters_{type}.csv.gz'

export BOOT_JSONS=$PWD/boot/rcsb_NA_graphQL.json.gz BOOT_CLUSTERS="$PWD/boot/clusters_{type}.csv.gz"
scripts/run_datasets_update.sh --bootstrap
```

(the full clustering can be time-consuming: about 30 minutes with 16 processes and 5 GB
of memory for the whole PDB in December 2026; the weekly incremental updates take 1-2
minutes). The bootstrap then classifies the chains and
computes NtC, base pairs, valence geometry, UCQS and eligibility of every entry. Most of
the time goes to the standalone DNATCO (valence geometry), which runs for every entry:
expect a day or more for the whole PDB. `BOOT_METHODS` (an existing chain classification
table) and `BOOT_VALENCE_DIR` (existing per-entry `*_valence_stats.csv`, in the store
layout `<prefix>/<middle>/<pdb_id>/`) are optional and only save time.
`run_datasets_update.sh --bootstrap IDS` first updates the snapshot with the entries in
IDS (new or changed since it was taken).

## Weekly runs

```sh
scripts/run_datasets_update.sh [CHANGED_IDS]     # default: CHANGED_IDS_FILE
```

`CHANGED_IDS` lists the PDB IDs new or modified since the previous release, one per line.
How it is produced is up to you; e.g. after syncing the mirror (wwPDB releases on
Wednesdays 00:00 UTC), the NA entries whose model mmCIF changed:

```sh
rsync -rlpt -z -i --port=33444 --files-from=na_cif.txt $WWPDB/data/structures/divided/mmCIF/ $PDB/cif/ \
  | awk '$1 ~ /^>f/ {print substr($2, 4, 4)}' > changed_ids.txt
```

(with `na_ids.txt` and `na_cif.txt` refreshed first). Validation reports regenerated by
wwPDB need not be listed: `validation_tracker.py` finds them. A run whose list equals that
of the latest release does nothing.

A new release is built in `WORK_DIR/<date>.tmp` and moved to `RELEASES_DIR/<date>` when
complete; only the newest `KEEP_RELEASES` releases are kept. The per-entry stores (NtC,
pairs, valence, standalone DNATCO files) and the validation state are kept in
`STORE_DIR`. Entries listed in `UCQS_RESCORE_FILE` are rescored in the next run (e.g.
after a change of the scoring rules).

The steps can also be run on their own, e.g.

    python3 ucqs_scores.py -j 8 -o ucqs.csv ids.txt
    python3 update_clusters.py --add-missing --remove obsolete.txt
    python3 update_entry_tables.py -j 16 --remove obsolete.txt changed_ids.txt
    python3 update_metadata.py --changed changed_ids.txt

## The scripts

### ucqs_scores.py

The UCQS (unified chain quality score) of the DataNAut paper (in preparation) ranks
chains of different polymer types and experimental methods on one scale; lower is better:

    UCQS = s * (resolution + sum_i w_i m_i)

The metrics m_i are per chain, from the wwPDB validation report: R_free (entry), RSCC and
RSR (averages over the observed residues of the chain), Q-score and average residue
inclusion (cryo-EM), the fraction of unobserved residues, and the per-chain clashscore
(the clashscore of the entry if it cannot be computed per chain). RSCC, Q-score and
average residue inclusion enter as 1 - x. Weights w_i and scaling factors s
(Supplementary Table S2 of the paper; `WEIGHTS`, `FACTORS` in the script):

| Polymer, method | R_free | 1 - RSCC | RSR | 1 - Q-score | 1 - res. incl. | frac. unobs. | clashscore | s |
|---|---|---|---|---|---|---|---|---|
| RNA, X-ray | 20.99 | 6.863 | 19.52 | | | 5.215 | 0.052 | 1 |
| RNA, cryo-EM | | | | 2.901 | 2.150 | 1.966 | 0.056 | 2.101 |
| DNA, X-ray | 17.02 | 8.827 | 19.86 | | | 12.77 | 0.042 | 1.150 |
| DNA, cryo-EM | | | | 2.630 | 1.941 | 1.337 | 0.037 | 2.021 |
| protein, X-ray | 16.48 | 15.00 | 20.83 | | | 9.934 | 0.076 | 1.177 |
| protein, cryo-EM | | | | 3.077 | 2.174 | 2.146 | 0.061 | 2.011 |

The scaling factors put the scores on the scale of RNA X-ray structures (mode matching).
A missing value gets a penalty (`PENALTY`): 100 for resolution and clashscore, 1 for
R_free, 40 for RSR, -1 for RSCC, Q-score and average residue inclusion (i.e. 2 after
1 - x). Each value is taken from the first source that has it: the validation XML report,
the validation mmCIF, the model mmCIF, the penalty.

Chains, polymer types and sequence lengths are read from the model mmCIF. Chains of RNA /
DNA entities are scored as RNA / DNA, chains of DNA/RNA hybrid entities as DNA if >= 50%
of their nucleotides are deoxyribonucleotides, otherwise as RNA. Cryo-EM entries use the
cryo-EM formula, all other methods (X-ray, NMR, neutron, ...) the X-ray formula.

`lib/clashscore_per_chain.py` (per-chain clashscore) and `lib/rna_h_counts.py`
(hydrogens from the CCD) are the helpers of the original scripts.

Entries without any validation report are skipped (status `no_report`), except those in
`--no-report-ok`, which are scored from the model mmCIF with the penalty values for all
validation metrics. `--status` writes per entry the status (`scored`,
`scored_without_report`, `no_report`, `no_model`, `failed`), method and release date. The
run fails only if more than 20% of the entries that have a report get no score.

`ids.txt`: PDB IDs (all polymer chains) or "pdbid chain" lines.

### validation_tracker.py

The weekly list of changed entries contains new and modified models, but not the
validation reports that change on their own: wwPDB regenerates reports (e.g. most NA
reports in March 2026), and a report can appear only after the entry (delayed at wwPDB,
or by a failed mirror sync).

The validation state (`STORE_DIR/validation_state.tsv.gz`) keeps for each NA entry the
size, modification time and md5 of the validation XML and mmCIF it was scored with, and
the status of entries without a report. Step 4:

1. `scan`: the reports of all NA entries against the state (md5 only for files whose size
   or time changed; a touched file is not rescored). Entries to score: the changed list,
   entries whose report is new, changed or gone (the old UCQS is dropped until a report is
   back), and overdue entries;
2. `ucqs_scores.py` on these, with `--no-report-ok` for the overdue ones;
3. `release_tables.py merge-ucqs`;
4. `record`: the new state (installed only when the release is published, so a failed run
   is repeated in full) and `validation_missing.txt`:
   - `pending`: no report yet, no UCQS;
   - `scored_without_report`: still no report `NO_REPORT_DAYS` (28) days after release;
     UCQS from the penalty values, rescored when a report appears;
   - `no_model`: no model mmCIF and no report (integrative structures).

The first run without a state rescores all entries once.

### update_clusters.py

90%-identity sequence neighborhoods of RNA and DNA entities (type from the RCSB
metadata), one cluster file per type.

- `--full`: everything from scratch (renumbers all groups);
- default: incremental; `--add-missing` adds all entries of the metadata not yet in the
  files, `-a ids.txt` given entries; existing group numbers stay stable;
- `--remove obsolete.txt`: drops the records of obsoleted entries (neighborhoods are not
  recomputed; a periodic `--full` run restores exact agreement with a fresh clustering).

### update_entry_tables.py

For the changed entries: extended mmCIF from the DNATCO server, else from the standalone
DNATCO (no base pairs); chain classification rows merged into the PDB-wide table; NtC and
base-pair tables per entry; valence statistics from the standalone DNATCO, reused unless
the extended mmCIF is newer. Empty server files are treated as missing.

### update_eligibility.py

For every RNA/DNA chain (chains of the classification table plus chains of entities typed
RNA/DNA in the RCSB metadata, so mirror-image and non-nucleotide chains are included)
whether it is eligible, and if not why: `excluded_entry`, `not_in_current_PDB`,
`L_enantiomer_majority`, `no_nucleotide_monomer`, `P_trace`, `abasic`, `short_reference`.
`--all` evaluates everything, otherwise only the changed entries are recomputed.

Almost all ineligible chains are caught by these rules (about 5,650 of 67,000 chains in
December 2026). `data/excluded_entries.txt` is only for errors the rules cannot detect,
e.g. wrong connectivity in the deposited model; it lists two entries. Add an entry as
`pdbid  # reason (date)`, one per line.

### update_metadata.py

Reads the list of changed PDB IDs, fetches their RCSB GraphQL records, adds or replaces
the entries with an RNA or DNA polymer in the metadata JSON (in place, so the order stays
stable), removes entries that no longer contain RNA/DNA, and drops the entries listed by
RCSB as removed, writing them to `obsolete.txt`.

### release_tables.py

`merge-ucqs`: UCQS rows of the rescored entries replace those of the previous release.
`aggregate`: concatenates the per-entry stores into the PDB-wide tables and writes the
verified PDB RNA / DNA / hybrid chain lists.

### report/

`make_reports.sh RELEASE_DIR [OUT_DIR]` evaluates the PDB-wide chain lists of a release
with the per-dataset report of datanaut-nf (`extract_dataset.py` and
`plot_dataset.R_template` are copies of its `bin/` files; keep them in step). A failed
report is only a warning; the release is then published without `report/`.

## Validation

- `ucqs_scores.py` reproduces the UCQS of the DataNAut paper for 48/48 test chains (RNA/DNA x
  X-ray/cryo-EM).
- `update_clusters.py`: incremental update of the whole-PDB clusters with three months of
  new entries is identical (up to group numbering) to a full re-clustering; `--full`
  reproduces the original clustering exactly on a 2,968-entry subset.
- `update_entry_tables.py`: NtC, base pairs, valence and classification identical to the
  previous project tables on the test entries.
- `update_eligibility.py`: all 20,171 RNA and 25,179 DNA candidate chains identical to the
  previous eligibility table.
- `validation_tracker.py`: weekly runs with reports removed, regenerated, touched and
  restored give the expected rescoring.
- `run_datasets_update.sh`: end-to-end bootstrap + weekly run.

## Citation

DataNAut (including the UCQS): paper in preparation.
NtC, base-pair and valence data come from DNATCO (https://dnatco.datmos.org/); please
also cite:

- NtC classes and the CANA alphabet: Černý J, Božíková P, Svoboda J, Schneider B.
  A unified dinucleotide alphabet describing both RNA and DNA structures.
  *Nucleic Acids Res.* 2020;48(11):6367–6381.
  [doi:10.1093/nar/gkaa383](https://doi.org/10.1093/nar/gkaa383)
- DNATCO: Černý J, Malý M, Božíková P, Prchalová T, Svoboda J, Biedermannová L,
  Schneider B. DNATCO v5.0: integrated web platform for 3D nucleic acid structure
  analysis. *Nucleic Acids Res.* 2026;54(1).
  [doi:10.1093/nar/gkaf1491](https://doi.org/10.1093/nar/gkaf1491)
- Valence geometry: Černý J, Nicholls RA, Brzezinski D, et al. New targets and procedures
  for validating the valence geometry of nucleic acid structures. *Nucleic Acids Res.*
  2026;54(1). [doi:10.1093/nar/gkaf1335](https://doi.org/10.1093/nar/gkaf1335)

## License

MIT, see [LICENSE](LICENSE). `lib/jcdna.mat` is the NUC.4.4 nucleotide substitution
matrix (Todd Lowe, 1992; distributed with NCBI BLAST and Biopython), extended by Jiří Černý
(U scores as T; I, P, X and Z as N).
