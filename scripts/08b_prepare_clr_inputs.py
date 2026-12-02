"""Build conservative CLR input tables from audited study outputs.

No treatment effect is calculated here. QC-approved samples are selected before
prevalence filtering, and absent genus rows are not imputed as zero.
"""
from pathlib import Path
import argparse
import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("study_outputs", help="study_outputs.tsv with relative genus_counts_path")
parser.add_argument("sample_manifest")
parser.add_argument("output_prefix")
parser.add_argument("--exclude-study", help="Optional study ID to omit before rebuilding the shared reference set")
args = parser.parse_args()
project = Path(args.study_outputs).resolve().parent.parent
studies = pd.read_csv(args.study_outputs, sep="\t", dtype=str)
meta = pd.read_csv(args.sample_manifest, sep="\t", dtype=str).fillna("")
if args.exclude_study:
    if args.exclude_study not in set(studies.study_id):
        raise ValueError(f"Unknown study requested for exclusion: {args.exclude_study}")
    studies = studies[studies.study_id.ne(args.exclude_study)].reset_index(drop=True)
    meta = meta[meta.study_id.ne(args.exclude_study)].reset_index(drop=True)
if studies.study_id.duplicated().any() or meta.sample_id.duplicated().any():
    raise ValueError("Duplicate study or sample IDs")
if not meta.qc_pass.isin(["0", "1"]).all() or not meta.primary_include.isin(["0", "1"]).all():
    raise ValueError("qc_pass and primary_include must be binary")
selected = meta[(meta.qc_pass == "1") & (meta.primary_include == "1")]
if not selected.study_id.isin(studies.study_id).all():
    raise ValueError("Approved samples from unaudited studies")
tables = []
for _, row in studies.iterrows():
    table = pd.read_csv(project / row.genus_counts_path, sep="\t", index_col=0)
    ids = selected.loc[selected.study_id.eq(row.study_id), "sample_id"].tolist()
    if len(ids) < 10 or set(selected.loc[selected.study_id.eq(row.study_id), "group"]) != {"control", "ETEC"}:
        raise ValueError(f"Study lacks 10 eligible samples across both groups: {row.study_id}")
    if table[ids].sum().le(0).any():
        raise ValueError(f"Zero genus-assigned counts in approved samples: {row.study_id}")
    tables.append(table[ids])
counts = pd.concat(tables, axis=1, join="inner")
if counts.isna().any().any() or counts.shape[0] == 0:
    raise ValueError("Missing or empty shared genus IDs; absent rows were not imputed")
if counts.sum().le(0).any():
    raise ValueError("Zero count column")
counts.index.name = "genus_id"
output = Path(args.output_prefix)
output.parent.mkdir(parents=True, exist_ok=True)
counts.to_csv(str(output) + "_genus_counts.tsv", sep="\t")
selected.to_csv(str(output) + "_sample_manifest.tsv", sep="\t", index=False)
print("QC-approved studies:", selected.study_id.nunique())
print("QC-approved samples:", selected.shape[0])
print("Shared genus IDs without missing-row imputation:", counts.shape[0])
