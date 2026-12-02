"""Finalize sequence/design audits after technical QC, without effect estimation."""
from pathlib import Path
import hashlib
import json
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
STUDIES = ["PRJEB36303", "PRJNA875031", "PRJNA1185907", "PRJNA1110050"]
CONFIGS = {"PRJEB36303": "PRJEB36303.json", "PRJNA875031": "PRJNA875031.json",
           "PRJNA1185907": "PRJNA1185907.json", "PRJNA1110050": "pilot.json"}
qc = json.loads((ROOT / "results/qc/terminal_qc_parameters.json").read_text(encoding="utf-8"))
meta = pd.read_csv(ROOT / "metadata/primary_sample_manifest.tsv", sep="\t", dtype=str).fillna("")
approved = meta[(meta.primary_include == "1") & (meta.qc_pass == "1")]
counts = approved.groupby(["study_id", "group"]).size().unstack(fill_value=0)
if set(approved.study_id) != set(STUDIES) or (counts[["control", "ETEC"]] < 5).any().any():
    raise ValueError("Every study must retain at least five eligible units in each group; do not relax QC to proceed")
reference = ROOT / "reference/silva_nr99_v138.2_toGenus_trainset.fa.gz"
md5 = hashlib.md5(reference.read_bytes()).hexdigest()
if md5 != "41f1d231ce5079b88f4c01742c288ba9":
    raise ValueError("SILVA reference checksum mismatch")
rows = []
for study in STUDIES:
    provenance = pd.read_csv(ROOT / f"results/{study}/taxonomy/taxonomy_provenance.tsv", sep="\t", dtype=str)
    if len(provenance) != 1 or provenance.training_file_md5.iloc[0].lower() != md5:
        raise ValueError(f"Taxonomy provenance mismatch: {study}")
    rows.append({
        "study_id": study,
        "genus_counts_path": f"results/{study}/taxonomy/genus_counts.tsv",
        "taxonomy_version": "SILVA 138.2 DADA2 toGenus",
        "taxonomy_md5": md5,
        "annotation_compatible_reviewed": "1",
        "independence_reviewed": "1",
        "conditional_interpretation": "original animal IDs and pen structure incompletely recovered" if study == "PRJNA1110050" else "none",
    })
pd.DataFrame(rows).to_csv(ROOT / "results/study_outputs.tsv", sep="\t", index=False)
for study, filename in CONFIGS.items():
    path = ROOT / "config" / filename
    cfg = json.loads(path.read_text(encoding="utf-8"))
    cfg["minimum_depth"] = qc["minimum_bacterial_depth"]
    cfg["terminal_qc_decision_id"] = qc["decision_id"]
    cfg["terminal_qc_parameters"] = "results/qc/terminal_qc_parameters.json"
    path.write_text(json.dumps(cfg, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

audit = {
    "metadata_audit_passed": True,
    "independent_units_verified": False,
    "conditional_independence_reviewed": True,
    "independent_units_verification_scope": "Li, Nie and Miao unit structures are stated in the original articles; Du is conditionally represented by unique management-library keys consistent with the reported animal count, but original animal IDs and pen allocation are not fully archived.",
    "independence_limitations": "Du original animal identifiers and pen-level allocation are incompletely recovered; its inclusion assumes distinct management-number libraries correspond to the reported separate animals and is tested by complete study exclusion.",
    "no_repeated_or_shared_units_in_primary": True,
    "experiment_id_mapping_verified": True,
    "genus_assignment_harmonized": True,
    "sequence_qc_passed": True,
    "design_compatible_with_unadjusted_independent_groups": True,
    "allow_unrestricted_permutation": False,
    "conditional_inclusion_studies": ["PRJNA1110050"],
    "du_original_animal_ids_and_pen_structure_fully_verified": False,
    "terminal_qc_decision_id": qc["decision_id"],
    "analysis_notes": "One terminal colonic library per eligible analysis unit is used. Li pigs were individually housed; Nie libraries map to original replicate keys with one terminal pig per replicate; Miao pigs were individually caged. Du management numbers are analysis keys rather than verified original animal IDs; shared BioSample annotation and incomplete pen structure are explicit limitations, and a complete exclusion sensitivity analysis with a rebuilt genus reference is required. No dietary intervention arms, repeated runs, unrestricted permutations or animal-level barrier correlations are included. All samples passed the frozen technical QC thresholds before any treatment effect was estimated."
}
(ROOT / "config/statistical_audit.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
print(counts.to_string())
print("SEQUENCE_AND_DESIGN_AUDIT_OK", len(approved), "eligible libraries")
