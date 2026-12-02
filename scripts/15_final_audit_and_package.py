"""Final scientific/output assertions and packaging of verified deliverables."""
from pathlib import Path
import hashlib
import json
import zipfile
import pandas as pd
from docx import Document

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "deliverables"
DOCX = OUT / "ETEC_cross_study_manuscript.docx"
MD = OUT / "ETEC_cross_study_manuscript.md"
CN = OUT / "中文结果核对摘要.md"
for path in [DOCX, MD, CN]:
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(path)

primary = pd.read_csv(ROOT / "results/meta_analysis/primary/meta_results.tsv", sep="\t")
nie = pd.read_csv(ROOT / "results/meta_analysis/exclude_PRJNA875031/meta_results.tsv", sep="\t")
du = pd.read_csv(ROOT / "results/meta_analysis/exclude_PRJNA1110050/meta_results.tsv", sep="\t")
assert len(primary) == 52 and primary.status.eq("estimated").all()
assert len(nie) == 54 and nie.status.eq("estimated").all()
assert len(du) == 67 and du.status.eq("estimated").all()
assert not (primary.q_BH < 0.05).any()
assert (nie.q_BH < 0.05).sum() == 2
assert not (du.q_BH < 0.05).any()
pseudo = pd.read_csv(ROOT / "results/meta_analysis/primary/pseudocount_sensitivity_meta.tsv", sep="\t")
assert not (pseudo.q_BH < 0.05).any()
nie_pseudo = pd.read_csv(ROOT / "results/meta_analysis/exclude_PRJNA875031/pseudocount_sensitivity_meta.tsv", sep="\t")
assert not (nie_pseudo.q_BH < 0.05).any()
assert len(pd.read_csv(ROOT / "tables/Table_3_clr_meta_results.tsv", sep="\t")) == 52

markdown = MD.read_text(encoding="utf-8")
chinese = CN.read_text(encoding="utf-8")
for expected in ["61 terminal colonic libraries", "Fifty-two common-reference genera", "minimum q = 0.4758",
                 "I² = 77.6%", "No genus passed BH adjustment after excluding Du"]:
    assert expected in markdown, expected
for expected in ["61 份终末结肠文库", "最小 BH q 为 0.4758", "没有任何菌属通过 BH 多重校正",
                 "不能称为差异显著菌属、稳定生物标志物或绝对丰度下降"]:
    assert expected in chinese, expected

document = Document(str(DOCX))
text = "\n".join(p.text for p in document.paragraphs)
assert "Cross-study reproducibility and heterogeneity" in text
assert "References" in text and "Figures" in text and "Tables" in text
assert len(document.tables) == 4
assert len(document.tables[2].rows) == 53  # header plus all 52 estimable genera
assert len(document.inline_shapes) == 4
assert "TO_REVIEW" not in text

quality_zip = OUT / "supplementary/Supplementary_File_2_quality_and_error_models.zip"
with zipfile.ZipFile(quality_zip) as archive:
    assert archive.testzip() is None
    quality_members = len(archive.namelist())
assert quality_members == 20

# Record observed verification, including the unavailable DOCX rendering route.
audit = {
    "scientific_numeric_assertions": "passed",
    "primary_genera": 52,
    "primary_BH_significant": 0,
    "exclude_Nie_genera": 54,
    "exclude_Nie_BH_significant_primary_pseudocount": 2,
    "exclude_Nie_BH_significant_alternative_pseudocounts": 0,
    "exclude_Du_genera": 67,
    "exclude_Du_BH_significant": 0,
    "docx_validation": "PASSED: docx.py build, 20 XSD parts plus semantic checks",
    "docx_tables": len(document.tables),
    "docx_table_3_data_rows": len(document.tables[2].rows) - 1,
    "docx_embedded_main_figures": len(document.inline_shapes),
    "main_figures_visually_opened_and_reviewed": True,
    "complete_forest_pages_verified": {"primary": 52, "exclude_Nie": 54, "exclude_Du": 67},
    "docx_visual_pdf_render": "not run: LibreOffice/soffice was not available",
    "author_metadata": "author, affiliation, funding, contribution, conflict and acknowledgement fields require author completion",
    "quality_and_error_model_archive_members": quality_members,
}
(OUT / "supplementary/Final_delivery_audit.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")

manifest = OUT / "SHA256SUMS.tsv"
files = sorted(p for p in OUT.rglob("*") if p.is_file() and p.name not in {manifest.name, "ETEC_cross_study_results_package.zip"})
manifest.write_text("sha256\tbytes\trelative_path\n" + "".join(
    f"{hashlib.sha256(path.read_bytes()).hexdigest()}\t{path.stat().st_size}\t{path.relative_to(OUT)}\n"
    for path in files), encoding="utf-8")

package = OUT / "ETEC_cross_study_results_package.zip"
with zipfile.ZipFile(package, "w", compression=zipfile.ZIP_DEFLATED) as archive:
    for path in sorted(p for p in OUT.rglob("*") if p.is_file() and p != package):
        archive.write(path, arcname=str(path.relative_to(OUT)))
with zipfile.ZipFile(package) as archive:
    assert archive.testzip() is None
    package_members = len(archive.namelist())

print(json.dumps(audit, indent=2, ensure_ascii=False))
print("PACKAGE_OK", package, "members=", package_members, "bytes=", package.stat().st_size)
print("FINAL_DELIVERY_AUDIT_OK")
