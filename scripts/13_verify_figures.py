"""Audit final figure files and complete R forest-plot coverage."""
from pathlib import Path
import re
import pandas as pd
from PIL import Image
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
rows = []
for path in sorted((ROOT / "figures").glob("Figure_*.png")):
    with Image.open(path) as image:
        image.verify()
    with Image.open(path) as image:
        rows.append({"file": str(path.relative_to(ROOT)), "kind": "main_png",
                     "pages_or_width": image.width, "height_or_estimated": image.height,
                     "expected": "nonempty valid PNG", "status": "pass"})

for name in ["primary", "exclude_PRJNA875031", "exclude_PRJNA1110050"]:
    directory = ROOT / "results" / "meta_analysis" / name
    pdf = directory / "forest_all_common_genera.pdf"
    meta = pd.read_csv(directory / "meta_results.tsv", sep="\t")
    expected = int(meta.status.eq("estimated").sum())
    reference = pd.read_csv(directory / "reference_taxa.tsv", sep="\t")
    expected_titles = [re.search(r"(?:^|\|)Genus=([^|]+)", x).group(1) for x in reference.genus_id]
    reader = PdfReader(str(pdf))
    texts = [page.extract_text() or "" for page in reader.pages]
    normalize = lambda value: re.sub(r"[^a-z0-9]+", "", value.lower())
    normalized_texts = [normalize(text) for text in texts]
    missing_titles = [title for title in expected_titles if not any(normalize(title) in text for text in normalized_texts)]
    matched = expected - len(missing_titles)
    if missing_titles:
        print("Unmatched PDF titles after whitespace normalization:", missing_titles)
    status = "pass" if len(reader.pages) == expected and matched == expected and all(text.strip() for text in texts) else "fail"
    rows.append({"file": str(pdf.relative_to(ROOT)), "kind": "complete_R_forest_pdf",
                 "pages_or_width": len(reader.pages), "height_or_estimated": expected,
                 "expected": f"one nonempty page per estimable genus; genus titles matched={matched}",
                 "status": status})
    if status != "pass":
        raise ValueError(f"Forest coverage verification failed: {name}; pages={len(reader.pages)}, expected={expected}, titles={matched}")

out = ROOT / "results/qc/final_figure_verification.tsv"
pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
print(pd.DataFrame(rows).to_string(index=False))
print("FINAL_FIGURE_AUDIT_OK")
