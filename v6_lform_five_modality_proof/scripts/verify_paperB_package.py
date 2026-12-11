"""
Programmatic Verification Audit for Companion Paper 2 Package:
  1. Cosine-Prohibition Code Audit across all Python scripts
  2. Banned AI Buzzword Audit across MD, PDF text, PDF metadata, and SVG figure
  3. PDF Text & Metadata Audit via PyMuPDF (fitz):
       - 0 raw LaTeX tokens
       - 0 raw markdown tokens
       - 0 personal local path leaks across PDF, MD, SVG, and PY deliverables
       - Embedded figure verification, byte-identical alias PDF check, & page count report
  4. Render every PDF page to 180-DPI PNG for visual inspection
"""

import glob
import hashlib
import json
import os
import re
import fitz

WORK_DIR = os.path.dirname(os.path.abspath(__file__))
PDF_PATH = os.path.join(WORK_DIR, "PAPER_B_PROTEINA_TRAP_AND_MICROBIOME_ARTIFACT_ATLAS.pdf")
PDF_ALIAS_PATH = os.path.join(WORK_DIR, "Paper2_Tumor_Microbiome_Detection_Limits.pdf")
MD_PATH = os.path.join(WORK_DIR, "PAPER_B_PROTEINA_TRAP_AND_MICROBIOME_ARTIFACT_ATLAS.md")
PNG_PATH = os.path.join(WORK_DIR, "figB_proteinA_trap_and_crossomic_artifact_atlas.png")
SVG_PATH = os.path.join(WORK_DIR, "figB_proteinA_trap_and_crossomic_artifact_atlas.svg")
PNG_PATH_2 = os.path.join(WORK_DIR, "figB2_primary_bcell_3d_breakage_and_invadeseq_limits.png")
SVG_PATH_2 = os.path.join(WORK_DIR, "figB2_primary_bcell_3d_breakage_and_invadeseq_limits.svg")
PNG_PATH_3 = os.path.join(WORK_DIR, "figB3_lform_five_modality_proof_atlas.png")
SVG_PATH_3 = os.path.join(WORK_DIR, "figB3_lform_five_modality_proof_atlas.svg")
PNG_PATH_4 = os.path.join(WORK_DIR, "figB4_intracellular_lymphoma_ighv_and_tlr9_sterol.png")
SVG_PATH_4 = os.path.join(WORK_DIR, "figB4_intracellular_lymphoma_ighv_and_tlr9_sterol.svg")
PNG_PATH_5 = os.path.join(WORK_DIR, "figB5_three_body_paracrine_gastric_and_regime_atlas.png")
SVG_PATH_5 = os.path.join(WORK_DIR, "figB5_three_body_paracrine_gastric_and_regime_atlas.svg")

RENDER_DIR = os.environ.get(
    "PAPERB_RENDER_DIR",
    os.path.join(WORK_DIR, "_pdf_page_previews")
)
os.makedirs(RENDER_DIR, exist_ok=True)
for old_png in glob.glob(os.path.join(RENDER_DIR, "page_*.png")):
    os.remove(old_png)

# 1. Cosine-Prohibition Code Audit
COSINE_PATTERNS = [
    r"cosine_similarity",
    r"F\.normalize\s*\(",
    r"scipy\.spatial\.distance\.cosine",
    r"\bcdist\s*\([^)]*cosine",
    r"\bpdist\s*\([^)]*cosine",
    r"sklearn\.metrics\.pairwise\.cosine",
]
py_files = sorted(glob.glob(os.path.join(WORK_DIR, "*.py")))
cosine_violations = []
for pf in py_files:
    if os.path.basename(pf) == os.path.basename(__file__):
        continue
    with open(pf, "r", encoding="utf-8", errors="ignore") as fh:
        for lno, line in enumerate(fh, 1):
            for pat in COSINE_PATTERNS:
                if re.search(pat, line):
                    cosine_violations.append({"file": os.path.basename(pf), "line": lno, "text": line.strip()})

# 2. PDF Audit via PyMuPDF (fitz)
doc = fitz.open(PDF_PATH)
n_pages = len(doc)
pdf_size = os.path.getsize(PDF_PATH)
full_text = []
total_images = 0
rendered_pages = []
for idx, page in enumerate(doc, 1):
    txt = page.get_text("text")
    full_text.append(txt)
    total_images += len(page.get_images(full=True))
    pix = page.get_pixmap(dpi=180)
    out_p = os.path.join(RENDER_DIR, f"page_{idx:02d}.png")
    pix.save(out_p)
    rendered_pages.append(out_p)
pdf_meta = doc.metadata
doc.close()

joined_pdf_text = "\n".join(full_text)
md_text = open(MD_PATH, "r", encoding="utf-8").read()
svg_text = open(SVG_PATH, "r", encoding="utf-8").read()
svg_text_2 = open(SVG_PATH_2, "r", encoding="utf-8").read()
svg_text_3 = open(SVG_PATH_3, "r", encoding="utf-8").read()
svg_text_4 = open(SVG_PATH_4, "r", encoding="utf-8").read()
svg_text_5 = open(SVG_PATH_5, "r", encoding="utf-8").read()

# 3. Banned AI Buzzword Audit
BANNED_TERMS = [
    "zero-cosine",
    "zero cosine",
    "four-lock",
    "4-lock",
    "crucible",
    "checkmate",
    "shockwave",
    "trojan",
    "forensic",
    "firewall",
    "chassis",
    "armor",
    "battle-tested",
    "ironclad",
    "smoking gun",
    "paradigm-shattering",
    "adversarial",
    "0/212",
    "independent verifiers",
    "auditors",
    "referee stack",
]

buzzword_hits = []
for src_label, src_txt in [
    ("MD", md_text),
    ("PDF_TEXT", joined_pdf_text),
    ("PDF_META", json.dumps(pdf_meta)),
    ("SVG1", svg_text),
    ("SVG2", svg_text_2),
    ("SVG3", svg_text_3),
    ("SVG4", svg_text_4),
    ("SVG5", svg_text_5),
]:
    low = src_txt.lower()
    for term in BANNED_TERMS:
        cnt = low.count(term.lower())
        if cnt > 0:
            buzzword_hits.append({"source": src_label, "term": term, "count": cnt})

# Also verify legacy ZCS token was cleanly renamed to L2S in deliverables
zcs_hits = []
for src_label, src_txt in [("MD", md_text), ("PDF_TEXT", joined_pdf_text), ("SVG1", svg_text), ("SVG2", svg_text_2), ("SVG3", svg_text_3), ("SVG4", svg_text_4), ("SVG5", svg_text_5)]:
    m = re.findall(r"\bZCS\b", src_txt)
    if m:
        zcs_hits.append({"source": src_label, "count": len(m)})

# 4. Raw LaTeX and Markdown Leak Audit
LATEX_PATTERNS = [
    r"\\times", r"\\mathrm", r"\\text\{", r"\\exp\b", r"\\ln\b",
    r"\\rho\b", r"\\gamma\b", r"\\lambda\b", r"\\Omega\b",
    r"\\ge\b", r"\\le\b", r"\\pm\b",
    r"\\to\b", r"\\leftrightarrow", r"\^\{", r"_\{", r"\$", r"\\"
]
latex_hits = []
for pat in LATEX_PATTERNS:
    m = re.findall(pat, joined_pdf_text)
    if m:
        latex_hits.append({"pattern": pat, "count": len(m), "sample": m[:5]})

MD_PATTERNS = [r"\*\*", r"`", r"!\[", r"(?m)^#{1,3}\s", r"\*[A-Za-z]", r"[A-Za-z]\*"]
md_check_text = re.sub(r"HLA-[A-Z0-9]+\*\d{2}:\d{2}", "HLA_ALLELE", joined_pdf_text)
md_hits = []
for pat in MD_PATTERNS:
    m = re.findall(pat, md_check_text)
    if m:
        md_hits.append({"pattern": pat, "count": len(m), "sample": m[:5]})

# 5. Personal Local Path Leak Audit across PDF text, PDF metadata, MD, SVG, PY
LEAK_PATTERNS = [r"(?i)[A-Za-z]:\\Users\\[^\\\s]+", r"(?i)[A-Za-z]:/Users/[^/\s]+", r"(?i)/Users/[^/\s]+", r"(?i)/home/[^/\s]+"]
leak_hits = []

def scan_leaks(label, text):
    for pat in LEAK_PATTERNS:
        found = re.findall(pat, text)
        if found:
            leak_hits.append({"source": label, "pattern": pat, "count": len(found)})

scan_leaks("PDF_TEXT", joined_pdf_text)
scan_leaks("PDF_META", json.dumps(pdf_meta))
for fpath in [MD_PATH, SVG_PATH, SVG_PATH_2, SVG_PATH_3, SVG_PATH_4, SVG_PATH_5] + py_files:
    if os.path.basename(fpath) == os.path.basename(__file__):
        continue
    with open(fpath, "r", encoding="utf-8", errors="ignore") as fh:
        scan_leaks(os.path.basename(fpath), fh.read())

# 6. Check alias PDF byte identity
def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()

alias_exists = os.path.exists(PDF_ALIAS_PATH)
alias_identical = alias_exists and (sha256_file(PDF_PATH) == sha256_file(PDF_ALIAS_PATH))

passed = (
    not cosine_violations
    and not buzzword_hits
    and not zcs_hits
    and not latex_hits
    and not md_hits
    and not leak_hits
    and total_images >= 5
    and alias_identical
)

report = {
    "status": "PASS" if passed else "FAIL",
    "deliverables": {
        "png1_bytes": os.path.getsize(PNG_PATH),
        "svg1_bytes": os.path.getsize(SVG_PATH),
        "png2_bytes": os.path.getsize(PNG_PATH_2),
        "svg2_bytes": os.path.getsize(SVG_PATH_2),
        "png3_bytes": os.path.getsize(PNG_PATH_3),
        "svg3_bytes": os.path.getsize(SVG_PATH_3),
        "png4_bytes": os.path.getsize(PNG_PATH_4),
        "svg4_bytes": os.path.getsize(SVG_PATH_4),
        "png5_bytes": os.path.getsize(PNG_PATH_5),
        "svg5_bytes": os.path.getsize(SVG_PATH_5),
        "md_bytes": os.path.getsize(MD_PATH),
        "pdf_bytes": pdf_size,
        "pdf_alias_exists": alias_exists,
        "pdf_alias_identical": alias_identical,
        "pdf_pages": n_pages,
        "pdf_embedded_images": total_images,
        "pdf_metadata": pdf_meta,
    },
    "checks": {
        "cosine_violations_count": len(cosine_violations),
        "banned_buzzword_hits_count": len(buzzword_hits),
        "legacy_zcs_hits_count": len(zcs_hits),
        "pdf_raw_latex_glitches_count": len(latex_hits),
        "pdf_raw_markdown_glitches_count": len(md_hits),
        "personal_path_leaks_count": len(leak_hits),
    },
    "details": {
        "cosine_violations": cosine_violations,
        "buzzword_hits": buzzword_hits,
        "zcs_hits": zcs_hits,
        "latex_hits": latex_hits,
        "md_hits": md_hits,
        "leak_hits": leak_hits,
        "rendered_pages": rendered_pages,
    },
}

print(json.dumps(report, indent=2))
if not passed:
    raise SystemExit(1)
