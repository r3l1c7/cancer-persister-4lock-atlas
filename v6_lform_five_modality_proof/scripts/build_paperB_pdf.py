"""
Compile Companion Paper 2 to publication-grade ReportLab PDF:
  PAPER_B_PROTEINA_TRAP_AND_MICROBIOME_ARTIFACT_ATLAS.pdf
  Paper2_Tumor_Microbiome_Detection_Limits.pdf

Styling:
  - Full Unicode DejaVu Sans / DejaVu Sans Mono
  - CC0-1.0 Public Domain header & footer
  - Embedded 300-DPI Figure 1 (figB_proteinA_trap_and_crossomic_artifact_atlas.png)
  - Zero raw LaTeX, zero raw markdown '**', zero personal local paths
"""

import os
import re
import html
import shutil
import matplotlib
from PIL import Image as PILImage

from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT, TA_JUSTIFY
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle,
    HRFlowable, KeepTogether, PageBreak
)

WORK_DIR = os.path.dirname(os.path.abspath(__file__))
MD_PATH = os.path.join(WORK_DIR, "PAPER_B_PROTEINA_TRAP_AND_MICROBIOME_ARTIFACT_ATLAS.md")
OUT_PDF = os.path.join(WORK_DIR, "PAPER_B_PROTEINA_TRAP_AND_MICROBIOME_ARTIFACT_ATLAS.pdf")
OUT_PDF_ALIAS = os.path.join(WORK_DIR, "Paper2_Tumor_Microbiome_Detection_Limits.pdf")


def register_fonts():
    ttf_dir = os.path.join(os.path.dirname(matplotlib.__file__), "mpl-data", "fonts", "ttf")
    pdfmetrics.registerFont(TTFont("DejaVu", os.path.join(ttf_dir, "DejaVuSans.ttf")))
    pdfmetrics.registerFont(TTFont("DejaVu-Bold", os.path.join(ttf_dir, "DejaVuSans-Bold.ttf")))
    pdfmetrics.registerFont(TTFont("DejaVu-Oblique", os.path.join(ttf_dir, "DejaVuSans-Oblique.ttf")))
    pdfmetrics.registerFont(TTFont("DejaVu-BoldOblique", os.path.join(ttf_dir, "DejaVuSans-BoldOblique.ttf")))
    pdfmetrics.registerFont(TTFont("DejaVuMono", os.path.join(ttf_dir, "DejaVuSansMono.ttf")))
    pdfmetrics.registerFont(TTFont("DejaVuMono-Bold", os.path.join(ttf_dir, "DejaVuSansMono-Bold.ttf")))
    pdfmetrics.registerFontFamily(
        "DejaVu",
        normal="DejaVu",
        bold="DejaVu-Bold",
        italic="DejaVu-Oblique",
        boldItalic="DejaVu-BoldOblique",
    )


def latex_to_rl_xml(expr: str) -> str:
    """Convert inline LaTeX math cleanly to Unicode + ReportLab XML (zero raw LaTeX)."""
    s = expr.strip()

    # Exact composite expressions first
    exact_map = [
        (r"K_{\mathrm{RBF}} = \exp(-\gamma \|v_{\mathrm{obs}} - v_{\mathrm{pred}}\|_2^2 / \|v_{\mathrm{pred}}\|_2^2)",
         "<i>K</i><sub>RBF</sub> = exp(−γ ‖<i>v</i><sub>obs</sub> − <i>v</i><sub>pred</sub>‖<sub>2</sub><sup>2</sup> / ‖<i>v</i><sub>pred</sub>‖<sub>2</sub><sup>2</sup>)"),
        (r"K_{\mathrm{RBF}} = \exp(-1.5 \|v_{\mathrm{obs}} - v_{\mathrm{pred}}\|_2^2 / (\|v_{\mathrm{pred}}\|_2^2 + 10^{-8}))",
         "<i>K</i><sub>RBF</sub> = exp(−1.5 ‖<i>v</i><sub>obs</sub> − <i>v</i><sub>pred</sub>‖<sub>2</sub><sup>2</sup> / (‖<i>v</i><sub>pred</sub>‖<sub>2</sub><sup>2</sup> + 10<sup>−8</sup>))"),
        (r"\mathrm{L2S} = 12.0 K_{\mathrm{RBF}} + 8.0 f_{by} + 1.2 L_{\mathrm{consec}} + 6.0 f_{\mathrm{expl}} + 0.12 S_{\mathrm{logI}} + B_{\mathrm{dual}} - P_{\mathrm{rms}}",
         "L2S = 12.0 <i>K</i><sub>RBF</sub> + 8.0 <i>f</i><sub>by</sub> + 1.2 <i>L</i><sub>consec</sub> + 6.0 <i>f</i><sub>expl</sub> + 0.12 <i>S</i><sub>logI</sub> + <i>B</i><sub>dual</sub> − <i>P</i><sub>rms</sub>"),
        (r"\mathrm{ZCS} = 12.0 K_{\mathrm{RBF}} + 8.0 f_{by} + 1.2 L_{\mathrm{consec}} + 6.0 f_{\mathrm{expl}} + 0.12 S_{\mathrm{logI}} + B_{\mathrm{dual}} - P_{\mathrm{rms}}",
         "L2S = 12.0 <i>K</i><sub>RBF</sub> + 8.0 <i>f</i><sub>by</sub> + 1.2 <i>L</i><sub>consec</sub> + 6.0 <i>f</i><sub>expl</sub> + 0.12 <i>S</i><sub>logI</sub> + <i>B</i><sub>dual</sub> − <i>P</i><sub>rms</sub>"),
        (r"\|v - r\|_2 / \|r\|_2",
         "‖<i>v</i> − <i>r</i>‖<sub>2</sub> / ‖<i>r</i>‖<sub>2</sub>"),
        (r"\exp(-\gamma \|v - r\|_2^2)",
         "exp(−γ ‖<i>v</i> − <i>r</i>‖<sub>2</sub><sup>2</sup>)"),
        (r"v_k = \ln(1 + I_k / I_{\mathrm{noise}})",
         "<i>v</i><sub>k</sub> = ln(1 + <i>I</i><sub>k</sub> / <i>I</i><sub>noise</sub>)"),
        (r"\lambda_{95}", "λ<sub>95</sub>"),
        (r"\text{C}_{21}\text{H}_{39}\text{O}^+", "C<sub>21</sub>H<sub>39</sub>O<sup>+</sup>"),
        (r"^{13}\text{C}", "<sup>13</sup>C"),
        (r"^{15}\text{N}", "<sup>15</sup>N"),
        (r"b^+/y^+", "<i>b</i><sup>+</sup>/<i>y</i><sup>+</sup>"),
        (r"b^{2+}/y^{2+}", "<i>b</i><sup>2+</sup>/<i>y</i><sup>2+</sup>"),
        (r"K_{\mathrm{RBF}}", "<i>K</i><sub>RBF</sub>"),
        (r"v_{\mathrm{pred}}", "<i>v</i><sub>pred</sub>"),
        (r"v_{\mathrm{obs}}", "<i>v</i><sub>obs</sub>"),
        (r"f_{by}", "<i>f</i><sub>by</sub>"),
        (r"L_{\mathrm{consec}}", "<i>L</i><sub>consec</sub>"),
        (r"f_{\mathrm{expl}}", "<i>f</i><sub>expl</sub>"),
        (r"S_{\mathrm{logI}}", "<i>S</i><sub>logI</sub>"),
        (r"B_{\mathrm{dual}}", "<i>B</i><sub>dual</sub>"),
        (r"P_{\mathrm{rms}}", "<i>P</i><sub>rms</sub>"),
        (r"\mathrm{ppm}_{\mathrm{rms}}", "ppm<sub>rms</sub>"),
        (r"\mathrm{Da}_{\mathrm{rms}}", "Da<sub>rms</sub>"),
        (r"\Delta\mathrm{L2S}", "ΔL2S"),
        (r"N_{\mathrm{decoy,mean}}", "<i>N</i><sub>decoy,mean</sub>"),
        (r"N_{\mathrm{decoy}}", "<i>N</i><sub>decoy</sub>"),
        (r"N_{\mathrm{target}}", "<i>N</i><sub>target</sub>"),
        (r"\varepsilon_{\min}", "ε<sub>min</sub>"),
        (r"K_{\min}", "<i>K</i><sub>min</sub>"),
        (r"\Delta cagA", "Δ<i>cagA</i>"),
        (r"\log_{2}", "log<sub>2</sub>"),
        (r"\log_2", "log<sub>2</sub>"),
        (r"\log_{1\mathrm{p}}", "log<sub>1p</sub>"),
        (r"\mathcal{C}", "<i>C</i>"),
        (r"L_{\mathrm{kb}}", "<i>L</i><sub>kb</sub>"),
        (r"\mathrm{CPM}", "CPM"),
        (r"\mathrm{UMI}", "UMI"),
        (r"f_{1}^{2}", "<i>f</i><sub>1</sub><sup>2</sup>"),
        (r"f_{0}", "<i>f</i><sub>0</sub>"),
        (r"f_{1}", "<i>f</i><sub>1</sub>"),
        (r"f_{2}", "<i>f</i><sub>2</sub>"),
        (r"R^{2}", "<i>R</i><sup>2</sup>"),
        (r"R^2", "<i>R</i><sup>2</sup>"),
        (r"L_{2}", "<i>L</i><sub>2</sub>"),
        (r"L_2", "<i>L</i><sub>2</sub>"),
        (r"p_0", "<i>p</i><sub>0</sub>"),
        (r"_{n}", "<sub><i>n</i></sub>"),
    ]
    for old, new in exact_map:
        s = s.replace(old, new)

    # Scientific notation: 10^{-19}, 10^{-8}, etc.
    s = re.sub(r"10\^\{([^}]+)\}", lambda m: f"10<sup>{m.group(1).replace('-', '−')}</sup>", s)

    # Generic subscripts and superscripts
    s = re.sub(r"_\{([^}]+)\}", r"<sub>\1</sub>", s)
    s = re.sub(r"\^\{([^}]+)\}", r"<sup>\1</sup>", s)

    # Greek & operators
    replacements = [
        (r"\times", "×"),
        (r"\cdot", "·"),
        (r"\rho", "ρ"),
        (r"\gamma", "γ"),
        (r"\kappa", "κ"),
        (r"\lambda", "λ"),
        (r"\varepsilon", "ε"),
        (r"\epsilon", "ε"),
        (r"\Omega", "Ω"),
        (r"\alpha", "α"),
        (r"\beta", "β"),
        (r"\Delta", "Δ"),
        (r"\delta", "δ"),
        (r"\sigma", "σ"),
        (r"\tau", "τ"),
        (r"\chi", "χ"),
        (r"\mu", "µ"),
        (r"\ge", "≥"),
        (r"\le", "≤"),
        (r"\approx", "≈"),
        (r"\pm", "±"),
        (r"\in", "∈"),
        (r"\infty", "∞"),
        (r"\rightarrow", "→"),
        (r"\to", "→"),
        (r"\leftrightarrow", "↔"),
        (r"\ln", "ln"),
        (r"\log", "log"),
        (r"\exp", "exp"),
        (r"\min", "min"),
        (r"\|", "‖"),
    ]
    for old, new in replacements:
        s = s.replace(old, new)

    # Strip \text{...} and \mathrm{...}
    s = re.sub(r"\\(?:text|mathrm)\{([^}]+)\}", r"\1", s)
    # Remove any stray backslashes
    s = s.replace("\\", "")
    # Tidy minus signs before digits and binary subtraction operators
    s = s.replace(" - ", " − ")
    s = re.sub(r"(?<=[\s=,(])-(?=\d)", "−", s)
    # Italicize standalone variables like p, z, Z, b, y
    if s in ("p", "z", "Z", "b", "y", "H", "U"):
        s = f"<i>{s}</i>"
    else:
        s = re.sub(r"\bp(?=\s*[=<>≤≥])", "<i>p</i>", s)
        s = re.sub(r"\bz(?=\s*[=<>≤≥])", "<i>z</i>", s)
    return s


def md_inline_to_xml(text: str) -> str:
    """Convert inline markdown (links, math, code, bold, italic) to clean ReportLab XML."""
    placeholders = {}
    counter = [0]

    def stash(val: str) -> str:
        key = f"@@PH{counter[0]}@@"
        counter[0] += 1
        placeholders[key] = val
        return key

    # 1. Strip markdown links [label](url) -> label
    text = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", text)

    # 2. Stash inline LaTeX math $...$
    def math_sub(m):
        return stash(latex_to_rl_xml(m.group(1)))

    text = re.sub(r"\$([^$]+)\$", math_sub, text)

    # 3. Stash inline code `...`
    def code_sub(m):
        esc = html.escape(m.group(1))
        # Format clean superscripts like 10^-5 or 10^3-10^4 inside monospace cleanly
        esc = re.sub(r"10\^([−\-]?\d+)", lambda mm: f"10<sup>{mm.group(1).replace('-', '−')}</sup>", esc)
        return stash(f'<font name="DejaVuMono" size="7.6" color="#1E293B">{esc}</font>')

    text = re.sub(r"`([^`]+)`", code_sub, text)

    # 4. Escape HTML entities in remaining raw text
    text = html.escape(text)

    # 4b. Format plain-text scientific exponents (e.g., 10^-19 in figure captions) cleanly
    text = re.sub(r"10\^([−\-]?\d+)", lambda mm: f"10<sup>{mm.group(1).replace('-', '−')}</sup>", text)

    # 4c. Bold-italic ***...*** before ** and *
    text = re.sub(r"\*\*\*(?!\s)((?:(?!\*\*\*).)+?)(?<!\s)\*\*\*", r"<b><i>\1</i></b>", text)

    # 5. Bold **...** first
    text = re.sub(r"\*\*(?!\s)((?:(?!\*\*).)+?)(?<!\s)\*\*", r"<b>\1</b>", text)

    # 6. Italic *...* (allow hyphen before opening asterisk, e.g., non-*Borrelia*)
    text = re.sub(r"(?<![\w\d+−])\*(?!\s)([^*\n]+?)(?<!\s)\*(?!\*)", r"<i>\1</i>", text)

    # 7. Restore placeholders
    for k, v in placeholders.items():
        text = text.replace(k, v)

    return text


def build_styles():
    navy = colors.HexColor("#0F172A")
    slate = colors.HexColor("#334155")
    muted = colors.HexColor("#475569")
    teal = colors.HexColor("#0F766E")

    return {
        "badge": ParagraphStyle(
            "badge", fontName="DejaVu-Bold", fontSize=7.6, leading=10,
            textColor=teal, spaceAfter=4, alignment=TA_LEFT
        ),
        "title": ParagraphStyle(
            "title", fontName="DejaVu-Bold", fontSize=14.4, leading=18.2,
            textColor=navy, spaceAfter=4, alignment=TA_LEFT
        ),
        "subtitle": ParagraphStyle(
            "subtitle", fontName="DejaVu-Oblique", fontSize=8.8, leading=12.0,
            textColor=muted, spaceAfter=4, alignment=TA_LEFT
        ),
        "meta": ParagraphStyle(
            "meta", fontName="DejaVu", fontSize=7.8, leading=10.8,
            textColor=slate, spaceAfter=5, alignment=TA_LEFT
        ),
        "h2": ParagraphStyle(
            "h2", fontName="DejaVu-Bold", fontSize=11.4, leading=14.8,
            textColor=navy, spaceBefore=12, spaceAfter=4, keepWithNext=True
        ),
        "h3": ParagraphStyle(
            "h3", fontName="DejaVu-Bold", fontSize=9.6, leading=13.0,
            textColor=colors.HexColor("#1E3A5F"), spaceBefore=8.5, spaceAfter=3.5, keepWithNext=True
        ),
        "body": ParagraphStyle(
            "body", fontName="DejaVu", fontSize=8.6, leading=12.5,
            textColor=colors.HexColor("#1E293B"), spaceAfter=5.0, alignment=TA_JUSTIFY
        ),
        "abstract": ParagraphStyle(
            "abstract", fontName="DejaVu", fontSize=6.9, leading=9.15,
            textColor=colors.HexColor("#1E293B"), spaceAfter=1.8, alignment=TA_JUSTIFY
        ),
        "bullet": ParagraphStyle(
            "bullet", fontName="DejaVu", fontSize=8.4, leading=12.1,
            textColor=colors.HexColor("#1E293B"), leftIndent=14, firstLineIndent=-8,
            spaceAfter=3.5, alignment=TA_JUSTIFY
        ),
        "subbullet": ParagraphStyle(
            "subbullet", fontName="DejaVu", fontSize=8.2, leading=11.8,
            textColor=colors.HexColor("#1E293B"), leftIndent=26, firstLineIndent=-8,
            spaceAfter=2.8, alignment=TA_JUSTIFY
        ),
        "ref": ParagraphStyle(
            "ref", fontName="DejaVu", fontSize=7.6, leading=10.6,
            textColor=slate, leftIndent=18, firstLineIndent=-18,
            spaceAfter=2.4, alignment=TA_LEFT
        ),
        "caption": ParagraphStyle(
            "caption", fontName="DejaVu", fontSize=7.6, leading=10.6,
            textColor=slate, spaceBefore=3, spaceAfter=6, alignment=TA_JUSTIFY
        ),
        "tbl_hdr": ParagraphStyle(
            "tbl_hdr", fontName="DejaVu-Bold", fontSize=7.2, leading=9.4,
            textColor=colors.white, alignment=TA_LEFT
        ),
        "tbl_cell": ParagraphStyle(
            "tbl_cell", fontName="DejaVu", fontSize=7.0, leading=9.3,
            textColor=colors.HexColor("#1E293B"), alignment=TA_LEFT
        ),
    }


def make_page_chrome(running_left: str, running_right: str):
    def draw_page(canvas, doc):
        canvas.saveState()
        w, h = letter
        # Running header on pages >= 2
        if doc.page >= 2:
            canvas.setStrokeColor(colors.HexColor("#CBD5E1"))
            canvas.setLineWidth(0.6)
            canvas.line(0.65 * inch, h - 0.50 * inch, w - 0.65 * inch, h - 0.50 * inch)
            canvas.setFont("DejaVu-Oblique", 7.2)
            canvas.setFillColor(colors.HexColor("#475569"))
            canvas.drawString(0.65 * inch, h - 0.43 * inch, running_left)
            canvas.drawRightString(w - 0.65 * inch, h - 0.43 * inch, running_right)

        # Running footer on all pages (CC0-1.0 Public Domain)
        canvas.setStrokeColor(colors.HexColor("#CBD5E1"))
        canvas.setLineWidth(0.5)
        canvas.line(0.65 * inch, 0.50 * inch, w - 0.65 * inch, 0.50 * inch)
        canvas.setFont("DejaVu", 7.2)
        canvas.setFillColor(colors.HexColor("#64748B"))
        canvas.drawString(
            0.65 * inch, 0.35 * inch,
            "Public Domain (CC0-1.0)  |  Companion Paper 2: Technical Artifacts, 3D Architecture, and Detection Limits"
        )
        canvas.drawRightString(w - 0.65 * inch, 0.35 * inch, f"Page {doc.page}")
        canvas.restoreState()

    return draw_page


def parse_markdown_to_story(md_path: str, styles: dict):
    with open(md_path, "r", encoding="utf-8") as f:
        lines = f.read().splitlines()

    base_dir = os.path.dirname(md_path)
    story = []
    usable_w = letter[0] - 1.30 * inch
    in_abstract = False
    abstract_paras = []
    in_references = False
    i = 0

    while i < len(lines):
        line = lines[i]
        stripped = line.strip()

        if not stripped:
            i += 1
            continue

        if stripped == "---":
            if in_abstract and abstract_paras:
                box_tbl = Table([[p] for p in abstract_paras], colWidths=[usable_w])
                box_tbl.setStyle(TableStyle([
                    ("BACKGROUND", (0, 0), (-1, -1), colors.HexColor("#F8FAFC")),
                    ("BOX", (0, 0), (-1, -1), 0.9, colors.HexColor("#94A3B8")),
                    ("LINEBEFORE", (0, 0), (0, -1), 3.0, colors.HexColor("#0F766E")),
                    ("LEFTPADDING", (0, 0), (-1, -1), 9),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 9),
                    ("TOPPADDING", (0, 0), (-1, -1), 1.5),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 1.5),
                    ("TOPPADDING", (0, 0), (-1, 0), 4.2),
                    ("BOTTOMPADDING", (0, -1), (-1, -1), 4.0),
                ]))
                story.append(box_tbl)
                story.append(Spacer(1, 7))
                abstract_paras = []
                in_abstract = False
            else:
                story.append(Spacer(1, 2))
                story.append(HRFlowable(width="100%", thickness=0.6, color=colors.HexColor("#E2E8F0"), spaceBefore=2, spaceAfter=5))
            i += 1
            continue

        # H1 Title
        if stripped.startswith("# "):
            title_txt = md_inline_to_xml(stripped[2:].strip())
            story.append(Paragraph(
                "COMPANION PAPER 2 OF 3  |  METHODOLOGICAL RESOURCE  |  PUBLIC DOMAIN (CC0-1.0)",
                styles["badge"]
            ))
            story.append(Paragraph(title_txt, styles["title"]))
            i += 1
            continue

        # Running Title line
        if stripped.startswith("**Running Title:**"):
            story.append(Paragraph(md_inline_to_xml(stripped), styles["subtitle"]))
            i += 1
            continue

        # Article Type / License line
        if stripped.startswith("Methodological Resource |") or stripped.startswith("**Article Type:**"):
            story.append(Paragraph(md_inline_to_xml(stripped), styles["meta"]))
            story.append(HRFlowable(width="100%", thickness=1.4, color=colors.HexColor("#0F172A"), spaceBefore=1, spaceAfter=7))
            i += 1
            continue

        # H2 Section
        if stripped.startswith("## "):
            h2_raw = stripped[3:].strip()
            if h2_raw == "Structured Abstract":
                in_abstract = True
                abstract_paras.append(Paragraph("<b>STRUCTURED ABSTRACT</b>", ParagraphStyle(
                    "abs_hdr", fontName="DejaVu-Bold", fontSize=8.6, leading=10.8,
                    textColor=colors.HexColor("#0F766E"), spaceAfter=2.5
                )))
                i += 1
                continue
            in_references = "References" in h2_raw
            story.append(Paragraph(md_inline_to_xml(h2_raw), styles["h2"]))
            h2_rule = HRFlowable(width="100%", thickness=0.9, color=colors.HexColor("#0F766E"), spaceBefore=0, spaceAfter=5)
            h2_rule.keepWithNext = True
            story.append(h2_rule)
            i += 1
            continue

        # H4 Sub-subsection
        if stripped.startswith("#### "):
            h4_raw = stripped[5:].strip()
            h4_style = ParagraphStyle(
                "h4_sub", fontName="DejaVu-Bold", fontSize=8.7, leading=11.4,
                textColor=colors.HexColor("#1E293B"), spaceBefore=5.5, spaceAfter=2.0,
                keepWithNext=True,
            )
            story.append(Paragraph(md_inline_to_xml(h4_raw), h4_style))
            i += 1
            continue

        # H3 Subsection
        if stripped.startswith("### "):
            h3_raw = stripped[4:].strip()
            story.append(Paragraph(md_inline_to_xml(h3_raw), styles["h3"]))
            i += 1
            continue

        # Embedded Figure ![caption](relpath)
        m_img = re.match(r"^!\[([^\]]+)\]\(([^)]+)\)$", stripped)
        if m_img:
            cap_text = m_img.group(1).strip()
            rel_path = m_img.group(2).strip()
            abs_img = os.path.normpath(os.path.join(base_dir, rel_path))
            if os.path.exists(abs_img):
                with PILImage.open(abs_img) as pil_im:
                    pw, ph = pil_im.size
                aspect = ph / float(pw)
                disp_w = usable_w
                disp_h = disp_w * aspect
                max_h = 5.45 * inch
                if disp_h > max_h:
                    disp_h = max_h
                    disp_w = disp_h / aspect

                rl_img = Image(abs_img, width=disp_w, height=disp_h)
                rl_img.hAlign = "CENTER"
                # Bold only the leading "Figure 1. Title." part, keep rest clean regular text
                cap_xml = md_inline_to_xml(cap_text)
                m_lead = re.match(r"^(Figure\s+\d+\.[^.]+\.)(.*)$", cap_xml)
                if m_lead:
                    cap_xml = f"<b>{m_lead.group(1)}</b>{m_lead.group(2)}"
                cap_p = Paragraph(cap_xml, styles["caption"])
                fig_block = KeepTogether([
                    Spacer(1, 5),
                    rl_img,
                    Spacer(1, 4),
                    cap_p,
                    Spacer(1, 5),
                ])
                story.append(fig_block)
            i += 1
            continue

        # Markdown Table
        if stripped.startswith("|") and stripped.endswith("|"):
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|") and lines[i].strip().endswith("|"):
                tbl_lines.append(lines[i].strip())
                i += 1
            if len(tbl_lines) >= 2:
                rows_raw = []
                for idx_r, tl in enumerate(tbl_lines):
                    cells = [c.strip() for c in tl.strip("|").split("|")]
                    if idx_r == 1 and all(re.match(r"^:?-{2,}:?$", c) for c in cells):
                        continue
                    rows_raw.append(cells)

                if rows_raw:
                    n_cols = len(rows_raw[0])
                    if n_cols == 7:
                        # Table 1: HLA-I 4-stage audit
                        fracs = [0.18, 0.14, 0.11, 0.12, 0.08, 0.15, 0.22]
                    elif n_cols == 6:
                        hdr_joined = " ".join(rows_raw[0]).lower()
                        if "chao1" in hdr_joined or "ambient" in hdr_joined:
                            # Table 3: INVADEseq occupancy benchmark
                            fracs = [0.155, 0.155, 0.155, 0.155, 0.150, 0.230]
                        elif "l1:" in hdr_joined or "proof run" in hdr_joined:
                            # Table 4: Five-modality L1/L2/L3 evidence matrix
                            fracs = [0.155, 0.170, 0.160, 0.180, 0.155, 0.180]
                        else:
                            # Table 2: Primary human 3D genome contact matrix
                            fracs = [0.155, 0.135, 0.1775, 0.1775, 0.1775, 0.1775]
                    elif n_cols == 5:
                        # Table 5: 7-Point Mandatory Decontamination Checklist
                        fracs = [0.048, 0.188, 0.144, 0.335, 0.285]
                    else:
                        fracs = [1.0 / n_cols] * n_cols
                    col_widths = [usable_w * f for f in fracs]

                    tbl_data = []
                    for r_i, row in enumerate(rows_raw):
                        st = styles["tbl_hdr"] if r_i == 0 else styles["tbl_cell"]
                        tbl_data.append([Paragraph(md_inline_to_xml(c), st) for c in row])

                    t = Table(tbl_data, colWidths=col_widths, repeatRows=1)
                    t.setStyle(TableStyle([
                        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#0F172A")),
                        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#F8FAFC")]),
                        ("GRID", (0, 0), (-1, -1), 0.45, colors.HexColor("#CBD5E1")),
                        ("VALIGN", (0, 0), (-1, -1), "TOP"),
                        ("LEFTPADDING", (0, 0), (-1, -1), 4.5),
                        ("RIGHTPADDING", (0, 0), (-1, -1), 4.5),
                        ("TOPPADDING", (0, 0), (-1, -1), 3.8),
                        ("BOTTOMPADDING", (0, 0), (-1, -1), 3.8),
                    ]))
                    # Check for an immediately following **Table N. ...** caption paragraph
                    tbl_caption_p = None
                    j = i
                    while j < len(lines) and not lines[j].strip():
                        j += 1
                    if j < len(lines) and re.match(r"^\*\*Table\s+\d+\.", lines[j].strip()):
                        tbl_caption_p = Paragraph(md_inline_to_xml(lines[j].strip()), styles["caption"])
                        i = j + 1

                    block = [Spacer(1, 4), t]
                    if tbl_caption_p is not None:
                        block.append(tbl_caption_p)
                    else:
                        block.append(Spacer(1, 7))
                    story.append(KeepTogether(block))
            continue

        # Indented sub-bullet vs top-level bullet
        if re.match(r"^\s{2,}-\s+", line):
            story.append(Paragraph("◦  " + md_inline_to_xml(stripped[2:].strip()), styles["subbullet"]))
            i += 1
            continue

        if stripped.startswith("- "):
            story.append(Paragraph("•  " + md_inline_to_xml(stripped[2:].strip()), styles["bullet"]))
            i += 1
            continue

        # Numbered list item
        m_num = re.match(r"^(\s*)(\d+)\.\s+(.*)$", line)
        if m_num:
            num_str = m_num.group(2)
            body_str = m_num.group(3).strip()
            st = styles["ref"] if in_references else styles["bullet"]
            story.append(Paragraph(f"<b>{num_str}.</b>  {md_inline_to_xml(body_str)}", st))
            i += 1
            continue

        # Normal paragraph
        p_xml = md_inline_to_xml(stripped)
        if in_abstract:
            abstract_paras.append(Paragraph(p_xml, styles["abstract"]))
        else:
            story.append(Paragraph(p_xml, styles["body"]))
        i += 1

    return story


def main():
    register_fonts()
    styles = build_styles()
    doc = SimpleDocTemplate(
        OUT_PDF,
        pagesize=letter,
        leftMargin=0.65 * inch,
        rightMargin=0.65 * inch,
        topMargin=0.68 * inch,
        bottomMargin=0.66 * inch,
        title="Cross-Omic Artifacts, Primary B-Cell 3D Genome Pre-Wiring, Three-Body Paracrine Signaling, and Six-Run Evaluation of Cell-Wall-Deficient Bacteria in Human Tumors",
        author="Public Domain Methodological Resource (CC0-1.0)",
        subject="Cross-Omic Artifacts, Primary 3D Architecture, Three-Body Paracrine Signaling, and L-Form Evaluation in Tumor Microbiomes",
    )
    story = parse_markdown_to_story(MD_PATH, styles)
    chrome = make_page_chrome(
        "Technical Artifacts, 3D Architecture, and Detection Limits",
        "Companion Paper 2 of 3  |  Public Domain (CC0-1.0)"
    )
    doc.build(story, onFirstPage=chrome, onLaterPages=chrome)
    shutil.copy2(OUT_PDF, OUT_PDF_ALIAS)
    print(f"Built PDF: {OUT_PDF} ({os.path.getsize(OUT_PDF):,} bytes)")
    print(f"Copied PDF: {OUT_PDF_ALIAS} ({os.path.getsize(OUT_PDF_ALIAS):,} bytes)")


if __name__ == "__main__":
    main()
