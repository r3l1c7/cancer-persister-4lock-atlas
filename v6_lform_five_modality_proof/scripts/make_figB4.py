"""
Generate Figure 4 for Companion Paper 2:
  figB4_intracellular_lymphoma_ighv_and_tlr9_sterol.png (300 DPI)
  figB4_intracellular_lymphoma_ighv_and_tlr9_sterol.svg (vector)

Three publication-grade panels (strictly non-cosine L2/exact metrics):
  (a) Run 6 94-library (156M-read) wall-less & obligate-intracellular lymphoma pathogen audit
      vs. Swedish blood-PCR clinical prevalence (Wenneras 2023/2026) & Q fever SIR (Melenotte 2016)
  (b) Clonal BCR IGHV stereotypy across 69 primary B-cell lymphomas vs. polyclonal controls,
      highlighting the Wenneras 2023 N. mikurensis-locked IGHV panel (IGHV1-2/1-69/3-15/3-21/3-23)
  (c) Wall-sensor silence (NOD1/TLR4) vs. endosomal TLR9 & downstream sterol (FDFT1/SQLE/LPCAT1)
      convergence in single-cell SMZL (GSE227833, 3/3 patients) and orbital MALT (GSE276421/GSE216340)
"""
import os
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
_LOCAL_RUN6 = os.path.join(os.path.dirname(OUT_DIR), "results", "run6_lymphoma_intracellular_results.json")
RUN6_JSON = _LOCAL_RUN6 if os.path.exists(_LOCAL_RUN6) else os.path.join(
    os.path.dirname(os.path.dirname(OUT_DIR)),
    "lform_proof_runs", "run6_lymphoma_intracellular", "run6_lymphoma_intracellular_results.json"
)
PNG_OUT = os.path.join(OUT_DIR, "figB4_intracellular_lymphoma_ighv_and_tlr9_sterol.png")
SVG_OUT = os.path.join(OUT_DIR, "figB4_intracellular_lymphoma_ighv_and_tlr9_sterol.svg")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.0,
    "axes.titlesize": 8.8,
    "axes.labelsize": 8.0,
    "xtick.labelsize": 7.2,
    "ytick.labelsize": 7.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "svg.fonttype": "none",
})

NAVY = "#0F172A"
SLATE = "#475569"
TEAL = "#0F766E"
BLUE = "#2563EB"
RED = "#DC2626"
AMBER = "#D97706"
PURPLE = "#7C3AED"
GRAY = "#94A3B8"
LIGHT = "#F8FAFC"


def main():
    with open(RUN6_JSON, "r", encoding="utf-8") as f:
        r6 = json.load(f)

    fig = plt.figure(figsize=(11.4, 7.0), dpi=300, facecolor="white")
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.05, 1.05], width_ratios=[1.05, 1.0],
                  hspace=0.44, wspace=0.28, left=0.145, right=0.975, top=0.90, bottom=0.085)

    fig.suptitle(
        "Wall-Less Intracellular Lymphoma Pathogens, Stereotyped IGHV Selection, and TLR9 / Sterol Convergence",
        fontsize=10.4, fontweight="bold", color=NAVY, y=0.968
    )
    fig.text(
        0.5, 0.935,
        "Run 6 calibrated across 94 libraries (156M reads, 14.85M masked 25-mers, 443 live BLAST queries), 69 clonal B-cell lymphomas, and 33,268 SMZL single cells",
        ha="center", fontsize=7.5, color=SLATE
    )

    # ------------------------------------------------------------------
    # PANEL A (Top-Left): Calibrated 156M-Read Tissue Ceiling vs. Clinical Blood-PCR Prevalence
    # ------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    labels_a = [
        "9-Group Pos. Ctrls\n(Exact / 1-SNP)",
        "Sterile HCT116\n(250K RNA-seq)",
        "Ribo-Dep. Nordic MCL\n(14 tumors, 28M)",
        "Ribo-Zero CLL/DL/FL\n(23 tumors, 46M)",
        "Poly(A) MALT/SMZL\n(45 runs, 58M)",
        "Swedish Blood PCR\nNew Lymphomas",
        "Swedish Blood PCR\nMZL Peak (2026)",
    ]
    vals_a = [99.9, 0.0, 0.0, 0.0, 0.0, 7.8, 9.3]
    cols_a = [TEAL, GRAY, BLUE, BLUE, SLATE, RED, "#991B1B"]
    y_pos = np.arange(len(labels_a))
    ax_a.barh(y_pos, vals_a, height=0.62, color=cols_a, edgecolor=NAVY, linewidth=0.5)
    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(labels_a, fontsize=6.7)
    ax_a.invert_yaxis()
    ax_a.set_xlim(0, 126)
    ax_a.set_xlabel("Detection Rate / Positive Rate (%)", fontsize=7.6)
    ax_a.set_title("a   Run 6: 156M-Read Tissue Ceiling vs. Clinical Blood PCR", loc="left", fontweight="bold", color=NAVY, pad=6)
    ax_a.grid(axis="x", linestyle="--", alpha=0.35, color=GRAY)
    ax_a.set_axisbelow(True)

    ann_texts = [
        "99–100% recall (9/9 groups)",
        "0/250,000 FPs (0.0%)",
        "0/14 BLAST target (<=0.107 RPM)",
        "0/23 BLAST target (<=0.065 RPM)",
        "0/45 positive (polyA; no floor)",
        "7.8% (9/116 prosp.; 3/5 doxy cure)",
        "9.3% MZL peak (endoth./blood PCR)",
    ]
    for yp, v, txt in zip(y_pos, vals_a, ann_texts):
        x_txt = v + 1.8 if v < 50 else 50.0
        col_txt = "white" if v >= 50 else NAVY
        ax_a.text(x_txt, yp, txt, va="center", ha="left" if v < 50 else "center",
                  fontsize=6.2, fontweight="bold" if v > 0 else "normal", color=col_txt)

    # Callout box inside Panel A middle-right white space (left-aligned text inside box)
    ax_a.text(
        0.985, 0.44,
        "443 live core_nt BLAST (11 RIDs):\n"
        "• 0/443 human FPs (100% bacterial)\n"
        "• 0/37 ribo-dep B-NHL <=0.0405 RPM\n"
        "• Non-MCL6 = Ralstonia/Sphing. kitome;\n"
        "  MCL6 = arthropod HiSeq index-hop\n"
        "• C. burnetii: DLBCL SIR 25.4 (pDC FISH)",
        transform=ax_a.transAxes, fontsize=5.8, va="center", ha="right", multialignment="left", color=NAVY,
        bbox=dict(boxstyle="round,pad=0.34", facecolor="#FEFCE8", edgecolor=AMBER, linewidth=0.7)
    )

    # ------------------------------------------------------------------
    # PANEL B (Top-Right): Stereotyped Clonal IGHV Dominance Across 69 Lymphomas
    # ------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])

    # Extract per-cohort top-1 IGHV dominance (%) and Wenneras-5 (>=30% clonal) highlight
    WEN5 = {"IGHV1-2", "IGHV1-69", "IGHV1-69D", "IGHV3-15", "IGHV3-21", "IGHV3-23"}
    host = r6["host_cohorts_ighv_tlr9_sterol"]

    cohort_groups = []
    # 1. Healthy Polyclonal Controls (GSE159808 ctrl + GSE145842 Tonsil + GSE216340 ctrl + GSE276421 IgG4)
    ctrl_vals = [x["top_pct"] for x in r6["gse159808_nordic_mcl_ighv"]["per_sample"] if not x["is_mcl"]]
    ctrl_vals += [x["top_pct"] for x in host["gse145842_ribozero_bnhl"]["dominant_ighv"] if x["group"] == "Tonsil"]
    cohort_groups.append(("Healthy\nControls\n(n=11)", [(v, False) for v in ctrl_vals]))

    # 2. Nordic MCL (GSE159808, n=14)
    mcl_pts = [(x["top_pct"], (x["top_ighv"] in WEN5 and x["top_pct"] >= 30.0))
               for x in r6["gse159808_nordic_mcl_ighv"]["per_sample"] if x["is_mcl"]]
    cohort_groups.append(("Nordic MCL\nGSE159808\n(n=14)", mcl_pts))

    # 3. Ocular Adnexal MALT (GSE216340, n=17)
    em_pts = [(x["top_pct"], (x["top_ighv"] in WEN5 and x["top_pct"] >= 30.0))
              for x in host["gse216340_ocular_malt"]["malt_dominant_ighv"] if x["subtype"] == "MALT"]
    cohort_groups.append(("Ocular MALT\nGSE216340\n(n=17)", em_pts))

    # 4. Orbital MALT (GSE276421, n=9)
    om_pts = [(x["top_pct"], (x["top_ighv"] in WEN5 and x["top_pct"] >= 30.0))
              for x in host["gse276421_orbital_malt"]["malt_dominant_ighv"]]
    cohort_groups.append(("Orbital MALT\nGSE276421\n(n=9)", om_pts))

    # 5. CLL + DLBCL + FL (GSE145842, n=23)
    bnhl_pts = [(x["top_pct"], (x["top_ighv"] in WEN5 and x["top_pct"] >= 30.0))
                for x in host["gse145842_ribozero_bnhl"]["dominant_ighv"] if x["group"] in ("CLL", "DLBCL", "FL")]
    cohort_groups.append(("CLL/DLBCL/FL\nGSE145842\n(n=23)", bnhl_pts))

    # 6. SMZL Spleen (GSE227833, n=3)
    smzl_pts = [(host["gse227833_smzl"]["bcr_clonotypes"][k]["top5_ighv"][0][2], False)
                for k in ["SMZL1_spleen", "SMZL2_spleen", "SMZL3_spleen"]]
    cohort_groups.append(("SMZL Spleen\nGSE227833\n(n=3)", smzl_pts))

    rng = np.random.default_rng(7)
    x_positions = np.arange(len(cohort_groups))
    for xi, (lbl, pts) in enumerate(cohort_groups):
        ys = [p[0] for p in pts]
        med = float(np.median(ys))
        # Draw median bar
        ax_b.hlines(med, xi - 0.28, xi + 0.28, colors=NAVY, linewidth=2.0, zorder=4)
        for v, is_wen in pts:
            jx = xi + rng.uniform(-0.18, 0.18)
            if is_wen:
                ax_b.scatter(jx, v, s=36, color=RED, edgecolor="white", linewidth=0.5, zorder=5)
            else:
                ax_b.scatter(jx, v, s=24, color=BLUE if xi > 0 else GRAY, alpha=0.75, edgecolor="white", linewidth=0.4, zorder=3)

    # Legend proxies
    ax_b.scatter([], [], s=36, color=RED, edgecolor="white", label="Wenneras-5 clonal >=30% (18/69 tumors)")
    ax_b.scatter([], [], s=24, color=BLUE, edgecolor="white", label="Other clonal IGHV (IGHV4-34/39/59, 5-51)")
    ax_b.scatter([], [], s=24, color=GRAY, edgecolor="white", label="Healthy polyclonal (med 10–21%)")
    ax_b.legend(loc="lower right", fontsize=6.0, frameon=True, facecolor="white", edgecolor="#CBD5E1")

    ax_b.axhline(30.0, linestyle=":", color=SLATE, linewidth=0.8)
    ax_b.set_xticks(x_positions)
    ax_b.set_xticklabels([g[0] for g in cohort_groups], fontsize=6.5)
    ax_b.set_ylim(0, 120)
    ax_b.set_ylabel("Top-1 IGHV Clonal Share (%)", fontsize=7.6)
    ax_b.set_title("b   Clonal IGHV Selection Across 69 Human B-Cell Lymphomas", loc="left", fontweight="bold", color=NAVY, pad=6)
    ax_b.grid(axis="y", linestyle="--", alpha=0.35, color=GRAY)
    ax_b.set_axisbelow(True)

    # Annotate key IGHV3-21 / IGHV1-69 clonal hits cleanly with zero overlap
    ax_b.text(0.82, 111.0, "IGHV3-21\n(93%, 82%)", ha="center", va="center", fontsize=5.8, color=RED, fontweight="bold")
    ax_b.text(2.10, 111.0, "IGHV3-21 (96%, 82%)\nIGHV3-23 (72%)", ha="center", va="center", fontsize=5.8, color=RED, fontweight="bold")
    ax_b.text(4.05, 111.0, "CLL IGHV1-69 (97%, 96%)\nFL IGHV3-23 (81%)", ha="center", va="center", fontsize=5.8, color=RED, fontweight="bold")

    # ------------------------------------------------------------------
    # PANEL C (Bottom-Left): Single-Cell SMZL (GSE227833, 3/3 Patients) Wall-Sensor Silence vs. TLR9 + Sterol
    # ------------------------------------------------------------------
    ax_c = fig.add_subplot(gs[1, 0])
    smzl_genes = ["NOD1\n(PGN)", "TLR4\n(LPS)", "TLR9\n(DNA)", "FDFT1\n(Sterol)", "SQLE\n(Sterol)", "LILRA4\n(pDC/IFN)"]
    smzl_keys = ["NOD1", "TLR4", "TLR9", "FDFT1", "SQLE", "LILRA4"]
    sb = host["gse227833_smzl"]["gex_summary"]["spleen_B_smzl_vs_hd"]["genes"]
    pp = host["gse227833_smzl"]["gex_summary"]["per_patient_spleen_B_detailed"]

    smzl_pct = [sb[k]["pct_pos_a"] for k in smzl_keys]
    hd_pct = [sb[k]["pct_pos_b"] for k in smzl_keys]
    pvals = [sb[k]["p"] for k in smzl_keys]

    x_c = np.arange(len(smzl_genes))
    w = 0.34
    ax_c.bar(x_c - w/2, hd_pct, width=w, color=GRAY, edgecolor=NAVY, linewidth=0.5, label="Healthy Spleen B (HD2, n=98)")
    bar_cols_c = [BLUE, BLUE, RED, AMBER, AMBER, PURPLE]
    ax_c.bar(x_c + w/2, smzl_pct, width=w, color=bar_cols_c, edgecolor=NAVY, linewidth=0.5, label="SMZL Spleen B (3 patients, n=4,926)")

    # Overlay individual patient dots (SMZL1/2/3) on SMZL bars to prove 3/3 reproducibility!
    for gi, k in enumerate(smzl_keys):
        for pi, pat in enumerate(["SMZL1", "SMZL2", "SMZL3"]):
            if k in pp[pat]:
                pv = pp[pat][k]["pct_pos"]
                ax_c.scatter(x_c[gi] + w/2 + (pi - 1) * 0.08, pv, s=16, color="white", edgecolor=NAVY, linewidth=0.7, zorder=6)

    # P-value labels above bars
    p_strs = ["p=0.023\n(3/3 down)", "p=0.96\n(silent)", "p=0.012\n(3/3 up)", "p=0.012\n(3/3 up)", "p=1.5e-4\n(3/3 up)", "p=2.3e-16\n(2/3 high)"]
    for gi, ps in enumerate(p_strs):
        top_y = max(hd_pct[gi], smzl_pct[gi], max(pp[p][smzl_keys[gi]]["pct_pos"] for p in ["SMZL1", "SMZL2", "SMZL3"]))
        ax_c.text(x_c[gi] + 0.04, top_y + 2.5, ps, ha="center", va="bottom", fontsize=5.8, color=NAVY, fontweight="bold")

    ax_c.set_xticks(x_c)
    ax_c.set_xticklabels(smzl_genes, fontsize=6.9)
    ax_c.set_ylim(0, 78)
    ax_c.set_ylabel("Expressing Spleen B Cells (%)", fontsize=7.6)
    ax_c.set_title("c   SMZL Spleen B Cells (GSE227833): NOD1 Down vs. TLR9 & Sterol Up", loc="left", fontweight="bold", color=NAVY, pad=6)
    ax_c.legend(loc="upper left", fontsize=6.2, frameon=True, facecolor="white", edgecolor="#CBD5E1")
    ax_c.grid(axis="y", linestyle="--", alpha=0.35, color=GRAY)
    ax_c.set_axisbelow(True)

    # ------------------------------------------------------------------
    # PANEL D (Bottom-Right): Cross-Cohort Ocular/Orbital MALT & DLBCL/FL Host Convergence
    # ------------------------------------------------------------------
    ax_d = fig.add_subplot(gs[1, 1])
    g27 = host["gse276421_orbital_malt"]["malt_vs_igg4_log2tpm"]
    g21 = host["gse216340_ocular_malt"]["malt_vs_oi_log2cpm"]

    genes_d = ["TLR9", "LPCAT1", "BIRC3", "MALT1", "NFKB2", "FDFT1", "NOD1", "TLR4"]
    d27 = [g27[g]["diff_mean"] for g in genes_d]
    p27 = [g27[g]["p"] for g in genes_d]
    d21 = [g21[g]["diff_mean"] for g in genes_d]
    p21 = [g21[g]["p"] for g in genes_d]

    y_d = np.arange(len(genes_d))
    h = 0.34
    ax_d.barh(y_d - h/2, d27, height=h, color=TEAL, edgecolor=NAVY, linewidth=0.5, label="Orbital MALT vs IgG4 (GSE276421, n=20)")
    ax_d.barh(y_d + h/2, d21, height=h, color=AMBER, edgecolor=NAVY, linewidth=0.5, label="Ocular MALT vs Inflam (GSE216340, n=21)")
    ax_d.axvline(0.0, color=NAVY, linewidth=0.8)

    for yi, (v1, pv1, v2, pv2) in enumerate(zip(d27, p27, d21, p21)):
        s1 = "*" if pv1 < 0.05 else ""
        s2 = "*" if pv2 < 0.05 else ""
        if pv1 < 0.01: s1 = "**"
        ax_d.text(v1 + (0.04 if v1 >= 0 else -0.04), yi - h/2, f"{v1:+.2f}{s1}", va="center",
                  ha="left" if v1 >= 0 else "right", fontsize=6.0, color=TEAL, fontweight="bold" if s1 else "normal")
        ax_d.text(v2 + (0.04 if v2 >= 0 else -0.04), yi + h/2, f"{v2:+.2f}{s2}", va="center",
                  ha="left" if v2 >= 0 else "right", fontsize=6.0, color="#B45309", fontweight="bold" if s2 else "normal")

    ax_d.set_yticks(y_d)
    ax_d.set_yticklabels(genes_d, fontsize=7.2, fontweight="bold")
    ax_d.invert_yaxis()
    ax_d.set_xlim(-0.45, 2.25)
    ax_d.set_xlabel("Log2 Expression Shift (MALT minus Non-Malignant Control)", fontsize=7.6)
    ax_d.set_title("d   Ocular/Orbital MALT: TLR9/BIRC3/LPCAT1 vs. Null Wall", loc="left", fontweight="bold", color=NAVY, pad=6)
    ax_d.legend(loc="lower right", fontsize=6.0, frameon=True, facecolor="white", edgecolor="#CBD5E1")
    ax_d.grid(axis="x", linestyle="--", alpha=0.35, color=GRAY)
    ax_d.set_axisbelow(True)

    # Note on DLBCL IL10 & FL SPTSSB in GSE145842
    ax_d.text(
        0.98, 0.34,
        "GSE145842 Ribo-Zero B-NHL:\n"
        "• DLBCL IL10 +1.67 log2 (p=0.045)\n"
        "  & NOD1 -0.76 (p=0.030)\n"
        "• FL SPTSSB +1.55 log2 (p=0.0025)\n"
        "* p<0.05, ** p<0.01 (MWU)",
        transform=ax_d.transAxes, fontsize=5.9, va="center", ha="right", multialignment="left", color=NAVY,
        bbox=dict(boxstyle="round,pad=0.32", facecolor=LIGHT, edgecolor="#CBD5E1", linewidth=0.6)
    )

    fig.text(
        0.5, 0.012,
        "Public Domain (CC0-1.0)  |  Exact 25-mer hash & live NCBI core_nt BLAST (non-cosine L2/exact metrics)  |  Clinical anchors: Melenotte et al. Blood 2016; Wenneras et al. BJH 2023, L&L 2026, Imm 2026",
        ha="center", fontsize=6.3, color=SLATE
    )

    fig.savefig(PNG_OUT, dpi=300, facecolor="white")
    fig.savefig(SVG_OUT, facecolor="white")
    plt.close(fig)
    print(f"Saved {PNG_OUT} ({os.path.getsize(PNG_OUT):,} B)")
    print(f"Saved {SVG_OUT} ({os.path.getsize(SVG_OUT):,} B)")


if __name__ == "__main__":
    main()
