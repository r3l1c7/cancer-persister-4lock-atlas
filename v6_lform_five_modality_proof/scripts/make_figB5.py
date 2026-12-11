"""
Generate Figure 5 for Companion Paper 2 (v9.0):
  figB5_three_body_paracrine_gastric_and_regime_atlas.png (300 DPI)
  figB5_three_body_paracrine_gastric_and_regime_atlas.svg (vector)

Four publication-grade panels (strictly non-cosine exact 4D Euclidean L2 matching & live NCBI BLAST):
  (a) Direct single-cell proof of Three-Body Paracrine Signaling in OSCC (PRJNA811533, N=2,798 strict
      singlet macrophages; 270 1:1 4D Euclidean pairs) + OSCC_13_T 99.4% bacteria-free epithelial receptors
  (b) Cross-cancer validation in GSE165897 HGSOC TLR4+ TAMs (6,917 macs) & dual anti-PD-L1 exclusion
      walls in IMvigor210 primary bladder (n=195: Excluded myeloid vs. Desert VEGFA/FDFT1/SPTSSB/DHCR7)
  (c) 100.0% (553/553) BLAST-verified PRJNA787226/GSE190449 post-eradication H. pylori (40 reads, 6/10 pts,
      0/40 ureA/B) & site-matched MR-3-GB oxyntic rupture (#1/10 OLFM4/TLR9/SQLE/FDFT1/DHCR7, #10/10 IGHG1)
  (d) Replicate-audited sterile PRISM (578 lines) + GDSC2 (242,036 curves) Regime 1 vs. Regime 2a/2b
      separation proving HTS plate offsets (amoxicillin rho=-0.012, doxycycline rho=+0.007)
"""
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.patches import Patch
import numpy as np

OUT_DIR = Path(__file__).resolve().parent
DATA_DIR = OUT_DIR.parent.parent / "lform_proof_runs" / "run7_paracrine_gastric_regime"
P2B_JSON = DATA_DIR / "three_body_paracrine_proof_results.json"
P2C_JSON = DATA_DIR / "prjna787226_100pct_blast_and_coupling.json"
P2D_JSON = DATA_DIR / "prism_gdsc2_regime_audit.json"
PNG_OUT = OUT_DIR / "figB5_three_body_paracrine_gastric_and_regime_atlas.png"
SVG_OUT = OUT_DIR / "figB5_three_body_paracrine_gastric_and_regime_atlas.svg"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 7.8,
    "axes.titlesize": 8.6,
    "axes.labelsize": 7.6,
    "xtick.labelsize": 6.8,
    "ytick.labelsize": 6.8,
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
    d2b = json.loads(P2B_JSON.read_text(encoding="utf-8"))
    d2c = json.loads(P2C_JSON.read_text(encoding="utf-8"))
    d2d = json.loads(P2D_JSON.read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(12.2, 7.7), dpi=300, facecolor="white")
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.08, 1.0], width_ratios=[1.02, 1.08],
                  hspace=0.40, wspace=0.28, left=0.088, right=0.980, top=0.895, bottom=0.075)

    fig.suptitle(
        "Three-Body Paracrine Signaling, 100% BLAST-Verified Gastric Field Rupture, and Sterile Antibiotic Regimes",
        fontsize=10.5, fontweight="bold", color=NAVY, y=0.968
    )
    fig.text(
        0.5, 0.935,
        "Non-cosine 4D Euclidean matching (PRJNA811533, GSE165897), IMvigor210 primary bladder (n=195), 553/553 BLAST PRJNA787226 (80M reads), and PRISM/GDSC2 replicate audit",
        ha="center", fontsize=7.3, color=SLATE
    )

    # =========================================================================
    # PANEL A: PRJNA811533 OSCC Strict Singlet Macrophages (N=2,798; 270 4D Euc pairs)
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    oscc_g = d2b["part1_oscc_prjna811533"]["genes"]
    genes_a = [
        "CCL3", "CCL4", "CXCL8", "CXCL2", "TNFAIP3", "IL1B", "TNF", "PTGS2",
        "CXCL1", "CD163", "MRC1", "IL6", "TLR2", "OSM", "NOD1", "TLR4", "ACTB", "RPL13A", "RPS18"
    ]
    t_vals = [oscc_g[g]["ols_t"] for g in genes_a]
    euc_q = [oscc_g[g]["euc4d_q"] for g in genes_a]
    cols_a = []
    for g, tv in zip(genes_a, t_vals):
        if g in ("ACTB", "RPL13A", "RPS18"):
            cols_a.append(GRAY)
        elif g in ("NOD1", "TLR4"):
            cols_a.append(BLUE)
        elif tv >= 3.0:
            cols_a.append(RED)
        else:
            cols_a.append(AMBER)

    ya = np.arange(len(genes_a))
    ax_a.barh(ya, t_vals, height=0.68, color=cols_a, edgecolor=NAVY, linewidth=0.45)
    ax_a.axvline(0, color=NAVY, lw=0.8)
    ax_a.axvline(1.96, color=SLATE, lw=0.65, ls=":")
    ax_a.axvline(-1.96, color=SLATE, lw=0.65, ls=":")
    for i, (g, tv, q4) in enumerate(zip(genes_a, t_vals, euc_q)):
        star = " ◆◆" if q4 < 0.001 else (" ◆" if q4 < 0.05 else "")
        if g in ("ACTB", "RPL13A", "RPS18"):
            star = ""
        ha = "left" if tv >= 0 else "right"
        dx = 0.18 if tv >= 0 else -0.18
        ax_a.text(tv + dx, i, f"{tv:+.1f}{star}", va="center", ha=ha, fontsize=5.8,
                  fontweight="bold" if (q4 < 0.05 and tv > 0) else "normal", color=NAVY)

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels(genes_a, fontsize=6.4, fontweight="bold")
    ax_a.invert_yaxis()
    ax_a.set_xlim(-5.2, 11.8)
    ax_a.set_xlabel("Macrophage Bacterial Load (>=5 vs 0 UMI) Adjusted OLS t", fontsize=7.3)
    ax_a.set_title("a   OSCC Singlet Macrophages (N=2,798): Paracrine Battery", loc="left", fontweight="bold", color=NAVY, pad=6)
    ax_a.grid(axis="x", ls="--", alpha=0.3, color=GRAY)
    ax_a.set_axisbelow(True)

    # Callout box in bottom-right clear space for OSCC_13_T 99.4% bacteria-free epithelial receptors
    ax_a.text(
        0.985, 0.04,
        "◆ 4D Euclidean 1:1 matched q<0.05 (◆◆ q<0.001)\n"
        "   270 pairs (med UMI 2,450 vs 2,426; non-cosine)\n"
        "• CCL4 recovered here after epi-doublet drop\n"
        "• OSCC_13_T bac==0 epi receptors (92% 0-UMI):\n"
        "   CD44 68%, ITGB1 60%, EGFR 44%, TNFRSF1A 33%,\n"
        "   STAT3 26%, OSMR 22% (CXCR1/2 0.0–0.2%)",
        transform=ax_a.transAxes, fontsize=5.45, va="bottom", ha="right", multialignment="left", color=NAVY,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#FEF2F2", edgecolor="#FCA5A5", lw=0.65)
    )

    # =========================================================================
    # PANEL B: Split b1 (HGSOC TLR4+ TAMs) + b2 (IMvigor210 Primary Bladder Dual Walls)
    # =========================================================================
    gs_b = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 1], width_ratios=[0.88, 1.15], wspace=0.42)
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[0, 1])

    # b1: HGSOC GSE165897 TLR4+ TAMs
    hg = d2b["part2_hgsoc_gse165897"]["genes"]
    genes_b1 = ["MRC1", "CCL3", "CCL4", "IL1B", "CCL2", "CXCL1", "IL6", "TNF", "ACTB", "RPS18", "RPL13A"]
    tb1 = [hg[g]["ols_t"] for g in genes_b1]
    cb1 = [GRAY if g in ("ACTB", "RPS18", "RPL13A") else TEAL for g in genes_b1]
    yb1 = np.arange(len(genes_b1))
    ax_b1.barh(yb1, tb1, height=0.65, color=cb1, edgecolor=NAVY, lw=0.45)
    ax_b1.axvline(0, color=NAVY, lw=0.8)
    for i, (g, tv) in enumerate(zip(genes_b1, tb1)):
        mk = " ◆" if (g == "MRC1") else ("*" if (hg[g]["ols_q"] < 0.05 and tv > 0) else "")
        ax_b1.text(tv + (0.18 if tv >= 0 else -0.18), i, f"{tv:+.1f}{mk}", va="center",
                   ha="left" if tv >= 0 else "right", fontsize=5.8, fontweight="bold" if tv > 2.5 else "normal", color=NAVY)
    ax_b1.set_yticks(yb1)
    ax_b1.set_yticklabels(genes_b1, fontsize=6.4, fontweight="bold")
    ax_b1.invert_yaxis()
    ax_b1.set_xlim(-4.8, 6.4)
    ax_b1.set_xlabel("TLR4+ vs TLR4- OLS t", fontsize=7.1)
    ax_b1.set_title("b1  HGSOC TAMs (n=6,917)", loc="left", fontweight="bold", color=NAVY, pad=6)
    ax_b1.grid(axis="x", ls="--", alpha=0.3, color=GRAY)
    ax_b1.set_axisbelow(True)
    ax_b1.text(0.97, 0.04, "◆ 4D Euc q=0.0036\n* OLS q<0.05\n(570 matched pairs)",
               transform=ax_b1.transAxes, fontsize=5.3, va="bottom", ha="right", multialignment="left", color=NAVY,
               bbox=dict(boxstyle="round,pad=0.22", facecolor=LIGHT, edgecolor="#CBD5E1", lw=0.55))

    # b2: IMvigor210 Primary Bladder (n=195) Excluded vs Inflamed & Desert vs Inflamed
    imv = d2b["part3_imvigor210_bladder"]["genes"]
    genes_b2 = ["CD8A", "TAP1", "MRC1", "CXCL8", "FAP", "VEGFA", "KDR", "FDFT1", "SPTSSB", "DHCR7", "METAP2"]
    ex_d = [imv[g]["excl_vs_infl_d"] for g in genes_b2]
    de_d = [imv[g]["des_vs_infl_d"] for g in genes_b2]
    yb2 = np.arange(len(genes_b2))
    h2 = 0.36
    ax_b2.barh(yb2 - h2 / 2, ex_d, height=h2, color=AMBER, edgecolor=NAVY, lw=0.4, label="Excluded - Inflamed (n=73 vs 46)")
    ax_b2.barh(yb2 + h2 / 2, de_d, height=h2, color=PURPLE, edgecolor=NAVY, lw=0.4, label="Desert - Inflamed (n=48 vs 46)")
    ax_b2.axvline(0, color=NAVY, lw=0.8)
    for i, g in enumerate(genes_b2):
        if g in ("VEGFA", "KDR", "FDFT1", "SPTSSB", "DHCR7"):
            p_de = imv[g]["des_vs_infl_p"]
            st = "**" if p_de < 0.005 else ("*" if p_de < 0.05 else "")
            if st:
                ax_b2.text(de_d[i] + 0.07, i + h2 / 2, f"+{de_d[i]:.2f}{st}", va="center", ha="left", fontsize=5.5, fontweight="bold", color=PURPLE)
        elif g == "METAP2":
            ax_b2.text(0.09, i + h2 / 2, "flat (p=0.94)", va="center", ha="left", fontsize=5.3, color=SLATE)
    ax_b2.set_yticks(yb2)
    ax_b2.set_yticklabels(genes_b2, fontsize=6.4, fontweight="bold")
    ax_b2.invert_yaxis()
    ax_b2.set_xlim(-3.2, 1.35)
    ax_b2.set_xlabel("Log2 CPM Shift vs. Inflamed", fontsize=7.1)
    ax_b2.set_title("b2  IMvigor210 Bladder (n=195)", loc="left", fontweight="bold", color=NAVY, pad=6)
    ax_b2.legend(loc="lower left", fontsize=5.4, frameon=True, facecolor="white", edgecolor="#CBD5E1")
    ax_b2.grid(axis="x", ls="--", alpha=0.3, color=GRAY)
    ax_b2.set_axisbelow(True)
    ax_b2.text(0.03, 0.25, "ORR: Infl 40% vs\nExcl 22% / Des 21%\nPrior BCG: SPP1↓\nIL6↓ IL10↓ (p≤0.006)",
               transform=ax_b2.transAxes, fontsize=5.2, va="bottom", ha="left", multialignment="left", color=NAVY,
               bbox=dict(boxstyle="round,pad=0.22", facecolor="#FFFBEB", edgecolor=AMBER, lw=0.55))

    # =========================================================================
    # PANEL C: 100% BLAST PRJNA787226/GSE190449 & Site-Matched MR-3-GB Oxyntic Rupture
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    rup = d2c["mr3_gb_site_matched_rupture"]
    genes_c = ["OLFM4", "MUC2", "CDX2", "MYD88", "SQLE", "FDFT1", "PCYT2", "DHCR7", "TLR9", "IGHG1", "ATP4B", "PGA3", "ATP4A"]
    dc_vals = [rup[g]["delta_vs_median_log2"] for g in genes_c]
    ranks_c = [rup[g]["rank_among_10_gb_desc"] for g in genes_c]
    cols_c = [RED if v > 0 else BLUE for v in dc_vals]
    yc = np.arange(len(genes_c))
    ax_c.barh(yc, dc_vals, height=0.66, color=cols_c, edgecolor=NAVY, lw=0.45)
    ax_c.axvline(0, color=NAVY, lw=0.8)
    for i, (g, dv, rk) in enumerate(zip(genes_c, dc_vals, ranks_c)):
        rk_tag = f" #{rk}/10" if rk in (1, 2, 9, 10) else ""
        ha = "left" if dv >= 0 else "right"
        dx = 0.18 if dv >= 0 else -0.18
        ax_c.text(dv + dx, i, f"{dv:+.1f}{rk_tag}", va="center", ha=ha, fontsize=5.8,
                  fontweight="bold" if rk in (1, 10) else "normal", color=NAVY)
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels(genes_c, fontsize=6.5, fontweight="bold")
    ax_c.invert_yaxis()
    ax_c.set_xlim(-8.5, 12.2)
    ax_c.set_xlabel("MR-3-GB minus Other-9-GB Median (Log2 CPM)", fontsize=7.3)
    ax_c.set_title("c   GSE190449 (80M Reads): Site-Matched MR-3-GB Rupture", loc="left", fontweight="bold", color=NAVY, pad=6)
    ax_c.grid(axis="x", ls="--", alpha=0.3, color=GRAY)
    ax_c.set_axisbelow(True)

    ax_c.text(
        0.985, 0.04,
        "100% NCBI core_nt BLAST (553/553, 17 RIDs):\n"
        "• 0/553 human FPs; 40 H. pylori reads (6/10 pts,\n"
        "  8/40 biopsies; 0/40 ureA/B; ssrA/tuf/rnpB/atpC)\n"
        "• Zero bias: depth p=0.525; kitome 114 vs 115 (p=0.90)\n"
        "• 5/5 MR vs N field p=0.0079; 8 HP+ TLR9 p=0.031\n"
        "• MR-3-GB (20 Hp reads): #1/10 OLFM4/TLR9/SQLE/\n"
        "  FDFT1/DHCR7 & #10/10 IGHG1 (42–53× ATP4A/B↓)",
        transform=ax_c.transAxes, fontsize=5.35, va="bottom", ha="right", multialignment="left", color=NAVY,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#EFF6FF", edgecolor="#93C5FD", lw=0.65)
    )

    # =========================================================================
    # PANEL D: Replicate-Audited Sterile PRISM (578 Lines) + GDSC2 Regime 1 vs 2a/2b
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    # Collect representative drugs in clean order
    flat_map = {}
    for reg, lst in d2d["regime_drugs"].items():
        for rec in lst:
            flat_map[rec["drug"]] = (reg, rec)

    drugs_d = [
        ("sulfamethoxazole", "R1"), ("vancomycin", "R1"), ("ciprofloxacin", "R1"),
        ("novobiocin", "R1"), ("doxycycline", "R1"), ("ceftriaxone", "R1"),
        ("amoxicillin", "R1"), ("rosuvastatin", "R2b"), ("pitavastatin", "R2b"),
        ("fluvastatin", "R2b"), ("etoposide", "R2a"), ("salinomycin", "R2a"),
        ("mebendazole", "R2a"), ("albendazole", "R2a"), ("mitomycin-c", "R2a"),
        ("monensin", "R2a"), ("daunorubicin", "R2a"), ("doxorubicin", "R2a"),
    ]
    yd = np.arange(len(drugs_d))
    reg_col = {"R1": BLUE, "R2b": AMBER, "R2a": RED}

    for i, (dn, rg) in enumerate(drugs_d):
        _, rec = flat_map[dn]
        cmed = rec["consensus"]["median"]
        rmeds = rec["rep_medians"]
        col = reg_col[rg]
        ax_d.barh(i, cmed, height=0.65, color=col, edgecolor=NAVY, lw=0.45, alpha=0.88)
        if len(rmeds) > 1:
            ax_d.plot([min(rmeds), max(rmeds)], [i, i], color=NAVY, lw=1.3, zorder=5)
            ax_d.scatter(rmeds, [i] * len(rmeds), s=12, color="white", edgecolor=NAVY, lw=0.7, zorder=6)
        lbl = f"{cmed:+.2f}"
        if dn == "amoxicillin":
            lbl += " (rep ρ=-0.01)"
        elif dn == "doxycycline":
            lbl += " (4-rep ρ=+0.01)"
        elif dn == "salinomycin":
            lbl += " (ρ=+0.43)"
        elif dn == "daunorubicin":
            lbl += " (ρ=+0.56)"
        ha = "right" if cmed < -0.25 else "left"
        dx = -0.09 if cmed < -0.25 else 0.09
        x_pos = min(rmeds) + dx if (cmed < -0.25 and len(rmeds) > 1) else (cmed + dx)
        if dn == "doxycycline":
            ha = "left"; x_pos = max(rmeds) + 0.14
        elif dn in ("ceftriaxone", "rosuvastatin"):
            ha = "left"; x_pos = 0.10
        ax_d.text(x_pos, i, lbl, va="center", ha=ha, fontsize=5.35,
                  fontweight="bold" if dn in ("amoxicillin", "doxycycline", "salinomycin", "daunorubicin") else "normal", color=NAVY)

    ax_d.axvline(0, color=NAVY, lw=0.8)
    ax_d.axvline(-2.0, color=RED, lw=0.65, ls=":")
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([d[0] for d in drugs_d], fontsize=6.2, fontweight="bold")
    ax_d.invert_yaxis()
    ax_d.set_xlim(-5.25, 2.25)
    ax_d.set_xlabel("Sterile PRISM Consensus Median Log2FC (578 Lines; Dots = Replicates)", fontsize=7.1)
    ax_d.set_title("d   PRISM & GDSC2 Replicate-Audited Regimes (p=1.97×10⁻⁶)", loc="left", fontweight="bold", color=NAVY, pad=6)
    ax_d.grid(axis="x", ls="--", alpha=0.3, color=GRAY)
    ax_d.set_axisbelow(True)

    # Legend with exact color Patch swatches & callout in open space
    handles_d = [
        Patch(facecolor=BLUE, edgecolor=NAVY, lw=0.5, label="Regime 1: 34 clinical Abx (med +0.01)"),
        Patch(facecolor=AMBER, edgecolor=NAVY, lw=0.5, label="Regime 2b: Host-sterol statins"),
        Patch(facecolor=RED, edgecolor=NAVY, lw=0.5, label="Regime 2a: 13 cytotoxics (med -2.01)"),
    ]
    ax_d.legend(handles=handles_d, loc="upper left", fontsize=5.4, frameon=True, facecolor="white", edgecolor="#CBD5E1")

    ax_d.text(
        0.02, 0.56,
        "HTS Plate-Offset Proof (n=521–537):\n"
        "• Amox/Doxy shifted reps: ρ ≈ 0.00\n"
        "  (31/34 R1 Abx: 0.0% lines < -2)\n"
        "• True cytotoxics: ρ = +0.40..+0.56\n"
        "• GDSC2 TGCT NEC8 (TP53-WT) vs\n"
        "  NCCIT: Bleo 0.020 vs 36.2 µM;\n"
        "  Cisplatin 3.29 vs 24.6 µM",
        transform=ax_d.transAxes, fontsize=5.3, va="center", ha="left", multialignment="left", color=NAVY,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#FEFCE8", edgecolor=AMBER, lw=0.65)
    )

    fig.text(
        0.5, 0.012,
        "Public Domain (CC0-1.0)  |  Non-cosine 4D Euclidean matching, exact Mann-Whitney / paired tests, and 100% live NCBI core_nt BLAST verification",
        ha="center", fontsize=6.2, color=SLATE
    )

    fig.savefig(PNG_OUT, dpi=300, facecolor="white")
    fig.savefig(SVG_OUT, facecolor="white")
    plt.close(fig)
    print(f"Saved {PNG_OUT} ({PNG_OUT.stat().st_size:,} B)")
    print(f"Saved {SVG_OUT} ({SVG_OUT.stat().st_size:,} B)")


if __name__ == "__main__":
    main()
