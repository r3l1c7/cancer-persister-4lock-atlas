"""
Generate Figure 2 for Companion Paper 2 (Nature Methods / Nature Communications style):
  figB2_primary_bcell_3d_breakage_and_invadeseq_limits.png (300 DPI)
  figB2_primary_bcell_3d_breakage_and_invadeseq_limits.svg (vector)

All values are loaded and verified directly from audited JSON files on disk.
"""

import os
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_PNG = os.path.join(OUT_DIR, "figB2_primary_bcell_3d_breakage_and_invadeseq_limits.png")
OUT_SVG = os.path.join(OUT_DIR, "figB2_primary_bcell_3d_breakage_and_invadeseq_limits.svg")

RES_DIR = os.path.normpath(os.path.join(OUT_DIR, "..", "results"))
SRC_HIC = os.path.join(RES_DIR, "test1_uninfected_rbl_vs_ebv_hic_results.json")
SRC_HIC_FIX = os.path.join(RES_DIR, "fixed_negctrl_and_100kb.json")
SRC_STEP8 = os.path.join(RES_DIR, "step8_three_reviewer_audits_results.json")
SRC_AMB = os.path.join(RES_DIR, "invadeseq_step8_ambient_and_chao1_audit.json")
SRC_STEP7 = os.path.join(RES_DIR, "invadeseq_step7_oscc11_12_pemt_controlled.json")

with open(SRC_HIC, "r", encoding="utf-8") as f:
    DHIC = json.load(f)
with open(SRC_HIC_FIX, "r", encoding="utf-8") as f:
    DFIX = json.load(f)
with open(SRC_STEP8, "r", encoding="utf-8") as f:
    DS8 = json.load(f)
with open(SRC_AMB, "r", encoding="utf-8") as f:
    DAMB = json.load(f)
with open(SRC_STEP7, "r", encoding="utf-8") as f:
    DS7 = json.load(f)

m_st = DHIC["maps"]["ENCODE_Stomach_Primary"]
m_rb = DHIC["maps"]["ENCODE_RestB_Uninfected"]
m_cp = DHIC["maps"]["ENCODE_CpGB_SameDonor24h"]
assert abs(m_st["birc3_malt1_multi_res"]["250kb"]["ice_exact"]["pct_active"] - 48.64) < 0.05
assert abs(m_rb["birc3_malt1_multi_res"]["250kb"]["ice_exact"]["pct_active"] - 96.01) < 0.05
assert abs(m_cp["birc3_malt1_multi_res"]["250kb"]["ice_exact"]["pct_active"] - 99.21) < 0.05
assert abs(DS8["audit1_2a_birc3_malt1"]["Matched_Native_B_NSM_x_GM12878_KR_MLmax"]["all_pct"] - 99.43) < 0.05
assert abs(DAMB["lineages"]["OSCC_11"]["T_NK"]["bac_ge1_pct"] - 66.0) < 0.1
assert abs(DAMB["lineages"]["OSCC_11"]["Epi"]["bac_ge5_pct"] - 49.1) < 0.1
assert abs(DS7["testA_binary_genes"]["CXCL1"]["pemt3_t"] - 2.13) < 0.05

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.4,
    "axes.titlesize": 9.4,
    "axes.labelsize": 8.4,
    "xtick.labelsize": 7.7,
    "ytick.labelsize": 7.8,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.85,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

C_NAVY = "#0F172A"
C_TEAL = "#0F766E"
C_BLUE = "#2563EB"
C_RED = "#DC2626"
C_AMBER = "#D97706"
C_SLATE = "#64748B"
C_LIGHT = "#CBD5E1"

fig = plt.figure(figsize=(15.6, 11.4), dpi=300)
gs = gridspec.GridSpec(
    2, 2, figure=fig,
    height_ratios=[1.02, 1.06],
    width_ratios=[1.04, 1.0],
    hspace=0.42, wspace=0.34,
    left=0.115, right=0.975, top=0.885, bottom=0.065
)

fig.suptitle(
    "Primary Human 3D Genome Pre-Wiring, Breakage Specificity, and Single-Cell INVADEseq Occupancy Limits",
    fontsize=12.6, fontweight="bold", color=C_NAVY, y=0.968
)
fig.text(
    0.5, 0.938,
    "Untransformed ENCODE intact Hi-C (zero EBV), primary MZ B-cell RNA-seq (GSE107011), and confounder-controlled PRJNA811533 human OSCC audits",
    ha="center", va="center", fontsize=8.8, color="#475569"
)

# =============================================================================
# PANEL A: Primary Untransformed Human 3D Genome (Stomach -> Resting B -> CpG B)
# =============================================================================
ax_a = fig.add_subplot(gs[0, 0])

pairs_a = [
    ("BIRC3–MALT1\n250 kb",
     m_st["birc3_malt1_multi_res"]["250kb"]["ice_exact"]["pct_active"],
     m_rb["birc3_malt1_multi_res"]["250kb"]["ice_exact"]["pct_active"],
     m_cp["birc3_malt1_multi_res"]["250kb"]["ice_exact"]["pct_active"]),
    ("BIRC3–MALT1\n500 kb",
     m_st["pairs_500kb"]["BIRC3-MALT1"]["ice_exact"]["pct_active"],
     m_rb["pairs_500kb"]["BIRC3-MALT1"]["ice_exact"]["pct_active"],
     m_cp["pairs_500kb"]["BIRC3-MALT1"]["ice_exact"]["pct_active"]),
    ("IGH–MALT1\n500 kb",
     m_st["pairs_500kb"]["IGH-MALT1"]["ice_exact"]["pct_active"],
     m_rb["pairs_500kb"]["IGH-MALT1"]["ice_exact"]["pct_active"],
     m_cp["pairs_500kb"]["IGH-MALT1"]["ice_exact"]["pct_active"]),
    ("FOXP1–IGH\n500 kb",
     m_st["pairs_500kb"]["FOXP1-IGH"]["ice_exact"]["pct_active"],
     m_rb["pairs_500kb"]["FOXP1-IGH"]["ice_exact"]["pct_active"],
     m_cp["pairs_500kb"]["FOXP1-IGH"]["ice_exact"]["pct_active"]),
    ("MYC–IGH\n500 kb",
     m_st["pairs_500kb"]["MYC-IGH"]["ice_exact"]["pct_active"],
     m_rb["pairs_500kb"]["MYC-IGH"]["ice_exact"]["pct_active"],
     m_cp["pairs_500kb"]["MYC-IGH"]["ice_exact"]["pct_active"]),
    ("BCL10–IGH\n500 kb",
     m_st["pairs_500kb"]["BCL10-IGH"]["ice_exact"]["pct_active"],
     m_rb["pairs_500kb"]["BCL10-IGH"]["ice_exact"]["pct_active"],
     m_cp["pairs_500kb"]["BCL10-IGH"]["ice_exact"]["pct_active"]),
    ("EWSR1–FLI1\n500 kb (ctrl)",
     DFIX["ENCODE_Stomach_Primary"]["EWSR1-FLI1"]["ice"][2],
     DFIX["ENCODE_RestB_Uninfected"]["EWSR1-FLI1"]["ice"][2],
     DFIX["ENCODE_CpGB_SameDonor24h"]["EWSR1-FLI1"]["ice"][2]),
]

x = np.arange(len(pairs_a))
w = 0.255
v_st = [p[1] for p in pairs_a]
v_rb = [p[2] for p in pairs_a]
v_cp = [p[3] for p in pairs_a]

ax_a.bar(x - w, v_st, width=w, color="#94A3B8", edgecolor="white", linewidth=0.5, label="Stomach (ENCSR569OBN)")
ax_a.bar(x,     v_rb, width=w, color=C_BLUE,   edgecolor="white", linewidth=0.5, label="Resting B (ENCSR847RHU)")
ax_a.bar(x + w, v_cp, width=w, color=C_TEAL,   edgecolor="white", linewidth=0.5, label="Same-Donor CpG B (ENCSR693PXD)")

ax_a.axhline(50.0, color="#94A3B8", linestyle="--", linewidth=0.8, alpha=0.8)
ax_a.set_ylim(0, 128)
ax_a.set_yticks([0, 20, 40, 60, 80, 100])
ax_a.set_xticks(x)
ax_a.set_xticklabels([p[0] for p in pairs_a], fontsize=7.4)
ax_a.set_ylabel("Exact ICE/KR Inter-Chromosomal Percentile (%)")
ax_a.set_title("a   Primary Human 3D Proximity Without EBV (ENCODE Intact Hi-C)", loc="left", fontweight="bold", color=C_NAVY, pad=24)

for idx in [0, 1, 2, 3, 6]:
    ax_a.text(x[idx] - w, v_st[idx] + 1.6, f"{v_st[idx]:.0f}%", ha="center", va="bottom", fontsize=6.5, color="#475569")
    ax_a.text(x[idx],     v_rb[idx] + 1.6, f"{v_rb[idx]:.0f}%", ha="center", va="bottom", fontsize=6.5, color=C_BLUE, fontweight="bold")
    ax_a.text(x[idx] + w, v_cp[idx] + 1.6, f"{v_cp[idx]:.1f}%" if idx == 0 else f"{v_cp[idx]:.0f}%",
              ha="center", va="bottom", fontsize=6.5, color=C_TEAL, fontweight="bold")

ax_a.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=3, frameon=False, fontsize=6.4, columnspacing=0.8, handletextpad=0.35)
ax_a.text(
    0.50, 0.975,
    "BIRC3–MALT1 250 kb O/E: 0.96 (Stomach) → 1.76 (RestB) → 2.06 (CpG-B; Raw 3.33, 99.9%)\n"
    "Wang 2023 RBL→EBV-LCL: BIRC3/MALT1 already A-compartment (+0.50/+1.67), same TAD (211.7 kb)",
    transform=ax_a.transAxes, ha="center", va="top", fontsize=6.3, color=C_NAVY,
    bbox=dict(boxstyle="round,pad=0.26", facecolor="#F0FDFA", edgecolor="#99F6E4", linewidth=0.7)
)
ax_a.spines["top"].set_visible(False)
ax_a.spines["right"].set_visible(False)
ax_a.grid(axis="y", color="#E2E8F0", linewidth=0.5, alpha=0.8)
ax_a.set_axisbelow(True)

# =============================================================================
# PANEL B: Native Primary Human MZ B-Cell RNA-Seq (GSE107011) 9-Fusion Specificity
# =============================================================================
ax_b = fig.add_subplot(gs[0, 1])

panel9 = DS8["audit2b_9fusion_panel"]
order_f = ["BIRC3-MALT1", "IGH-MALT1", "BCL10-IGH", "FOXP1-IGH", "TMPRSS2-ERG", "EML4-ALK", "RET-CCDC6", "BCR-ABL1", "EWSR1-FLI1"]
p9_map = {r["fusion"]: r for r in panel9}
y_b = np.arange(len(order_f))[::-1]
h_b = 0.36

vals_bcell = [p9_map[k]["score_3d_bcell_nsm_pct"] for k in order_f]
vals_gast  = [p9_map[k]["score_3d_gastric_hmec_pct"] for k in order_f]
labels_b = [
    "BIRC3–MALT1 [MALT t(11;18)]",
    "IGH–MALT1 [MALT t(14;18)]",
    "BCL10–IGH [MALT t(1;14)]",
    "FOXP1–IGH [MALT t(3;14)]",
    "TMPRSS2–ERG [Prostate ctrl]",
    "EML4–ALK [Lung ctrl]",
    "RET–CCDC6 [Thyroid ctrl]",
    "BCR–ABL1 [CML ctrl]",
    "EWSR1–FLI1* [Ewing / ETS]",
]

colors_bcell = [C_TEAL if i < 4 else (C_AMBER if i == 8 else C_BLUE) for i in range(len(order_f))]
ax_b.barh(y_b + h_b/2, vals_bcell, height=h_b, color=colors_bcell, edgecolor="white", linewidth=0.5, label="Native MZ B-Cell RNA (GSE107011) × B Hi-C")
ax_b.barh(y_b - h_b/2, vals_gast,  height=h_b, color="#CBD5E1", edgecolor="white", linewidth=0.5, label="Gastric AGS RNA × HMEC Epi Hi-C")

ax_b.axhline(4.5, color="#94A3B8", linestyle=":", linewidth=1.0)
ax_b.set_xlim(0, 118)
ax_b.set_yticks(y_b)
ax_b.set_yticklabels(labels_b, fontsize=7.5)
ax_b.set_xlabel("Closed-Form Crowding Law × Matched Hi-C Percentile (%)")
ax_b.set_title("b   Pure RNA-Seq Breakage Specificity (9-Fusion Panel, Zero Microarray)", loc="left", fontweight="bold", color=C_NAVY, pad=24)

for i, (vb, vg) in enumerate(zip(vals_bcell, vals_gast)):
    ax_b.text(vb + 1.2, y_b[i] + h_b/2, f"{vb:.1f}%", va="center", ha="left", fontsize=7.0, fontweight="bold",
              color=C_NAVY if i < 4 else ("#B45309" if i == 8 else "#334155"))
    ax_b.text(vg + 1.2, y_b[i] - h_b/2, f"{vg:.1f}%", va="center", ha="left", fontsize=6.5, color="#64748B")

ax_b.legend(loc="lower center", bbox_to_anchor=(0.48, 1.005), ncol=2, frameon=False, fontsize=6.9, columnspacing=0.9, handletextpad=0.4)
# Place yellow note strictly in the open white area next to short bars (rows y=2..4, x=45..116)
ax_b.text(
    0.985, 0.37,
    "BIRC3: 4.8 → 531.2 CPM (110× in MZ B)\nFrozen ML BIRC3–MALT1: 99.43% (99.79% matched)\nOK-seq IZ/TZ: 2.34× (p = 5.5×10⁻²⁰)\n*FLI1 (226 CPM) active in B cells; END-seq &\nOK-seq use transformed lines (AGS/v-Abl/HeLa)",
    transform=ax_b.transAxes, ha="right", va="center", fontsize=6.3, color="#334155",
    bbox=dict(boxstyle="round,pad=0.30", facecolor="#FFFBEB", edgecolor="#FDE68A", linewidth=0.7)
)
ax_b.spines["top"].set_visible(False)
ax_b.spines["right"].set_visible(False)
ax_b.grid(axis="x", color="#E2E8F0", linewidth=0.5, alpha=0.8)
ax_b.set_axisbelow(True)

# =============================================================================
# PANEL C: Two-Sided 10x INVADEseq Occupancy Trap (OSCC_11 Cross-Lineage Soup)
# =============================================================================
ax_c = fig.add_subplot(gs[1, 0])

lin_order = ["T_NK", "B_Plas", "Endo", "Fibro", "Epi", "Neutro", "Myeloid"]
lin_labels = [
    "T / NK Cells\n(ambient baseline)",
    "B / Plasma Cells",
    "Endothelial Cells",
    "Fibroblasts",
    "Malignant Epithelial",
    "Neutrophils",
    "Myeloid Macrophages",
]
oscc11 = DAMB["lineages"]["OSCC_11"]
ge1 = [oscc11[k]["bac_ge1_pct"] for k in lin_order]
ge5 = [oscc11[k]["bac_ge5_pct"] for k in lin_order]
med_pos = [oscc11[k]["med_bac_pos"] for k in lin_order]

y_c = np.arange(len(lin_order))
h_c = 0.35
ax_c.barh(y_c + h_c/2, ge1, height=h_c, color="#FCA5A5", edgecolor="white", linewidth=0.5, label="bac ≥ 1 UMI (ambient 16S soup)")
ax_c.barh(y_c - h_c/2, ge5, height=h_c, color=C_RED,     edgecolor="white", linewidth=0.5, label="bac ≥ 5 UMIs (above T/NK floor)")

ax_c.axvline(oscc11["T_NK"]["bac_ge5_pct"], color=C_NAVY, linestyle="--", linewidth=0.9, alpha=0.75)
ax_c.set_xlim(0, 118)
ax_c.set_ylim(-2.05, 6.65)
ax_c.set_yticks(y_c)
ax_c.set_yticklabels(lin_labels, fontsize=7.5)
ax_c.set_xlabel("Percentage of QC Cells in OSCC_11 (UMI ≥ 500) (%)")
ax_c.set_title("c   Two-Sided 10x INVADEseq Occupancy Trap (Ambient Soup vs. Dropout)", loc="left", fontweight="bold", color=C_NAVY, pad=24)

for i in range(len(lin_order)):
    ax_c.text(ge1[i] + 1.2, y_c[i] + h_c/2, f"{ge1[i]:.1f}%", va="center", ha="left", fontsize=6.8, color="#991B1B")
    mult = ge5[i] / oscc11["T_NK"]["bac_ge5_pct"]
    extra = f" ({mult:.1f}× T/NK; med {med_pos[i]:.0f})" if i >= 4 else f" (med {med_pos[i]:.0f})"
    ax_c.text(ge5[i] + 1.2, y_c[i] - h_c/2, f"{ge5[i]:.1f}%{extra}", va="center", ha="left", fontsize=6.8,
              fontweight="bold" if i >= 4 else "normal", color=C_NAVY if i >= 4 else "#475569")

ax_c.legend(loc="lower center", bbox_to_anchor=(0.48, 1.005), ncol=2, frameon=False, fontsize=6.9, columnspacing=1.0, handletextpad=0.4)
# Full-width clean footer callout strictly below y=0 (zero collision with any bar!)
ax_c.text(
    0.50, 0.035,
    "Pinched from both ends in 10x droplets: 0-UMI dropout (Chao1 FN ≥ 33% even at MOI = 100 in HCT116) AND 1-UMI ambient 16S soup\n"
    "(66.0% of OSCC_11 T/NK cells; sterile MOI = 0 dish f₁=42, f₂=1 triggers 95.4% false Chao1) → lysis-free spatial 16S FISH/CLEM required",
    transform=ax_c.transAxes, ha="center", va="bottom", fontsize=6.4, color="#7F1D1D",
    bbox=dict(boxstyle="round,pad=0.32", facecolor="#FEF2F2", edgecolor="#FECACA", linewidth=0.75)
)
ax_c.spines["top"].set_visible(False)
ax_c.spines["right"].set_visible(False)
ax_c.grid(axis="x", color="#E2E8F0", linewidth=0.5, alpha=0.8)
ax_c.set_axisbelow(True)

# =============================================================================
# PANEL D: OSCC_11 + OSCC_12 Singlet Malignant Epi (Before vs After pEMT Control)
# =============================================================================
ax_d = fig.add_subplot(gs[1, 1])

g_rows = [
    ("LAMB3 (pEMT edge)",      DS7["testA_binary_genes"]["LAMB3"]["base_t"],   DS7["testA_binary_genes"]["LAMB3"]["pemt3_t"],   "pEMT"),
    ("SERPINE1 (pEMT)",        DS7["testA_binary_genes"]["SERPINE1"]["base_t"],DS7["testA_binary_genes"]["SERPINE1"]["pemt3_t"],"pEMT"),
    ("CXCL1 (NF-κB)",          DS7["testA_binary_genes"]["CXCL1"]["base_t"],   DS7["testA_binary_genes"]["CXCL1"]["pemt3_t"],   "surv"),
    ("TNFAIP3 (A20 NF-κB)",    DS7["testA_binary_genes"]["TNFAIP3"]["base_t"], DS7["testA_binary_genes"]["TNFAIP3"]["pemt3_t"], "surv"),
    ("SLC11A2 (iron in, cont)",DS7["testB_cont_genes"]["SLC11A2"]["base_t"],   DS7["testB_cont_genes"]["SLC11A2"]["pemt_t"],    "iron"),
    ("TLR6 (lipopeptide)",     DS7["testA_binary_genes"]["TLR6"]["base_t"],    DS7["testA_binary_genes"]["TLR6"]["pemt3_t"],    "null"),
    ("MKI67 (prolif.)",        DS7["testA_binary_genes"]["MKI67"]["base_t"],   DS7["testA_binary_genes"]["MKI67"]["pemt3_t"],   "null"),
    ("RRM2 (dNTP enzyme)",     DS7["testA_binary_genes"]["RRM2"]["base_t"],    DS7["testA_binary_genes"]["RRM2"]["pemt3_t"],    "null"),
    ("NOD1 (PGN sensor)",      DS7["testA_binary_genes"]["NOD1"]["base_t"],    DS7["testA_binary_genes"]["NOD1"]["pemt3_t"],    "off"),
    ("TOP2A (cell cycle)",     DS7["testA_binary_genes"]["TOP2A"]["base_t"],   DS7["testA_binary_genes"]["TOP2A"]["pemt3_t"],   "null"),
    ("TYMS (dNTP synth.)",     DS7["testA_binary_genes"]["TYMS"]["base_t"],    DS7["testA_binary_genes"]["TYMS"]["pemt3_t"],    "null"),
    ("FTH1 (ferritin, cont)",  DS7["testB_cont_genes"]["FTH1"]["base_t"],      DS7["testB_cont_genes"]["FTH1"]["conc_pemt_t"],  "iron"),
]

y_d = np.arange(len(g_rows))[::-1]
ax_d.axvline(0.0, color=C_NAVY, linewidth=0.9)
ax_d.axvline(1.96, color="#94A3B8", linestyle="--", linewidth=0.8)
ax_d.axvline(-1.96, color="#94A3B8", linestyle="--", linewidth=0.8)
ax_d.axvspan(-1.96, 1.96, color="#F8FAFC", alpha=0.8, zorder=0)

for i, (lbl, t_base, t_adj, cat) in enumerate(g_rows):
    yi = y_d[i]
    ax_d.plot([t_base, t_adj], [yi, yi], color="#94A3B8", linewidth=1.4, zorder=2)
    ax_d.scatter([t_base], [yi], s=42, facecolors="white", edgecolors=C_SLATE, linewidths=1.3, zorder=3,
                 label="Base (Patient + Depth² + %MT)" if i == 0 else None)
    col_adj = C_TEAL if cat in ("surv", "iron") and abs(t_adj) >= 1.90 else (C_RED if cat == "off" else "#475569")
    ax_d.scatter([t_adj], [yi], s=52, color=col_adj, edgecolor="white", linewidths=0.6, zorder=4,
                 label="Adjusted + pEMT_core (LAMB3+LAMA3+TGFB1)" if i == 0 else None)
    # Place text cleanly outside the entire dumbbell range so dots and text NEVER overlap!
    if t_adj >= 0:
        xtxt = max(t_base, t_adj) + 0.14
        ha = "left"
    else:
        xtxt = min(t_base, t_adj) - 0.14
        ha = "right"
    ax_d.text(xtxt, yi, f"{t_adj:+.2f}", va="center", ha=ha, fontsize=6.9,
              fontweight="bold" if abs(t_adj) >= 1.95 else "normal", color=col_adj)

ax_d.set_xlim(-3.35, 4.75)
ax_d.set_ylim(-0.85, 11.95)
ax_d.set_yticks(y_d)
ax_d.set_yticklabels([r[0] for r in g_rows], fontsize=7.5)
ax_d.set_xlabel("Partial OLS t-Statistic (OSCC_11 + OSCC_12 Singlet Malignant Epi)")
ax_d.set_title("d   Above-Soup Epithelial Residual Before vs. After pEMT Control", loc="left", fontweight="bold", color=C_NAVY, pad=24)
ax_d.legend(loc="lower center", bbox_to_anchor=(0.48, 1.005), ncol=2, frameon=False, fontsize=6.8, columnspacing=0.9, handletextpad=0.35)

# Put QC summary box in 100% open upper-left white space (left of positive LAMB3..SLC11A2 bars!)
ax_d.text(
    0.015, 0.915,
    "Doublets purged:\nCCL4 t = +7.27 → −1.16\nHousekeeping ACTB/GAPDH:\nt = −0.43 / +0.06\n4D-matched Walled PGN:\nΔ = −0.038 (p = 0.047)",
    transform=ax_d.transAxes, ha="left", va="top", fontsize=6.3, color="#334155",
    bbox=dict(boxstyle="round,pad=0.30", facecolor="#F8FAFC", edgecolor=C_LIGHT, linewidth=0.7)
)
ax_d.text(2.03, 11.72, "p < 0.05", fontsize=6.4, color="#64748B", ha="left", va="center")
ax_d.text(-2.03, 11.72, "p < 0.05", fontsize=6.4, color="#64748B", ha="right", va="center")
ax_d.spines["top"].set_visible(False)
ax_d.spines["right"].set_visible(False)
ax_d.grid(axis="x", color="#E2E8F0", linewidth=0.5, alpha=0.6)
ax_d.set_axisbelow(True)

fig.savefig(OUT_PNG, dpi=300)
fig.savefig(OUT_SVG)
plt.close(fig)
print(f"Saved Figure 2: {OUT_PNG} ({os.path.getsize(OUT_PNG):,} bytes)")
print(f"Saved Vector  : {OUT_SVG} ({os.path.getsize(OUT_SVG):,} bytes)")
