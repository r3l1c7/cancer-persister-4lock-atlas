import glob
import json
import os
import numpy as np
from scipy.stats import spearmanr, mannwhitneyu
from huggingface_hub import hf_hub_download

BASE = r"C:\Users\brent\.gemini\antigravity\scratch\bacterial_lipid_fingerprints\data_only_ms2_discovery\cellgemma_virtual_screen"
GEO_AUDIT = r"C:\Users\brent\.gemini\antigravity\scratch\bacterial_lipid_fingerprints\data_only_ms2_discovery\swarm_breakthrough\persister_drug\geo_8cohorts_4lock_perturbation_audit.json"

res = json.load(open(os.path.join(BASE, "cellgemma_full_4lock_screen_results.json"), encoding="utf-8"))
lfcs = json.load(open(os.path.join(BASE, "cellgemma_full_key_gene_lfcs.json"), encoding="utf-8"))
npz = np.load(os.path.join(BASE, "real_human_baselines_19720.npz"), allow_pickle=True)
genes_all = [str(g) for g in npz["genes"]]
g2i = {g: i for i, g in enumerate(genes_all)}

hepg2_mdg = json.load(open(hf_hub_download("google/cellgemma-e4b", "decoders/hepg2/mean_delta_global.json"), encoding="utf-8"))
tahoe_mdg = json.load(open(hf_hub_download("google/cellgemma-e4b", "decoders/tahoe/mean_delta_global.json"), encoding="utf-8"))

# 1. Zero-cosine code audit across all scripts in cellgemma_virtual_screen
cos_hits = []
for p in sorted(glob.glob(os.path.join(BASE, "*.py"))):
    if os.path.basename(p) == "step5_clamping_free_stage1_audit.py":
        continue
    txt = open(p, encoding="utf-8", errors="ignore").read()
    for ln, line in enumerate(txt.splitlines(), 1):
        low = line.lower()
        if "cosine" in low and not line.strip().startswith("#"):
            if "zero_cosine" not in low and "zero-cosine" not in low and "no cosine" not in low and "print(" not in low and "assert" not in low:
                cos_hits.append((os.path.basename(p), ln, line.strip()))
print(f"ZERO-COSINE AUDIT: {len(cos_hits)} actual code violations -> {cos_hits}")

# 2. Exact 4-lock gene modules (verbatim from step3_run_full_cellgemma_screen.py)
LOCK1_DOWN = ["MYC", "CCND1", "CDK4", "STAT3", "NFKB1", "RELA", "CTNNB1", "JUN", "BIRC5", "CCNE1"]
LOCK2_UP   = ["ATM", "BRCA1", "BRCA2", "APC", "PMS2", "RB1", "MSH2", "MLH1", "CHEK2", "TP53"]
LOCK3_DOWN = ["ELOVL1", "SOAT1", "IL4I1", "FPR1", "SCD", "CERS2", "SPTLC2", "ABCD1", "GPX4", "SLC7A11", "BCL2", "BCL2L1", "MCL1", "BIRC3"]
LOCK3_UP   = ["PHGDH"]
LOCK4_DOWN = ["CD44", "ALDH1A3", "ABCG2", "ITGA6", "MMP7", "MMP9", "SERPINE1", "LOXL2", "VIM", "SNAI1", "SNAI2", "ZEB1", "ZEB2"]
LOCK4_UP   = ["CDH1"]

def score_stage1(s1):
    def vals(gl): return [s1[g] for g in gl if g in s1]
    l1 = float(np.mean([-v for v in vals(LOCK1_DOWN)]))
    l2 = float(np.mean([+v for v in vals(LOCK2_UP)]))
    l3 = float(np.mean([-v for v in vals(LOCK3_DOWN)] + [+v for v in vals(LOCK3_UP)]))
    l4 = float(np.mean([-v for v in vals(LOCK4_DOWN)] + [+v for v in vals(LOCK4_UP)]))
    rev4 = l1 + l2 + l3 + l4
    sig5 = float(np.mean([s1["SOAT1"], s1["ELOVL1"], s1["IL4I1"], s1["FPR1"], -s1["PHGDH"]])) if all(g in s1 for g in ("SOAT1","ELOVL1","IL4I1","FPR1","PHGDH")) else 0.0
    return {
        "rev4": round(rev4, 5),
        "L1_prolif": round(l1, 5),
        "L2_repair": round(l2, 5),
        "L3_lipid": round(l3, 5),
        "L4_csc_emt": round(l4, 5),
        "Sig5": round(sig5, 5),
    }

def get_stage1(key_lfcs, ctrl_vec, mdg_dict):
    # Exact clamping-free Stage-1 residual:
    # In step3 reconstruct(): baseline = max(0, ctrl + mdg), pred = baseline + residual_vec
    # raw_lfc = pred - ctrl = (baseline - ctrl) + residual_vec
    # Therefore exact Stage-1 residual_vec[g] = raw_lfc[g] - (max(0, ctrl[g] + mdg[g]) - ctrl[g])
    s1 = {}
    for g, raw_lfc in key_lfcs.items():
        if g in g2i and g in mdg_dict:
            c = float(ctrl_vec[g2i[g]])
            mdg = float(mdg_dict[g])
            base_lfc = max(0.0, c + mdg) - c
            s1[g] = float(raw_lfc) - base_lfc
    return s1

aurora_ctrl = npz["AURORA_Human_Metastasis"]

# PART 3A: 16 Single CRISPR on AURORA_Human_Metastasis
single_out = {}
print("\n=== PART 3A: EXACT CLAMPING-FREE STAGE-1 RESIDUALS (16 Single CRISPR on AURORA Mets) ===")
for k, entry in lfcs["single_ko"].items():
    s1 = get_stage1(entry["key_lfcs"], aurora_ctrl, hepg2_mdg)
    sc = score_stage1(s1)
    nz = {g: round(v, 4) for g, v in sorted(s1.items(), key=lambda x: -abs(x[1])) if abs(v) >= 0.001}
    single_out[k] = {
        "scores": sc,
        "stage1_net_hits": entry.get("stage1_net_hits"),
        "n_up_tokens": entry.get("n_up_tokens"),
        "n_dn_tokens": entry.get("n_dn_tokens"),
        "n_nonzero_lock_genes": len(nz),
        "top_shifts": nz,
    }

for k, d in sorted(single_out.items(), key=lambda x: -x[1]["scores"]["rev4"]):
    sc = d["scores"]
    top8 = list(d["top_shifts"].items())[:8]
    print(f"{k:10s} | S1_Rev4={sc['rev4']:+.5f} (L1={sc['L1_prolif']:+.4f} L2={sc['L2_repair']:+.4f} L3={sc['L3_lipid']:+.4f} L4={sc['L4_csc_emt']:+.4f} Sig5={sc['Sig5']:+.4f}) | hits={d['stage1_net_hits']:+d} | {top8}")

# PART 3B: 18 Double CRISPR on AURORA_Human_Metastasis
double_out = {}
print("\n=== PART 3B: EXACT CLAMPING-FREE STAGE-1 RESIDUALS (18 Double CRISPR on AURORA Mets) ===")
for k, entry in lfcs["double_ko"].items():
    s1 = get_stage1(entry["key_lfcs"], aurora_ctrl, hepg2_mdg)
    sc = score_stage1(s1)
    nz = {g: round(v, 4) for g, v in sorted(s1.items(), key=lambda x: -abs(x[1])) if abs(v) >= 0.001}
    g1, g2 = entry["g1"], entry["g2"]
    r1 = single_out[g1]["scores"]["rev4"]
    r2 = single_out[g2]["scores"]["rev4"]
    best_single = max(r1, r2)
    syn = round(sc["rev4"] - best_single, 5)
    double_out[k] = {
        "scores": sc,
        "g1": g1, "g1_rev4": r1,
        "g2": g2, "g2_rev4": r2,
        "best_single_rev4": best_single,
        "synergy": syn,
        "stage1_net_hits": entry.get("stage1_net_hits"),
        "top_shifts": nz,
    }

for k, d in sorted(double_out.items(), key=lambda x: -x[1]["synergy"]):
    sc = d["scores"]
    top8 = list(d["top_shifts"].items())[:8]
    print(f"{k:18s} | S1_Rev4={sc['rev4']:+.5f} | BestS={d['best_single_rev4']:+.5f} | Syn={d['synergy']:+.5f} (L2={sc['L2_repair']:+.4f} L3={sc['L3_lipid']:+.4f} L4={sc['L4_csc_emt']:+.4f}) | {top8}")

# PART 2: 55 Drugs clamping-free Stage-1 residual across 3 human states
drug_summary = []
for dname, dentry in lfcs["drugs"].items():
    cls = dentry["class"]
    st_scores = {}
    st_top = {}
    for st, sentry in dentry["states"].items():
        s1 = get_stage1(sentry["key_lfcs"], npz[st], tahoe_mdg)
        st_scores[st] = score_stage1(s1)
        st_top[st] = {g: round(v, 4) for g, v in sorted(s1.items(), key=lambda x: -abs(x[1])) if abs(v) >= 0.001}
    mean_rev4 = float(np.mean([v["rev4"] for v in st_scores.values()]))
    mean_sig5 = float(np.mean([v["Sig5"] for v in st_scores.values()]))
    drug_summary.append({
        "drug": dname,
        "class": cls,
        "mean_S1_Rev4": round(mean_rev4, 5),
        "mean_S1_Sig5": round(mean_sig5, 5),
        "Mh_Rev4": st_scores["M_hominis_Hijacked"]["rev4"],
        "AURORA_Rev4": st_scores["AURORA_Human_Metastasis"]["rev4"],
        "CTC_Rev4": st_scores["Pure_Human_CTC"]["rev4"],
        "AURORA_top": list(st_top["AURORA_Human_Metastasis"].items())[:7],
    })

drug_summary.sort(key=lambda x: -x["mean_S1_Rev4"])
print("\n=== PART 2: TOP 15 & BOTTOM 5 DRUGS (Exact Clamping-Free Stage-1 Tahoe Residual) ===")
for i, r in enumerate(drug_summary[:15], 1):
    print(f"#{i:2d} {r['drug']:22s} [{r['class'][:16]:16s}] | Mean_S1_Rev4={r['mean_S1_Rev4']:+.5f} (Mh={r['Mh_Rev4']:+.4f} AUR={r['AURORA_Rev4']:+.4f} CTC={r['CTC_Rev4']:+.4f}) | {r['AURORA_top']}")
print("--- Bottom 5 ---")
for i, r in enumerate(drug_summary[-5:], len(drug_summary) - 4):
    print(f"#{i:2d} {r['drug']:22s} [{r['class'][:16]:16s}] | Mean_S1_Rev4={r['mean_S1_Rev4']:+.5f} | {r['AURORA_top']}")

cw_vals = [r["mean_S1_Rev4"] for r in drug_summary if r["class"] == "A_CellWall_NegativeControl"]
print(f"\nCell-Wall Negative Controls (n={len(cw_vals)}): mean={np.mean(cw_vals):+.5f} -> {[(r['drug'], r['mean_S1_Rev4']) for r in drug_summary if r['class']=='A_CellWall_NegativeControl']}")
class_stats = {}
for cls in sorted(set(r["class"] for r in drug_summary)):
    if cls == "A_CellWall_NegativeControl":
        continue
    vals = [r["mean_S1_Rev4"] for r in drug_summary if r["class"] == cls]
    u, p = mannwhitneyu(vals, cw_vals, alternative="greater")
    class_stats[cls] = {"n": len(vals), "mean": round(float(np.mean(vals)), 5), "mwu_p_gt_cw": round(float(p), 4)}
    print(f"  {cls:42s} (n={len(vals):2d}): mean={np.mean(vals):+.5f} vs CW {np.mean(cw_vals):+.5f} | MWU p={p:.4f}")

# PART 2B: Dual-drug combos (clamping-free Stage-1 across states)
drug_by_name = {r["drug"]: r for r in drug_summary}
combo_out = {}
print("\n=== PART 2B: 10 DUAL-DRUG COMBOS (Clamping-Free Stage-1 Tahoe) ===")
for k, centry in lfcs["combos"].items():
    st_scores = {}
    st_top = {}
    for st, sentry in centry["states"].items():
        s1 = get_stage1(sentry["key_lfcs"], npz[st], tahoe_mdg)
        st_scores[st] = score_stage1(s1)
        st_top[st] = {g: round(v, 4) for g, v in sorted(s1.items(), key=lambda x: -abs(x[1])) if abs(v) >= 0.001}
    mean_rev4 = float(np.mean([v["rev4"] for v in st_scores.values()]))
    d1, d2 = centry["d1"], centry["d2"]
    best_single = max(drug_by_name[d1]["mean_S1_Rev4"], drug_by_name[d2]["mean_S1_Rev4"])
    syn = round(mean_rev4 - best_single, 5)
    combo_out[k] = {
        "mean_S1_Rev4": round(mean_rev4, 5),
        "best_single_S1_Rev4": best_single,
        "synergy": syn,
        "states": st_scores,
        "AURORA_top": list(st_top.get("AURORA_Human_Metastasis", {}).items())[:6],
    }
    print(f"{k:28s} | Mean_S1_Rev4={mean_rev4:+.5f} | BestS={best_single:+.5f} | Syn={syn:+.5f} | {combo_out[k]['AURORA_top']}")

# PART 1: Blind Wet-Lab Validation vs real GEO RNA-seq
print("\n=== PART 1: BLIND WET-LAB VALIDATION (Clamping-Free Stage-1 Tahoe vs Real GEO RNA-seq) ===")
geo = json.load(open(GEO_AUDIT, encoding="utf-8"))
VAL_MAP = {
    "Salinomycin_HMLE_Twist": ("WetLab_HMLE_Twist_Mock", "GSE124975_HMLE_Twist_Sal_vs_Mock"),
    "Salinomycin_A549":       ("WetLab_A549_UT",         "GSE279184_A549_Sen_Sal_48h_vs_UT"),
    "Azithromycin_CRC3D":     ("WetLab_CRC3D_Ctrl",      "GSE304081_CRC_3D_Azithromycin_vs_Ctrl"),
    "Clindamycin_CRC3D":      ("WetLab_CRC3D_Ctrl",      "GSE304081_CRC_3D_Clindamycin_vs_Ctrl"),
    "Linezolid_CRC3D":        ("WetLab_CRC3D_Ctrl",      "GSE304081_CRC_3D_Linezolid_vs_Ctrl"),
    "Fluorouracil_CRC3D":     ("WetLab_CRC3D_Ctrl",      "GSE298808_SW480_5FU_only_vs_DMSO"),
}
val_out = {}
for k, entry in lfcs["validation"].items():
    ctrl_key, geo_key = VAL_MAP[k]
    s1 = get_stage1(entry["key_lfcs"], npz[ctrl_key], tahoe_mdg)
    sc = score_stage1(s1)
    nz = {g: round(v, 4) for g, v in sorted(s1.items(), key=lambda x: -abs(x[1])) if abs(v) >= 0.001}
    g_wet = geo[geo_key]["genes"]
    common = [g for g in s1 if g in g_wet]
    raw_common = [g for g in entry["key_lfcs"] if g in g_wet]
    rho_s1, p_s1 = spearmanr([s1[g] for g in common], [g_wet[g]["log2fc"] for g in common])
    rho_raw, p_raw = spearmanr([entry["key_lfcs"][g] for g in raw_common], [g_wet[g]["log2fc"] for g in raw_common])
    # Sign agreement on nonzero Stage-1 genes
    nz_common = [g for g in nz if g in g_wet]
    sign_agree = sum(1 for g in nz_common if (nz[g] > 0) == (g_wet[g]["log2fc"] > 0))
    val_out[k] = {
        "geo_contrast": geo_key,
        "S1_Rev4": sc["rev4"],
        "n_common": len(common),
        "rho_stage1_vs_wetlab": round(float(rho_s1), 4) if np.isfinite(rho_s1) else None,
        "p_stage1_vs_wetlab": round(float(p_s1), 4) if np.isfinite(p_s1) else None,
        "rho_raw_vs_wetlab": round(float(rho_raw), 4) if np.isfinite(rho_raw) else None,
        "nz_sign_agree": f"{sign_agree}/{len(nz_common)}",
        "top_shifts": nz,
    }
    print(f"  {k:24s} | S1_Rev4={sc['rev4']:+.5f} | rho_S1={rho_s1:+.3f} (p={p_s1:.3f}) | rho_raw={rho_raw:+.3f} | sign={sign_agree}/{len(nz_common)} | {list(nz.items())[:6]}")

out_path = os.path.join(BASE, "step5_clamping_free_stage1_audit.json")
with open(out_path, "w", encoding="utf-8") as f:
    json.dump({
        "zero_cosine_violations": len(cos_hits),
        "single_crispr_stage1": single_out,
        "double_crispr_stage1": double_out,
        "drugs_stage1_55": drug_summary,
        "drugs_class_vs_cellwall": class_stats,
        "combos_stage1_10": combo_out,
        "validation_stage1": val_out,
    }, f, indent=2)
print(f"\nSaved exact clamping-free audit -> {out_path}")
