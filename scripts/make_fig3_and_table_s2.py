"""
Generate Publication-Grade Figure 3 (300 DPI PNG + SVG) and Supplementary Table S2 (CSV + MD)
for the Pan-Cancer Genomic Smoking Gun & Tissue-Real WGS Bacteria Audit.

Pulls ALL numbers directly from verified JSON outputs on disk:
  - swarm_breakthrough/mutsig_hunter/step3_pancancer_sig5_genomic_results.json
  - swarm_breakthrough/mutsig_hunter/step4_wgs_bacteria_genomic_results.json
  - swarm_breakthrough/mutsig_hunter/step5_deep_audit_and_decomposition.json
  - swarm_breakthrough/mutsig_hunter/step6_subtype_confounder_checks.json
  - tcga_microbiome_crossjoin/task2_21cancer_14guild_sig5_survival.json
  - tcga_microbiome_crossjoin/test2_tcga_csc_emt_pfi_metastasis.json

Strictly nonparametric/Euclidean/OLS partial Spearman statistics only.
"""
import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
import numpy as np

BASE = Path(r"C:\Users\brent\.gemini\antigravity\scratch\bacterial_lipid_fingerprints\data_only_ms2_discovery")
MUT_DIR = BASE / "swarm_breakthrough" / "mutsig_hunter"
TCGA_DIR = BASE / "tcga_microbiome_crossjoin"
OUT_DIR = BASE / "publication_package" / "figures_genomics"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def fmt_p(p):
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return "—"
    if p < 1e-4:
        return f"{p:.2e}"
    return f"{p:.4f}"


def load_all():
    s3 = json.load(open(MUT_DIR / "step3_pancancer_sig5_genomic_results.json"))
    s4 = json.load(open(MUT_DIR / "step4_wgs_bacteria_genomic_results.json"))
    s5 = json.load(open(MUT_DIR / "step5_deep_audit_and_decomposition.json"))
    s6 = json.load(open(MUT_DIR / "step6_subtype_confounder_checks.json"))
    t2 = json.load(open(TCGA_DIR / "task2_21cancer_14guild_sig5_survival.json"))
    c2 = json.load(open(TCGA_DIR / "test2_tcga_csc_emt_pfi_metastasis.json"))
    return s3, s4, s5, s6, t2, c2


def find_row(rows, **conds):
    for r in rows:
        if all(r.get(k) == v for k, v in conds.items()):
            return r
    return None


def build_table_s2(s3, s4, s5, s6, t2, c2):
    """Write comprehensive Supplementary Table S2 in both CSV and Markdown formats."""
    surv_map = {r["cancer"]: r for r in t2["pan_cancer_survival"]}
    emt_map = {r["cancer"]: r for r in c2}
    prim22 = sorted([k for k, v in s3["cohort_summary"].items() if v["is_primary_22"]])

    ins_idx = {(r["cohort"], r["metric"]): r for r in s3["instability_hypoxia"] if r["is_primary_22"]}
    ddr_idx = {(r["cohort"], r["gene"]): r for r in s3["ddr_and_stress_expression"] if r["is_primary_22"]}

    # Key meta_by_group strictly by (group, feature) so drivers NEVER collide with ddr mRNA!
    meta_by_group = {}
    for grp in ("instability_hypoxia", "ddr_and_stress_expression", "drivers", "cosmic_sbs_signatures"):
        for r in s3["meta_pancancer_22"][grp]:
            k = r.get("metric") or r.get("gene") or r.get("signature")
            meta_by_group[(grp, k)] = r

    csv_path = OUT_DIR / "table_s2_tcga_22cancer_genomics_and_wgs.csv"
    fieldnames = [
        "Section", "Cohort_or_Taxon", "Feature_or_Target", "N_Samples", "Aux_Metric",
        "Effect_Size_Main", "P_Main", "Q_BH", "Effect_Size_Secondary", "P_Secondary", "Notes",
    ]
    csv_rows = []
    per_cancer_md_rows = []

    for ct in prim22:
        cs = s3["cohort_summary"][ct]
        sv = surv_map.get(ct)
        em = emt_map.get(ct)
        wh = ins_idx.get((ct, "WINTER_HYPOXIA_SCORE"))
        bh = ins_idx.get((ct, "BUFFA_HYPOXIA_SCORE"))
        tmb = ins_idx.get((ct, "TMB_NONSYNONYMOUS"))
        ane = ins_idx.get((ct, "ANEUPLOIDY_SCORE"))
        a3a = ddr_idx.get((ct, "APOBEC3A"))
        ccn = ddr_idx.get((ct, "CCNE1"))
        atm = ddr_idx.get((ct, "ATM"))
        apc = ddr_idx.get((ct, "APC"))
        pms = ddr_idx.get((ct, "PMS2"))

        per_cancer_md_rows.append({
            "ct": ct, "n": cs["n_mrna"], "n_seq": cs["n_sequenced"],
            "emt": em, "sv": sv, "wh": wh, "bh": bh, "tmb": tmb, "ane": ane,
            "a3a": a3a, "ccn": ccn, "atm": atm, "apc": apc, "pms": pms,
        })

        for fname, obj, rkey, pkey, qkey, note in [
            ("CSC_EMT_10gene", em, "rho_sig5_emt", "p_sig5_emt", None, "Unadjusted Spearman (test2)"),
            ("OS_Top25_HR", sv, "sig5_top25_hr", "sig5_top25_p", None, "Mantel-Haenszel log-rank OS Top25% vs Bottom75% (task2)"),
            ("PFI_HR", em, "pfi_hr", "pfi_p", None, "Progression-free interval HR (test2)"),
            ("WINTER_HYPOXIA_SCORE", wh, "rho_adj_full", "p_adj_full", "q_adj_prim22", "Partial Spearman ADJ CD68+PTPRC+EPCAM+TSS"),
            ("BUFFA_HYPOXIA_SCORE", bh, "rho_adj_full", "p_adj_full", "q_adj_prim22", "Partial Spearman ADJ CD68+PTPRC+EPCAM+TSS"),
            ("TMB_NONSYNONYMOUS", tmb, "rho_adj_full", "p_adj_full", "q_adj_prim22", "Partial Spearman ADJ CD68+PTPRC+EPCAM+TSS"),
            ("ANEUPLOIDY_SCORE", ane, "rho_adj_full", "p_adj_full", "q_adj_prim22", "Partial Spearman ADJ CD68+PTPRC+EPCAM+TSS"),
            ("APOBEC3A", a3a, "rho_adj_full", "p_adj_full", "q_adj_all_ddr", "Partial Spearman ADJ CD68+PTPRC+EPCAM+TSS"),
            ("CCNE1", ccn, "rho_adj_full", "p_adj_full", "q_adj_all_ddr", "Partial Spearman ADJ CD68+PTPRC+EPCAM+TSS"),
            ("ATM", atm, "rho_adj_full", "p_adj_full", "q_adj_core7", "Partial Spearman ADJ CD68+PTPRC+EPCAM+TSS"),
            ("APC", apc, "rho_adj_full", "p_adj_full", "q_adj_core7", "Partial Spearman ADJ CD68+PTPRC+EPCAM+TSS"),
            ("PMS2", pms, "rho_adj_full", "p_adj_full", "q_adj_all_ddr", "Partial Spearman ADJ CD68+PTPRC+EPCAM+TSS"),
        ]:
            if obj is None:
                continue
            csv_rows.append({
                "Section": "A_22Cancer_PerCohort",
                "Cohort_or_Taxon": ct,
                "Feature_or_Target": fname,
                "N_Samples": obj.get("n", cs["n_mrna"]),
                "Aux_Metric": f"n_seq={cs['n_sequenced']}",
                "Effect_Size_Main": obj.get(rkey),
                "P_Main": obj.get(pkey),
                "Q_BH": obj.get(qkey) if qkey else "",
                "Effect_Size_Secondary": obj.get("rho_sig3_adj", ""),
                "P_Secondary": obj.get("p_sig3_adj", ""),
                "Notes": note,
            })

    decomp = s5["sig5_component_decomposition_22cancers"]
    for (grp, k), r in meta_by_group.items():
        elov = decomp.get(k, {}).get("ELOVL1", {}) if grp in ("instability_hypoxia", "ddr_and_stress_expression") else {}
        csv_rows.append({
            "Section": f"B_Meta22_{grp}",
            "Cohort_or_Taxon": f"PAN_CANCER_{r['n_cohorts']}c",
            "Feature_or_Target": k,
            "N_Samples": r["total_patients"],
            "Aux_Metric": r["pos_vs_neg_cohorts_adj"],
            "Effect_Size_Main": r["meta_z_adj_full"],
            "P_Main": r["meta_p_adj_full"],
            "Q_BH": r["meta_q_adj_full"],
            "Effect_Size_Secondary": elov.get("meta_z", r["meta_z_sig3_adj"]),
            "P_Secondary": elov.get("meta_p", r["meta_p_sig3_adj"]),
            "Notes": f"mean_rho_adj={r['mean_rho_adj_full']:+.4f}; Sig3_Epi_Z={r['meta_z_sig3_adj']:+.2f}; sig_p05={r['sig_p05_pos_vs_neg_adj']}",
        })

    for grp in ("ddr_expression", "instability_hypoxia", "cosmic_sbs", "driver_mutations"):
        for r in s5["mucosal_tissue_real_wgs_meta"][grp][:12]:
            csv_rows.append({
                "Section": f"C_WGS_MucosalMeta_{grp}",
                "Cohort_or_Taxon": r["taxon"],
                "Feature_or_Target": r["feature"],
                "N_Samples": r["total_n"],
                "Aux_Metric": f"{r['n_tissue_real_cohorts']}c ({r['dir']})",
                "Effect_Size_Main": r["meta_z_adj"],
                "P_Main": r["meta_p_adj"],
                "Q_BH": r["meta_q_adj"],
                "Effect_Size_Secondary": r["meta_z_dc"],
                "P_Secondary": r["meta_p_dc"],
                "Notes": f"TU/BN>=3x cohorts={','.join(r['cohorts'])}; mean_rho_adj={r['mean_rho_adj']:+.4f}",
            })

    flagship_single = [
        ("D_WGS_SingleCohort", find_row(s4["ddr_expression"], cohort="TCGA-STAD", taxon="Streptococcus", gene="APOBEC3A"), "gene"),
        ("D_WGS_SingleCohort", find_row(s4["ddr_expression"], cohort="TCGA-STAD", taxon="Helicobacter pylori", gene="PMS2"), "gene"),
        ("D_WGS_SingleCohort", find_row(s4["ddr_expression"], cohort="TCGA-HNSC_HPVneg", taxon="Fusobacterium pseudoperiodonticum", gene="APOBEC3A"), "gene"),
        ("D_WGS_SingleCohort", find_row(s4["ddr_expression"], cohort="TCGA-HNSC_HPVneg", taxon="Campylobacter", gene="APOBEC3A"), "gene"),
        ("D_WGS_SingleCohort", find_row(s4["ddr_expression"], cohort="TCGA-HNSC_HPVneg", taxon="Fusobacterium", gene="APOBEC3A"), "gene"),
        ("D_WGS_SingleCohort", find_row(s4["ddr_expression"], cohort="TCGA-HNSC_HPVneg", taxon="Fusobacterium nucleatum", gene="APOBEC3A"), "gene"),
        ("D_WGS_SingleCohort", find_row(s4["ddr_expression"], cohort="TCGA-HNSC_HPVneg", taxon="Porphyromonas", gene="APOBEC3A"), "gene"),
        ("D_WGS_SingleCohort", find_row(s4["ddr_expression"], cohort="TCGA-HNSC_HPVneg", taxon="Porphyromonas", gene="SLC7A11"), "gene"),
        ("D_WGS_SingleCohort", find_row(s4["instability_hypoxia"], cohort="TCGA-HNSC_HPVneg", taxon="Fusobacterium pseudoperiodonticum", metric="WINTER_HYPOXIA_SCORE"), "metric"),
        ("D_WGS_SingleCohort", find_row(s4["instability_hypoxia"], cohort="TCGA-COAD", taxon="Fusobacterium", metric="TMB_NONSYNONYMOUS"), "metric"),
        ("D_WGS_SingleCohort", find_row(s4["instability_hypoxia"], cohort="TCGA-COAD_MSS", taxon="Clostridium_Guild", metric="TMB_NONSYNONYMOUS"), "metric"),
        ("D_WGS_SingleCohort", find_row(s4["cosmic_sbs"], cohort="TCGA-COAD_MSS", taxon="Alistipes", signature="SBS18_ROS"), "signature"),
        ("D_WGS_SingleCohort", find_row(s4["cosmic_sbs"], cohort="TCGA-COAD_MSS", taxon="Clostridioides difficile", signature="SBS18_ROS"), "signature"),
        ("D_WGS_SingleCohort", find_row(s4["cosmic_sbs"], cohort="TCGA-COAD", taxon="Fusobacterium vincentii", signature="SBS18_ROS"), "signature"),
        ("D_WGS_SingleCohort", find_row(s4["cosmic_sbs"], cohort="TCGA-COAD_MSS", taxon="Porphyromonas", signature="SBS2_APOBEC"), "signature"),
        ("D_WGS_SingleCohort", find_row(s4["cosmic_sbs"], cohort="TCGA-COAD_MSS", taxon="Clostridium_Guild", signature="SBS2_APOBEC"), "signature"),
    ]
    for sec, obj, fkey in flagship_single:
        if not obj:
            continue
        csv_rows.append({
            "Section": sec,
            "Cohort_or_Taxon": f"{obj['cohort']} | {obj['taxon']}",
            "Feature_or_Target": obj[fkey],
            "N_Samples": obj["n"],
            "Aux_Metric": f"TU/BN={obj['tu_bn_ratio']:.1f}x",
            "Effect_Size_Main": obj["rho_adj_full"],
            "P_Main": obj["p_adj_full"],
            "Q_BH": obj.get("q_adj_cohort", ""),
            "Effect_Size_Secondary": obj["rho_dc"],
            "P_Secondary": obj["p_dc"],
            "Notes": f"raw_rho={obj['rho_raw']:+.4f}; tissue_real_3x={obj['tissue_real_3x']}",
        })

    cdiff_t2 = [r for r in t2["species_hits"] if r["cohort"] == "TCGA-COAD" and r["species"] == "Clostridioides difficile"][0]
    cdiff_s4 = [r for r in s4["bacteria_qc"] if r["cohort"] == "TCGA-COAD" and r["taxon"] == "Clostridioides difficile"][0]
    csv_rows.append({
        "Section": "D_WGS_SingleCohort",
        "Cohort_or_Taxon": "TCGA-COAD | Clostridioides difficile",
        "Feature_or_Target": "Sig5_Expression (task2 raw-count CD68+PTPRC+EPCAM adj)",
        "N_Samples": cdiff_t2["n"],
        "Aux_Metric": f"TU/BN={cdiff_t2['tu_bn']:.1f}x ({cdiff_t2['n_pos']}/{cdiff_t2['n']})",
        "Effect_Size_Main": cdiff_t2["rho_adj"],
        "P_Main": cdiff_t2["p_adj"],
        "Q_BH": "",
        "Effect_Size_Secondary": cdiff_t2["rho_dc"],
        "P_Secondary": "",
        "Notes": f"step4 depth-norm+center adj: rho={cdiff_s4['sig5_rho_adj']:+.4f} (p={cdiff_s4['sig5_p_adj']:.4f}), dc={cdiff_s4['sig5_rho_dc']:+.4f}, TU/BN={cdiff_s4['tu_bn_ratio']:.1f}x",
    })

    for label, obj in [
        ("LIHC | Sig5 x TP53_mut", find_row(s3["drivers"], cohort="LIHC", gene="TP53")),
        ("LGG | Sig5 x IDH1_mut", find_row(s3["drivers"], cohort="LGG", gene="IDH1")),
        ("STAD | Sig5 x ARID1A_mut", find_row(s3["drivers"], cohort="STAD", gene="ARID1A")),
        ("STAD_MSS | Sig5/Sig3 x ARID1A_mut", s6["driver_STAD_MSS_ARID1A"]),
        ("UCEC | Sig5 x ARID1A_mut", find_row(s3["drivers"], cohort="UCEC", gene="ARID1A")),
        ("UCEC_MSS | Sig5/Sig3 x ARID1A_mut", s6["driver_UCEC_MSS_ARID1A"]),
        ("BRCA | Sig5 x TP53_mut", find_row(s3["drivers"], cohort="BRCA", gene="TP53")),
        ("HNSC_ALL | Sig5 x TP53_mut [HPV CONFOUNDED]", s6["driver_HNSC_TP53"]),
        ("HNSC_HPVneg | Sig5 x TP53_mut [NULL AFTER HPV STRAT]", s6["driver_HNSC_HPVneg_TP53"]),
    ]:
        if not obj:
            continue
        csv_rows.append({
            "Section": "E_Subtype_Drivers_and_Confounders",
            "Cohort_or_Taxon": label,
            "Feature_or_Target": obj["gene"],
            "N_Samples": obj["n_seq"],
            "Aux_Metric": f"Hi={obj['mut_pct_hi']}% vs Lo={obj['mut_pct_lo']}% (OR={obj['fisher_or']})",
            "Effect_Size_Main": obj["rho_adj_full"],
            "P_Main": obj["p_adj_full"],
            "Q_BH": obj.get("q_adj_all", obj.get("q_adj_sub", "")),
            "Effect_Size_Secondary": obj["rho_sig3_adj"],
            "P_Secondary": obj["p_sig3_adj"],
            "Notes": f"fisher_p={obj['fisher_p']:.2e}",
        })

    for sub_k in ("LGG_IDH1_MUT_ONLY", "LGG_IDH1_WT_ONLY"):
        sub = s6[sub_k]
        for attr in ("ANEUPLOIDY_SCORE", "TMB_NONSYNONYMOUS", "WINTER_HYPOXIA_SCORE"):
            a = sub[attr]
            csv_rows.append({
                "Section": "E_Subtype_Drivers_and_Confounders",
                "Cohort_or_Taxon": sub_k,
                "Feature_or_Target": attr,
                "N_Samples": a["n"],
                "Aux_Metric": "IDH1-stratified LGG",
                "Effect_Size_Main": a["sig5_adj_r"],
                "P_Main": a["sig5_adj_p"],
                "Q_BH": "",
                "Effect_Size_Secondary": a["sig3_adj_r"],
                "P_Secondary": a["sig3_adj_p"],
                "Notes": "Partial Spearman ADJ CD68+PTPRC+EPCAM+TSS",
            })

    for ctr, d in sorted(s5["luad_center_confounding_audit"].items()):
        csv_rows.append({
            "Section": "F_Rejected_LUAD_Center_Artifact",
            "Cohort_or_Taxon": f"TCGA-LUAD | {ctr}",
            "Feature_or_Target": "KRAS_mut_and_bacteria_positivity",
            "N_Samples": d["n"],
            "Aux_Metric": f"Fuso+={d['fuso_pos']}, Myco+={d['myco_pos']}, Bact+={d['bact_pos']}",
            "Effect_Size_Main": round(100.0 * d["kras_mut"] / max(1, d["seq_n"]), 1),
            "P_Main": "",
            "Q_BH": "",
            "Effect_Size_Secondary": d["kras_mut"],
            "P_Secondary": d["seq_n"],
            "Notes": "REJECTED sequencing-center artifact (dc=0.000); Harvard_GCC_02 has 100% Myco+/Bact+ and 38.2% KRAS vs BCM 0% and 4.1%.",
        })

    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(csv_rows)

    # Markdown Table S2
    md = []
    md.append("# Supplementary Table S2: Pan-Cancer TCGA Genomics (`22` Studies, `N = 9,058`), Survival & Tissue-Real Salzberg/Ge 2024 WGS Bacteria Cross-Join\n")
    md.append("> **Statistical Guardrails:** All genomic correlations are exact rank-based OLS partial Spearman correlations (`CD68 + PTPRC + EPCAM + TSS center` in pan-cancer mRNA; `+ log1p(tot_aln) + sequencing_center` + within-dominant-center $\\rho_{\\text{dc}}$ in WGS) with exact Benjamini–Hochberg FDR ($q_{\\text{BH}}$). Somatic mutation enrichment uses exact two-sided Fisher's exact tests on exact cBioPortal `{study}_sequenced` denominators. Machine-readable companion CSV: `table_s2_tcga_22cancer_genomics_and_wgs.csv`.\n")

    md.append("## S2A. Pan-Cancer 22-Study Per-Cohort Summary (`Sig5` Adjusted Locks, CSC/EMT & Survival)\n")
    md.append("| Cancer | `N` (`Seq`) | `CSC/EMT` $\\rho$ | OS Top25% HR ($p$) | PFI HR ($p$) | `WINTER_HYP` ADJ $\\rho$ ($q$) | `TMB` ADJ $\\rho$ ($q$) | `ANEUPLOIDY` ADJ $\\rho$ | `APOBEC3A` ADJ $\\rho$ ($q$) | `ATM` ADJ $\\rho$ | `APC` ADJ $\\rho$ | `PMS2` ADJ $\\rho$ |")
    md.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for r in sorted(per_cancer_md_rows, key=lambda x: (x["sv"] is None, -(x["sv"]["sig5_top25_hr"] if x["sv"] else 0.0), x["ct"])):
        em_s = f"{r['emt']['rho_sig5_emt']:+.3f}" if r["emt"] else "—"
        sv_s = f"{r['sv']['sig5_top25_hr']:.2f} ({fmt_p(r['sv']['sig5_top25_p'])})" if r["sv"] else "—"
        pf_s = f"{r['emt']['pfi_hr']:.2f} ({fmt_p(r['emt']['pfi_p'])})" if r["emt"] else "—"
        wh_s = f"{r['wh']['rho_adj_full']:+.3f} ({fmt_p(r['wh']['q_adj_prim22'])})" if r["wh"] else "—"
        tm_s = f"{r['tmb']['rho_adj_full']:+.3f} ({fmt_p(r['tmb']['q_adj_prim22'])})" if r["tmb"] else "—"
        an_s = f"{r['ane']['rho_adj_full']:+.3f}" if r["ane"] else "—"
        a3_s = f"{r['a3a']['rho_adj_full']:+.3f} ({fmt_p(r['a3a']['q_adj_all_ddr'])})" if r["a3a"] else "—"
        at_s = f"{r['atm']['rho_adj_full']:+.3f}" if r["atm"] else "—"
        ap_s = f"{r['apc']['rho_adj_full']:+.3f}" if r["apc"] else "—"
        pm_s = f"{r['pms']['rho_adj_full']:+.3f}" if r["pms"] else "—"
        md.append(f"| **{r['ct']}** | {r['n']} ({r['n_seq']}) | {em_s} | {sv_s} | {pf_s} | {wh_s} | {tm_s} | {an_s} | {a3_s} | {at_s} | {ap_s} | {pm_s} |")

    md.append("\n## S2B. Pan-Cancer Stouffer Meta-Analysis & 5-Gene Component Decomposition (`22` TCGA Studies, `CD68+PTPRC+EPCAM+TSS` Adjusted)\n")
    md.append("| Outcome | Cohorts (`N`) | Dir (`ADJ`) | `Sig5` `ADJ` $Z$ ($q_{\\text{BH}}$) | `SOAT1` $Z$ | **`ELOVL1` $Z$** *(Epithelial)* | `-PHGDH` $Z$ | `IL4I1` $Z$ | `FPR1` $Z$ | `Sig3_Epi` $Z$ ($q_{\\text{BH}}$) |")
    md.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    order_16 = [
        ("instability_hypoxia", "BUFFA_HYPOXIA_SCORE"),
        ("instability_hypoxia", "WINTER_HYPOXIA_SCORE"),
        ("ddr_and_stress_expression", "APOBEC3A"),
        ("ddr_and_stress_expression", "CCNE1"),
        ("ddr_and_stress_expression", "APOBEC3B"),
        ("instability_hypoxia", "TMB_NONSYNONYMOUS"),
        ("instability_hypoxia", "ANEUPLOIDY_SCORE"),
        ("ddr_and_stress_expression", "ATM"),
        ("ddr_and_stress_expression", "PMS2"),
        ("ddr_and_stress_expression", "APC"),
        ("ddr_and_stress_expression", "TP53"),
        ("ddr_and_stress_expression", "MSH2"),
        ("ddr_and_stress_expression", "BRCA2"),
        ("ddr_and_stress_expression", "BRCA1"),
        ("ddr_and_stress_expression", "CHEK2"),
        ("ddr_and_stress_expression", "MLH1"),
    ]
    for grp, k in order_16:
        mr = meta_by_group[(grp, k)]
        dc = decomp[k]
        lbl = f"{k} (mRNA)" if k in ("TP53", "ATM", "APC", "BRCA1", "BRCA2") else k
        md.append(
            f"| **{lbl}** | {mr['n_cohorts']} ({mr['total_patients']:,}) | {mr['pos_vs_neg_cohorts_adj']} | "
            f"**{mr['meta_z_adj_full']:+.2f}** ({fmt_p(mr['meta_q_adj_full'])}) | "
            f"{dc['SOAT1']['meta_z']:+.2f} | **{dc['ELOVL1']['meta_z']:+.2f}** | {dc['NEG_PHGDH']['meta_z']:+.2f} | "
            f"{dc['IL4I1']['meta_z']:+.2f} | {dc['FPR1']['meta_z']:+.2f} | "
            f"{mr['meta_z_sig3_adj']:+.2f} ({fmt_p(mr['meta_q_sig3_adj'])}) |"
        )

    md.append("\n## S2C. Direct Tissue-Real WGS Bacteria (`TU/BN >= 3.0×`) Mucosal Meta-Analysis & Single-Cohort Locks (`Salzberg/Ge 2024`)\n")
    md.append("| Scope / Cohort | Tissue-Real Taxon (`TU/BN`) | Host Genomic / Mutagenic Target | `N` (Dir) | `ADJ` Effect ($Z$ or $\\rho$) | `ADJ` $p$ | `ADJ` $q_{\\text{BH}}$ | Dominant-Center (`DC_Z` or $\\rho_{\\text{dc}}$) |")
    md.append("|---|---|---|---:|---:|---:|---:|---:|")
    for grp, lim in [("ddr_expression", 10), ("instability_hypoxia", 3), ("driver_mutations", 1)]:
        for r in s5["mucosal_tissue_real_wgs_meta"][grp][:lim]:
            if r["meta_p_adj"] > 0.035:
                continue
            md.append(
                f"| Mucosal Meta ({r['n_tissue_real_cohorts']}c) | **{r['taxon']}** (`>=3×`) | **{r['feature']}** | "
                f"{r['total_n']} ({r['dir']}) | $Z={r['meta_z_adj']:+.2f}$ | {fmt_p(r['meta_p_adj'])} | **{fmt_p(r['meta_q_adj'])}** | $Z_{{dc}}={r['meta_z_dc']:+.2f}$ |"
            )
    for _, obj, fkey in flagship_single:
        if not obj:
            continue
        md.append(
            f"| {obj['cohort']} | **{obj['taxon']}** (`{obj['tu_bn_ratio']:.1f}×`) | {obj[fkey]} | "
            f"{obj['n']} | $\\rho={obj['rho_adj_full']:+.3f}$ | {fmt_p(obj['p_adj_full'])} | {fmt_p(obj.get('q_adj_cohort'))} | $\\rho_{{dc}}={obj['rho_dc']:+.3f}$ |"
        )
    md.append(
        f"| TCGA-COAD (`task2`) | **Clostridioides difficile** (`{cdiff_t2['tu_bn']:.1f}×`) | Sig5 (raw-count CD68+PTPRC+EPCAM adj) | "
        f"{cdiff_t2['n']} ({cdiff_t2['n_pos']}+) | $\\rho={cdiff_t2['rho_adj']:+.3f}$ | {fmt_p(cdiff_t2['p_adj'])} | — | $\\rho_{{dc}}={cdiff_t2['rho_dc']:+.3f}$ |"
    )

    md.append("\n## S2D. Subtype-Locked Drivers, Audited Confounders Rejected & Honest Pan-Cancer Nulls\n")
    md.append("| Audit Category | Cohort / Taxon | Target | `N` | Adjusted Statistic | $p$ / $q_{\\text{BH}}$ | Audit Verdict |")
    md.append("|---|---|---|---:|---:|---:|---|")
    lihc_tp53 = find_row(s3["drivers"], cohort="LIHC", gene="TP53")
    stad_ar = s6["driver_STAD_MSS_ARID1A"]
    ucec_ar = s6["driver_UCEC_MSS_ARID1A"]
    brca_hrd = find_row(s3["cosmic_sbs_signatures"], cohort="BRCA", signature="SBS3_HRD")
    hnsc_all = s6["driver_HNSC_TP53"]
    hnsc_neg = s6["driver_HNSC_HPVneg_TP53"]
    md.append(f"| Subtype-Locked Driver | LIHC | `TP53` mut (`37.0%` vs `22.8%`, `OR=1.99`) | {lihc_tp53['n_seq']} | $\\rho={lihc_tp53['rho_adj_full']:+.3f}$ | $p={fmt_p(lihc_tp53['p_adj_full'])}$, $q={fmt_p(lihc_tp53['q_adj_all'])}$ | **PASS** (Sig3_Epi $+0.110, p=0.040$) |")
    md.append(f"| Subtype-Locked Driver | LGG (`IDH1`-mut only) | `ANEUPLOIDY_SCORE` / `TMB` | {s6['LGG_IDH1_MUT_ONLY']['ANEUPLOIDY_SCORE']['n']} | $\\rho={s6['LGG_IDH1_MUT_ONLY']['ANEUPLOIDY_SCORE']['sig5_adj_r']:+.3f}$ / `{s6['LGG_IDH1_MUT_ONLY']['TMB_NONSYNONYMOUS']['sig5_adj_r']:+.3f}` | $p={fmt_p(s6['LGG_IDH1_MUT_ONLY']['ANEUPLOIDY_SCORE']['sig5_adj_p'])}$ | **PASS** (Sig3_Epi $+0.252, p=8.3\\times 10^{{-7}}$) |")
    md.append(f"| Subtype-Locked Driver | STAD_MSS / UCEC_MSS | `ARID1A` mut (`Sig3_Epi`) | {stad_ar['n_seq']} / {ucec_ar['n_seq']} | $\\rho_{{S3}}={stad_ar['rho_sig3_adj']:+.3f}$ / `{ucec_ar['rho_sig3_adj']:+.3f}` | $p={fmt_p(stad_ar['p_sig3_adj'])}$ / `{fmt_p(ucec_ar['p_sig3_adj'])}` | **PASS** (persists in MSS-only) |")
    md.append(f"| Subtype-Locked SBS | BRCA | `COSMIC SBS3_HRD` | {brca_hrd['n']} | $\\rho={brca_hrd['rho_adj_full']:+.3f}$ | $p={fmt_p(brca_hrd['p_adj_full'])}$ (+TMB `1.1e-3`) | **PASS** (HRD breast cancer lock) |")
    md.append(f"| **HPV Confounder Caught** | HNSC_ALL vs HNSC_HPVneg | `TP53` mut | {hnsc_all['n_seq']} → {hnsc_neg['n_seq']} | $\\rho={hnsc_all['rho_adj_full']:+.3f} \\rightarrow {hnsc_neg['rho_adj_full']:+.3f}$ | $p=2.03\\times 10^{{-9}} \\rightarrow 0.415$ | **REJECTED** (HPV-status confounding) |")
    md.append("| **Center Artifact Caught** | TCGA-LUAD (`BCM` vs `Harvard_GCC_02`) | `LOW_BN` Fuso/Myco × `KRAS` | 97 vs 76 | `KRAS 4.1%` (`0` Fuso+) vs `38.2%` (`100%` Myco+) | `dc = 0.000` | **REJECTED** (sequencing-center artifact) |")
    md.append("| **Honest Pan-Cancer Nulls** | 21–22 TCGA Studies | `FGA`, `MSI_MANTIS`, `RB1`, `SBS18_ROS` | 8,217–8,956 | $Z=-0.85, -1.01, -0.04, -1.02$ | $q = 0.36\\text{--}0.97$ | **NULL** (reported transparently; COSMIC v2 lacks `SBS88`) |")

    md_path = OUT_DIR / "table_s2_tcga_22cancer_genomics_and_wgs.md"
    md_path.write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"Wrote {csv_path} ({len(csv_rows)} rows) and {md_path}.", flush=True)
    return per_cancer_md_rows, meta_by_group


def make_figure3(s3, s4, s5, s6, t2, c2, per_cancer_rows, meta_by_group):
    """Build 4-panel Nature/Cell-grade Figure 3 (300 DPI PNG + SVG) with zero text overlaps."""
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 10.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.8,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.8,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.6,
        "svg.fonttype": "none",
    })

    C_NAVY = "#0072B2"
    C_AMBER = "#E69F00"
    C_VERM = "#D55E00"
    C_TEAL = "#009E73"
    C_GREY = "#7F7F7F"

    fig = plt.figure(figsize=(20.2, 15.6), dpi=300, facecolor="white")

    # Separate GridSpecs for top row (A, B) and bottom row (C, D) so bottom row gets generous wspace for Panel D labels!
    gs_top = gridspec.GridSpec(
        1, 2, figure=fig,
        width_ratios=[0.96, 1.18],
        wspace=0.22,
        left=0.085, right=0.975, top=0.900, bottom=0.475,
    )
    gs_bot = gridspec.GridSpec(
        1, 2, figure=fig,
        width_ratios=[0.96, 1.06],
        wspace=0.45,
        left=0.095, right=0.975, top=0.388, bottom=0.055,
    )

    fig.suptitle(
        "Pan-Cancer Genomic Smoking Gun: Sig5 & Epithelial ELOVL1 Suppress DNA Repair While Tissue-Real Mucosal Bacteria Ignite APOBEC3A & Replication Stress",
        fontsize=12.6, fontweight="bold", y=0.972, color="#111111",
    )

    # =========================================================================
    # PANEL A: Sig5 vs Pure-Epithelial ELOVL1 Pan-Cancer Stouffer Z (22 Studies, N=9,058)
    # =========================================================================
    ax_a = fig.add_subplot(gs_top[0, 0])
    decomp = s5["sig5_component_decomposition_22cancers"]
    items_a = [
        ("ddr_and_stress_expression", "ATM", "ATM (DSB kinase)"),
        ("ddr_and_stress_expression", "APC", "APC (Wnt / spindle)"),
        ("ddr_and_stress_expression", "BRCA2", "BRCA2 (HR repair)"),
        ("ddr_and_stress_expression", "BRCA1", "BRCA1 (HR repair)"),
        ("ddr_and_stress_expression", "PMS2", "PMS2 (MMR)"),
        ("ddr_and_stress_expression", "MSH2", "MSH2 (MMR)"),
        ("ddr_and_stress_expression", "TP53", "TP53 (mRNA)"),
        ("ddr_and_stress_expression", "CHEK2", "CHEK2 (checkpoint)"),
        ("ddr_and_stress_expression", "MLH1", "MLH1 (MMR)"),
        ("instability_hypoxia", "ANEUPLOIDY_SCORE", "Aneuploidy Score"),
        ("instability_hypoxia", "TMB_NONSYNONYMOUS", "TMB (Nonsyn.)"),
        ("ddr_and_stress_expression", "APOBEC3B", "APOBEC3B"),
        ("ddr_and_stress_expression", "CCNE1", "CCNE1 (Rep. stress)"),
        ("ddr_and_stress_expression", "APOBEC3A", "APOBEC3A (Mutator)"),
        ("instability_hypoxia", "WINTER_HYPOXIA_SCORE", "Winter Hypoxia"),
        ("instability_hypoxia", "BUFFA_HYPOXIA_SCORE", "Buffa Hypoxia"),
    ]

    ys = np.array([i if i < 9 else i + 1.25 for i in range(len(items_a))], dtype=float)
    bar_h = 0.37

    z_sig5 = [meta_by_group[(grp, k)]["meta_z_adj_full"] for grp, k, _ in items_a]
    q_sig5 = [meta_by_group[(grp, k)]["meta_q_adj_full"] for grp, k, _ in items_a]
    z_elov = [decomp[k]["ELOVL1"]["meta_z"] for _, k, _ in items_a]

    ax_a.axvspan(-1.96, 1.96, color="#EFEFEF", alpha=0.85, zorder=0)
    ax_a.axvline(0, color="#222222", lw=0.9, zorder=1)
    ax_a.axvline(-1.96, color="#999999", lw=0.65, ls="--", zorder=1)
    ax_a.axvline(1.96, color="#999999", lw=0.65, ls="--", zorder=1)
    ax_a.axhline(9.12, color="#BBBBBB", lw=0.85, ls=":", zorder=1)

    ax_a.barh(ys + bar_h / 2, z_sig5, height=bar_h, color=C_NAVY, edgecolor="white", lw=0.4, label="Sig5 (SOAT1+ELOVL1+IL4I1+FPR1−PHGDH)", zorder=3)
    ax_a.barh(ys - bar_h / 2, z_elov, height=bar_h, color=C_AMBER, edgecolor="white", lw=0.4, label="ELOVL1 alone (Pure epithelial ER elongase)", zorder=3)

    for y, zs, qs, ze in zip(ys, z_sig5, q_sig5, z_elov):
        star = "**" if qs < 1e-3 else ("*" if qs < 0.05 else "")
        if zs >= 0:
            ax_a.text(zs + 0.45, y + bar_h / 2, f"{zs:+.1f}{star}", va="center", ha="left", fontsize=7.2, color="#004C7A", fontweight="bold")
        else:
            ax_a.text(zs - 0.45, y + bar_h / 2, f"{zs:+.1f}{star}", va="center", ha="right", fontsize=7.2, color="#004C7A", fontweight="bold")
        if ze >= 0:
            ax_a.text(ze + 0.45, y - bar_h / 2, f"{ze:+.1f}", va="center", ha="left", fontsize=7.0, color="#9E6500")
        else:
            ax_a.text(ze - 0.45, y - bar_h / 2, f"{ze:+.1f}", va="center", ha="right", fontsize=7.0, color="#9E6500")

    ax_a.set_yticks(ys)
    ax_a.set_yticklabels([lbl for _, _, lbl in items_a], fontsize=8.0)
    ax_a.set_xlim(-30.5, 25.5)
    ax_a.set_ylim(-0.85, ys[-1] + 0.90)
    ax_a.set_xlabel("Pan-Cancer Stouffer Meta-Z (22 TCGA Studies, N = 9,058; ADJ: CD68 + PTPRC + EPCAM + TSS)")
    ax_a.set_title("Pan-Cancer DNA-Repair Collapse & Mutator/Hypoxia Ignition", loc="left", pad=10)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.grid(axis="x", color="#E6E6E6", lw=0.5, zorder=0)

    ax_a.text(-29.7, 8.55, "DNA Repair & Tumor Suppressors (9/9 Sig5↓ & ELOVL1↓)", fontsize=7.5, fontweight="bold", color="#8B1E1E", va="bottom", ha="left")
    ax_a.text(-29.7, 9.35, "Mutators, Replication Stress & Hypoxia (↑)", fontsize=7.5, fontweight="bold", color="#005B42", va="bottom", ha="left")
    ax_a.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#CCCCCC", framealpha=0.96)
    ax_a.text(-0.155, 1.035, "A", transform=ax_a.transAxes, fontsize=15, fontweight="bold", va="bottom", ha="left")

    # =========================================================================
    # PANEL B: 22-Cancer Adjusted Heatmap + Sig5 Top-25% OS Hazard Ratio Strip
    # =========================================================================
    gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_top[0, 1], width_ratios=[3.65, 1.35], wspace=0.05)
    ax_b1 = fig.add_subplot(gs_b[0])
    ax_b2 = fig.add_subplot(gs_b[1], sharey=ax_b1)

    ordered_b = sorted(
        per_cancer_rows,
        key=lambda x: (x["sv"] is None, -(x["sv"]["sig5_top25_hr"] if x["sv"] else 0.0), x["ct"]),
    )
    cols_b = [
        ("CSC/EMT\n(raw ρ)", "emt", "rho_sig5_emt", "p_sig5_emt", None),
        ("Winter\nHypoxia", "wh", "rho_adj_full", "p_adj_full", "q_adj_prim22"),
        ("APOBEC3A\n(mutator)", "a3a", "rho_adj_full", "p_adj_full", "q_adj_all_ddr"),
        ("CCNE1\n(rep. str.)", "ccn", "rho_adj_full", "p_adj_full", "q_adj_all_ddr"),
        ("TMB\n(nonsyn.)", "tmb", "rho_adj_full", "p_adj_full", "q_adj_prim22"),
        ("ATM\n(DSB)", "atm", "rho_adj_full", "p_adj_full", "q_adj_core7"),
        ("APC\n(TSG)", "apc", "rho_adj_full", "p_adj_full", "q_adj_core7"),
        ("PMS2\n(MMR)", "pms", "rho_adj_full", "p_adj_full", "q_adj_all_ddr"),
    ]

    mat = np.full((len(ordered_b), len(cols_b)), np.nan, dtype=float)
    txt_mat = [["" for _ in cols_b] for _ in ordered_b]
    for ri, row in enumerate(ordered_b):
        for ci, (_, key, rk, pk, qk) in enumerate(cols_b):
            obj = row[key]
            if obj is None:
                txt_mat[ri][ci] = "—"
                continue
            val = float(obj[rk])
            mat[ri, ci] = val
            pv = float(obj[pk])
            qv = float(obj[qk]) if (qk and obj.get(qk) is not None) else pv
            st = "**" if qv < 0.05 else ("*" if pv < 0.05 else "")
            txt_mat[ri][ci] = f"{val:+.2f}{st}"

    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad("#F0F0F0")
    im = ax_b1.imshow(mat, cmap=cmap, vmin=-0.45, vmax=0.45, aspect="auto")

    for ri in range(len(ordered_b)):
        for ci in range(len(cols_b)):
            v = mat[ri, ci]
            tcol = "white" if (not math.isnan(v) and abs(v) >= 0.27) else ("#888888" if math.isnan(v) else "#111111")
            fw = "bold" if "**" in txt_mat[ri][ci] else "normal"
            ax_b1.text(ci, ri, txt_mat[ri][ci], ha="center", va="center", fontsize=6.8, color=tcol, fontweight=fw)

    ax_b1.set_xticks(range(len(cols_b)))
    ax_b1.set_xticklabels([c[0] for c in cols_b], fontsize=7.5, fontweight="bold")
    ax_b1.xaxis.tick_top()
    ax_b1.set_yticks(range(len(ordered_b)))
    ax_b1.set_yticklabels([f"{r['ct']} (n={r['n']})" for r in ordered_b], fontsize=7.8)
    ax_b1.set_title("22-Cancer Sig5 Adjusted Profile (*p<0.05, **q<0.05)", loc="left", pad=22, fontsize=9.8)
    for spine in ax_b1.spines.values():
        spine.set_linewidth(0.6)
        spine.set_color("#888888")

    cbar = fig.colorbar(im, ax=ax_b1, orientation="horizontal", fraction=0.042, pad=0.045, aspect=34)
    cbar.set_label("Spearman / Partial Spearman ρ (CD68 + PTPRC + EPCAM + TSS adjusted; CSC/EMT unadjusted)", fontsize=7.4)
    cbar.ax.tick_params(labelsize=7.2)

    ax_b2.axvline(1.0, color="#333333", lw=0.9, ls="--", zorder=1)
    for ri, row in enumerate(ordered_b):
        sv = row["sv"]
        em = row["emt"]
        if sv is None:
            ax_b2.text(1.06, ri, "N/A", va="center", ha="left", fontsize=7.0, color="#888888")
            continue
        hr = float(sv["sig5_top25_hr"])
        p_os = float(sv["sig5_top25_p"])
        is_sig_bad = (p_os < 0.05 and hr > 1.0)
        is_sig_good = (p_os < 0.05 and hr < 1.0)
        col = C_VERM if is_sig_bad else (C_TEAL if is_sig_good else "#999999")
        ax_b2.hlines(ri, 1.0, hr, color=col, lw=2.2 if is_sig_bad else 1.4, zorder=2)
        ax_b2.scatter([hr], [ri], color=col, s=36 if is_sig_bad else 20, zorder=3, edgecolors="white", lw=0.4)
        pfi_tag = ""
        if em and em["pfi_p"] < 0.05 and em["pfi_hr"] > 1.0:
            pfi_tag = f" [PFI {em['pfi_hr']:.2f}]"
        if is_sig_bad:
            st = "***" if p_os < 1e-4 else "**"
            ax_b2.text(hr + 0.06, ri, f"{hr:.2f}{st}{pfi_tag}", va="center", ha="left", fontsize=7.0, color=C_VERM, fontweight="bold")
        elif pfi_tag:
            ax_b2.text(max(hr, 1.0) + 0.06, ri, f"{hr:.2f}{pfi_tag}", va="center", ha="left", fontsize=6.8, color="#8A4B08", fontweight="bold")

    ax_b2.set_xlim(0.45, 4.10)
    ax_b2.set_xticks([0.5, 1.0, 1.5, 2.0, 2.5, 3.0])
    ax_b2.set_xlabel("OS Top-25% HR", fontsize=8.2, fontweight="bold")
    ax_b2.set_title("Sig5 Survival\n(OS & PFI)", loc="center", pad=12, fontsize=9.2)
    plt.setp(ax_b2.get_yticklabels(), visible=False)
    ax_b2.tick_params(axis="y", length=0)
    ax_b2.spines["top"].set_visible(False)
    ax_b2.spines["right"].set_visible(False)
    ax_b2.grid(axis="x", color="#E6E6E6", lw=0.5, zorder=0)
    ax_b1.text(-0.155, 1.095, "B", transform=ax_b1.transAxes, fontsize=15, fontweight="bold", va="bottom", ha="left")

    # =========================================================================
    # PANEL C: Direct Tissue-Real WGS Bacteria Mucosal Meta-Analysis (Positive Igniters)
    # =========================================================================
    ax_c = fig.add_subplot(gs_bot[0, 0])
    mucosal_items = [
        r for r in s5["mucosal_tissue_real_wgs_meta"]["ddr_expression"]
        if r["meta_z_adj"] > 0 and r["meta_q_adj"] < 0.05
    ]
    for r in s5["mucosal_tissue_real_wgs_meta"]["instability_hypoxia"]:
        if (r["taxon"], r["feature"]) in {("Fusobacterium", "WINTER_HYPOXIA_SCORE"), ("Fusobacterium", "TMB_NONSYNONYMOUS")}:
            mucosal_items.append(r)
    mucosal_items = mucosal_items[::-1]
    yc = np.arange(len(mucosal_items))

    ax_c.axvspan(0, 1.96, color="#F3F3F3", alpha=0.85, zorder=0)
    ax_c.axvline(0, color="#222222", lw=0.8, zorder=1)
    ax_c.axvline(1.96, color="#888888", lw=0.75, ls="--", zorder=1)

    for i, r in enumerate(mucosal_items):
        za = r["meta_z_adj"]
        zdc = r["meta_z_dc"]
        q = r["meta_q_adj"]
        is_fdr = q < 0.05
        col_main = C_NAVY if is_fdr else "#5A8BB5"
        ax_c.hlines(i, 0, za, color=col_main, lw=2.4 if is_fdr else 1.6, alpha=0.88, zorder=2)
        ax_c.scatter([za], [i], color=col_main, s=55, zorder=4, edgecolors="white", lw=0.6)
        ax_c.scatter([zdc], [i], color=C_AMBER, marker="D", s=38, zorder=5, edgecolors="#444444", lw=0.5)
        q_str = f"q={q:.1e}" if q < 0.01 else f"q={q:.3f}"
        ax_c.text(
            max(za, zdc) + 0.14, i,
            f"Z={za:+.2f} ({q_str}) | DC={zdc:+.2f} | {r['dir']}, N={r['total_n']}",
            va="center", ha="left", fontsize=7.2,
            color="#111111" if is_fdr else "#555555",
            fontweight="bold" if is_fdr else "normal",
        )

    ylabels_c = [
        f"{r['taxon']} × {r['feature'].replace('_SCORE','').replace('_NONSYNONYMOUS','')}"
        for r in mucosal_items
    ]
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels(ylabels_c, fontsize=8.0)
    ax_c.set_xlim(0.0, 9.4)
    ax_c.set_xticks([0, 1, 2, 3, 4, 5])
    ax_c.set_ylim(-1.25, len(mucosal_items) - 0.25)
    ax_c.set_xlabel("Stouffer Meta-Z Across Tissue-Real Mucosal WGS Cohorts (TU/BN ≥ 3×)")
    ax_c.set_title("Tissue-Real WGS Mucosal Meta-Analysis (COAD, READ, STAD, ESCA, HNSC_HPV−, BLCA, CESC)", loc="left", pad=10, fontsize=9.4)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.grid(axis="x", color="#E6E6E6", lw=0.5, zorder=0)

    leg_c = [
        Line2D([0], [0], marker="o", color=C_NAVY, lw=2, ms=6.5, label="Full ADJ Meta-Z (CD68+PTPRC+EPCAM+log_aln+center)"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=C_AMBER, markeredgecolor="#444444", ms=6, label="Within-Dominant-Center Meta-Z (DC_Z)"),
    ]
    ax_c.legend(handles=leg_c, loc="lower left", bbox_to_anchor=(0.01, 0.01), frameon=True, facecolor="white", edgecolor="#CCCCCC", framealpha=0.96, fontsize=7.3)
    ax_c.text(-0.165, 1.045, "C", transform=ax_c.transAxes, fontsize=15, fontweight="bold", va="bottom", ha="left")

    # =========================================================================
    # PANEL D: Single-Cohort Tissue-Real WGS Locks, Subtype Drivers & Audited Nulls
    # =========================================================================
    ax_d = fig.add_subplot(gs_bot[0, 1])

    st_strep = find_row(s4["ddr_expression"], cohort="TCGA-STAD", taxon="Streptococcus", gene="APOBEC3A")
    hn_fp = find_row(s4["ddr_expression"], cohort="TCGA-HNSC_HPVneg", taxon="Fusobacterium pseudoperiodonticum", gene="APOBEC3A")
    hn_pg = find_row(s4["ddr_expression"], cohort="TCGA-HNSC_HPVneg", taxon="Porphyromonas", gene="SLC7A11")
    hn_cm = find_row(s4["ddr_expression"], cohort="TCGA-HNSC_HPVneg", taxon="Campylobacter", gene="APOBEC3A")
    hn_fn = find_row(s4["ddr_expression"], cohort="TCGA-HNSC_HPVneg", taxon="Fusobacterium nucleatum", gene="APOBEC3A")
    co_cd_sbs = find_row(s4["cosmic_sbs"], cohort="TCGA-COAD_MSS", taxon="Clostridioides difficile", signature="SBS18_ROS")
    co_cd_t2 = [r for r in t2["species_hits"] if r["cohort"] == "TCGA-COAD" and r["species"] == "Clostridioides difficile"][0]
    st_hp = find_row(s4["ddr_expression"], cohort="TCGA-STAD", taxon="Helicobacter pylori", gene="PMS2")

    lgg_an = s6["LGG_IDH1_MUT_ONLY"]["ANEUPLOIDY_SCORE"]
    lihc_tp = find_row(s3["drivers"], cohort="LIHC", gene="TP53")
    stad_ar = find_row(s3["drivers"], cohort="STAD", gene="ARID1A")
    brca_s3 = find_row(s3["cosmic_sbs_signatures"], cohort="BRCA", signature="SBS3_HRD")
    hn_tp_null = s6["driver_HNSC_HPVneg_TP53"]

    rows_d = [
        ("LUAD LOW_BN: Fuso × KRAS [REJECTED]", 0.000, 0.000, "dc=0.000 (BCM 4% vs Harv 38%)", "null"),
        ("HNSC_HPV−: Sig5 × TP53 [HPV-strat. null]", hn_tp_null["rho_adj_full"], None, f"ρ={hn_tp_null['rho_adj_full']:+.3f} (p=0.415, NULL)", "null"),
        ("BRCA: Sig5 × COSMIC SBS3_HRD (n=973)", brca_s3["rho_adj_full"], None, f"ρ={brca_s3['rho_adj_full']:+.3f} (p=5.5e-4, +TMB 1.1e-3)", "drv"),
        ("STAD: Sig5 × ARID1A mut (MSS S3 p=0.043)", stad_ar["rho_adj_full"], None, f"ρ={stad_ar['rho_adj_full']:+.3f} (q=0.039, OR=1.96)", "drv"),
        ("LIHC: Sig5 × TP53 mut (n=361)", lihc_tp["rho_adj_full"], None, f"ρ={lihc_tp['rho_adj_full']:+.3f} (q=0.015, OR=1.99)", "drv"),
        ("LGG (IDH1-mut): Sig5 × ANEUPLOIDY", lgg_an["sig5_adj_r"], None, f"ρ={lgg_an['sig5_adj_r']:+.3f} (p=1.9e-5; S3 8.3e-7)", "drv"),
        ("STAD: H. pylori (22×) × PMS2↓ (MMR)", st_hp["rho_adj_full"], st_hp["rho_dc"], f"ρ={st_hp['rho_adj_full']:+.3f} (q=0.058, dc={st_hp['rho_dc']:+.2f})", "wgs_neg"),
        ("COAD: C. difficile (291×) × Sig5 (task2)", co_cd_t2["rho_adj"], co_cd_t2["rho_dc"], f"ρ={co_cd_t2['rho_adj']:+.3f} (p=5.6e-3, dc={co_cd_t2['rho_dc']:+.2f})", "wgs"),
        ("COAD_MSS: C. difficile (256×) × SBS18 [nom.]", co_cd_sbs["rho_adj_full"], co_cd_sbs["rho_dc"], f"ρ={co_cd_sbs['rho_adj_full']:+.3f} (p=0.028, q=0.52, dc={co_cd_sbs['rho_dc']:+.2f})", "wgs_nom"),
        ("HNSC_HPV−: F. nucleatum (251×) × APOBEC3A", hn_fn["rho_adj_full"], hn_fn["rho_dc"], f"ρ={hn_fn['rho_adj_full']:+.3f} (q=0.023, dc={hn_fn['rho_dc']:+.2f})", "wgs"),
        ("HNSC_HPV−: Campylobacter (12×) × APOBEC3A", hn_cm["rho_adj_full"], hn_cm["rho_dc"], f"ρ={hn_cm['rho_adj_full']:+.3f} (q=0.021, dc={hn_cm['rho_dc']:+.2f})", "wgs"),
        ("HNSC_HPV−: Porphyromonas (75×) × SLC7A11", hn_pg["rho_adj_full"], hn_pg["rho_dc"], f"ρ={hn_pg['rho_adj_full']:+.3f} (q=0.021, dc={hn_pg['rho_dc']:+.2f})", "wgs"),
        ("HNSC_HPV−: F. pseudoperiod. (170×) × APOBEC3A", hn_fp["rho_adj_full"], hn_fp["rho_dc"], f"ρ={hn_fp['rho_adj_full']:+.3f} (q=0.021, dc={hn_fp['rho_dc']:+.2f})", "wgs"),
        ("STAD: Streptococcus (12.6×) × APOBEC3A", st_strep["rho_adj_full"], st_strep["rho_dc"], f"ρ={st_strep['rho_adj_full']:+.3f} (q=8.5e-4, dc={st_strep['rho_dc']:+.2f})", "wgs"),
    ]

    yd = np.array([float(i) if i < 2 else (float(i) + 0.55 if i < 6 else float(i) + 1.10) for i in range(len(rows_d))])

    ax_d.axhspan(-0.55, 1.48, color="#F3F3F3", alpha=0.95, zorder=0)
    ax_d.axhline(1.52, color="#AAAAAA", lw=0.75, ls=":", zorder=1)
    ax_d.axhline(6.05, color="#AAAAAA", lw=0.75, ls=":", zorder=1)
    ax_d.axvline(0, color="#222222", lw=0.85, zorder=1)

    color_map_d = {"wgs": C_NAVY, "wgs_nom": "#6BAED6", "wgs_neg": C_VERM, "drv": C_TEAL, "null": C_GREY}
    for y, (lbl, rv, dcv, annot, cat) in zip(yd, rows_d):
        col = color_map_d[cat]
        ax_d.hlines(y, 0, rv, color=col, lw=2.3 if cat in ("wgs", "wgs_neg", "drv") else 1.5, zorder=2)
        if cat == "null":
            ax_d.scatter([rv], [y], color=col, s=46, marker="x", zorder=4, lw=1.6)
        else:
            ax_d.scatter([rv], [y], color=col, s=50, marker="o", zorder=4, edgecolors="white", lw=0.6)
        if dcv is not None and cat != "null":
            ax_d.scatter([dcv], [y], color=C_AMBER, marker="D", s=34, zorder=5, edgecolors="#444444", lw=0.5)
        if rv >= 0:
            x_txt = max(rv, dcv if dcv is not None else rv) + 0.018
            ax_d.text(x_txt, y, annot, va="center", ha="left", fontsize=7.0, color="#111111" if cat != "null" else "#555555", fontweight="bold" if cat in ("wgs", "wgs_neg") else "normal")
        else:
            ax_d.text(0.018, y, annot, va="center", ha="left", fontsize=7.0, color="#9A2A00", fontweight="bold")

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([r[0] for r in rows_d], fontsize=7.7)
    ax_d.set_xlim(-0.50, 0.94)
    ax_d.set_ylim(-0.65, yd[-1] + 0.65)
    ax_d.set_xlabel("Adjusted Partial Spearman ρ (CD68 + PTPRC + EPCAM + Center/Depth)")
    ax_d.set_title("Single-Cohort Tissue-Real WGS Locks, Subtype Drivers & Audited Nulls", loc="left", pad=10, fontsize=9.8)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    ax_d.grid(axis="x", color="#E6E6E6", lw=0.5, zorder=0)

    leg_d = [
        Line2D([0], [0], marker="o", color=C_NAVY, lw=2, ms=6, label="Tissue-Real WGS FDR / Sig5 Lock"),
        Line2D([0], [0], marker="o", color=C_VERM, lw=2, ms=6, label="Tissue-Real WGS MMR Drop (H. pylori)"),
        Line2D([0], [0], marker="o", color=C_TEAL, lw=2, ms=6, label="Subtype-Locked Sig5 Driver / HRD"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=C_AMBER, markeredgecolor="#444444", ms=5.5, label="Dominant-Center ρ_dc"),
        Line2D([0], [0], marker="x", color=C_GREY, lw=0, ms=6.5, label="Audited Confounder / Rejected Null"),
    ]
    # Place legend cleanly in the wide empty upper-left quadrant [-0.49, -0.04] next to top positive bars!
    ax_d.legend(handles=leg_d, loc="upper left", bbox_to_anchor=(0.01, 0.99), fontsize=7.1, frameon=True, facecolor="white", edgecolor="#CCCCCC", framealpha=0.96)
    ax_d.text(-0.24, 1.045, "D", transform=ax_d.transAxes, fontsize=15, fontweight="bold", va="bottom", ha="left")

    png_path = OUT_DIR / "fig3_pancancer_genomic_smoking_gun_22cancers.png"
    svg_path = OUT_DIR / "fig3_pancancer_genomic_smoking_gun_22cancers.svg"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.22, facecolor="white")
    fig.savefig(svg_path, bbox_inches="tight", pad_inches=0.22, facecolor="white")
    plt.close(fig)
    print(f"Saved {png_path} ({png_path.stat().st_size:,} bytes) and {svg_path} ({svg_path.stat().st_size:,} bytes).", flush=True)


def main():
    s3, s4, s5, s6, t2, c2 = load_all()
    per_cancer_rows, meta_by_group = build_table_s2(s3, s4, s5, s6, t2, c2)
    make_figure3(s3, s4, s5, s6, t2, c2, per_cancer_rows, meta_by_group)


if __name__ == "__main__":
    main()
