# v5 Primary Untransformed 3D Genome, Breakage Specificity & Single-Cell INVADEseq Audit

> **Public Domain (`CC0-1.0`):** All scripts and audited JSON outputs supporting the new Sections 2.5, 2.6, Tables 2–3, and Figure 2 (`figB2_primary_bcell_3d_breakage_and_invadeseq_limits.png`) of **Companion Paper 2** ([PDF](../standalone_papers/Paper2_Tumor_Microbiome_Detection_Limits.pdf)).

## Public Primary Datasets & Accessions

| Modality | Public Accession(s) | Description |
|---|---|---|
| **Primary Human Intact Hi-C (GRCh38, Zero EBV)** | `ENCSR569OBN` (`ENCFF883XXW`), `ENCSR847RHU` (`ENCFF076LWH`), `ENCSR693PXD` (`ENCFF836NBM`), `ENCSR978JTT` (`ENCFF452JLC`) | Normal primary human stomach, uninfected healthy resting primary B cells (22yo donor), same-donor 24 h sterile `0.5 µM CpG ODN`-activated primary B cells, and EBV+ GM12878 LCL control |
| **Donor-Matched Resting B vs. EBV-LCL Hi-C (hg19, cis)** | `GSE128952` (`GSM6886325`, `GSM6886326`) | Wang *et al.* (*Nat. Commun.* 2023) cis-compartment & TAD boundary verification for `BIRC3` and `MALT1` |
| **Native Primary Human Sorted B-Cell RNA-seq** | `GSE107011` | Monaco *et al.* (*Cell Rep.* 2019) sorted naive, non-switched memory / marginal-zone (`B_NSM`), and switched memory B cells (*n* = 4 donors) |
| ***H. pylori* END-seq, Gastric RNA-seq & Human OK-seq** | `GSE245644`, `GSE162056`, `GSE193547` (`GSM5814025`) | Sibony-Benyamini *et al.* (*Genome Med.* 2025) human AGS and mouse v-Abl pro-B END-seq, Kontizas *et al.* (2020) AGS RNA-seq, and Liu *et al.* (*NAR* 2023) HeLa S3 OK-seq |
| **Human OSCC Single-Cell INVADEseq & MOI Spike-Ins** | `PRJNA811533` (`OSCC_11`, `OSCC_12`, `OSCC_13_T`, `OSCC_14_T`, `HCT116 MOI = 0/100/500`) | Galeano Niño *et al.* (*Nature* 2022), re-quantified at full depth (690M+ reads via `kallisto`/`bustools`, 100% 10x v2 barcode match) |

## Directory Contents

### Audited JSON Results (`results/`)
- `test1_uninfected_rbl_vs_ebv_hic_results.json` — ENCODE primary Stomach / Resting B / Same-Donor CpG B / EBV+ GM12878 intact Hi-C exact ICE/KR + official SCALE + Wang 2023 cis A/B compartment decomposition.
- `fixed_negctrl_and_100kb.json` — Canonical-order negative controls (`BCR–ABL1` `chr9×22`, `EWSR1–FLI1` `chr11×22`) and `100 kb` (`300 kb` box) contact density check.
- `step8_three_reviewer_audits_results.json` — Native `GSE107011` RNA-seq $\to$ RNA-seq `BIRC3–MALT1` (`99.43%` all / `99.79%` matched), 9-fusion specificity panel, and `OK-seq` initiation/termination zone (`2.34×`, $p = 5.51 \times 10^{-20}$) + head-on/co-directional audit.
- `step6_cracks1_2_3_4a_results.json`, `partA_two_regime_human_results.json`, `partB_zeroshot_human_to_mouse_vabl_results.json` — Blind `chr11–22` two-regime *H. pylori* breakage benchmark, closed-form crowding law ($\mathcal{C}(g) = \log_2(\mathrm{CPM}+1) - \log_2(L_{\mathrm{kb}})$), zero-shot human-to-mouse `Birc3 ↔ Cdh1` double dissociation, and median-centered STI-571 G1-arrest erasure.
- `invadeseq_step8_ambient_and_chao1_audit.json` — Cross-lineage ambient 16S soup (`T/NK` internal floor vs. $\ge 5$ UMI epithelial/neutrophil/myeloid enrichment) across `OSCC_11–14` plus `HCT116 MOI = 0/100/500` Chao1 dropout vs. sterile false-alarm benchmark.
- `invadeseq_step7_oscc11_12_pemt_controlled.json` — `OSCC_11 + OSCC_12` strict singlet malignant epithelial partial OLS (`N = 751`) before vs. after `pEMT_core` (`LAMB3+LAMA3+TGFB1`) control and 1:1 4D exact Euclidean matching (`n = 90` pairs).
- `invadeseq_step5_ultrastrict_audit.json` — Four-patient ultra-strict singlet epithelial audit (`N = 999`, doublet purging, `0.094%` partial $R^2$).

### Reproducible Scripts (`scripts/`)
- `step6_test1_uninfected_rbl_vs_ebv_hic.py` & `step6b_fix_negctrl_and_100kb.py` — Direct S3 HTTP-Range intact Hi-C streaming, exact Sinkhorn–Knopp ICE/KR balancing, and ENCODE SCALE extraction.
- `step8_three_reviewer_audits.py` — Native `GSE107011` RNA-seq 9-fusion specificity panel and `OK-seq` replication-fork directionality audit.
- `step7_oscc11_12_above_soup_pemt_control.py` — Above-soup (`≥ 5` UMI) `OSCC_11 + OSCC_12` singlet epithelial `pEMT_core`-controlled regression and 4D exact Euclidean matching (no cosine similarity).
- `make_figB2.py`, `build_paperB_pdf.py`, `verify_paperB_package.py` — Deterministic 300-DPI Figure 2 generator (reading directly from `../results/`), ReportLab PDF compiler, and programmatic verification audit.
