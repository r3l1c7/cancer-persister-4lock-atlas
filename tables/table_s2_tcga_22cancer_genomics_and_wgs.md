# Supplementary Table S2: Pan-Cancer TCGA Genomics (`22` Studies, `N = 9,058`), Survival & Tissue-Real Salzberg/Ge 2024 WGS Bacteria Cross-Join

> **Statistical Guardrails:** All genomic correlations are exact rank-based OLS partial Spearman correlations (`CD68 + PTPRC + EPCAM + TSS center` in pan-cancer mRNA; `+ log1p(tot_aln) + sequencing_center` + within-dominant-center $\rho_{\text{dc}}$ in WGS) with exact Benjamini–Hochberg FDR ($q_{\text{BH}}$). Somatic mutation enrichment uses exact two-sided Fisher's exact tests on exact cBioPortal `{study}_sequenced` denominators. Machine-readable companion CSV: `table_s2_tcga_22cancer_genomics_and_wgs.csv`.

## S2A. Pan-Cancer 22-Study Per-Cohort Summary (`Sig5` Adjusted Locks, CSC/EMT & Survival)

| Cancer | `N` (`Seq`) | `CSC/EMT` $\rho$ | OS Top25% HR ($p$) | PFI HR ($p$) | `WINTER_HYP` ADJ $\rho$ ($q$) | `TMB` ADJ $\rho$ ($q$) | `ANEUPLOIDY` ADJ $\rho$ | `APOBEC3A` ADJ $\rho$ ($q$) | `ATM` ADJ $\rho$ | `APC` ADJ $\rho$ | `PMS2` ADJ $\rho$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **LGG** | 514 (514) | +0.663 | 2.77 (3.62e-09) | 2.34 (4.79e-09) | +0.234 (1.97e-06) | +0.198 (8.57e-05) | +0.332 | +0.158 (0.0023) | -0.047 | -0.183 | +0.073 |
| **LIHC** | 366 (361) | +0.557 | 1.68 (0.0055) | 1.02 (0.9073) | +0.408 (2.34e-13) | +0.123 (0.0615) | +0.233 | +0.111 (0.0839) | -0.033 | -0.110 | +0.049 |
| **KIRC** | 510 (400) | +0.167 | 1.63 (0.0025) | 1.73 (0.0010) | +0.263 (5.84e-08) | +0.026 (0.7520) | +0.031 | +0.109 (0.0412) | -0.255 | -0.210 | -0.054 |
| **LUSC** | 484 (481) | +0.534 | 1.62 (0.0016) | 1.40 (0.0768) | +0.127 (0.0246) | -0.022 (0.7686) | -0.101 | +0.020 (0.7560) | -0.173 | -0.141 | -0.158 |
| **THCA** | 497 (487) | +0.412 | 1.57 (0.3734) | 1.40 (0.2604) | +0.106 (0.0612) | +0.090 (0.1267) | +0.029 | +0.207 (5.10e-05) | +0.055 | +0.143 | -0.201 |
| **GBM** | 155 (154) | +0.513 | 1.36 (0.1327) | 1.56 (0.0253) | +0.454 (2.57e-07) | +0.035 (0.7965) | +0.148 | -0.022 (0.8565) | -0.124 | -0.211 | -0.045 |
| **COADREAD** | 592 (532) | +0.620 | 1.31 (0.1888) | 1.02 (0.9171) | +0.100 (0.1515) | -0.035 (0.6079) | +0.029 | +0.224 (2.09e-06) | -0.124 | -0.124 | -0.038 |
| **CESC** | 294 (288) | +0.304 | 1.14 (0.6323) | 0.79 (0.4309) | +0.201 (0.0041) | +0.012 (0.9409) | +0.010 | -0.128 (0.0781) | -0.085 | -0.131 | -0.072 |
| **OV** | 300 (291) | +0.380 | 1.13 (0.4956) | 1.16 (0.3689) | -0.018 (0.8651) | -0.064 (0.4425) | -0.101 | +0.076 (0.3269) | -0.155 | -0.120 | -0.121 |
| **HNSC** | 515 (507) | +0.524 | 1.12 (0.4638) | 1.07 (0.6916) | +0.229 (2.97e-06) | +0.089 (0.1233) | +0.095 | +0.110 (0.0405) | -0.078 | -0.098 | -0.152 |
| **ESCA** | 181 (181) | +0.563 | 1.07 (0.7938) | 0.78 (0.3487) | — | +0.171 (0.0697) | -0.005 | +0.098 (0.3269) | -0.142 | -0.082 | -0.115 |
| **STAD** | 412 (409) | +0.346 | 1.04 (0.8437) | 1.05 (0.7977) | — | +0.151 (0.0115) | -0.099 | +0.230 (4.13e-05) | -0.349 | -0.159 | -0.106 |
| **BLCA** | 407 (406) | +0.562 | 1.03 (0.8557) | 1.12 (0.4957) | -0.022 (0.7860) | +0.046 (0.5357) | +0.060 | +0.212 (0.0002) | -0.176 | -0.051 | -0.221 |
| **SARC** | 253 (253) | +0.514 | 1.03 (0.8993) | 1.11 (0.5959) | — | +0.160 (0.0442) | +0.121 | +0.035 (0.6881) | -0.071 | -0.018 | -0.026 |
| **KIRP** | 283 (276) | +0.410 | 1.01 (0.9834) | 0.57 (0.1148) | +0.231 (0.0010) | +0.039 (0.6904) | -0.175 | +0.066 (0.4124) | -0.112 | -0.130 | -0.014 |
| **UCEC** | 527 (515) | +0.152 | 0.99 (0.9757) | 0.92 (0.7050) | +0.101 (0.3414) | +0.004 (0.9650) | -0.062 | +0.231 (3.44e-06) | -0.078 | +0.052 | -0.167 |
| **BRCA** | 1082 (1064) | +0.419 | 0.88 (0.5370) | 0.90 (0.6100) | +0.210 (1.73e-10) | +0.082 (0.0296) | +0.033 | +0.215 (2.10e-10) | -0.127 | -0.123 | -0.102 |
| **LUAD** | 510 (510) | +0.411 | 0.81 (0.2280) | 0.94 (0.6792) | +0.177 (0.0006) | +0.065 (0.2881) | +0.068 | +0.153 (0.0035) | -0.239 | -0.168 | -0.110 |
| **PRAD** | 493 (493) | +0.372 | 0.67 (0.6083) | 1.15 (0.5528) | +0.131 (0.0601) | -0.046 (0.4782) | +0.016 | +0.193 (0.0002) | -0.010 | +0.113 | -0.239 |
| **KICH** | 65 (65) | +0.635 | 0.41 (0.3833) | 0.29 (0.2055) | — | +0.125 (0.5095) | +0.127 | +0.088 (0.6216) | -0.271 | -0.344 | -0.218 |
| **PAAD** | 177 (172) | — | — | — | +0.220 (0.0177) | -0.029 (0.8251) | -0.110 | +0.279 (0.0016) | -0.119 | -0.135 | -0.133 |
| **SKCM** | 441 (437) | — | — | — | +0.201 (0.0002) | +0.146 (0.0115) | -0.058 | +0.307 (1.03e-08) | -0.095 | -0.066 | -0.286 |

## S2B. Pan-Cancer Stouffer Meta-Analysis & 5-Gene Component Decomposition (`22` TCGA Studies, `CD68+PTPRC+EPCAM+TSS` Adjusted)

| Outcome | Cohorts (`N`) | Dir (`ADJ`) | `Sig5` `ADJ` $Z$ ($q_{\text{BH}}$) | `SOAT1` $Z$ | **`ELOVL1` $Z$** *(Epithelial)* | `-PHGDH` $Z$ | `IL4I1` $Z$ | `FPR1` $Z$ | `Sig3_Epi` $Z$ ($q_{\text{BH}}$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **BUFFA_HYPOXIA_SCORE** | 18 (7,402) | 18+ / 0- | **+15.24** (7.61e-52) | +2.29 | **+19.26** | -12.83 | +20.24 | +11.74 | +4.55 (1.40e-05) |
| **WINTER_HYPOXIA_SCORE** | 18 (7,402) | 16+ / 2- | **+15.66** (2.20e-54) | +1.89 | **+14.89** | -3.73 | +15.96 | +13.56 | +6.62 (2.87e-10) |
| **APOBEC3A** | 22 (9,058) | 20+ / 2- | **+14.61** (4.16e-47) | -1.06 | **+8.49** | -1.74 | +19.52 | +10.73 | +3.45 (0.0011) |
| **CCNE1** | 22 (9,058) | 18+ / 4- | **+8.07** (3.72e-15) | +3.72 | **+11.60** | -12.63 | +17.02 | +1.62 | +1.11 (0.3220) |
| **APOBEC3B** | 22 (9,058) | 17+ / 5- | **+5.65** (6.59e-08) | +5.09 | **+7.48** | -10.42 | +13.70 | +0.14 | +0.69 (0.5588) |
| **TMB_NONSYNONYMOUS** | 22 (8,796) | 17+ / 5- | **+5.60** (4.21e-08) | +4.69 | **+3.13** | +1.26 | +6.16 | -1.68 | +5.16 (1.00e-06) |
| **ANEUPLOIDY_SCORE** | 22 (8,751) | 14+ / 8- | **+2.83** (0.0074) | +6.22 | **+0.70** | -4.87 | +6.93 | -0.96 | +1.29 (0.2263) |
| **ATM (mRNA)** | 22 (9,058) | 1+ / 21- | **-11.43** (3.29e-29) | +14.58 | **-24.28** | +8.03 | -18.27 | -9.37 | -1.40 (0.2141) |
| **PMS2** | 22 (9,058) | 2+ / 20- | **-10.50** (7.15e-25) | -2.82 | **-7.60** | -1.88 | +1.42 | -12.32 | -7.26 (1.35e-12) |
| **APC (mRNA)** | 22 (9,058) | 3+ / 19- | **-8.48** (1.38e-16) | +19.22 | **-16.29** | +10.32 | -32.39 | -8.16 | +6.97 (1.02e-11) |
| **TP53 (mRNA)** | 22 (9,058) | 10+ / 12- | **-3.76** (0.0005) | -4.40 | **-7.89** | -1.18 | +9.25 | -2.96 | -7.69 (6.00e-14) |
| **MSH2** | 22 (9,058) | 6+ / 16- | **-3.43** (0.0014) | +20.79 | **-10.01** | -9.44 | -7.03 | -6.52 | +0.59 (0.6108) |
| **BRCA2 (mRNA)** | 22 (9,058) | 9+ / 13- | **-3.40** (0.0014) | +23.22 | **-16.32** | -1.94 | -5.96 | -6.90 | +1.58 (0.1654) |
| **BRCA1 (mRNA)** | 22 (9,058) | 7+ / 15- | **-3.17** (0.0030) | +18.97 | **-12.57** | -5.55 | -3.47 | -7.16 | +0.46 (0.6892) |
| **CHEK2** | 22 (9,058) | 8+ / 14- | **-2.43** (0.0222) | -1.04 | **-4.64** | -13.27 | +17.13 | +2.02 | -10.41 (1.36e-24) |
| **MLH1** | 22 (9,058) | 5+ / 17- | **-2.20** (0.0375) | +9.33 | **-3.46** | -2.51 | -11.51 | +2.50 | +1.71 (0.1328) |

## S2C. Direct Tissue-Real WGS Bacteria (`TU/BN >= 3.0×`) Mucosal Meta-Analysis & Single-Cohort Locks (`Salzberg/Ge 2024`)

| Scope / Cohort | Tissue-Real Taxon (`TU/BN`) | Host Genomic / Mutagenic Target | `N` (Dir) | `ADJ` Effect ($Z$ or $\rho$) | `ADJ` $p$ | `ADJ` $q_{\text{BH}}$ | Dominant-Center (`DC_Z` or $\rho_{\text{dc}}$) |
|---|---|---|---:|---:|---:|---:|---:|
| Mucosal Meta (4c) | **Porphyromonas** (`>=3×`) | **APOBEC3A** | 377 (4+/0-) | $Z=+4.66$ | 3.14e-06 | **0.0003** | $Z_{dc}=+2.75$ |
| Mucosal Meta (3c) | **Prevotella** (`>=3×`) | **CCNE1** | 275 (3+/0-) | $Z=+4.00$ | 6.23e-05 | **0.0033** | $Z_{dc}=+2.95$ |
| Mucosal Meta (4c) | **Streptococcus** (`>=3×`) | **APOBEC3A** | 390 (3+/1-) | $Z=+3.67$ | 0.0002 | **0.0084** | $Z_{dc}=+3.06$ |
| Mucosal Meta (3c) | **Prevotella** (`>=3×`) | **FANCD2** | 275 (3+/0-) | $Z=+3.59$ | 0.0003 | **0.0088** | $Z_{dc}=+3.42$ |
| Mucosal Meta (3c) | **Prevotella** (`>=3×`) | **APOBEC3A** | 275 (3+/0-) | $Z=+3.38$ | 0.0007 | **0.0155** | $Z_{dc}=+1.91$ |
| Mucosal Meta (4c) | **Porphyromonas** (`>=3×`) | **CCNE1** | 377 (3+/1-) | $Z=+3.12$ | 0.0018 | **0.0314** | $Z_{dc}=+2.76$ |
| Mucosal Meta (4c) | **Streptococcus** (`>=3×`) | **SLC7A11** | 390 (3+/1-) | $Z=+3.00$ | 0.0027 | **0.0395** | $Z_{dc}=+2.70$ |
| Mucosal Meta (4c) | **Streptococcus** (`>=3×`) | **FANCD2** | 390 (4+/0-) | $Z=+2.97$ | 0.0030 | **0.0395** | $Z_{dc}=+2.31$ |
| Mucosal Meta (4c) | **Streptococcus** (`>=3×`) | **GPX4** | 390 (0+/4-) | $Z=-2.92$ | 0.0035 | **0.0406** | $Z_{dc}=-2.73$ |
| Mucosal Meta (3c) | **Prevotella** (`>=3×`) | **BLM** | 275 (3+/0-) | $Z=+2.86$ | 0.0042 | **0.0446** | $Z_{dc}=+2.13$ |
| Mucosal Meta (3c) | **Fusobacterium** (`>=3×`) | **WINTER_HYPOXIA_SCORE** | 211 (3+/0-) | $Z=+2.93$ | 0.0034 | **0.0955** | $Z_{dc}=+2.91$ |
| Mucosal Meta (3c) | **Mycoplasma** (`>=3×`) | **TMB_NONSYNONYMOUS** | 222 (0+/3-) | $Z=-2.62$ | 0.0087 | **0.1222** | $Z_{dc}=-2.71$ |
| Mucosal Meta (6c) | **Fusobacterium** (`>=3×`) | **TMB_NONSYNONYMOUS** | 451 (5+/1-) | $Z=+2.30$ | 0.0216 | **0.1880** | $Z_{dc}=+2.04$ |
| Mucosal Meta (3c) | **Fusobacterium** (`>=3×`) | **FBXW7** | 179 (3+/0-) | $Z=+2.17$ | 0.0302 | **0.3023** | $Z_{dc}=+2.50$ |
| TCGA-STAD | **Streptococcus** (`12.6×`) | APOBEC3A | 113 | $\rho=+0.423$ | 5.07e-06 | 0.0009 | $\rho_{dc}=+0.363$ |
| TCGA-STAD | **Helicobacter pylori** (`22.3×`) | PMS2 | 113 | $\rho=-0.296$ | 0.0019 | 0.0582 | $\rho_{dc}=-0.402$ |
| TCGA-HNSC_HPVneg | **Fusobacterium pseudoperiodonticum** (`169.9×`) | APOBEC3A | 109 | $\rho=+0.362$ | 0.0002 | 0.0210 | $\rho_{dc}=+0.403$ |
| TCGA-HNSC_HPVneg | **Campylobacter** (`12.1×`) | APOBEC3A | 109 | $\rho=+0.349$ | 0.0003 | 0.0210 | $\rho_{dc}=+0.361$ |
| TCGA-HNSC_HPVneg | **Fusobacterium** (`158.7×`) | APOBEC3A | 109 | $\rho=+0.345$ | 0.0003 | 0.0210 | $\rho_{dc}=+0.303$ |
| TCGA-HNSC_HPVneg | **Fusobacterium nucleatum** (`251.4×`) | APOBEC3A | 109 | $\rho=+0.333$ | 0.0005 | 0.0228 | $\rho_{dc}=+0.302$ |
| TCGA-HNSC_HPVneg | **Porphyromonas** (`75.4×`) | APOBEC3A | 109 | $\rho=+0.326$ | 0.0007 | 0.0257 | $\rho_{dc}=+0.252$ |
| TCGA-HNSC_HPVneg | **Porphyromonas** (`75.4×`) | SLC7A11 | 109 | $\rho=+0.359$ | 0.0002 | 0.0210 | $\rho_{dc}=+0.415$ |
| TCGA-HNSC_HPVneg | **Fusobacterium pseudoperiodonticum** (`169.9×`) | WINTER_HYPOXIA_SCORE | 109 | $\rho=+0.262$ | 0.0071 | 0.3779 | $\rho_{dc}=+0.174$ |
| TCGA-COAD | **Fusobacterium** (`2624.2×`) | TMB_NONSYNONYMOUS | 84 | $\rho=+0.244$ | 0.0300 | 0.9698 | $\rho_{dc}=+0.290$ |
| TCGA-COAD_MSS | **Clostridium_Guild** (`8.3×`) | TMB_NONSYNONYMOUS | 64 | $\rho=+0.279$ | 0.0325 | 0.9364 | $\rho_{dc}=+0.268$ |
| TCGA-COAD_MSS | **Alistipes** (`795.9×`) | SBS18_ROS | 62 | $\rho=+0.364$ | 0.0054 | 0.4913 | $\rho_{dc}=+0.122$ |
| TCGA-COAD_MSS | **Clostridioides difficile** (`255.7×`) | SBS18_ROS | 62 | $\rho=+0.291$ | 0.0282 | 0.5188 | $\rho_{dc}=+0.314$ |
| TCGA-COAD | **Fusobacterium vincentii** (`2050.1×`) | SBS18_ROS | 82 | $\rho=+0.282$ | 0.0131 | 0.6883 | $\rho_{dc}=+0.223$ |
| TCGA-COAD_MSS | **Porphyromonas** (`956.1×`) | SBS2_APOBEC | 62 | $\rho=+0.305$ | 0.0209 | 0.5188 | $\rho_{dc}=+0.366$ |
| TCGA-COAD_MSS | **Clostridium_Guild** (`8.3×`) | SBS2_APOBEC | 62 | $\rho=+0.292$ | 0.0277 | 0.5188 | $\rho_{dc}=+0.413$ |
| TCGA-COAD (`task2`) | **Clostridioides difficile** (`290.7×`) | Sig5 (raw-count CD68+PTPRC+EPCAM adj) | 102 (62+) | $\rho=+0.272$ | 0.0056 | — | $\rho_{dc}=+0.229$ |

## S2D. Subtype-Locked Drivers, Audited Confounders Rejected & Honest Pan-Cancer Nulls

| Audit Category | Cohort / Taxon | Target | `N` | Adjusted Statistic | $p$ / $q_{\text{BH}}$ | Audit Verdict |
|---|---|---|---:|---:|---:|---|
| Subtype-Locked Driver | LIHC | `TP53` mut (`37.0%` vs `22.8%`, `OR=1.99`) | 361 | $\rho=+0.198$ | $p=0.0002$, $q=0.0145$ | **PASS** (Sig3_Epi $+0.110, p=0.040$) |
| Subtype-Locked Driver | LGG (`IDH1`-mut only) | `ANEUPLOIDY_SCORE` / `TMB` | 392 | $\rho=+0.219$ / `+0.141` | $p=1.87e-05$ | **PASS** (Sig3_Epi $+0.252, p=8.3\times 10^{-7}$) |
| Subtype-Locked Driver | STAD_MSS / UCEC_MSS | `ARID1A` mut (`Sig3_Epi`) | 331 / 348 | $\rho_{S3}=+0.114$ / `+0.148` | $p=0.0427$ / `0.0069` | **PASS** (persists in MSS-only) |
| Subtype-Locked SBS | BRCA | `COSMIC SBS3_HRD` | 973 | $\rho=+0.112$ | $p=0.0006$ (+TMB `1.1e-3`) | **PASS** (HRD breast cancer lock) |
| **HPV Confounder Caught** | HNSC_ALL vs HNSC_HPVneg | `TP53` mut | 507 → 415 | $\rho=+0.267 \rightarrow +0.041$ | $p=2.03\times 10^{-9} \rightarrow 0.415$ | **REJECTED** (HPV-status confounding) |
| **Center Artifact Caught** | TCGA-LUAD (`BCM` vs `Harvard_GCC_02`) | `LOW_BN` Fuso/Myco × `KRAS` | 97 vs 76 | `KRAS 4.1%` (`0` Fuso+) vs `38.2%` (`100%` Myco+) | `dc = 0.000` | **REJECTED** (sequencing-center artifact) |
| **Honest Pan-Cancer Nulls** | 21–22 TCGA Studies | `FGA`, `MSI_MANTIS`, `RB1`, `SBS18_ROS` | 8,217–8,956 | $Z=-0.85, -1.01, -0.04, -1.02$ | $q = 0.36\text{--}0.97$ | **NULL** (reported transparently; COSMIC v2 lacks `SBS88`) |
