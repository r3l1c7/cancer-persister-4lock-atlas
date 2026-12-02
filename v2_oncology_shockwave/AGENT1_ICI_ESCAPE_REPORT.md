# BREAKTHROUGH A — REAL HUMAN IMMUNOTHERAPY (ANTI-PD-1 / ANTI-PD-L1 / ANTI-CTLA-4) ESCAPE & FAILURE AUDIT

**Audit Date:** 2026-12-02  
**Scope:** 8 independent public human ICI clinical RNA-seq cohorts (`N = 843` pre-treatment ICI patients; `6` OS cohorts `N = 800`, `491` deaths; `777` RECIST/DCB-evaluable patients; `59` paired Pre- vs. On-treatment biopsies) **plus** 1 randomized non-ICI targeted-therapy comparator arm (`Braun 2020` CheckMate-025 Everolimus mTORi, `n = 130`), totaling **`N = 973` unique patients (`1,032` tumor transcriptomes)**.  
**Guardrails Enforced:** Zero cosine similarity anywhere (exact Mann-Whitney U / AUROC, exact Spearman & OLS-residual partial Spearman, exact log-rank & multivariable Cox PH, 1,000× random 5-gene negative control permutations per cohort, full Rule 2 bug/censoring/gene-ID/normalization auditing).  
**Primary Artifacts:** [agent1_ici_escape_results.json](agent1_ici_escape_results.json), [ici_loaders.py](ici_loaders.py), [step4_master_ici_audit.py](step4_master_ici_audit.py), [step5_deep_forensic_audit.py](step5_deep_forensic_audit.py), [step5b_elovl1_ddr9_norm_audit.py](step5b_elovl1_ddr9_norm_audit.py).

---

## 1. Executive Verdict (Brutally Honest Summary)

> **PRIMARY HYPOTHESIS FALSIFIED FOR HUMAN IMMUNOTHERAPY (ICI) ESCAPE.**  
> Across **8 independent real human anti-PD-1 / anti-PD-L1 / anti-CTLA-4 clinical trials (`N = 843` ICI patients)** and **2 paired Pre- vs. On-treatment biopsy cohorts (`n = 59` pairs)**, neither **`TumorLipid5`** (`ELOVL1 + SOAT1 + FA2H + GPX4 + MCL1`), **`LipidLock`**, **`Sig5`**, nor any individual lipid-lock gene (`ELOVL1`, `GPX4`, `SOAT1`, `FA2H`, `ABCD1`, `SPTLC2`, `SCD`, `MCL1`) drives pan-cancer immunotherapy resistance or on-treatment immune escape.

### What FAILED (Honest Falsifications)
1. **Pre-Treatment ICI Resistance (`NR vs R`, 8 ICI cohorts, `N = 777` evaluable):**
   - `TumorLipid5`: Fixed-effects Meta `AUC_NR = 0.457` (`p = 0.0645`; RE `0.463`) — slightly **LOWER** in Non-Responders (opposite to resistance!). **7 of 8** ICI cohorts were null or reversed.
   - `LipidLock`: Meta `AUC_NR = 0.458` (`p = 0.0693`). `LipidLock_Up8`: Meta `AUC_NR = 0.448` (`p = 0.0263`, significantly higher in **Responders**).
   - `Sig5` (immune-coupled): Meta `AUC_NR = 0.418` (`p = 2.68e-4`; RE `0.397`) — strongly predicts **RESPONSE**, not resistance, because `IL4I1 + FPR1 + SOAT1` track macrophage/T-cell inflammation (`rho(CD68) = +0.59 to +0.77`).
   - **Cherry-Picking Warning:** ONLY the tiny `Hugo 2016` cohort (`GSE78220, n = 26`) showed strong resistance (`TumorLipid5 AUC_NR = 0.786, p = 0.0146`, 1,000× perm `p_emp = 0.004`). It **completely failed to replicate** in the three larger melanoma anti-PD-1 cohorts (`Liu 2019 n = 121`, `Gide 2019 n = 73`, `Riaz 2017 n = 51`), all of which trended in the *opposite* direction (`AUC_NR = 0.379–0.456`).
2. **Overall Survival Under ICI (6 ICI OS cohorts, `N = 800`, `491` deaths):**
   - `TumorLipid5`: Univariate Meta OS `HR = 0.914` (`p = 0.0444`, `I² = 37%`); Immune-Adjusted (`+ CD8A + CD274 + PTPRC + CD68`) Meta OS `HR = 0.923` (`p = 0.0904`, `I² = 0%`); `CD8A`-High Immune-Hot Meta OS `HR = 0.945` (`p = 0.375`).
   - `LipidLock_Up8`: Univariate Meta OS `HR = 0.897` (`p = 0.0166`, `I² = 4%`); Immune-Adjusted Meta OS **`HR = 0.893` (`p = 0.0202`, `I² = 0%`)** — significantly **protective** under ICI.
   - Individual `ELOVL1`: Meta OS `HR = 1.001` (`p = 0.984`), Immune-Adjusted `HR = 0.986` (`p = 0.768`) — **exact null**.
   - Individual `GPX4`: Meta OS `HR = 0.949` (`p = 0.238`), Immune-Adjusted `HR = 0.944` (`p = 0.219`); in Melanoma-only meta-analysis `GPX4` was **significantly protective** (`OS HR = 0.809, p = 0.0156`, driven by `Liu 2019 adjHR = 0.67, p = 0.0028`).
3. **Paired On-Treatment Escape (`Riaz 2017 GSE91061 n = 43` pairs & `Gide 2019 n = 16` pairs):**
   - **Complete null in BOTH paired cohorts** (across all 3 normalizations in Riaz: `rld`, `log2FPKM`, `log2CPM`): Non-Responders (`PD`) do **NOT** selectively upregulate `TumorLipid5` (`Riaz rld Delta PD vs CR/PR AUC = 0.389, p = 0.368`; `fpkm = 0.488, p = 0.939`; `cpm = 0.512, p = 0.939`; `Gide = 0.556, p = 0.797`) or any of the 9 individual lipid genes (`all p > 0.15`), even though positive-control `CD8A` robustly surged on-treatment in Responders (`Riaz dR = +0.744, p = 0.0391`; `Gide dR = +0.727, p = 0.0039`).

### What PASSED or Revealed Crucial Real Biology (4 Key Findings)
1. **TARGETED-THERAPY (mTORi) vs. ICI DISSOCIATION IN CHECKMATE-025 (`Braun 2020`, Randomized ccRCC Trial):**
   - In the **Everolimus (mTOR inhibitor, non-ICI) comparator arm (`n = 130`)**, **`TumorLipid5` IS SIGNIFICANTLY LETHAL AND BEATS 1,000× RANDOM 5-GENE PERMUTATIONS**: Univariate OS `HR = 1.24 (p = 0.0279, p_emp = 0.023)`, **Immune-Adjusted OS `HR = 1.29 (p = 0.0171, p_emp = 0.015)`**, Median-split log-rank `p = 0.013`, Top-25% `HR = 1.60 (p = 0.033)`.
   - In the **Nivolumab (anti-PD-1) arm (`n = 181`)** of the exact same ccRCC trial, `TumorLipid5` continuous adjusted OS is attenuated to null (`adjHR = 1.08, p = 0.458, p_emp = 0.328`), though top-quartile/lineage-specific risk persists in ccRCC (`TumorLipid5` top-25% `HR = 1.48, p = 0.0489`; `ELOVL1` top-25% `HR = 1.67, p = 0.0098`; `ABCD1 adjHR = 1.24, p = 0.0318`; pathologist-`Infiltrated` ccRCC median-split `TumorLipid5 HR = 1.93, LR p = 0.0458` & `GPX4 HR = 1.93, LR p = 0.0474`). The formal `TumorLipid5 × Arm` interaction is null (`adj inter HR = 0.92, p = 0.518`).
   - **Takeaway:** In ccRCC, the lipid-persister state tracks **intrinsic mTORi / targeted-therapy resistance**, NOT anti-PD-1-specific escape; across bladder and melanoma ICI trials, checkpoint blockade neutralizes or reverses its baseline TCGA hazard!
2. **RULE 2 DISCOVERY #1 — `TumorLipid5` IS STILL MYELOID/LEUKOCYTE-CONTAMINATED IN BULK TUMORS:**
   - Despite omitting `IL4I1` and `FPR1`, **`SOAT1`** tracks macrophages (`rho(CD68) = +0.370 to +0.685`) and **`MCL1`** tracks leukocytes (`rho(PTPRC) = +0.212 to +0.613`), causing `TumorLipid5` to correlate negatively with tumor purity (`rho = -0.287` in Liu 2019) and positively with `CD68` (`+0.37 to +0.73`).
   - **Crucially**, stripping out `SOAT1` and `MCL1` to a pure 2-gene **`ELOVL1 + GPX4`** pair **STILL** fails to predict ICI escape (`IMvigor210 adjOS = 0.92 p = 0.17`, `Liu adjOS = 0.77 p = 0.048 [protective]`, `Riaz adjOS = 1.09 p = 0.68`, `Gide adjOS = 1.05 p = 0.87`, `Braun Nivo adjOS = 1.12 p = 0.25`). Thus the null ICI result is **NOT** merely a myeloid-contamination artifact.
3. **RULE 2 DISCOVERY #2 — `ELOVL1 → DDR9` COLLAPSE REPLICATES UNDER COMPOSITION-ROBUST (DESEQ2 / UPPER-QUARTILE) NORMALIZATION, BUT IS MASKED BY CPM/TPM:**
   - On the **exact same raw counts**, total-sum normalization (`log2(CPM+1)` / `log2(TPM+1)`) introduces strong positive sample-median covariance (`r = +0.21 to +0.70`) that completely erases `ELOVL1 → DDR9` (`IMvigor210 CPM adj_rho = +0.027`; `Riaz CPM adj_rho = +0.126`).
   - Under **composition-robust normalization** (DESeq2 median-of-ratios or TCGA-style Upper-Quartile), `ELOVL1 → DDR9` negative coupling **reappears cleanly**:
     - `IMvigor210 Upper-Quartile (n = 348)`: `raw_rho = -0.194 (p = 2.7e-4)`, **`adj_rho = -0.131 (p = 0.014, 8/9 DDR genes negative)`**, `adj+sample_med = -0.154 (p = 0.0041)`.
     - `IMvigor210 DESeq2 (n = 348)`: `raw_rho = -0.163 (p = 0.0022)`, `adj_rho = -0.105 (p = 0.052, 6/9 neg)`, **`adj+sample_med = -0.188 (p = 4.5e-4)`**.
     - `Riaz 2017 DESeq2/rld/UQ (n = 51)`: `raw_rho = -0.279 to -0.313 (p = 0.025–0.047)`, `adj_rho = -0.179 to -0.204 (8/9 DDR genes negative)`.
     - `Braun 2020 Nivo (UQ/ComBat, n = 181)`: `adj_rho = -0.134 (p = 0.075, 8/9 DDR genes negative)`.
     - `Liu 2019 DESeq2 (n = 121)`: flips from `+0.215` (TPM) to `-0.056 (6/9 DDR genes negative)`.
   - Importantly, verifying `IMvigor210` under `DESeq2` and `UQ` confirms that **`TumorLipid5`'s ICI survival/response conclusion is 100% normalization-invariant** (`AUC_NR = 0.448`, `adjOS HR = 0.905–0.908`).
4. **ON-TREATMENT `DDR9` DROP IN RIAZ 2017 RESPONDERS:**
   - Across all 3 Riaz normalizations, Responders (`CR/PR`) significantly dropped `DDR9` on-treatment (`Wilcoxon p = 0.0391`), giving `DDR9 Delta NR vs R AUC = 0.741–0.747 (p = 0.025–0.029)` — likely reflecting rapid tumor-cell eradication and T-cell replacement (`CD8A +0.744, p = 0.039`) rather than lipid-driven escape (not replicated in Gide EDT `n = 16`, `AUC = 0.365, p = 0.41`).

---

## 2. Rule 2 Data Integrity, Censoring Verification & Positive Controls

Every cohort was audited BEFORE hypothesis testing. Four critical data-integrity traps were caught and fixed:
1. **`Riaz 2017 (GSE91061)` Inverted Censoring Flag:** Official `riazn/bms038_analysis/exome/baseline_analysis.r` uses `Surv(OSWK/52, !OS_SOR)`. Verified empirically: CR has `mean(OS_SOR) = 1.00` (median OS `1,046 d`), PD has `mean(OS_SOR) = 0.26` (median OS `272 d`). Coded `os_event = 1 - OS_SOR`, `pfs_event = 1 - PFS_SOR`. Duplicate On-treatment sample (`Pt109`, 2 replicates) was averaged per patient.
2. **`IMvigor210` & `Braun 2020` Deceptive Censoring Column Names:** Both `censOS` (IMvigor210) and `OS_CNSR`/`PFS_CNSR` (Braun 2020) actually code **`1 = EVENT (DEAD/PROGRESSED)`** (`IMvigor210 CR=4%, PD=86%`; `Braun CRPR=44%, PD=80%, PD PFS_CNSR=100%`). Direct `cds.RData` extraction of IMvigor210 (`31,286 × 348`) matched `348/348` sample IDs against `merck-hc/ImVigor210`.
3. **`Liu 2019` Missing `GPX4` & `FPR1` in GitHub Raw Counts:** `rnaseq_rawcounts.txt` omitted `GPX4` and `FPR1`; we fetched the official *Nature Medicine* published TPM matrix (`MOESM3_TPM.txt`, 20,848 genes × 121 patients), achieving **26/26 (100%) core-gene coverage across all 9 cohort-arms**.
4. **`Hugo 2016 (GSE78220)` Sample Leakage & Duplicate Patient:** Excluded `Pt16.OnTx` (on-treatment biopsy) and averaged baseline duplicates `Pt27A.baseline` / `Pt27B.baseline` (`26` unique pre-treatment patients).

| Cohort-Arm | Cancer / Drug | N (R / NR) | OS N (Ev) | PFS N | Core Genes | Positive Control `rho(CD8A,IFNG)` | Positive Control `CD8A AUC_NR` (`<0.5`=Higher in R) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **IMvigor210** (Mariathasan *Nature* 2018) | Bladder / Atezo (PD-L1) | 348 (68 / 230) | 348 (232) | 0 | 26/26 | `+0.725` | `0.410` (`p = 0.0241`) |
| **Braun 2020 Nivo** (*Nat Med* 2020) | ccRCC / Nivo (PD-1) | 181 (39 / 133) | 181 (123) | 181 | 26/26 | `+0.558` | `0.492` (`p = 0.884`)* |
| **Braun 2020 Evero** (*Nat Med* 2020, **Non-ICI Control**) | ccRCC / Everolimus (mTORi) | 130 (5 / 104) | 130 (108) | 130 | 26/26 | `+0.584` | `0.406` (`p = 0.494`) |
| **Liu 2019** (*Nat Med* 2019) | Melanoma / PD-1 | 121 (47 / 72) | 121 (62) | 121 | 26/26 | `+0.821` | `0.484` (`p = 0.769`) |
| **Gide 2019** (*Cancer Cell* 2019, +16 Paired) | Melanoma / PD-1 ± CTLA-4 | 73 (40 / 33) | 73 (29) | 73 | 26/26 | `+0.867` | `0.196` (`p = 8.8e-6`) |
| **Riaz 2017** (*Cell* 2017, +43 Paired) | Melanoma / Nivo (PD-1) | 51 (10 / 39) | 51 (34) | 51 | 26/26 | `+0.929` | `0.326` (`p = 0.094`) |
| **Hugo 2016** (*Cell* 2016, `GSE78220`) | Melanoma / Pembro (PD-1) | 26 (14 / 12) | 25 (11) | 0 | 26/26 | `+0.791` | `0.488` (`p = 0.939`) |
| **Jung 2019** (*Nat Commun* 2019, `GSE135222`) | NSCLC / PD-1 or PD-L1 | 27 (7 / 20) | 0 (0) | 27 | 26/26 | `+0.757` | `0.264` (`p = 0.072`) |
| **Cho 2020** (*Exp Mol Med* 2020, `GSE126044`) | NSCLC / PD-1 | 16 (5 / 11) | 0 (0) | 0 | 26/26 | `+0.780` | `0.018` (`p = 9.2e-4`) |
| **META-ANALYSIS (ALL 8 ICI COHORTS)** | **Pan-ICI** | **843 (226 / 550)** | **800 (491)** | **453** | **26/26** | **`+0.56–+0.93`** | **`0.311` (`p = 1.04e-20`)** |

*\*Note: Known clinical hallmark of ccRCC (Braun et al. Nat Med 2020): baseline CD8 infiltration does not predict anti-PD-1 response in ccRCC.*

---

## 3. Complete Per-Cohort Audit: `TumorLipid5`, `LipidLock`, `Sig5`, `ELOVL1`, `GPX4`

*Convention: `AUC_NR > 0.50` = higher in Non-Responders (predicts ICI failure); `HR > 1.00` = worse survival (per 1-SD increase). `adjOS` controls for `CD8A + CD274 + PTPRC + CD68`; `fullOS` additionally controls for `MKI67` + `log1p(TMB)` (IMvigor210, Liu, Braun) + `Purity` (Liu, Braun).*

### 3A. `TumorLipid5` (`z(ELOVL1) + z(SOAT1) + z(FA2H) + z(GPX4) + z(MCL1)`) Across All 9 Cohort-Arms

| Cohort-Arm | `AUC_NR` (`p`) | `PD vs CR/PR` AUC | OS Uni `HR` (`p`) | OS Immune-Adj `HR` (`p`) | OS Full-Adj `HR` (`p`) | Med-Split LR `p` | Top-25% `HR` (LR `p`) | `CD8A`-Hot OS `HR` (`p`) | 1,000× Perm `p_emp` (Resp / adjOS) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **IMvigor210** (Bladder Atezo, `n=348`) | `0.427` (`0.069`) | `0.401` | **`0.86` (`0.0179`)** | **`0.88` (`0.0349`)** | `0.88` (`0.088`) | `0.0022` | `0.74` (`0.057`) | **`0.80` (`0.0163`)** | `0.762` / `0.790` |
| **Braun 2020 Nivo** (ccRCC PD-1, `n=181`) | `0.524` (`0.650`) | `0.528` | `1.13` (`0.174`) | `1.08` (`0.458`) | `0.98` (`0.882`) | `0.115` | **`1.48` (`0.0489`)** | `1.16` (`0.215`) | `0.418` / `0.328` |
| **Liu 2019** (Melanoma PD-1, `n=121`) | `0.424` (`0.165`) | `0.419` | `0.82` (`0.096`) | `0.83` (`0.196`) | `0.76` (`0.082`) | `0.256` | `0.61` (`0.127`) | `0.91` (`0.634`) | `0.986` / `0.860` |
| **Gide 2019** (Melanoma PD-1±CTLA4, `n=73`) | `0.379` (`0.077`) | `0.412` | `0.77` (`0.238`) | `0.92` (`0.805`) | `0.92` (`0.832`) | `0.220` | `0.65` (`0.330`) | `1.12` (`0.754`) | `0.918` / `0.882` |
| **Riaz 2017** (Melanoma Nivo, `n=51`) | `0.456` (`0.682`) | `0.448` | `0.91` (`0.561`) | `0.98` (`0.908`) | `0.90` (`0.629`) | `0.708` | `1.11` (`0.796`) | `1.19` (`0.519`) | `0.572` / `0.569` |
| **Hugo 2016** (Melanoma Pembro, `n=26`) | **`0.786` (`0.0146`)** | **`0.786`** | `1.05` (`0.871`) | `1.14` (`0.703`) | `1.28` (`0.489`) | `0.271` | `1.52` (`0.545`) | `1.26` (`0.601`) | **`0.004`** / `0.397` |
| **Jung 2019** (NSCLC PD-1/L1, `n=27`) | `0.357` (`0.288`) | `0.357` | PFS `1.02` (`0.929`) | PFS `1.22` | — | — | — | — | `0.953` / `0.612` |
| **Cho 2020** (NSCLC PD-1, `n=16`) | `0.273` (`0.180`) | `0.273` | — | — | — | — | — | — | `0.964` / — |
| **CONTROL: Braun Everolimus** (mTORi, `n=130`) | `0.627` (`0.354`) | `0.681` | **`1.24` (`0.0279`)** | **`1.29` (`0.0171`)** | `1.23` (`0.167`) | **`0.0130`** | **`1.60` (`0.0331`)** | `1.27` (`0.0688`) | `0.182` / **`0.015`** |

*Subgroup sensitivity checks (TumorLipid5):* `Liu Ipi-Naive (n=74)` `adjOS HR = 0.65 (p = 0.0486)`; `Liu Prior-Ipi (n=47)` `adjOS HR = 1.14 (p = 0.543)`; `Riaz Ipi-Naive (n=25)` `adjOS HR = 1.05 (p = 0.874)`; `Riaz Ipi-Prog (n=26)` `adjOS HR = 1.06 (p = 0.828)`; `Gide PD-1 mono (n=41)` `OS HR = 0.55 (p = 0.0114)`; `Gide PD-1+CTLA-4 (n=32)` `AUC_NR = 0.255 (p = 0.0263)`.

### 3B. Cross-Cohort Inverse-Variance Meta-Analysis (All 8 Independent ICI Cohorts, Excluding Everolimus Control)

| Signature / Gene | Meta `AUC_NR` (FE / RE) | FE `p` (Resp) | Meta OS Uni `HR` (`p`, `I²`) | Meta OS Immune-Adj `HR` (`p`, RE `p`) | Meta `CD8A`-Hot OS `HR` (`p`) | Verdict Under ICI |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`TumorLipid5`** | `0.457` / `0.463` | `0.0645` | `0.914` (`0.0444`, `37%`) | `0.923` (`0.0904`, RE `0.0904`) | `0.945` (`0.375`) | **FAIL (null / slightly protective)** |
| `TumorLipid5 - PHGDH` | `0.446` / `0.444` | `0.0190` | `0.920` (`0.0562`, `51%`) | `0.920` (`0.0865`, RE `0.152`) | `0.924` (`0.214`) | **FAIL (reversed/protective)** |
| **`LipidLock`** | `0.458` / `0.441` | `0.0693` | `0.965` (`0.427`, `38%`) | `0.958` (`0.385`, RE `0.385`) | `0.958` (`0.513`) | **FAIL (null)** |
| `LipidLock_Up8` | `0.448` / `0.449` | `0.0263` | **`0.897` (`0.0166`, `4%`)** | **`0.893` (`0.0202`, RE `0.0202`)** | `0.991` (`0.892`) | **REVERSED (protective)** |
| **`Sig5`** (Immune-coupled) | **`0.418` / `0.397`** | **`2.68e-4`** | `0.956` (`0.324`, `60%`) | `1.006` (`0.923`, RE `0.843`) | `0.982` (`0.781`) | **Tracks Response (myeloid/T-cell)** |
| **`DDR9`** | `0.455` / `0.466` | `0.0524` | `0.923` (`0.0901`, `0%`) | `0.940` (`0.248`, RE `0.475`) | `0.966` (`0.614`) | **Null / mild favorable trend** |
| `ELOVL1` | `0.482` / `0.492` | `0.428` | `1.001` (`0.984`, `13%`) | `0.986` (`0.768`, RE `0.816`) | `1.008` (`0.909`) | **Exact NULL** (`Braun` ccRCC only) |
| `SOAT1` | `0.448` / `0.438` | `0.0244` | `0.964` (`0.425`, `4%`) | `0.991` (`0.861`, RE `0.861`) | `1.041` (`0.539`) | **Null / macrophage-linked R** |
| `FA2H` | `0.468` / `0.473` | `0.170` | `0.949` (`0.272`, `15%`) | `0.919` (`0.0886`, RE `0.291`) | `0.915` (`0.178`) | **Null / mild protective** |
| `ABCD1` | `0.461` / `0.461` | `0.0935` | `0.956` (`0.336`, `57%`) | `0.962` (`0.451`, RE `0.464`) | — | **Null** (`Braun +`, `Liu -`) |
| `SPTLC2` | `0.501` / `0.497` | `0.959` | `0.924` (`0.0939`, `0%`) | `0.910` (`0.0551`, RE `0.0551`) | — | **Null / mild protective** |
| `SCD` | `0.480` / `0.480` | `0.393` | `0.942` (`0.199`, `24%`) | `0.934` (`0.173`, RE `0.340`) | — | **Null** |
| `GPX4` | `0.488` / `0.463` | `0.601` | `0.949` (`0.238`, `41%`) | `0.944` (`0.219`, RE `0.361`) | `0.966` (`0.583`) | **Null** (Melanoma `HR=0.809, p=0.016`) |
| `MCL1` | `0.435` / `0.419` | `0.0054` | `0.921` (`0.0750`, `10%`) | `0.965` (`0.482`, RE `0.482`) | `0.993` (`0.910`) | **Leukocyte-linked R / null adjOS** |
| `PHGDH` | `0.526` / `0.547` | `0.262` | `0.987` (`0.782`, `24%`) | `0.990` (`0.826`, RE `0.821`) | `1.034` (`0.616`) | **Null** (Gide `OS HR=1.68`, Jung PFS `2.01`) |
| *Pos Ctrl: `CD8A`* | **`0.311` / `0.332`** | **`1.04e-20`** | **`0.893` (`0.0134`, `71%`)** | `0.892` (`0.144`) | — | **PASS (Strong Responder)** |
| *Pos Ctrl: `IFNG`* | **`0.357` / `0.346`** | **`7.37e-11`** | `0.935` (`0.186`, `76%`) | `1.022` (`0.758`) | — | **PASS (Strong Responder)** |
| *Pos Ctrl: `CD274`* | **`0.398` / `0.395`** | **`7.11e-6`** | `0.917` (`0.0699`, `53%`) | `1.013` (`0.826`) | — | **PASS (Strong Responder)** |

### 3C. Pathologist-Annotated Inflamed / Infiltrated Tumors & Braun 2020 Randomized Interaction

- **IMvigor210 Pathologist-`inflamed` (`n = 74`):** `TumorLipid5` `AUC_NR = 0.409 (p = 0.259)`, `OS HR = 0.78 (p = 0.082)`; **`LipidLock` `OS HR = 0.73 (p = 0.0442)`, median-split `HR = 0.45 (LR p = 0.0094)`** — protective even inside truly inflamed bladder tumors.
- **Braun 2020 Nivolumab Pathologist-`Infiltrated` ccRCC (`n = 49`):** `TumorLipid5` `AUC_NR = 0.617 (p = 0.213)`, `OS HR = 1.34 (p = 0.0975)`, **median-split `HR = 1.93 (LR p = 0.0458)`**; `ELOVL1` `AUC_NR = 0.658 (p = 0.092)`, `OS HR = 1.39 (p = 0.065)`; `GPX4` **median-split `HR = 1.93 (LR p = 0.0474)`**.
- **Braun 2020 Randomized `Nivolumab (n=181)` vs. `Everolimus (n=130)` Interaction Test:**
  - `TumorLipid5`: Nivo `adjHR = 1.08 (p = 0.458)` vs. Everolimus **`adjHR = 1.29 (p = 0.0171)`**; Interaction `adjHR = 0.92 (p = 0.518)`.
  - `ELOVL1`: Nivo `adjHR = 1.20 (p = 0.0677)` vs. Everolimus `adjHR = 1.17 (p = 0.117)`; Interaction `adjHR = 1.05 (p = 0.721)`.
  - **Interpretation:** Even in ccRCC (the ONLY cancer type showing HR > 1), the hazard is **treatment-agnostic or slightly stronger under mTOR inhibition (Everolimus)** than under anti-PD-1 (Nivolumab).

---

## 4. Paired On-Treatment Escape Audit (`Riaz 2017 n = 43` Pairs & `Gide 2019 n = 16` Pairs)

Within-patient `Delta = On - Pre` (signatures standardized using Pre-treatment mean/SD for zero leakage; individual genes in exact log2 fold-change).

| Marker | Riaz 2017 (`rld`, `n=43`: 18 PD / 15 SD / 9 CRPR) `dPD` (`p`) | Riaz `dR` (`p`) | Riaz `dPD vs dR` AUC (`p`) | Riaz `FPKM` / `CPM` `dPD vs dR` AUC | Gide 2019 (`n=16`: 5 PD / 2 SD / 9 CRPR) `dPD` (`p`) | Gide `dR` (`p`) | Gide `dPD vs dR` AUC (`p`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`TumorLipid5`** | `+0.215` (`0.393`) | `+0.333` (`0.203`) | `0.389` (`0.368`) | `0.488` / `0.512` | `+1.125` (`0.312`) | `-0.116` (`0.820`) | `0.556` (`0.797`) |
| **`LipidLock`** | `-0.089` (`0.417`) | `+0.260` (`0.570`) | `0.407` (`0.456`) | `0.414` / `0.432` | `+0.221` (`0.438`) | `+0.521` (`0.359`) | `0.467` (`0.898`) |
| **`Sig5`** | `+0.099` (`0.671`) | `+0.114` (`0.496`) | `0.488` (`0.939`) | `0.506` / `0.506` | `+2.342` (`0.125`) | `+2.074` (`0.074`) | `0.467` (`0.898`) |
| **`DDR9`** | `-0.091` (`0.609`) | **`-0.337` (`0.0391`)** | `0.735` (`0.0538`) | **`0.772` (`0.025`) / `0.778` (`0.022`)** | `-0.630` (`0.125`) | `-0.087` (`0.910`) | `0.200` (`0.083`) |
| `ELOVL1` | `+0.044` (`0.734`) | `+0.043` (`0.496`) | `0.475` (`0.857`) | `0.568` / `0.568` | `+0.026` (`0.438`) | `+0.078` (`0.426`) | `0.444` (`0.797`) |
| `SOAT1` | `-0.072` (`0.609`) | `-0.087` (`0.820`) | `0.537` (`0.777`) | `0.574` / `0.574` | `-0.125` (`0.625`) | `+0.016` (`1.000`) | `0.356` (`0.438`) |
| `FA2H` | `-0.015` (`0.671`) | `+0.001` (`1.000`) | `0.469` (`0.817`) | `0.469` / `0.481` | `-0.345` (`0.625`) | `-0.651` (`0.652`) | `0.489` (`1.000`) |
| `ABCD1` | `+0.117` (`0.369`) | `-0.185` (`0.734`) | `0.617` (`0.341`) | `0.673` / `0.667` | `+0.204` (`0.438`) | `+0.006` (`0.570`) | `0.533` (`0.898`) |
| `SPTLC2` | `-0.098` (`0.899`) | `+0.015` (`0.734`) | `0.432` (`0.589`) | `0.525` / `0.525` | `+0.057` (`0.625`) | `+0.062` (`0.426`) | `0.511` (`1.000`) |
| `SCD` | `-0.112` (`0.899`) | `-0.027` (`0.734`) | `0.568` (`0.589`) | `0.605` / `0.605` | `-0.217` (`0.063`) | **`-0.213` (`0.0078`)** | `0.556` (`0.797`) |
| `GPX4` | `-0.010` (`0.899`) | `+0.029` (`0.426`) | `0.420` (`0.520`) | `0.481` / `0.481` | `-0.022` (`0.812`) | `-0.062` (`0.734`) | `0.644` (`0.438`) |
| `MCL1` | `+0.031` (`0.468`) | `-0.003` (`0.910`) | `0.537` (`0.777`) | `0.611` / `0.611` | `+0.207` (`0.188`) | `+0.052` (`0.203`) | `0.667` (`0.364`) |
| `PHGDH` | `+0.135` (`0.325`) | `+0.003` (`1.000`) | `0.549` (`0.700`) | `0.605` / `0.580` | `-0.585` (`0.625`) | `-0.391` (`0.301`) | `0.467` (`0.898`) |
| *Pos Ctrl: `CD8A`* | `-0.079` (`0.899`) | **`+0.744` (`0.0391`)** | `0.272` (`0.0605`) | `0.265` / `0.272` | `+1.482` (`0.125`) | **`+0.727` (`0.0039`)** | `0.667` (`0.364`) |
| *Pos Ctrl: `IFNG`* | `+0.457` (`0.181`) | `+0.983` (`0.359`) | `0.463` (`0.777`) | `0.401` / `0.414` | `+1.394` (`0.250`) | **`+1.093` (`0.0039`)** | `0.422` (`0.699`) |

- **All On-Treatment Absolute Biopsies (`Riaz n = 57`):** `TumorLipid5` On-treatment `NR vs R AUC = 0.354 (p = 0.161)`, On-treatment OS `uni HR = 0.69 (p = 0.083)`, `adjHR = 0.78 (p = 0.249)`. 1,000× permutation `p_emp` for paired `Delta PD vs CR/PR`: Riaz `rld p_emp = 0.716`, `fpkm p_emp = 0.739`, `cpm p_emp = 0.697`; Gide `p_emp = 0.508`.

---

## 5. `ELOVL1 → DDR9` Collapse & Normalization Sensitivity Audit

Testing `ELOVL1 → DDR9` (partial Spearman controlling for `CD68 + PTPRC`) uncovered a critical methodological distinction between **total-sum normalizations (`CPM`/`TPM`/`FPKM`)** and **composition-robust normalizations (`DESeq2 median-of-ratios`, `rld`, `Upper-Quartile` as used in TCGA)**:

| Cohort & Normalization | Raw `rho(ELOVL1, DDR9)` (`p`) | Partial `adj_rho` (`\| CD68, PTPRC`) (`p`) | DDR9 Genes Neg (`k/9`) | Partial `adj_rho` (`+ sample_median`) (`p`) |
| :--- | :---: | :---: | :---: | :---: |
| **IMvigor210** (`log2CPM`) | `-0.022` (`0.68`) | `+0.027` (`0.62`) | 2/9 | `+0.024` (`0.66`) |
| **IMvigor210** (`DESeq2 median-ratio`) | **`-0.163` (`0.0022`)** | `-0.105` (`0.052`) | 6/9 | **`-0.188` (`4.5e-4`)** |
| **IMvigor210** (`Upper-Quartile`, TCGA-style) | **`-0.194` (`2.7e-4`)** | **`-0.131` (`0.014`)** | **8/9** | **`-0.154` (`0.0041`)** |
| **Braun 2020 Nivo** (`UQ/ComBat`) | `-0.140` (`0.060`) | `-0.134` (`0.075`) | **8/9** | — |
| **Riaz 2017 Pre** (`log2CPM` / `log2FPKM`) | `+0.007` / `+0.000` | `+0.126` / `+0.116` | 1/9 / 1/9 | `+0.056` |
| **Riaz 2017 Pre** (`DESeq2 rld`) | **`-0.313` (`0.025`)** | `-0.204` (`0.160`) | **8/9** | — |
| **Riaz 2017 Pre** (`DESeq2` / `Upper-Quartile`) | **`-0.293` (`0.037`) / `-0.279` (`0.047`)** | `-0.179` / `-0.189` | **8/9** / **8/9** | `-0.165` / `-0.175` |
| **Liu 2019** (`Official TPM`) | `+0.215` (`0.018`) | `+0.103` (`0.27`) | 2/9 | `+0.014` (`0.88`) |
| **Liu 2019** (`DESeq2 median-ratio`) | `-0.024` (`0.80`) | `-0.056` (`0.55`) | **6/9** | `-0.042` (`0.65`) |

- **Key Takeaway:** The `ELOVL1 → DDR9` negative coupling **IS reproducible in real human ICI biopsies (`IMvigor210`, `Riaz`, `Braun Nivo`, `Liu`) ONLY under composition-robust (DESeq2/UQ) normalization**, because total-sum `CPM`/`TPM` in FFPE/biopsy RNA-seq creates large positive global-median covariance (`r = +0.21 to +0.70`) that swamps moderate negative gene-gene correlations.

---

## 6. Strategic Conclusion & Pivot Recommendation

1. **DO NOT claim `TumorLipid5`, `LipidLock`, or `ELOVL1/GPX4` as a pan-cancer anti-PD-1 / anti-PD-L1 resistance biomarker.** Across 8 independent ICI trials (`N = 843`), the pan-ICI meta-analysis is definitively **null-to-protective** (`AUC_NR = 0.457`, `adjOS HR = 0.923`, paired escape null in both Riaz and Gide). Relying on `Hugo 2016 (n = 26)` alone would be a classic small-sample false positive.
2. **WHAT THIS PROVES BIOLOGICALLY (MAJOR PIVOT INSIGHT):**
   - Checkpoint immunotherapy (anti-PD-1 / anti-PD-L1) **breaks or bypasses** the baseline TCGA survival hazard of the lipid-persister state in bladder cancer (`IMvigor210 OS HR = 0.86–0.88`) and melanoma (`Liu/Gide/Riaz`).
   - By contrast, in the **randomized CheckMate-025 Everolimus (mTOR inhibitor) arm (`n = 130`)**, `TumorLipid5` remained **significantly lethal (`adjOS HR = 1.29, p = 0.0171`, 1,000× perm `p_emp = 0.015`)** — directly pointing our mechanistic focus toward **targeted-therapy / cytotoxic drug-tolerant persister (DTP) survival** (mTORi, MAPKi/BRAFi, EGFRi, ferroptosis/chemotherapy persistence) rather than T-cell checkpoint escape!
