# Pan-Cancer 4-Lock Metastatic Persister Atlas (Public Domain `CC0-1.0`)

[![DOI](https://img.shields.io/badge/Zenodo%20v3.0%20DOI-10.5281%2Fzenodo.24778046-blue)](https://doi.org/10.5281/zenodo.24778046)
[![Concept DOI](https://img.shields.io/badge/All%20Versions-10.5281%2Fzenodo.24730453-blue)](https://doi.org/10.5281/zenodo.24730453)
[![License: CC0-1.0](https://img.shields.io/badge/License-CC0%201.0%20Public%20Domain-lightgrey.svg)](LICENSE)
[![Zero Cosine](https://img.shields.io/badge/Cosine%20Similarity-0%20Violations%20Verified-brightgreen)](manuscript/PUBLICATION_AUDIT_CERTIFICATE.md)

> **Public Domain (`CC0-1.0`):** Use any mass-spec transition, target pair, drug panel, table, or script here freely — no permission, license fee, or credit needed. The only goal is getting these falsifiable predictions tested in real wet labs to help make metastatic cancer treatable.

**Permanent Zenodo Preprint v3.0 (23-page PDF w/ Figs. 1–7 + 7-page 12-Objection Hostile Reviewer FAQ + full 42-file ZIP):** https://doi.org/10.5281/zenodo.24778046 (All-versions Concept DOI: https://doi.org/10.5281/zenodo.24730453)

---

## 60-Second Plain-English Summary

Across **16 human cancer types** (direct LC-MS/MS), **22 TCGA cohorts (`N = 9,058–10,734` patients)**, **72 paired human primary-to-metastasis tumors**, **210 strict single human circulating tumor cells (CTCs)**, **4,686 PRISM drugs × 556 cell lines**, and **8 public GEO perturbation cohorts**, we found a conserved **4-Lock Metastatic Cancer Stem Cell (CSC) Axis** linked to **cell-wall-less (L-form / coccoid) intracellular bacterial persisters**:

1. **Two concrete MS2 blind spots hid the lipid signature:**
   - **Sodiated `VLCFA-CE` charge inversion:** Standard lipidomics searches for `m/z 369.3516` miss ~91% of sodiated very-long-chain cholesteryl esters (`CE 22:5`, `22:4`, `24:1`, `24:4`) because `[M+Na]+` loses neutral cholestadiene **`-368.3443 Da`** and keeps charge on the fatty acyl chain. Tracking `[M+Na]+` separates tumors from normal tissue with `AUC = 0.992–0.999` (e.g., `CE 22:5 / CE 18:2` up `90.8×`, `34/34` lung LCNEC; `100%` tumor-exclusive Panel-6 in `84`-pair HCC liver).
   - **Unannotated `1-deoxyceramides` (`m/z 266.284`):** Bacterial/tumor **`L-Serine` depletion** (`L-Ala / L-Ser` surge) forces `SPTLC2` onto `L-Alanine`, generating odd-chain `1-deoxyceramides` (`DeoxyCer(m18:1/23:0)` `215×`, `AUC = 0.992`; 3D GBM organoids `AUC = 1.000`) coupled to the peroxisomal `2-OH-FA(24:0) → FA(23:0)` ladder (`ρ = +0.868, p = 3.1e-11`).
2. **Intracellular bacterial markers appear *without* bacterial cell walls:**
   - Solid tumors spike `N-formylmethionine` (`fMet`, `2.4–3.9×`), `4-HPLA`, `ILA`, `L-Ala/L-Ser`, and polyamines (`Putrescine`/`N-AcPut`) — the exact chemical signature produced by pure bacterial biofilms/persisters (`ST001671`, `ST002978`, `ST004898`, `ST003973`) — while **peptidoglycan (`0/12` cohorts) and LPS (`0/14` cohorts) are absent**, even though the same LC-MS pipelines cleanly detect PG/LPS in `5/9` pure bacterial cultures.
   - Live cell-wall-less *Mycoplasma hominis* (`GSE278319`) and *C. difficile* `TcdB` (`GSE209699`) causally reproduce all 4 locks in pure human cells (Lock 1: proliferation; Lock 2: collapse of 9 DNA-repair genes including `ATM`/`BRCA1`/`BRCA2`, matching pure-epithelial `ELOVL1` in TCGA `N = 9,058` at `ATM Z = -24.28`; Lock 3: `VLCFA-CE`/`1-deoxyCer`/anti-death shields `MCL1`/`GPX4`; Lock 4: EMT/CSC survival in paired human metastases and single CTCs).
3. **Actionable vulnerabilities (and built-in negative controls):**
   - **Real wet-lab PRISM (`4,686 × 556`) + 8 GEO cohorts:** Top selective killers of `Sig5` (`SOAT1 + ELOVL1 + IL4I1 + FPR1 - PHGDH`, which predicts patient death across 5 major cancers `HR = 1.62–3.85`) are **lipophilic statins (`Pitavastatin` `#1/4,686`, `q = 2.43e-6`)**, **polyamine blockers (`1,12-Besm` `#8`)**, **intracellular 50S/30S antibiotics (`Tetracycline`, `Rifampin`, `Clindamycin`, `Azithromycin`, `Linezolid`)**, **CSC ionophores (`Salinomycin`)**, and **`3-MST` inhibition (`HMPSNE`)** — whereas **all 5 cell-wall-targeting antibiotics (`Vancomycin`, `Amoxicillin`, `Ceftriaxone`, `Aztreonam`, `Cefuroxime`) are 100% null (`q = 0.20–0.94`)**.
   - **In-domain `CellGemma` (`HepG2`) CRISPR screen on real human `AURORA` distant metastases:** Independently confirms **`ELOVL1`** (`#2/16`, `MCL1 -0.59`, `SCD -0.28`, `TP53 +0.05`) and **`FA2H`** (`#3/16`, `MCL1 -0.30`, `SCD -0.24`, `GPX4 -0.10`), and discovers emergent **`SOAT1 + ABCD1` double-knockout synthetic lethality** (`#1` synergy `+0.0326`, collapsing both `MCL1 -0.50` and `GPX4 -0.09` when neither single knockout does).

![Unified 4-Lock Intracellular Persister Model](figures/fig6_unified_4lock_coccoid_persister_model.png)

---

## v2 Update: Universal 7-Therapy Persister Convergence, Spatial Bleed Bounds, & `973`-Patient Immunotherapy Audit

Three independent follow-up audits (`0` cosine violations, full confounder & permutation controls) tested the boundaries of this hypothesis across `2,000+` real human clinical & single-cell profiles ([`v2_oncology_shockwave/`](v2_oncology_shockwave/)):

1. **Universal Drug-Tolerant Persister (`DTP`) Convergence Across `13` Independent Human Studies (`25` Contrasts, All `7` Therapy Classes — [Report](v2_oncology_shockwave/AGENT2_UNIVERSAL_DTP_REPORT.md)):**
   - EGFR-i, BRAF/MEK-i, KRAS(G12C)-i, HER2-i (Hangauer *Nature* 2017), Chemo/Diapause (Rehman *Cell* 2021), Endocrine Dormancy, and GBM DTPs converge onto a shared transcriptional program (`12/13` positive LOSO): **`13/13` (`100%`) `MSH2` DOWN (`Z = -10.94, q = 7.5e-26`)**, `PARP1`/`BRCA1`/`BRCA2`/`CHEK2`/`MLH1` DOWN, `CDKN1A (p21)` quiescence UP, **`TLR2` (*Mycoplasma* sensor) + `IL4I1`/`CYP1A1`-AhR UP**, while **`TLR4` (Gram-neg LPS sensor) is DOWN in `12/12` (`100%`) studies (`p = 0.0005`)** — and **live *M. hominis* exposure (`GSE278319`) shows significant concordance with the 13-study DTP consensus (`ρ = +0.297, p = 0.0091`)**.
   - **Two-Phase Lipid Switch (Consistent With Hangauer *Nature* 2017):** Acute DTPs downregulate de novo lipogenesis (`FADS1 -8.28`, `SCD -6.37`, `HMGCR -4.02`) while upregulating exogenous import (`CD36 +4.03`, `ACSL4 +4.03`, `ABCD1 +2.60`) against flat basal `GPX4` (`Z = +0.04`); chronic 12-week adapted PDAC cells (`ST003760`) then markedly accumulate **`CE 26:1` (`17.6×`)** and **`CE 24:1` (`12.0×`, `AUC = 1.00`)**.
   - **Wet-Lab Drug Reversal:** **`Azithromycin` (`ρ = -0.329, p = 0.027`)**, **`Clindamycin` (`ρ = -0.306, p = 0.038`)**, and **`Salinomycin` (restoring `BRCA1/BRCA2/MSH2/MLH1` by `+1.52 log2FC`)** inversely correlate with **`10/13`** DTP studies, while **`5-FU` chemo aligns in the same direction as the DTP state (`ρ = +0.410, p = 0.0067`)**.
2. **Single-Cell Perturbation Concordance, `100 µm` Spatial Paracrine Halo, & Adversarial-LP Bleed Bounds ([Report](v2_oncology_shockwave/AGENT3_SPATIAL_HIT_AND_HIDE_REPORT.md)):**
   - Inside macrophage-free clonal human cancer cells (`HT-29`, `HCT-116`, `3D CRC spheroids`, `GeoMx PanCK+` protein), *F. nucleatum* exposure reproducibly induces `CDKN1A (p21)` quiescence (`Ki-67 -1.91, p = 3.0e-5`), **`0 UP / 6–7 DOWN` HR/MMR DNA-repair suppression** (`BRCA1/BRCA2/MSH2/PARP1/XRCC5`), and epithelial-intrinsic `MCL1`/`SLC7A11`/`GPX4` (`7/7` OSCC patients, opposite to macrophages)/`ELOVL1`/`FA2H`/`ABCD1`/`SERPINE1` shifts.
   - On `CRC_16` Visium (`3,106` spots), `CXCL8` increases **`5.1×`** at Ring 0 (`p = 5.7e-25`) and `SERPINE1`/`EMT` forms a **`100 µm` Ring-1 paracrine invasion halo (`p = 8.7e-15`)**. Deep inside the tumor core (`> 1,010 µm` from any edge), *Fusobacterium* reaches **`107×` above calibrated SpotClean bleed** (adversarial LP lower bound **`eps_min = 3,383`** vs. physical maximum `1.0` under the fitted kernel), penetrates **`7.64×` deeper than *Bacteroides***, and passes exact 2D torus-shift co-localization (`ρ = +0.628, p_torus = 0.0010`).
3. **`973`-Patient Real Human Immunotherapy vs. Targeted-Therapy Audit ([Report](v2_oncology_shockwave/AGENT1_ICI_ESCAPE_REPORT.md)):**
   - Across `8` real human anti-PD-1/PD-L1 clinical cohorts (`N = 777–800`, `491` deaths: `IMvigor210`, `CheckMate-025`, `Liu`, `Gide`, `Riaz` `43` pairs, `Hugo`, `Jung`, `Cho`), **`TumorLipid5` does NOT cause pan-cancer ICI resistance** (`AUC_NR = 0.457`; `LipidLock_Up8` is slightly protective `adj OS HR = 0.893, p = 0.020`; paired on-treatment escape = `0/9` genes).
   - **Critical Randomized Control Pivot (`CheckMate-025`):** In the **Everolimus (mTOR inhibitor) targeted-therapy arm (`n = 130`)**, **`TumorLipid5` is significantly lethal (`immune-adj OS HR = 1.29, p = 0.0171`, `1,000×` permutation `p = 0.015`; Top-25% `HR = 1.60, p = 0.033`)** — showing this persister state drives failure under **chemo & targeted therapy**, whereas **anti-PD-1/PD-L1 largely neutralizes it**.
   - **UV Melanoma (`TCGA-SKCM`, `n = 443`) & `22`-Cancer Audit:** Pure-tumor `ELOVL1 → DDR9` collapse is universal across **`22/22` cancers** (`20/22 p < 0.05`; UV-High melanoma `SBS7 ≥ 0.50`: `ρ = -0.372, p = 5.0e-13`; `IMvigor210` DESeq2 `p = 4.5e-4`).

---

## v3.0 Update: Same-Biopsy 4-Layer HCC & CRC Crucible, Scale-Invariant Paper-1 Ω Survival & Multi-Lab HeLa Sterility Audit

An adversarially audited `6`-wave same-biopsy crucible (`42` additional zero-cosine scripts, `0/42` cosine violations, `6/6` audit waves independently recomputed; [`v3_same_biopsy_crucible/`](v3_same_biopsy_crucible/)) tested directly whether tumor lipids detect and identify active intracellular infections inside the **exact same biopsy**:

1. **Lethal Tumor-Intrinsic Progenitor–Peroxisomal Attractor (`ST005107` ↔ `GSE242315/339353` HCC, `n = 84` pairs):**
   - The `20/84` `VLCFA-CE+` (`panel6 ≥ 3`) HCC subset shows median OS **`20.5 vs. 78.0 months`** (`p = 9.34 × 10⁻⁵`, multivariable Cox **`HR = 4.31, p = 6.93 × 10⁻³`**; microbe-controlled `HR = 4.02–4.94`).
   - Driven by tumor-intrinsic **`SPTSSB` (`AUC = 0.923, q = 0.0004`), `ELOVL4` (`AUC = 0.880, q = 0.0017`), `KRT19`, `EPCAM`, `FAR2`, `SOAT1`, `IL4I1`** (`0/103` adjacent-normal field effect; `HBV`/cirrhosis/steatosis/`SPP1`/`PLIN2` foam-TAM NULL; survives enzyme-stripped `KRT19 + EPCAM` non-circularity `dR² = 0.194 / 0.181`), with relative `BRCA1` deficit per unit `MKI67` (`partial rho = -0.371 / -0.424`) and sterile `cGAS/STING/IL4I1` alarm (`R² = 0.800`).
2. **Calibration-Free 3-Lipid Scale-Invariant Cross-Ratio Moment Invariant (`Paper-1 Ω = 4·AA·BB / AB²`) Predicts Human Survival:**
   - On `100%`-observed `PC 16:0|18:2` (`scale_err = 4.44 × 10⁻¹⁵`), `Ω` jumps **`+4.9×`** (`TP–NT p = 1.41 × 10⁻¹¹`, `p6 ≥ 3 AUC = 0.849`) and independently predicts HCC overall survival (**uni `HR = 2.40, p = 1.37 × 10⁻⁵, C = 0.732`; multi `HR = 2.06, p = 1.88 × 10⁻³, C = 0.768`**).
3. **Honest Assay-Boundary Falsifications:**
   - Across `4.92M` raw unfiltered ENA reads (`76/76` matched HCC libraries on flowcell `HKTT7DSXY` + NCBI `core_nt` BLAST, live HBV `p = 2.49 × 10⁻¹¹` & non-poly-A HCV `p = 1.30 × 10⁻⁴` sensitivity), active `≥ 47.1 RPM` viral/Mollicute/bacterial RNA infection is **refuted** (`0/76` Mollicutes/protozoa/non-HBV-HCV viruses; bacteria numerically lower `22.3 vs. 41.2 RPM`, all kitome); same-biopsy CRC (`Zenodo:7326674`, `80` pairs) yields `0/2,915` partial FDR `< 0.10`.
   - **`0/134` obligate microbial lipids** exist in standard mammalian Lipotype panels (`ST005107`), and strict Leave-One-Study-Out 4-kingdom classification across `13` host-lipidome studies (`N = 294`) collapses to chance (`bAcc = 0.224` vs. leaked 5-fold `AUC = 1.000`).
4. **Cell-Line Sterility Blind Spot & Coccoid/L-Form Pharmacology:**
   - **`4/11` random `"WT/Control HeLa"` labs (`50%` of Total-RNA labs)** on ENA carried `100%`-BLAST-verified covert *Mesomycoplasma hyorhinis* or *Mycoplasmopsis pulmonis* (up to **`5.84%` of cellular RNA = `125×` `HPV-18`**), while pure *M. mycoides* (`ST003251`) packs `39–45%` CEs and surges `CE 24:1` `400×` under stress.
   - Integrates **Sadeghloo *Virulence* 2025** & **Gladyshev 2020** (`amoxicillin`/`fluoroquinolones` trigger ROS → `AapA1/IsoA1` + `AmiA`/`GM-dipeptide` `NOD1`/`IL-8`-silent PG remodeling + `spoT`/`ppGpp` stable-RNA shutdown, matching `ciprofloxacin` `+0.202` PRISM LFC, whereas `doxycycline`/`rifampicin` do not) + **Liang *Int J Cancer* 2025** (Gram-positive cocci `TLR2↑/TLR4↓` & membrane `Lysyl-PG`/`anteiso-C15/C17` L-form markers) + Errington L-form blockers (`manidipine`/`flunarizine` `2×` control CCBs in PRISM).
5. **The Unseparated "Unkilled Phase-2 vs. Phase-3 Autopilot" & Zero-Proteomics Russell-Body Gap:**
   - Primary PubMed audit shows **`API2::MALT1` (`t(11;18)`) alone fails to induce lymphoma masses in transgenic mice** without antigenic stimulation (`Sagaert 2006, PMID: 17145608`), `23.1%` of human `t(11;18)+` MALT lymphomas still reach CR on antibiotics (`PMID: 36695064`), germ-free `TCRβ−/− p53−/−` mice get `0/10` colon adenocarcinomas vs. `7/10` conventionalized (`PMID: 11289103`), and **`0` PubMed LMD-proteomics/MS studies** exist on human tissue Russell bodies despite EM/IHC documenting Ig-negative internal cores (`Hsu 1982, PMID: 6275697`; `Gasparoni 2005, PMID: 16038378`).
6. **v3.1 Pan-Organ Metastasis & `CTC` Raw-FASTQ Crucible (`12.8M` Reads, `216` Human Libraries, `6` NCBI `core_nt` BLAST Runs; [`v3_1_metastasis_ctc_crucible/`](v3_1_metastasis_ctc_crucible/PAN_ORGAN_METASTASIS_CTC_CRUCIBLE.md)):**
   - **Three-Continent Distant Metastasis Proof:** Removing the poly-A blindfold (**Japan Ribo-Depleted `PRJDB16094`**) caught `98.7%–100.0%`-BLAST-verified obligate human oral anaerobes in **`2/3` distant CRC liver metastases at `70K` reads** (**`Fusobacterium animalis` `Fna C2`**, `F. polymorphum`, `Prevotella melaninogenica`, `Porphyromonas oral taxon 275`, `Actinomyces dentalis`, `Streptococcus agalactiae`, `S. aureus`), confirmed in **USA `Bullman 2017` Total-RNA** (`Porphyromonas gingivicanis` `100%/101bp`, `25–100×` primary→met biomass drop), **Korea `GSE50760` `4×`-deep liver met** (**`Peptostreptococcus anaerobius` `98.0%/101bp`** + `2× E. coli` in `AMC_5`), and beyond the portal vein (`F. animalis` in Lung-to-Brain Met `LUNBRM40-B` `100%/99bp` & Melanoma Blood `CTCs` `Pt2212` `99.3%/137bp`).
   - **`0 / 216` Clinical *Mycoplasma* Boundary & 3 Proven Technical Traps:** *Mycoplasma* is strictly a lab cell-culture plague (`4/11` WT HeLa labs vs. `0/216` clinical tumors/mets after BLAST); meanwhile **Poly-A** (`0/18` shallow liver mets), **`10 pg` single-cell SMART-seq2** (`1`-cell `CTC` vs `1`-cell `WBC` **`AUC = 0.499, p = 1.000`**, `~10,000 RPM` water kitome), and **FFPE blocks** (`20–28%` bacterial/mold RNA vs. `0–48 RPM` in fresh-frozen brain mets `PRJNA1152884`) explain why prior cancer-microbiome papers contradict each other.

![Same-Biopsy 4-Layer HCC Crucible, Paper-1 Omega Survival & HeLa QC Audit](figures/fig7_same_biopsy_crucible_and_hela_qc.png)

---

## Start Here (Pick Your Role)

| If you are a… | Open this first | Time needed |
|---|---|---|
| **Wet-lab cancer biologist** | [**`WET_LAB_QUICKSTART.md`**](WET_LAB_QUICKSTART.md) & [`wet_lab_protocols/therapeutic_and_crispr_panel.csv`](wet_lab_protocols/therapeutic_and_crispr_panel.csv) | 3 minutes |
| **Mass-spec / lipidomics chemist** | [`wet_lab_protocols/targeted_ms2_inclusion_list.csv`](wet_lab_protocols/targeted_ms2_inclusion_list.csv) & [Table S1](tables/table_s1_16cancer_and_bacterial_massspec.md) | 2 minutes |
| **Clinical / computational researcher** | [`wet_lab_protocols/sig5_patient_scoring_formula.py`](wet_lab_protocols/sig5_patient_scoring_formula.py) (stdlib-only CLI) | 1 minute |
| **Skeptical referee / auditor** | [`manuscript/HOSTILE_REVIEWER_FAQ_AND_LIMITATIONS.md`](manuscript/HOSTILE_REVIEWER_FAQ_AND_LIMITATIONS.md) & [Audit Certificate](manuscript/PUBLICATION_AUDIT_CERTIFICATE.md) | 5 minutes |

### Score Your Own Patient RNA-seq Cohort in 5 Seconds (Zero Dependencies)
```bash
python wet_lab_protocols/sig5_patient_scoring_formula.py --self-test
python wet_lab_protocols/sig5_patient_scoring_formula.py --input your_log2_tpm.csv --output sig5_4lock_scores.csv
```

---

## Radical Transparency: What Passed vs. What Failed

We publish our negative controls and failed models alongside our positive findings:

- **What passed:** Zero-cosine NNLS chimeric MS2 recovery (`MTBLS2207` `4×` recall @ 5% FDR over legacy cosine at `3 Da`); `16` cancer types by direct LC-MS; `9` pure bacterial biofilm/persister cohorts with PG/LPS head-to-head controls; `22` TCGA cohorts (`N = 9,058–10,734`) with purity/macrophage/center confounder adjustments; `72` paired human metastases + `210` strict single CTCs; `PRISM 4,686 × 556` (cell-wall antibiotics `100%` null); `8` real wet-lab GEO perturbation cohorts; and in-domain `CellGemma` `HepG2` single/double-CRISPR synthetic lethality on real `AURORA` metastases.
- **What failed (and is explicitly NOT claimed):**
  1. **Bulk WGS in internal solid organs** (`LUAD`, `LIHC`, `BRCA`, `GBM`, `KIRC`) hits a bulk detection wall (`TU/SN ≈ 0.6–1.0×`), requiring single-cell (`INVADEseq`/`SAHMI`) or direct metabolomic resolution.
  2. **External CRC cohort `MTBLS8090`** showed denominator-driven `ILA/IndS` without raw `ILA` elevation (unlike paired colon cohort `MTBLS13729`, which cleanly replicated `ILA` and `ILA/PAGln`).
  3. **`CellGemma` sterile 24h `Tahoe` drug decoder FAILED both our blind GEO RNA-seq check (`ρ = -0.16 to +0.07, all p ≥ 0.34`) and our cell-wall antibiotic negative control** (`Amoxicillin`/`Aztreonam`/`Vancomycin` outscored active classes, `MWU p = 0.91–1.00`) because sterile 24h 2D cell lines lack intracellular bacteria. All small-molecule claims are therefore anchored strictly in **real wet-lab PRISM + GEO RNA-seq**, never `Tahoe` virtual drug scores.
  4. **Rule-2 Self-Corrections (v2):**
     - **`ST003051` Erratum:** Our earlier v1 note citing `443× CE(24:1)` in 7-day fulvestrant breast cells was driven by `7` Plasma QC samples mislabeled `"Hormone treatment:No"` in study metadata; comparing true `T47D` fulvestrant vs. vehicle shows acute 7d DTPs *deplete* CEs (`0.21–0.58×`), while chronic 12-week adapted PDAC cells (`ST003760`) markedly accumulate `CE 26:1 (17.6×)` and `CE 24:1 (12.0×)`.
     - **`SOAT1` Tissue Compartment:** Single-cell `INVADEseq` shows `SOAT1` is down in acute bacteria-invaded OSCC epithelial cells (`-0.09***`) and tracks myeloid/stromal composition in bulk biopsies, whereas `MCL1`, `SLC7A11`, `GPX4` (`7/7` patients), `ELOVL1`, `FA2H`, `ABCD1`, and `SERPINE1` are true epithelial-intrinsic targets.
     - **Pan-ICI Resistance Falsified:** Across `8` real anti-PD-1/PD-L1 cohorts (`N = 800`), `TumorLipid5` does *not* drive ICI failure (`adj OS HR = 0.923`, `0/9` paired escape genes) — instead, it selectively associates with worse survival on **targeted/cytotoxic therapy** (`CheckMate-025 Everolimus adj HR = 1.29, p = 0.017`, `1,000×` perm `p = 0.015`).
  5. **Rule-2 Self-Corrections & Assay Boundaries (v3.0):**
     - **Same-Biopsy Active Infection Refuted Above `47.1 RPM` in HCC & CRC:** Across `4.92M` raw ENA reads (`76/76` matched `ST005107`/`GSE242315` HCC libraries on flowcell `HKTT7DSXY` + NCBI `core_nt` BLAST, live HBV `p = 2.49 × 10⁻¹¹` & non-poly-A HCV `p = 1.30 × 10⁻⁴` positive controls), active `≥ 47.1 RPM` Mollicutes/protozoa/non-HBV-HCV viruses scored `0/76` and bacteria were numerically lower (`22.3 vs. 41.2 RPM`, all kitome); same-biopsy CRC (`Zenodo:7326674`, `80` pairs) gave `0/2,915` partial FDR `< 0.10`. The lethal `VLCFA-CE+` HCC state is driven by a **tumor-intrinsic `SPTSSB`/`ELOVL4`/`KRT19`/`EPCAM` progenitor–peroxisomal attractor** (multivariable OS `HR = 4.31, p = 6.93 × 10⁻³`), while ultra-low-biomass `< 15 RPM` DNA-only / dormant non-poly-A coccoids remain open scope.
     - **Standard Mammalian Lipid Panels Cannot Classify Pathogen Kingdom (`0/134` Obligate Microbial Lipids Measured):** Strict Leave-One-Study-Out 4-kingdom classification across `13` host-lipidome studies (`N = 294`) collapses to chance (`bAcc = 0.224` vs. leaked 5-fold `AUC = 1.000`).
     - **Two Upstream Artifacts Caught & Disqualified:** (a) `ST005107` odd-chain CEs proved to be a total-CE mass/LOD artifact (`AUC = 0.561, p = 0.502` CE-matched); (b) upstream CRC dataset `KRCA_metabolomics_data_anon.xlsx` exhibited inverted sample labels and was disqualified from inference.

---

## Repository Contents

- [`WET_LAB_QUICKSTART.md`](WET_LAB_QUICKSTART.md) — 1-page falsification checklist (LC-MS re-mining, 3D organoid drug checkmate, CRISPR synthetic lethality, and metastatic seeding assay controls).
- [`v3_1_metastasis_ctc_crucible/`](v3_1_metastasis_ctc_crucible/) — Sanitized v3.1 `12.8M`-read, `6`-cohort (`216` human libraries, `6` official NCBI `core_nt` BLAST RIDs) Pan-Organ Metastasis & `CTC` Raw-FASTQ Crucible (`PAN_ORGAN_METASTASIS_CTC_CRUCIBLE.md`), quantifying the 3-continent obligate-anaerobe hits, the `0/216` clinical *Mycoplasma* boundary, and the 3 technical traps (Poly-A, `10 pg` scRNA-seq kitome, FFPE).
- [`v3_same_biopsy_crucible/`](v3_same_biopsy_crucible/) — Sanitized v3.0 same-biopsy 4-layer HCC & CRC crucible synthesis (`SYNTHESIS_REPORT.md`), machine-readable falsification ledger (`falsification_ledger.json`), adversarial audit certificate (`ADVERSARIAL_AUDIT_CERTIFICATE.md`, `0/42` cosine violations, `6/6` waves verified), and meta-protocol audit (`FINAL_META_AUDIT.md`).
- [`v2_oncology_shockwave/`](v2_oncology_shockwave/) — Full v2 audit reports & JSONs (`973`-patient ICI vs. Everolimus audit, `13`-study 7-therapy Universal DTP Convergence, `10,667`-cell & `55 µm` spatial SpotClean bleed-bound audit, and `22`-cancer `SKCM` UV audit).
- [`wet_lab_protocols/`](wet_lab_protocols/) — Copy-paste Orbitrap/Q-TOF MS2 inclusion CSV, drug/CRISPR target panel CSV, and zero-dependency `Sig5`/4-Lock scorer.
- [`manuscript/`](manuscript/) — Full v3.1 manuscript Markdown (Sections 2.1–2.10), 13-point Hostile Reviewer FAQ & Limitations, and Publication Audit Certificate (`0` cosine violations).
- [`figures/`](figures/) — All 7 publication figures (`300 DPI` PNG + `Fig. 7` vector `.svg`; full compiled PDFs & archival bundle on Zenodo [`10.5281/zenodo.24730453`](https://doi.org/10.5281/zenodo.24730453)).
- [`tables/`](tables/) — Supplementary Tables S1–S4 (`1,027` machine-readable CSV rows + formatted Markdown).
- [`scripts/`](scripts/) — Zero-cosine figure/table generators, package verifier, and clamping-free `CellGemma` Stage-1 CRISPR audit script.
