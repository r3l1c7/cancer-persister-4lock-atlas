# 1-Page Wet-Lab Quickstart: 3 Fast Ways to Test (or Falsify) This Axis

> **License: CC0-1.0 Public Domain.** Take any protocol, ion list, or target pair here and run it in your lab — no credit, co-authorship, or permission needed.  
> **Full preprint v4.0, Standalone Papers A & B PDFs & raw audit:** https://doi.org/10.5281/zenodo.24853261 (All versions: https://doi.org/10.5281/zenodo.24730453)

If you only have **1 afternoon** (mass-spec data already on disk) or **2 weeks** (3D organoids/spheroids), these are the **3 cheapest, cleanest falsification experiments**.

---

## Test 1 (Zero Bench Cost, 1 Afternoon): Re-Mine Your Existing Tumor LC-MS `.mzML` Files

Standard lipidomics pipelines systematically miss two of the strongest signals in solid tumors because of two concrete MS2 blind spots. You do **not** need new samples to check this — open any paired tumor vs. adjacent-normal `.mzML` cohort you already own and check our exact transitions in [`wet_lab_protocols/targeted_ms2_inclusion_list.csv`](wet_lab_protocols/targeted_ms2_inclusion_list.csv):

| What to look for | Exact $m/z$ / MS2 signature | Why standard search misses it | Built-in control |
|---|---|---|---|
| **Sodiated `VLCFA-CE` (`CE 22:5`, `22:4`, `24:1`, `24:4`)** | `[M+Na]+` (`721.5894`, `723.6051`, `757.6833`, `751.6364`) → **neutral loss `-368.3443 Da`** (acyl+Na fragment; near-zero `m/z 369.3516`) | Standard sterol filters demand `m/z 369.3516`. In `[M+Na]+`, charge inverts onto the fatty acyl chain, hiding ~91% of sodiated CEs | Normalize to **`CE(18:2)`** (`671.5738`), which stays flat (~1.0–1.1×) |
| **Unannotated `1-Deoxyceramides`** | `[M+H]+` `620.6340` (`m18:1/23:0`), `622.6497` (`m18:0/23:0`), `634.6497` (`m18:1/24:0`) → **fragment `m/z 266.2842`** (`m18:1` deoxy base) + `354.3727` (`C23:0`) | Standard sphingosine filters look for `m/z 264.2686` and GNPS/MS-DIAL have 0 library hits for these odd-chain `1-deoxyCer`s | Compare to canonical **`Cer(d18:1/24:1)`** (`648.6289 → 264.2686`), which stays flat (~0.95×) |
| **Polar bacterial/host triad + Serine drop** | Negative mode: **`fMet`** (`176.0387 → 128.0355 / 98.0249` + `34S` at `178.0346`), **`4-HPLA`** (`181.0506`), **`ILA`** (`204.0666`); Positive HILIC: **`L-Ala / L-Ser`** (`90.055 / 106.050`) + **`Putrescine`** (`89.107`) | Missed in lipid-only extractions | **Cell-wall negative controls:** check **`MurNAc` (`292.1038`)**, **`Kdo` (`237.0616`)**, **`3-OH-C14:0` (`243.1966`)** — should be **absent** in tumors despite positive `fMet`/`VLCFA-CE` |

- **How this gets falsified:** If paired human solid tumors (especially high-grade lung, liver HCC, thyroid, GBM/brain mets, or iCCA) show flat `CE(22:5)/CE(18:2)` and flat `m/z 266.284` `1-deoxyceramides` in properly extracted `[M+Na]+` / `[M+H]+` lipidomics, the sterol/deoxyCer branch is false in that tumor type.
- **Bonus check (D/L chirality):** Run chiral LC on `ILA` (`204.0666`) and `4-HPLA` (`181.0506`) to separate microbial D-isomers from host `GOT1`/`IL4I1` L-isomers.

---

## Test 2 (2 Weeks, 3D Organoids or Spheroids): Drug Checkmate + Mandatory Cell-Wall Negative Controls

**Critical design rule:** Do **not** run a 24-hour sterile 2D monolayer assay. Intracellular bacterial persisters and lipid-buffered CSCs take **7–14 days in 3D spheroids or patient-derived organoids** (ideally stratified into `Sig5`-high vs. `Sig5`-low using [`wet_lab_protocols/sig5_patient_scoring_formula.py`](wet_lab_protocols/sig5_patient_scoring_formula.py)).

Run the exact arms in [`wet_lab_protocols/therapeutic_and_crispr_panel.csv`](wet_lab_protocols/therapeutic_and_crispr_panel.csv):

1. **Host lipid-axis arm:** **Pitavastatin** (lipophilic statin; `#1/4,686` selective killer of `Sig5`-high & CSC/EMT lines in PRISM, `q = 2.4e-6`) — or **Avasimibe** (`SOAT1` inhibitor) / **HMPSNE** (`3-MST` inhibitor that restores `L-Serine` 2.16×).
2. **Intracellular persister arm:** **Clindamycin**, **Azithromycin**, **Linezolid**, or **Tigecycline** (cell-penetrant 50S/30S inhibitors active against cell-wall-less persisters; all 3 inverted live *M. hominis* in 12d 3D CRC `GSE304081`, `p < 0.01`), or low-dose **Salinomycin** (`p = 1.2e-253` EMT reversal + DNA-repair restoration).
3. **Combination arm:** **Pitavastatin + Clindamycin (or Tigecycline / low-dose Salinomycin)** — cutting off the host cholesterol/VLCFA supply *while* clearing intracellular persisters.
4. **MANDATORY Negative Controls (in parallel):**
   - **Cell-wall antibiotics:** **Vancomycin** or **Amoxicillin** (100% null in PRISM across 556 lines, `q = 0.20–0.94`).
   - **Standard-of-care comparator:** **5-FU** (or carboplatin/paclitaxel), which fails to drop `Sig5`.

- **Readouts at Day 7 & Day 14:** 3D viability / secondary sphere formation, `Sig5` (`SOAT1`, `ELOVL1`, `IL4I1`, `FPR1`, `PHGDH`) + `VIM/CDH1/MCL1/GPX4/BRCA2/ATM` qPCR, and `CE(22:5)/CE(18:2)` + `fMet` LC-MS.
- **How this gets falsified:** If Vancomycin/Amoxicillin kills equally well, or if Pitavastatin + Clindamycin shows no selective advantage in `Sig5`-high over `Sig5`-low 3D organoids, the cell-wall-less persister drug model is falsified.

---

## Test 3 (2 Weeks, CRISPRi / siRNA): Synthetic-Lethal Dual-Drain Collapse (`SOAT1 + ABCD1`, `ELOVL1`, `FA2H`)

In our in-domain `CellGemma` (`HepG2`) virtual CRISPR screen on real human `AURORA` distant metastases (verified clamping-free Stage-1 residuals, Section 16 of the atlas) combined with DepMap `18,000`-gene CRISPR dependencies:

| Perturbation | Predicted effect on metastatic CSCs | Escape route to watch / pair against |
|---|---|---|
| **`SOAT1 + ABCD1` Double KD** *(Top synthetic-lethal pair, synergy `+0.0326`)* | Seals both VLCFA-CE drains (lipid droplet `SOAT1` + peroxisomal importer `ABCD1` `#6/18,000` DepMap) → emergent collapse of **both `MCL1` (`-0.50`) AND `GPX4` (`-0.09`)**, which neither single KD touches alone | Read out apoptosis (`cleaved PARP` / `MCL1`) + ferroptosis (`BODIPY-C11` / `GPX4`) |
| **`ELOVL1` Single KD** *(`#2/16`; TCGA `ATM Z = -24.28`)* | Strongest single-gene `MCL1` (`-0.59`) + `SCD` (`-0.28`) collapse AND the only single target lifting `TP53` (`+0.05`) | Triggers compensatory `GPX4` (`+0.15`) rebound |
| **`FA2H` Single KD** *(`#3/16`)* | Simultaneously drops `MCL1` (`-0.30`), `SCD` (`-0.24`), **and `GPX4` (`-0.10`)** without `GPX4` rebound | Measure `2-OH-FA(24:0)` & `DeoxyCer(m18:1/23:0)` depletion |
| **`SOAT1 + SCD` or `BCAP31 + NFE2L1` Double KD** | Collapses `SCD`, `CD44`, `LOXL2` (druggable via Avasimibe + SCD1 inhibitor) | `BCAP31 + NFE2L1` eliminates `NFKB1` escape seen with `BCAP31` alone |
| **WARNING — Do NOT target `HACL1` alone** | Blocking peroxisomal α-oxidation (`HACL1`) is strongly **pro-EMT** (`CD44 +0.73`, `SNAI2 +0.47`, `SERPINE1 +0.29`) | Use `HACL1` KD only as a mechanistic specificity control |

- **How this gets falsified:** If `SOAT1 + ABCD1` dual knockdown in `Sig5`-high metastatic lines/organoids fails to beat single `SOAT1` or `ABCD1` knockdown on `MCL1`/`GPX4` depletion and viability, the dual-drain synthetic lethality hypothesis is falsified.

---

## v2 Mechanistic Updates (Timing & Clinical Context — Read Before Designing Assays)

1. **Two-Phase Lipid Timing Matters (Do NOT Misread Day 7 vs. Week 12):**
   - **Phase 1 (Acute Quiescent DTPs, 6–14 days):** Across `13` independent human DTP studies (`7` therapy classes), acute persisters **shut off de novo lipogenesis (`SCD`, `FADS1/2`, `HMGCR`, `ELOVL1`)** and deplete bulk CEs (`0.21–0.58×`) while **upregulating exogenous import (`CD36`, `ACSL4`, `ABCD1`)** against flat basal `GPX4` — creating acute ferroptosis vulnerability (`Hangauer Nature 2017`) and **100% (`13/13`) `MSH2`/`BRCA1`/`BRCA2`/`PARP1` repair shutdown**.
   - **Phase 2 (Chronic 12-Week Adapted Outgrowth & Established Tumors):** Chronic chemo-adapted cells (`ST003760` PDAC) and established solid tumors strongly accumulate **`VLCFA-CE` (`CE 26:1 17.6×`, `CE 24:1 12.0×`, `AUC = 1.00`)** and **`1-deoxyceramides`**. Measure `CD36/ACSL4/ABCD1` + `GPX4` sensitivity in acute DTPs, and `VLCFA-CE`/`1-deoxyCer` in chronic outgrowth / patient biopsies.
2. **Epithelial vs. Myeloid/Stromal Separation:** Single-cell `INVADEseq` indicates `MCL1`, `SLC7A11`, `GPX4` (`7/7` OSCC patients), `ELOVL1`, `FA2H`, `ABCD1`, and `SERPINE1` are **epithelial-intrinsic**, whereas `SOAT1` in bulk biopsies tracks **myeloid/stromal composition** (and chronic adaptation).
3. **Therapy-Class Context (`973`-Patient Real Clinical Trial Audit):** `TumorLipid5` associates with worse survival under **targeted/cytotoxic therapy** (e.g., `CheckMate-025` Everolimus mTORi `adj HR = 1.29, p = 0.017`, `1,000×` perm `p = 0.015`; `5-FU` moves *with* the 13-study DTP consensus `ρ = +0.410, p = 0.0067`), whereas **anti-PD-1/PD-L1 immunotherapy largely neutralizes this hazard (`N = 800`, `adj OS HR = 0.893, p = 0.020`)**. Prioritize persister-reversing combinations (`Azithromycin`, `Clindamycin`, `Salinomycin`, `Pitavastatin`, `SOAT1 + ABCD1`) in **chemo- and targeted-therapy-resistant** models!

---

## v3.0 Crucible Updates (Same-Biopsy Biomarker, Direct Non-Mammalian MS & Cell-Line QC)

1. **Calibration-Free 3-Lipid Survival Ratio (`Paper-1 Ω`):** If you have acyl-resolved `PC` lipidomics (`PC 16:0_16:0`, `PC 16:0_18:2`, `PC 18:2_18:2`), compute **`Ω = 4 · AA · BB / AB²`** — exact scale invariance (`err = 4.4 × 10⁻¹⁵`, zero internal standard needed). In paired human HCC (`ST005107`, `n = 80`), `Ω(PC 16:0|18:2)` jumps `+4.9×` (`p = 1.4 × 10⁻¹¹`) and independently predicts overall survival (**uni `HR = 2.40, p = 1.4 × 10⁻⁵, C = 0.732`; multi `HR = 2.06, p = 1.9 × 10⁻³, C = 0.768`**).
2. **Do NOT Expect Standard Mammalian Lipid Panels to ID Microbes:** Standard Lipotype panels (`ST005107`) measure **`0/134` obligate microbial lipids**, and canonical host lipidomes fail strict LOSO 4-kingdom classification (`bAcc = 0.224`). To prove or falsify an occult intracellular microbe inside a biopsy, explicitly target **non-mammalian lipids** (`CAG` cholesteryl α-glucosides for *H. pylori*; `Lysyl-PG`/`Alanyl-PG`/`iso`/`anteiso-C15/C17` for Gram-positive cocci/L-forms; cyclopropane/`3-OH` FAs) with `¹³C` pulse-chase + extraction blanks, paired with **host-DNA-depleted WGS / rRNA-depleted total RNA** (not poly-A) targeting `HP0315`/`AapA1`/`Csd3` + **`Rpf` resuscitation** (`Sadeghloo Virulence 2025`) and a **`0.22 µm` cytoplast split (`amoxicillin` vs. liposomal `Nano-Mupirocin`/`rifampicin`)**.
3. **Avoid Bactericidal Coccoid-Escape Triggers & Verify Flask Sterility by RNA-Seq:** Bactericidal β-lactams (`amoxicillin`) and fluoroquinolones (`ciprofloxacin` PRISM LFC `+0.202`, `80%` *Mycoplasma* cure failure) actively induce ROS → `AapA1` + `AmiA`/`GM-dipeptide` (`NOD1`/`IL-8`-silent) + `spoT`/`ppGpp` (RNA-silent) coccoid/VBNC persistence (`Sadeghloo 2025`; `Gladyshev 2020`; `Chaput 2006`); use non-`AapA1`-inducing **`doxycycline`/`rifampicin`/`clindamycin`** paired with **L-form membrane disruptors (`pitavastatin`, `manidipine`/`flunarizine`, `salinomycin`)**. Always QC cell lines by **ribo-depleted RNA-seq** (4/11 random `"WT HeLa"` labs on ENA carried `100%`-BLAST-verified covert *M. hyorhinis* or *M. pulmonis*, up to `5.84%` of cellular RNA).
4. **Decisive "Phase-2 Unkilled L-Form vs. Phase-3 Autopilot" & Archival Russell-Body Tests:** Never equate `amoxicillin`/`ciprofloxacin` failure or `osimertinib`/`imatinib` DTP survival with proven cytoplasmic sterility (`API2::MALT1` alone fails to induce lymphoma in transgenic mice without antigenic stimulation, `PMID: 17145608`). Assay eradication-failed `t(11;18)+` MALT lymphomas and TKI-surviving DTP cytoplasm directly by deep WGS + `16S/23S` FISH + `GM-dipeptide`/`Lysyl-PG`/`anteiso-C15:0` PRM-HRMS2 before/after anti-coccoid/L-form clearance—and run 1-afternoon **FFPE LMD-LC-MS/MS proteomics + lipidomics** on Ig-negative tissue Russell-body cores (`0` PubMed MS studies to date; `Hsu 1982`, `Gasparoni 2005`).
5. **Avoid the Three Proven Sequencing Traps & Target Metastatic Seeding (`v3.1` 12.8M-Read Crucible):** Never use (a) **poly-A RNA-seq** (`0/18` CRC liver mets at `38K` reads vs. `2/3` positive for BLAST-verified `Fusobacterium animalis`/`Prevotella melaninogenica`/`Porphyromonas` in **ribo-depleted** `PRJDB16094`), (b) **`10 pg` single-cell SMART-seq2** (`1`-cell `CTC` vs. `1`-cell `WBC` `AUC = 0.499, p = 1.00` due to `~10,000 RPM` water kitome), or (c) **FFPE blocks** (`20–28%` environmental/mold RNA vs. `0–48 RPM` in fresh-frozen brain mets `PRJNA1152884`). Always use **fresh-frozen ribo-depleted Total RNA / deep DNA + `16S` FISH + non-mammalian L-form lipids** with same-batch negative controls—and score **metastatic colonization & `CTC` survival** (`Fu Cell 2022`), not primary bulk shrinkage alone.

---

## v4.0 Clinical Translation & Forensic Decontamination Updates (Read Before Clinical/MS Studies)

1. **Retire Bulk `Sig5` for Epithelial Stratification — Use `LipidLock_Epi5` & `NegHR_Core`:** Living-human RCT (`I-SPY 2`, `N = 987` + `736` LCM-RPPA) and serial MRD audits proved bulk `Sig5` tracks myeloid/immune `PD-L1` infiltration (`q = 6.3 × 10⁻⁶`). Stratify epithelial cohorts with **`LipidLock_Epi5` (`ELOVL1`, `FA2H`, `ABCD1`, `SPTSSB`, `ELOVL4`)**—which tracks pure-epithelial `pS6 S240/244` (`q = 0.012`), `p4E-BP1 T70` (`q = 0.013`), and `ERα` loss (`q = 0.014`)—and use **`NegHR_Core`** (proliferation-orthogonal HR loss) to test **PARP-i + platinum** combinations (`I-SPY 2 Veliparib+Carbo OR = 2.83, q9 = 0.0397`; single-agent PARP-i fails in 2D WT).
2. **Match Drugs to Lineage & Clinical Unbound PK:**
   - **Pitavastatin** (`#4/4,686` on bulk `Sig5`) selectively kills **mesenchymal/`CSC_EMT` cells**, NOT epithelial `LipidLock_Epi5` (`#3,591`), and faces a **`650–2,100×` systemic unbound PK chasm** (`4 mg QD Cmax,u = 0.6–1.5 nM` vs. `975–1,270 nM IC50`) outside `SLCO1B1+` hepatobiliary tumors. Moreover, oral atorvastatin monotherapy in humans (`GSE63427`) drops `SOAT1`/`ELOVL1`/`ABCD1` in PD-engaged tumors but immediately fires a **compensatory `SPTSSB`/`FA2H`/`ELOVL4` rebound**—requiring co-blockade rather than statin monotherapy.
   - **Epithelial `LipidLock_Epi5` Drug & CRISPR Priorities:** Test **`Sirolimus`** (`#5`, `78.6 nM`), **VDR agonists** (`paricalcitol #1 q = 0.0105`), **EGFR/HER2 TKIs** (`poziotinib 116.4 nM`), **`MCL1` inhibitors** (pure EOC persisters double `2.12×, p = 0.0049` on chemo), and **spliceosome/`MPDU1` CRISPR KOs (`q ≤ 0.0045`)**. Do **not** test `Doxycycline` in axenic 2D monolayers (`null`, `#1,628`)—only in colonized 3D/in-vivo models.
3. **Three Mandatory Firewalls for `Paper-1 Ω` Clinical Lipidomics (`standalone_papers/PAPER_A_OMEGA_THERMODYNAMIC_COLLAPSE.md`):** Use **organ-specific baselines** (`Brain +5.23`, `Lung +3.56` collapse down toward `0`; `Oral −3.12`, `Liver −7.33`, `Thyroid −8.02` rise toward `0`), **spike a SIL heavy quartet** to cancel inter-instrument ionization drift (`+1.18 log2` across platforms vs. `0.090 log2` within UHPSFC), enforce the **MS2 Isobar Purity Gate (`r < 0.80`)** to block `83–97%` `16:0/20:4` & `18:0/18:2` bleed, and do **not** use unassisted blood plasma `Ω` against benign pancreatitis (`AUC = 0.48–0.57`) or BPH (`AUC = 0.47`).
4. **Enforce the 7-Point Cross-Omic Decontamination Checklist (`standalone_papers/PAPER_B_PROTEINA_TRAP_AND_MICROBIOME_ARTIFACT_ATLAS.md`):** In HLA-I immunopeptidomics, **NEVER delete `SPA_STAA8` Protein A from the FASTA**—deleting it triggers a **`VG` (`156.090 Da`) → `R` (`156.101 Da`) isobaric spillover** onto *F. nucleatum* (`NRLEAQKNL`) and *P. anaerobius* (`NVLGEALDQK`); keep affinity-bead proteins as explicitly flagged traps alongside `1:1` deep-sea extremophiles and axenic cell-line IPs. In lipidomics, replace untargeted DDA (`0/636,673` tumor MS2 hits) with **targeted PRM/MRM** against heavy standards.
