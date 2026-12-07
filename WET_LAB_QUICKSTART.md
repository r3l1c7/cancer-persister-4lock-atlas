# Wet-Lab Quickstart: Five Practical Ways to Test These Findings

> **License: Public Domain (`CC0-1.0`).** Every mass-spec transition, blood ratio, drug combination, and decontamination check below is free to use without permission, license fees, or co-authorship.  
> **Three Companion Papers & Permanent Archive:** [Zenodo All-Versions Concept DOI (`10.5281/zenodo.24730453`)](https://doi.org/10.5281/zenodo.24730453)

---

## Test 1 (1 Afternoon, Zero Bench Cost): Run the 4-Peak PDAC Blood Panel & Tissue `Ω` on Existing `.mzML` Data
From **Companion Paper 1** ([PDF](standalone_papers/Paper1_Membrane_Order_And_PDAC_Blood_Test.pdf)):

1. **Four-Peak Pancreatic Cancer Blood Panel (Breaks Chronic Pancreatitis & Catches CA19-9-Negative PDAC):**
   * Measure just four abundant plasma/serum PC peaks (`PC 32:2`, `PC 34:1`, `PC 34:2`, `PC 36:2`) and compute two ratios:
     - **Zero-calibration cross-platform ratio:** $\log_2([\text{PC } 34{:}1] / [\text{PC } 34{:}2])$ (cancels the saturated `PC 32:0` hardware villain; transfers raw across UHPSFC, Biocrates LC-MS/MS, and ShotgunHR with $+0.004\;\log_2$ plasma-vs-serum bias and `AUC = 0.863` in early T1–T2 M0 PDAC).
     - **Chronic-pancreatitis & CA19-9-negative breaker:** $\Omega_{U2} = \log_2(4\cdot[\text{PC } 32{:}2][\text{PC } 36{:}2] / [\text{PC } 34{:}2]^2)$ (breaks chronic pancreatitis at `AUC = 0.757`, $p = 4.4 \times 10^{-5}$; catches CA19-9-negative PDAC at `AUC = 0.812`, $r = -0.020$ with CA19-9; paired with CA19-9 lifts 5-fold CV `AUC` to **`0.9715`** vs. healthy and **`0.9494`** vs. high-risk).
   * *Clinical screening boundary (sepsis control):* While $\Omega_{U2}$ stays flat in adult septic shock (`ST002903`, $p = 0.855$), severe acute sepsis with `LCAT` collapse (`MTBLS12058` pediatric sepsis, `FPR = 89.6%`) confounds `PC 34:1/34:2`—so restrict the 4-peak PDAC blood test strictly to **non-septic ambulatory and high-risk surveillance populations** (excluding acute ICU sepsis via fever, WBC, and CRP).
   * *In acyl-resolved plasma (`ST004767`)*, also test **`PC 16:0|16:1(9Z)`** (`AUC = 0.864`, beats acute + chronic pancreatitis $p = 0.016$); *in pre-diagnostic HCC serum*, test `PC(34:1+36:1/35:1) − PC(16:0|16:1)` (`AUC = 0.727`, $p = 2.0 \times 10^{-16}$).
2. **Surgical Tissue `log2 Ω` & 4-Enzyme Fingerprinting (`LPCAT1`/`SCD`, `ETNK2`/`PCYT2`, `FADS1`/`FADS2`, `MBOAT7`):**
   * Use negative-ion fatty-acyl MS2 (blocking 83%–97% MS1 isobar bleed) and enforce the software purity gate **`r < 0.80`** on `18:2_18:2` vs. `16:0_20:4` (catching duplicated pseudo-acyl tables).
   * Test the cross-matrix sign-concordant ratio `Δlog2 Ω(PC 16:0|18:2 − PC 16:0|16:1)` (`AUC = 0.9152` in HCC, `0.9135` in Grade 1–2) and single-feature survival predictor `Δlog2 Ω_PI(20:3 − 18:2)` (out-of-fold CV `C = 0.7880`, $\mathrm{HR} = 0.320$, $p = 4.27 \times 10^{-8}$).
3. **Hidden Sterol & Deoxyceramide Transitions ([`wet_lab_protocols/targeted_ms2_inclusion_list.csv`](wet_lab_protocols/targeted_ms2_inclusion_list.csv)):**
   * Check sodiated `[M+Na]+ VLCFA-CE` neutral loss **`-368.3443 Da`** (not `m/z 369.3516`) and odd-chain `1-deoxyceramides` via fragment **`m/z 266.2842`** (not `264.2686`).

---

## Test 2 (2 Weeks, 3D Organoids / Spheroids): Clinical Repurposing Panel for Statin-Rebound & Immune-Cold `DHCR7+` Tumors
From **Companion Paper 3** ([PDF](standalone_papers/Paper3_Statin_Escape_And_Drug_Vulnerabilities.pdf)):

Stratify 3D models by `SPTSSB`/`FA2H`/`ELOVL4` rebound, `DHCR7`, and lineage (avoiding pitavastatin monotherapy outside `SLCO1B1+` liver tumors due to its 650–2,100× extrahepatic free-drug PK gap):

1. **Intercept Downstream of `HMGCR` (`Mevalonate Bifurcation`):** In statin-rebound (`SPTSSB`-high) or immune-cold `DHCR7`-high (`CRLM-OM`) tumors where `HMGCR` statins fail, test **`FDPS` inhibition (`zoledronic acid` / `alendronate` — depletes FPP/prenylation)** or **selective `FDFT1` (squalene synthase) genetic knockdown / safer next-generation probes** (`DHCR7 → FDFT1_KO` ranks **`#1 / 18,443` genome-wide, `BH-FDR q = 2.37 × 10⁻⁸`**; note `FDFT1` consumes FPP rather than depleting it, and historical clinical probe `lapaquistat`/TAK-475 was discontinued in 2007 for hepatotoxicity).
2. **Oral PLK1 Inhibition (`Lung` & `Colorectal` Only — Exclude `Breast`!):** Test **Phase 2 oral `onvansertib` (`NMS-1286937`, discovery-wide `q = 0.0002`)** or **`volasertib`** in `SPTSSB`/statin-rebound Lung and CRC organoids (94% cytotoxic kill, 60.9% covered within human oral free-drug levels; co-induced with `SPTSSB` in human atorvastatin trials, $p = 0.020$).
3. **`ASAH1` Acid Ceramidase Overload (Use Safer Selective `ASAH1` Inhibitors):** `Carmofur` isolates `ASAH1`-driven ceramide lethality independent of `5-FU` ($p = 0.0105$), but carries delayed leukoencephalopathy toxicity clinically—use **selective non-neurotoxic `ASAH1` inhibitors** (or `carmofur` vs. plain `5-FU` strictly as an in-vitro tool comparator).
4. **`mTORC1`, `MBTPS1` & Dual `SPTSSA + SPTSSB` Combinations (Caution on Systemic `TYK2`):** Test **`everolimus` / `temsirolimus`**, **`MBTPS1` (S1P) blockade**, or **dual `SPTSSA + SPTSSB` CRISPRi**; in `NegDDR9`/anti-HER2-resistant models test **`cobimetinib` / `trametinib`** regardless of `KRAS`/`BRAF` status; in high-`Ω` models test **`GPX4` / `AZD8055` / `GSK2816126`**. **Safety warning:** Do **not** test systemic `deucravacitinib` (`TYK2` inhibitor) in immune-competent CRC liver-metastasis models without separating epithelial vs. immune `TYK2` roles, as 2026 *Cancer Research* evidence shows `TYK2` promotes antitumor immunosurveillance and `deucravacitinib` promoted liver metastasis in vivo.
5. **Do NOT Waste Bench Effort On:** `MDM2` inhibitors (100% `TP53`-WT confounding) or cytotoxic-dose VDR agonists (`>1,000×` above clinical free plasma levels).

---

## Test 3 (Clinical Biomarker): Predict Immunotherapy Response & Timing
From **Companion Papers 1 & 2**:
* **Who responds to anti-PD-1 (`Pole A` vs. `Pole B`):** High-`Ω` / `LPCAT1+` / `DTP_Desat_Collapse` tumors turn `PD-1`/`TAP1`/`TAP2` ON and strongly benefit from **Pembrolizumab** (`I-SPY 2 OR_int = 3.12`, $p = 0.0027$) and **Veliparib + Carboplatin** (`OR_int = 3.05`), whereas `CRLM-OM` (`SLC27A5`/`CYP2A6`/`BAAT`/`PLA2G12B`/`DHCR7`/`GPX4`-high) actively suppresses `TAP1/2`.
* **When to add immunotherapy:** Across breast NAC, melanoma MAPKi, and ovarian NACT, therapy first triggers an early `TLR4↑ + MHC-I↑` window before late residual outgrowth collapses `MHC-I` (`T2→T3` breast RD $p = 0.026$; melanoma relapse $p = 0.036$).

---

## Test 4 (Clean Microbiology & 3D Genomics): Seven Mandatory Artifact Rules for Tumor Microbiome Studies
From **Companion Paper 2** ([PDF](standalone_papers/Paper2_Tumor_Microbiome_Detection_Limits.pdf)):
1. **HLA-I/II & whole-tissue proteomics:** **Never delete `SPA_STAA8` Protein A from the search FASTA** (deleting it triggers `V+G → R` spillover onto *F. nucleatum* `NRLEAQKNL`); keep 247 affinity/reagent proteins as labeled traps, always compete clinical bacteria directly against **Human Reviewed Swiss-Prot (+PTMs)** (eliminating 11/12 published bacteria-only Naghavian `.mzid` hits) AND **1:1 strictly-archaeal controls** (zero bacterial extremophiles, preserving 99.7% of core bacterial peptides), and enforce a non-M1 chemical formylation gate (`r_chem_formyl`, blocking 5.6%–33.2% formic-acid `fM1` mimicry) alongside physiological human mtDNA `fM1` positive controls.
2. **Lipidomics & convergent polar metabolites:** Replace untargeted DDA (`0/502` tumor MS2 hits across 750 audited raw files for `MK-7–13`, odd/cyc PG, odd CL, `UDP-MurNAc`, `m-DAP`, `Lysyl-PG`, and `OL`) with **targeted PRM/MRM + heavy standards**, enforce even- vs. odd-carbon separation (`ST005107` HCC `CL(58–68)` is 100% host even-carbon DNL, $R^2 = 0.791$), and apply $^{13}\text{C}$/$^{15}\text{N}$ isotope tracing to apportion host vs. microbial flux on chemically verified convergent `34S`-`fMet`, `ILA`, and `4-HPLA`.
3. **Bulk metatranscriptomics & structural ncRNAs:** Use **fresh-frozen tissue** and **dual bacterial+human ribo-depleted total RNA** (avoid poly-A, FFPE blocks, and 10 pg SMART-seq2), index structural ncRNAs (`ssrA`/`rnpB`/`ssrS`/`ffs`) at **`stride = 1`, `step = 1`** with individual-k-mer human/mtDNA masking (avoiding whole-read mtDNA discarding), verify every hit by NCBI `core_nt` / RefSeq 16S type-strain BLAST (separating authentic oral commensal *Metamycoplasma salivarium* from lab-culture *M. hyorhinis*/*M. arginini*), and include within-tumor co-resident species controls (as in CRC `CCR121`, where *Fusobacterium* `div/rib = −6.56` while co-resident *B. fragilis* and *P. micra* remain walled).
4. **Cell-line sterility:** Screen culture stocks by ribo-depleted RNA-seq (`4/11` random wild-type HeLa cohorts carried covert *Mycoplasma* vs. `0/216` non-oral clinical tumors).
5. **Single-cell `INVADEseq` (`10x` droplets):** Never treat `0` captured 16S UMIs as "bacteria-free" (Chao1 FN `≥ 33.0%` at `MOI = 100`) and never trust `≥ 1` UMI or uncalibrated Chao1 in ulcerated biopsies (ambient 16S soup contaminates `66.0%` of non-phagocytic `T/NK` cells in `OSCC_11` and triggers `95.4%` false Chao1 in sterile `MOI = 0` `HCT116`). Always measure the same-emulsion `T/NK` ambient floor, enforce `≥ 5` bacterial UMIs + strict singlet gating (`PTPRC == 0`, `CD68/LYZ/S100A8/COL1A1 ≤ 1`), and adjust epithelial regressions for depth and leading-edge `pEMT` (`LAMB3+LAMA3+TGFB1`).
6. **3D genomics without viral proxies:** Replace EBV-immortalized `GM12878` with untransformed primary human tissues and uninfected primary cells (`ENCSR569OBN` stomach, `ENCSR847RHU` resting B, `ENCSR693PXD` same-donor sterile CpG-B; paired with `POLR2A`/`CTCF` ChIA-PET and `GSE232769` replication) and native RNA-seq (`GSE107011`) rather than cross-platform microarrays.
7. **L-form causality:** Pair bulk multi-omics with lysis-free spatial 16S RNAscope/FISH + LTA/PGN immunostaining + TEM/CLEM on fresh-frozen sections and $^{13}\text{C}$/$^{15}\text{N}$ flux tracing rather than further untargeted bulk DDA mining.

---

## Test 5 (Closing the Exact Two Remaining Primary Wet-Lab Substrates & Russell-Body Gap)
Bulk detection ceilings and `10x` droplet dropout/ambient-soup bounds neither prove nor disprove sparse or cell-wall-deficient (L-form) intracellular bacteria, while published *H. pylori* `END-seq` and `OK-seq` still rely on transformed/viral lines (`AGS`, `v-Abl`, `HeLa`). Three direct bench assays settle causality cleanly:
1. **Lysis-free spatial `16S` RNAscope/FISH + LTA/PGN immunostaining + TEM/CLEM & osmotic L-form clearance reversal:** On fresh-frozen biopsies paired with sterile blanks (eliminating droplet lysis, ambient soup, and 0-UMI dropout simultaneously), directly measure cell-by-cell occupancy and morphotype, and compare microbe-positive vs. microbe-cleared isogenic tumor cells (controlling for mitochondrial toxicity; pairing cell-penetrant ribosomal drugs like `azithromycin`/`clindamycin`/`rifampicin` against cell-wall negative controls `vancomycin`/`amoxicillin`) to test whether clearing the microbe reverses host `log2 Ω` collapse and `SPTSSB`.
2. **Primary untransformed human organoid & sterile-CpG-cycling B-cell `END-seq` / `OK-seq`:** Run `END-seq` and replication-fork directionality directly in *H. pylori*-exposed primary human gastric organoids and uninfected sterile-`0.5 µM CpG ODN`-activated primary human B cells (including chronic multi-generation exposure vs. acute 24 h infection) to verify whether closed-form transcriptional crowding and primary 3D `BIRC3 × MALT1` proximity (`99.21%`) drive breakage and `t(11;18)` translocation in untransformed diploid genomes.
3. **Laser-microdissection LC-MS/MS of human tissue Russell bodies:** Profile Ig-negative internal cores of archival human tissue Russell bodies against matched adjacent stroma with bead-free controls (`0` published LMD-proteomics studies to date).
