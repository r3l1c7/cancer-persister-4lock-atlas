# Wet-Lab Quickstart: Four Practical Ways to Test These Findings

> **License: Public Domain (`CC0-1.0`).** Every mass-spec transition, target pair, quality-control gate, and protocol below is free to use without permission, license fees, or co-authorship.  
> **Companion Papers & Permanent Archive:** [Zenodo All-Versions Concept DOI (`10.5281/zenodo.24730453`)](https://doi.org/10.5281/zenodo.24730453)

This guide summarizes the four fastest, cleanest experiments a laboratory can run to verify or falsify our two companion papers—spanning **1 afternoon** on existing mass-spectrometry files to **2 weeks** in 3D organoids or fresh-frozen biopsies.

---

## Test 1 (1 Afternoon, Zero Bench Cost): Check Membrane Order (`Ω`) and Hidden Lipids in Existing `.mzML` Files

If your lab already has paired tumor and adjacent-normal lipidomics data, you can test **Companion Paper 1** directly without collecting a single new sample (full ion list in [`wet_lab_protocols/targeted_ms2_inclusion_list.csv`](wet_lab_protocols/targeted_ms2_inclusion_list.csv)).

### A. Calibration-Free Phospholipid Order (`log₂ Ω`) and 4-Enzyme Fingerprinting
For any two fatty-acyl chains $A$ and $B$ within a phospholipid class (`PC`, `PE`, `PG`, or `PI`), compute:

$$\log_2 \Omega(A|B) = 2 + \log_2[\mathrm{AA}] + \log_2[\mathrm{BB}] - 2\log_2[\mathrm{AB}]$$

* **What to expect in solid tumors:** Healthy organs sit far from zero on opposite sides (brain +5.23, lung +3.56; liver -7.33, oral mucosa -3.12, thyroid `PE -8.02`). Tumors move inward toward random pairing (`|log₂ Ω| → 0`), tracking grade (glioma Grade 2 → 3 → GBM → metastasis, $\rho = -0.729$) and survival (HCC `PC + PI + PG` combined $C = 0.825$).
* **Four classes read four separate enzymes:** `PC 16:0|18:2` tracks **`LPCAT1` / `SCD`**, `PE 16:0|18:1` tracks **`ETNK2` / `PCYT2`**, `PG 18:1|20:4` tracks **`FADS1` / `FADS2`**, and `PI 18:1|20:3` tracks **`MBOAT7`**.
* **Three required quality checks:**
  1. **Use true negative-ion fatty-acyl MS2**, not MS1 sum compositions (`PC/PE 36:4` and `36:2` are 83–97% contaminated by `16:0/20:4` and `18:0/18:2`, which erases diagnostic accuracy).
  2. **Check the isobar purity gate (`r < 0.80`):** Correlate `18:2_18:2` against `16:0_20:4` (and `18:1_18:1` against `18:0_18:2`) across samples. If $r \ge 0.80$, the table contains duplicated sum-composition peaks rather than true acyl-resolved measurements.
  3. **Use organ-specific reference ranges and a heavy-isotope standard quartet** when comparing across different mass spectrometers (ion-efficiency differences shift baselines by `~1.2 log₂` across instruments, whereas matched protocols stay within `0.09 log₂`). Do **not** use blood plasma `Ω` alone to distinguish cancer from benign pancreatitis (`AUC = 0.48–0.57`) or BPH (`AUC = 0.47`).

### B. Two Frequently Missed Tumor Lipid Transitions
| Target class | Exact $m/z$ & MS2 signature | Why standard pipelines miss it | Built-in control |
|---|---|---|---|
| **Sodiated `VLCFA-CE` (`CE 22:5`, `22:4`, `24:1`, `24:4`)** | `[M+Na]+` (721.5894, 723.6051, 757.6833, 751.6364) → neutral loss **-368.3443 Da** | Standard sterol filters look for `m/z 369.3516`; in `[M+Na]+`, the charge stays on the fatty acyl chain | Normalize to **`CE(18:2)`** (671.5738), which stays near 1.0–1.1× |
| **Odd-chain `1-Deoxyceramides`** | `[M+H]+` 620.6340 (`m18:1/23:0`), 622.6497 (`m18:0/23:0`) → fragment **`m/z 266.2842`** | Standard ceramide filters look for canonical sphingosine `m/z 264.2686` | Compare to **`Cer(d18:1/24:1)`** (`648.6289 → 264.2686`) |
| **Polar bacterial/host metabolites** | Neg mode: **`fMet`** (176.0387), **`4-HPLA`** (181.0506), **`ILA`** (204.0666); HILIC pos: **`L-Ala / L-Ser`** | Omitted in nonpolar lipid extractions | Check cell-wall controls **`MurNAc`** (292.1038) and **`Kdo`** (237.0616) in parallel; chiral LC on `ILA`/`4-HPLA` separates microbial D- from host L-isomers |

---

## Test 2 (2 Weeks, 3D Organoids or Spheroids): Break Compensatory Statin Escape

Our clinical trial (`GSE63427`), `TCGA (N = 4,648)`, `DepMap (n = 910)`, pharmacokinetic, and `CellGemma` analyses show **why statin monotherapy fails in solid tumors**:
1. Oral atorvastatin drops `SOAT1`, `ELOVL1`, and `ABCD1` in pharmacodynamically engaged breast tumors (`GSE63427`), but tumors immediately upregulate a **compensatory sphingolipid shield (`SPTSSB`, `FA2H`, `ELOVL4`)**.
2. **`SPTSSB` backs up its paralog `SPTSSA`** (`DepMap p = 3.3 × 10⁻¹²`; independently reproduced in `CellGemma`, where single `SPTSSB` knockout triggered `SPTSSA` upregulation +0.105).
3. Standard oral **pitavastatin (4 mg/day)** reaches 650–2,100× lower free blood concentrations than needed outside `SLCO1B1`-expressing liver tumors, and kills mesenchymal (`CSC_EMT`) rather than epithelial (`LipidLock_Epi5`) cells.

### Priority Perturbations to Test in 3D Cultures (7–14 days, Stratified by `LipidLock_Epi5`)
1. **Dual `SPTSSA + SPTSSB` knockdown** (or shared `SPTLC1/SPTLC2` catalytic-core blockade): Top emergent synergy pair in our 2-seed `CellGemma` HCC screen (`p = 0.044` vs. neutral olfactory controls; triggers strong `CDKN1A/p21` induction +0.389).
2. **`MBTPS1` (Site-1 Protease / S1P) inhibition** (e.g., `PF-429242` or CRISPRi): Shuts down `SCD`, `HMGCS1`, `FASN`, `FADS2`, `SREBF2`, and `HMGCR` simultaneously while inducing the endogenous mTOR brake `DDIT4` (+0.216).
3. **Clinically reachable epithelial comparators:** mTOR inhibitors (**everolimus / sirolimus / temsirolimus**), **MCL1 inhibitors** (pure ovarian cancer persisters expand 2.12× on chemotherapy, `p = 0.0049`), and **PARP-i + platinum** in proliferation-adjusted `NegHR_Core`-high tumors (`I-SPY 2 Veliparib+Carbo OR = 2.83, q = 0.0397`).
4. **Intracellular persister comparison (in colonized 3D/in-vivo models only—not axenic 2D monolayers):** Compare cell-penetrant 50S/30S ribosomal inhibitors (**azithromycin, clindamycin, rifampicin, doxycycline**) against mandatory **cell-wall-targeting negative controls (vancomycin, amoxicillin)**, which were completely inactive across 556 `PRISM` lines (`q = 0.20–0.94`).

*Note on timing:* Acute drug-tolerant persisters (6–14 days) initially turn *down* de novo lipogenesis (`SCD`, `FADS1`, `HMGCR`) and import exogenous lipids (`CD36`, `ACSL4`, `ABCD1`), whereas chronic 12-week adapted outgrowth and established tumors accumulate `VLCFA-CE` (`CE 24:1`, `CE 26:1`) and `1-deoxyceramides`.

---

## Test 3 (Avoiding Technical Artifacts): Clean Detection of Low-Biomass Intracellular Microbes

**Companion Paper 2** shows why routine bulk omics routinely either miss rare intracellular bacteria or generate false positives. Follow these five rules in any tumor-microbiome assay:

1. **HLA-I immunopeptidomics — NEVER delete Protein A (`SPA_STAA8`) from the search database:** W6/32 magnetic immunoprecipitation beads leach *S. aureus* Protein A into both tumor and sterile cell-line pulldowns (`62:0`, $p = 2.17 \times 10^{-19}$). Deleting `SPA_STAA8` without removing its spectra causes a secondary mass-degenerate collision (`V+G = 156.090 Da` vs. `R = 156.101 Da`) that reassigns leached Protein A onto *Fusobacterium nucleatum* (`NRLEAQKNL`) and *Peptostreptococcus anaerobius* (`NVLGEALDQK`). Keep `SPA_STAA8`, `SBI`, Protein G, and IgG in the database as explicitly flagged reagent traps, include bead-only and sterile cell-line IPs, and compete candidate microbial peptides 1:1 against biologically impossible deep-sea extremophiles.
2. **Lipidomics — use targeted PRM/MRM with heavy standards, not untargeted DDA:** Standard Top-N Orbitrap DDA yielded 0 / 636,673 tumor MS2 hits for bacterial `Lysyl-PG` and ornithine lipids while MS1 hits failed shifted-mass decoy FDR (0.125–1.000) due to human `PC/SM` (184.0731) and brain ether-lipid (307.2993) isobars.
3. **Sequencing — use fresh-frozen tissue and ribo-depleted total RNA (not poly-A, FFPE, or 10 pg SMART-seq2):** Poly-A selection misses ~95% of bacterial transcripts (0/18 shallow liver metastases vs. 2/3 positive in ribo-depleted `PRJDB16094`), 10 pg single-cell SMART-seq2 saturates at ~10,000 RPM water kitome (`CTC` vs. `WBC AUC = 0.499`), and FFPE blocks inflate microbial reads to 20–28% (>5,000× above fresh-frozen tissue). Verify all non-human hits against NCBI `core_nt` BLAST.
4. **Cell-line sterility QC:** Check lab cell lines by ribo-depleted RNA-seq (4/11 random wild-type HeLa cohorts carried covert *Mycoplasma*, compared to 0/216 clinical human tumors).

---

## Test 4 (Direct Causal Test): Resolving the Open L-Form Persister & Russell-Body Question

Because routine bulk public datasets hit the measurement limits documented in **Companion Paper 2**, they can neither prove nor rule out whether low-copy, cell-wall-deficient (L-form) intracellular bacteria help initiate or sustain the conserved membrane-order collapse (`log₂ Ω → 0`) and sphingolipid escape (`SPTSSB`) documented in **Companion Paper 1**. Two decisive bench experiments can settle this directly:

1. **Direct L-form isolation / visualization + clearance reversal:** Pair **fresh-frozen tumor biopsies** with osmotic L-form preservation, `16S/23S` FISH, and targeted PRM/MRM mass spectrometry (`Lysyl-PG`, `anteiso-C15/C17`, `GM-dipeptide`, `CAG`) alongside sterile reagent blanks. Where intracellular persisters are confirmed, test whether clearing the microbe (comparing microbe-positive vs. microbe-cleared isogenic tumor cells, controlling for mitochondrial toxicity) reverses host `log₂ Ω` collapse, restores `LPCAT1`/`ETNK2`/`MBOAT7` balance, and suppresses `SPTSSB`.
2. **Laser-microdissection proteomics and lipidomics of tissue Russell bodies:** Despite decades of electron microscopy and immunohistochemistry noting immunoglobulin-negative internal cores in human tissue Russell bodies, no published laser-microdissection LC-MS/MS proteomics study has yet profiled their contents. Profiling microdissected Russell-body cores against matched adjacent stroma with bead-free controls is a straightforward, high-clarity 1-afternoon mass-spectrometry experiment.
