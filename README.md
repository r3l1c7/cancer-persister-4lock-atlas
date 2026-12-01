# Pan-Cancer 4-Lock Metastatic Persister Atlas (Public Domain `CC0-1.0`)

[![DOI](https://img.shields.io/badge/Zenodo%20DOI-10.5281%2Fzenodo.24730454-blue)](https://doi.org/10.5281/zenodo.24730454)
[![License: CC0-1.0](https://img.shields.io/badge/License-CC0%201.0%20Public%20Domain-lightgrey.svg)](LICENSE)
[![Zero Cosine](https://img.shields.io/badge/Cosine%20Similarity-0%20Violations%20Verified-brightgreen)](manuscript/PUBLICATION_AUDIT_CERTIFICATE.md)

> **Public Domain (`CC0-1.0`):** Use any mass-spec transition, target pair, drug panel, table, or script here freely — no permission, license fee, or credit needed. The only goal is getting these falsifiable predictions tested in real wet labs to help make metastatic cancer treatable.

**Permanent Zenodo Preprint (17-page PDF + 5-page Hostile Reviewer FAQ + full ZIP):** https://doi.org/10.5281/zenodo.24730454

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

---

## Repository Contents

- [`WET_LAB_QUICKSTART.md`](WET_LAB_QUICKSTART.md) — 1-page falsification checklist (LC-MS re-mining, 3D organoid drug checkmate, CRISPR synthetic lethality).
- [`wet_lab_protocols/`](wet_lab_protocols/) — Copy-paste Orbitrap/Q-TOF MS2 inclusion CSV, drug/CRISPR target panel CSV, and zero-dependency `Sig5`/4-Lock scorer.
- [`manuscript/`](manuscript/) — Full manuscript Markdown, 10-point Hostile Reviewer FAQ & Limitations, and Publication Audit Certificate (`0` cosine violations).
- [`figures/`](figures/) — All 6 publication figures (`300 DPI` PNG; vector `.svg` + full 17-page compiled PDF archived on Zenodo [`10.5281/zenodo.24730454`](https://doi.org/10.5281/zenodo.24730454)).
- [`tables/`](tables/) — Supplementary Tables S1–S4 (`1,027` machine-readable CSV rows + formatted Markdown).
- [`scripts/`](scripts/) — Zero-cosine figure/table generators, package verifier, and clamping-free `CellGemma` Stage-1 CRISPR audit script.
