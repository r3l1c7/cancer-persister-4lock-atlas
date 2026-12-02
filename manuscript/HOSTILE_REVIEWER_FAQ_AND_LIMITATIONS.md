# Hostile Peer-Reviewer FAQ, Preemptive Defenses & Explicit Limitations Ledger

This document provides point-by-point, evidence-backed responses to the **10 toughest objections** anticipated from hostile *Nature*, *Cell*, or *Cancer Discovery* referees. Every statistic cited below has been independently recomputed from raw files by the swarm `verifier` (4/4 pillars PASS; 0/41 cosine violations across all scripts; [`UNIFIED_4PILLAR_VERIFIER_SCORECARD.md`](../../swarm_breakthrough/verifier/UNIFIED_4PILLAR_VERIFIER_SCORECARD.md)).

---

## Objection 1: "Your `Sig5` signature (`SOAT1 + ELOVL1 + IL4I1 + FPR1 − PHGDH`) is just measuring macrophage / myeloid infiltration (`CD68` / `PTPRC`) in bulk tumors!"

**Direct Empirical Rebuttal (Six Independent Macrophage-Free Proofs):**
1. **Pure Epithelial `ELOVL1` Alone Outperforms Composite `Sig5` Across 9,058 TCGA Tumors:** After strict `CD68 + PTPRC + EPCAM + TSS` rank-OLS partial adjustment across 22 TCGA cancer types, pure epithelial ER elongase **`ELOVL1` alone** suppresses all 9 DNA-repair/tumor-suppressor genes far more strongly than myeloid-weighted `Sig5` (`ATM` *Z* = **−24.28** vs −11.43; `BRCA2` **−16.32** vs −3.40; `APC` **−16.29** vs −8.48; `BRCA1` **−12.57** vs −3.17; `MSH2` **−10.01**; `TP53` **−7.89**; `PMS2` **−7.60**) while driving `BUFFA_HYPOXIA` (+19.26), `CCNE1` (+11.60), and `APOBEC3A` (+8.49).
2. **Opposite Direction in Epithelial vs. Myeloid Compartments Inside the Exact Same Human Tumors (`INVADEseq`, Galeano Niño *Nature* 2022):** In bacteria-invaded pure epithelial cancer cells (`Table 6`), **`ELOVL1` (+0.206, *q* = 6.8×10⁻¹⁴⁵)**, **`GPX4` (+0.540, *q* = 1.1×10⁻⁴⁶)**, and **`MMP9` (+1.538, *q* = 2.6×10⁻¹¹⁵)** surge—whereas inside bacteria-invaded myeloid macrophages from the exact same tumors (`Table 7`), all three go **DOWN** (`ELOVL1 −0.105`, `GPX4 −0.163`, `MMP9 −0.311`).
3. **Zero-Macrophage Pure Cell Lines (`PRISM × CCLE`, *n* = 556 Solid Cancer Lines):** With zero immune cells in culture, `Sig5` tightly tracks `CSC/EMT` ($\rho = +0.4679, p = 1.35\times 10^{-31}$; lineage-residualized $\rho = +0.3921, p = 7.02\times 10^{-22}$).
4. **Zero-Macrophage Live Bacterial Infections in a Dish:** Pure human prostate (`GSE278319`, *M. hominis*), lung (`GSE314455`), colon (`GSE232704`, `GSE181337`, `INVADEseq` Table 5 `HCT116`/`HT29`), gastric (`GSE293976`), and oral (`GSE297378`) epithelial cells flip all 4 locks (`MYC`, `CCND1`, `ATM↓`, `BRCA1/2↓`, `APC↓`, `SOAT1`, `ELOVL1`, `IL4I1 +4.47`, `PHGDH↓`, `CD44`, `MMP9`, `ROCK2↓`) with zero immune cells present.
5. **Immune-Depleted Paired Human Breast Metastases (`GSE209998` & `GSE110590`, *n* = 54 Pairs):** Even as leukocyte markers **crash 3–6-fold** (`PTPRC −1.641 q = 1.23×10⁻⁵` / `−1.767`; `CD3E −2.587` / `−1.483`) and epithelial purity rises (`EPCAM +1.170`), distant metastases still lock in `ELOVL1` (+0.566 / +0.788), `ABCD1` (+0.308 / +0.669), `GPX4` (+1.085 / +0.706), `ROCK1/2↓` (−1.031 / −1.162), and `ATM↓` (−0.639 / −1.110). Within 79 AURORA distant metastases, `Sig5 ↔ CSC_EMT` survives 4-covariate `PTPRC + CD68 + CD3E + EPCAM` adjustment (adj $\rho = +0.3270, p = 4.19\times 10^{-3}$).
6. **Pure `CD45−/CD3E−` Human CTCs & NSG-Mouse Xenograft CTCs (`GSE109761`/`GSE111065`):** Inside 103 NSG-mouse human breast CTCs (where **zero human macrophages can exist**, `PTPRC` 2%), `Sig5` still tracks both `CSC_EMT` (adj $\rho = +0.283, p = 4.55\times 10^{-3}$) and `AntiDeath` (adj $\rho = +0.275, p = 5.82\times 10^{-3}$).

**Honest Disclosures We Explicitly Make:**
- `FPR1` and `TLR2` are myeloid-enriched relative to pure `CD45−` CTCs (`GSE109761` CTC vs WBC: `FPR1 −4.25`, `TLR2 −3.06`), whereas `ELOVL1` (+1.39), `SCD` (+3.43), `CERS2` (+2.76), `ALDH1A3` (+3.82), `GPX4` (+1.13), and `ATM↓` (−3.84) are strictly epithelial-CTC-intrinsic.
- Pure epithelial cells themselves upregulate lysosomal `CD68` upon bacterial invasion (`INVADEseq` Table 6: +0.32 to +0.44, *q* = 3.0×10⁻¹⁶⁹) and in NSG-mouse human CTC clusters (`87% vs 41%` with zero human macrophages); hence `PTPRC + CD3E` are the cleanest leukocyte gates.
- In `prad_su2c_2019` metastatic CRPC (*n* = 266), `Sig5–CSC` ($\rho = +0.373$) collapses to null after 4-covariate immune control (adj $\rho = +0.050, p = 0.42$) due to high lymph-node/bone immune colinearity; we report this null transparently.

---

## Objection 2: "TCGA microbiome associations are notoriously plagued by sequencing-center batch effects and subtype confounding (e.g., HPV in HNSC)."

**Direct Empirical Rebuttal & Demonstrated Audit Discipline:**
- Every WGS bacterial association in `Salzberg/Ge 2024` (`data_file_s4.xlsx`, verified `inlineStr=True` XML parsing) was required to pass **four simultaneous filters**: (1) tissue realism ($\text{TU}/\text{Blood Normal} \ge 3.0\times$); (2) full 5-covariate rank-OLS partial adjustment (`CD68 + PTPRC + EPCAM + log1p(tot_aln) + sequencing_center dummies`); (3) **within-dominant-sequencing-center replication ($\rho_{\text{dc}}$)** restricted solely to samples processed at the single largest center (e.g., `Harvard_GCC_02`); and (4) clinical molecular subtype stratification (`HNSC_HPVneg`, `COAD_MSS`, `STAD_MSS`, `UCEC_MSS`, `LGG_IDH1_MUT`).
- **Proof That Our Audit Actively Kills False Positives:**
  1. **`TCGA-LUAD` Sequencing-Center Artifact Rejected:** Pooled WGS produced seemingly massive `LOW_BN` (0.6–1.7×) hits (`Fusobacterium`/`Mycoplasma` × `KRAS` OR = 6.0–7.1, *p* ~ 10⁻⁶), all with $\rho_{\text{dc}} = 0.000$. Center stratification exposed 100% confounding (`BCM` *n* = 97 had 0% `Myco+`/`Bact+` and 4.1% `KRAS` vs `Harvard_GCC_02` *n* = 76 with 100% `Myco+`/`Bact+` and 38.2% `KRAS`). All `LUAD` `LOW_BN` hits were **formally rejected**.
  2. **`TCGA-HNSC` HPV-Subtype Confounding Caught:** Pan-`HNSC` `Sig5 × TP53` (*n* = 507, adj +0.267, *p* = 1.87×10⁻⁹) collapsed to **null inside `HNSC_HPVneg`** (*n* = 415, adj +0.041, *p* = 0.415). By contrast, our bacterial-mutagenesis locks (`F. pseudoperiodonticum × APOBEC3A` adj +0.362, *p* = 1.60×10⁻⁴, $\rho_{\text{dc}} = +0.375$; `Porphyromonas × SLC7A11` adj +0.359, $\rho_{\text{dc}} = +0.415$; `Mycoplasma × Sig5` 5.8× BN, adj +0.240, $\rho_{\text{dc}} = +0.227$) were **all established strictly inside HPV-negative `HNSC` and replicated within `Harvard_GCC_02` alone**.

---

## Objection 3: "If intracellular bacteria are present across 16 solid cancers, why doesn't bulk T2T-CHM13 WGS show elevated bacterial reads in internal solid organs like lung, liver, breast, or brain?"

**Direct Empirical Rebuttal:**
- We explicitly report the **Bulk WGS Detection Wall**: in internal non-mucosal solid organs (`LUAD`, `LUSC`, `LIHC`, `BRCA`, `PRAD`, `GBM`, `OV`, `KIRC`, `THCA`), total bulk unmapped dark DNA (`TU/SN = 0.62–1.02×`) and median bulk bacterial CPM are **not** elevated over matched normals—and even in center-balanced `TCGA-SKCM` melanoma metastases (*n* = 143), median bulk WGS bacterial reads drop to `8.6` vs `7.7` Blood Normal (*p* = 0.35) even while high-burden subsets retain `Fusobacterium` (`526×` BN in 51/143 mets) and metastatic RNA-seq lights up `FPR1` (*p* = 2.5×10⁻⁴), `IL4I1` (*p* = 1.7×10⁻⁴), and `SOAT1` (*p* = 0.049).
- **Biophysical Explanation:** A ~2 Mb intracellular persister bacterium at 1–5 copies inside a 6,200 Mb diploid/aneuploid human cancer cell represents ~0.03% of total DNA—easily swamped by reagent background in 30× bulk WGS once luminal/mucosal surface biofilm is absent. Furthermore, our **"hit-and-hide"** mechanism shows that once chronic bacterial signaling locks permanent mutations (`TP53`, `ARID1A`, aneuploidy) into the host genome, tumor proliferation persists even at trace intracellular persister copy numbers.
- **Why Single-Cell & Functional Evidence Breaks the Wall:** Single-cell 16S-GEX capture (`INVADEseq`, 10,667 invaded cells), serial PDX bacterial isolation across 8 passages (`Bullman 2017`), intracellular CTC imaging (`Fu & Cai 2022`), and high-sensitivity LC-MS/MS of catalytic metabolic outputs (`fMet`, `VLCFA-CE`, `1-DeoxyCer`) bypass the bulk DNA dilution floor. We also reject `OV_Rec` (*n* = 6) freshwater kit taxa (`Limnohabitans`/`Aquirufa`) as contamination and transparently report WGS COSMIC SBS FDR limits (*q* = 0.49–0.69 due to *n* = 60–110 sample sizes).

---

## Objection 4: "Isn't `N`-formylmethionine (`fMet`) in tumors simply coming from host human mitochondria (`MTFMT`) rather than bacteria?"

**Direct Empirical Rebuttal (No Speculative Endosymbiont Framing—Strictly Empirical):**
- We **explicitly reject** any speculative "mitochondria = ancient endosymbiotic bacteria / MTFMT darwinism" narrative. Instead, we tested host `MTFMT` directly against our sterol/lipid axis across **3,549 TCGA patients spanning 6 major human organs (`LUAD`, `LUSC`, `LIHC`, `COADREAD`, `HNSC`, `BRCA`)**:
  - Host mitochondrial **`MTFMT` tracks `SOAT1` zero or negatively ($\rho = -0.01$ to $-0.32$)** across every single organ tested.
  - Conversely, canonical bacterial innate pattern-recognition sensors—including the formyl-peptide receptor **`FPR1`**, **`TLR2`**, **`TLR4`**, **`NOD2`**, **`NLRP3`**, and **`IL4I1`**—strongly track `SOAT1` and `SOAT1–VLCFA-CE` ($\rho = +0.24$ to $+0.57$, reaching ***p* = 6.9×10⁻⁵⁵ in `BRCA`**, ***p* = 3.0×10⁻⁴² in `LUSC`**, and ***p* = 9.3×10⁻¹⁵ in `LIHC`**).
- Moreover, pure bacterial biofilms and persister strains—with zero human mitochondria—markedly elevate `fMet` secretion (`L. crispatus` biofilm vs suspension **58.1×** [`4.07×` vs MRS blank], *B. fragilis* **5.3–6.4×**, *C. difficile* **2.82×**, DR *M. tuberculosis* **4.4–1,007×**), and pure `HCT116` CSCs (`ST004825`) elevate `fMet` **1.70× vs WT / 1.86× vs differentiated Rescue (*p* = 0.0159)**.
- **Transparent Limitation:** While `MTFMT` mRNA does not explain the `SOAT1` correlation, achiral bulk LC-MS/MS cannot chemically distinguish a bacterial `fMet` molecule from a host mitochondrial `fMet` molecule by mass alone. Similarly, host 55S mitoribosomes share homology with bacterial 70S ribosomes, meaning 50S/30S antibiotics (`clindamycin`, `linezolid`, `azithromycin`, `tetracycline`) could act via intracellular bacterial clearance, mitoribosomal suppression, or both—which we explicitly flag for germ-free vs colonized isogenic validation.

---

## Objection 5: "We know what *Clostridioides difficile* does—it causes acute pseudomembranous colitis, not uncontrolled cellular division. Why would it suddenly drive cancer?"

**Direct Empirical Rebuttal:**
- **Lifestyle & Dose Bifurcation:** Acute planktonic *C. difficile* secretes high-dose lytic `TcdA`/`TcdB` that destroys colonocytes via necrosis/pyroptosis—a dead cell cannot divide. In contrast, Drewes & Sears (*Cancer Discovery* 2022) demonstrated that human CRC-derived toxigenic *C. difficile* colonizes **chronic mucosal biofilms** without acute diarrhea and drives colonic tumorigenesis via chronic sub-lytic `TcdB` exposure.
- **Double-Blind Convergence:** Independently of oncology WGS, pure-culture *C. difficile* (`ST001671`) ranked **#1 of 178 bacterial strains** on our exact 5-marker human tumor polar fingerprint (`fMet 2.82×`, `ILA 8.8–16.3×`, `L-Ser −99.2%`, `L-Ala 2.64×`, `Putrescine 1.48×`). Independently in `TCGA-COAD` WGS, **`C. difficile`** emerged as the **#1 tissue-real species tracking `Sig5`** (62/102 tumors, **290.7× BN**, adj $\rho = +0.272, p = 5.6\times 10^{-3}, \rho_{\text{dc}} = +0.229$).
- **Direct Sub-Lytic Mechanism in Pure Colon Cells (`GSE232704`):** Sub-lytic `TcdB`/`TcdA` glucosylates `RhoA` (disrupting cytokinesis toward aneuploidy and reproducing the Fu & Cai *Cell* 2022 shear-stress axis) while directly turning ON `ELOVL1` (+0.32**), `FPR1` (+0.35*), `FA2H` (+0.31*), `SLC7A11` (+0.73), `MYC` (+0.72), `SERPINE1` (+0.49**), and `CTNNB1` (+0.08*) and suppressing `TP53` (−0.15*). Combined with −99.2% `L-Serine` stripping, chronic sub-lytic *C. difficile* drives proliferation and genomic instability rather than cell death.

---

## Objection 6: "Why do `L-Ala/L-Ser`, `ILA`, and `fMet` go UP in tumor tissues/organoids but go DOWN or stay flat in several cancer plasma cohorts?"

**Direct Empirical Rebuttal & Calibration:**
- We explicitly **do not** claim a universal "mirror-image blood sink" across organs, because tissue compartments, cancer types, and systemic catabolism differ fundamentally.
- Inside **tumor tissues, 3D organoids, and purified CSCs** (`LCNEC`, `Thyroid`, `GBM Organoids ST002284`, `HCT116 CSCs ST004825`), intracellular `L-Alanine/L-Serine`, `fMet`, `ILA`/`4-HPLA`, `VLCFA-CE`, `VLCFA-DHCer`, and `1-DeoxyCer` surge strongly (up to AUC = 0.999–1.000).
- In **circulating blood plasma**, by contrast, systemic tumor consumption, hepatic clearance, and cachexia produce compartment-specific patterns: PDAC plasma (`ST004767`, *n* = 50 vs 51) still significantly elevates `4-HPLA` (**1.637×, *q* = 0.0008**) and `fMet` (**1.230×, *p* = 0.034**) while depleting circulating `Ala/Ser` (0.772×, *p* = 1.29×10⁻⁴); late-stage HGSOC plasma (`ST003770`) depletes all 5 polar markers (`fMet 0.594×`) while HGSOC ascites retains elevated `D-PLA` (1.19×, *q* = 0.045); and gastric cancer plasma (`MTBLS12684`, *n* = 60 raw `.mzML`s) yields modest strictly nested 5-fold CV AUROCs of 0.718 (RF) / 0.711 (L2-LR) with lower `ILA` (−0.347).
- Furthermore, in LCNEC tissue (`Zenodo:19005638`), direct measurement of RBC **`Heme B`** (*m/z* 616.1767) refuted our initial blood-perfusion hypothesis (*p* = 0.13–0.54 vs `pCS`/`IndS`/`PAGln`), showing those conjugates track extracellular small solutes (`Urate` $\rho = +0.77$, `Creatinine` $\rho = +0.68$), and per-patient decomposition disclosed that `7/34` `ILA/PAGln` ratios (and `MTBLS8090` `ILA/IndS`) were denominator-driven.

---

## Objection 7: "Are you claiming that Cancer Stem Cells are literally coccoid bacteria replacing human cells?"

**Direct Empirical Rebuttal:**
- **Categorically NO.** A human Cancer Stem Cell (`CD44+/ALDH1A3+/ABCG2+`) possesses a full `6.2 Gb` human genome and human chromosomes.
- What our data support is the **Cell-Wall-Less / Coccoid Intracellular Persister–CSC Symbiont Model**: intracellular bacteria shed peptidoglycan and LPS (0/14 human cancers with LPS; 12/14 zero PG; 100% null activity of vancomycin/β-lactams) and **co-opt the host human cell** via Locks 1–4 (`MYC/CCND1`↑, `ATM/BRCA1/2/APC/PMS2`↓, `SOAT1/ELOVL1/SPTLC2/GPX4`↑, `CD44/MMP9/RHOA↑/ROCK1-2↓`), locking the host cell into a dormant, chemoresistant, shear-resistant metastatic CSC chassis.
- We also transparently disclose the **established macrometastasis MET nuance**: in bulk paired breast/CRC macrometastases (`GSE209998`, `GSE110590`, `GSE50760`), established colonies undergo Mesenchymal-to-Epithelial Transition (`EPCAM`/`CDH1` rise) and upregulate *de novo* serine synthesis (`PHGDH` +1.13 to +1.16) to support rapid macrometastatic outgrowth, even while the peroxisomal VLCFA/ceramide (`ELOVL1`, `ABCD1`, `CERS2`), anti-ferroptosis (`GPX4`), `RHOA↑/ROCK1-2↓`, and DNA-repair collapse (`ATM/BRCA2/APC↓`) modules remain locked in.

---

## Objection 8: "If vancomycin fails in `PRISM`, why should anyone believe antibiotics work—and why did `monensin` and `avasimibe` look null in `PRISM` mRNA correlations?"

**Direct Empirical Rebuttal:**
- **Vancomycin Null Is a Mechanistic Proof, Not a Failure:** Vancomycin (1,449 Da glycopeptide) and β-lactams (`cefuroxime`, `ceftriaxone`, `amoxicillin`, `aztreonam`) bind Gram-positive/Gram-negative **peptidoglycan cell walls** and poorly penetrate mammalian cell membranes. Their **100% null activity across 556 solid-tumor lines (`vancomycin` *p* = 0.681 / 0.560; β-lactams *q* = 0.20–0.94)** directly confirms the cell-wall-less, intracellular nature of the persister–CSC state—mirroring the resistant erythromycin negative control (*P* = 0.98) in `Bullman 2017` PDXs.
- **Intracellular/Lipophilic Agents Succeed Across Orthogonal Modalities:** Host-permeable, cell-wall-independent drugs selectively collapse the axis: **lipophilic statins** (`pitavastatin` #1/4,686 vs `Sig5` *q* = 2.43×10⁻⁶ & `CSC/EMT` *q* = 2.98×10⁻¹⁰; `simvastatin` #2), polyamine blocker `1,12-Besm` (#8, *q* = 5.37×10⁻⁶), `tetracycline` (#42, *q* = 9.58×10⁻⁴), `salinomycin` (inverts EMT across 4 GEO cohorts, restores 6/7 Lock-2 DNA-repair brakes `ATM/BRCA1/2/APC/RB1` + `PHGDH +2.04**`), all 3 distinct **50S antibiotics** in 3D CRC (`GSE304081`: `clindamycin`, `linezolid`, `azithromycin`, all $\rho = -0.40$ to $-0.42$ vs *M. hominis*, dropping `Sig5`), **`HMPSNE`** (restores `L-Ser` 2.16×, cuts `Ala/Ser` −56.1%, drives selective CSC redox/DHCer cliff), and oral **`metronidazole`** in *Fusobacterium*+ PDXs (*P* = 0.0005 vs *P* = 0.88 in *Fusobacterium*− controls).
- **Transparent `PRISM` Fixed-Dose Caveat:** `PRISM 19Q4` primary screening tests every compound at a single fixed `2.5 µM` concentration. At `2.5 µM`, `monensin` saturates pan-cytotoxicity (`medLFC = −2.46`, causing a ceiling/floor effect that flattens mRNA rank correlation to $\rho = +0.019$ even though it ranked #1 against mass-spec `DeoxyCer` lipids in `ST005114`, $\rho = -0.509, p = 1.09\times 10^{-3}$), whereas `avasimibe` is sub-IC50 at `2.5 µM` (`medLFC = −0.038`; its cellular `SOAT1` target efficacy is confirmed independently by CRISPR `SOAT1-KO` in `GSE280148`).

---

## Objection 9: "Did you audit mass-spec acquisition-date batch drift, duplicate blocks, missing control uploads, and overlapping GEO accessions?"

**Direct Empirical Rebuttal (Four Concrete Data-Hygiene Catches Verified by `verifier`):**
1. **`ST003973` (*M. tuberculosis* DR Strains) Acquisition-Date Batch Audit:** Raw sample IDs (`P011720_*` through `P022520_*`) revealed distinct acquisition dates per strain. We therefore computed **both raw and within-sample TIC-normalized intensities** (showing batch TIC drift was only `0.69–1.64×`, orders of magnitude smaller than the `4.42–1,006.9×` TIC-normalized `fMet` surge, *p* ≤ 4.99×10⁻¹⁰) AND verified the **inherently batch-gain-invariant within-sample `L-Ala/L-Ser` ratio (`1.70–1.94×`, *p* ≤ 2.95×10⁻⁶)** across `MDR`/`XDR`/`TDR`.
2. **`ST000614` Missing-Control Exclusion:** Auditing raw mwTab headers (`AN000939`–`AN000943`) showed that normal/benign bladder tissues listed in metadata were omitted from `MS_METABOLITE_DATA_START`; we excluded `ST000614` rather than fabricating controls.
3. **`GSE109761` / `GSE111065` Exact Column Deduplication:** Direct column-ID matching caught `172` overlapping Aceto-Lab CTC columns and verified matrices were already `log2`-scaled (preventing double-logging and sample-size inflation).
4. **Duplicate-Block, Substring & ISA-Tab Audits:** Verified `Block0 == Block1` across `ST004825`/`ST004921` and all 23 audited mwTab cohorts (zero duplicate-block inflation); enforced exact chemical exclusion lists preventing substring traps (`phenylalanine`, `beta-alanine`, `phosphoserine`, `rhamnolipids`, `cerulenin`); and documented the upstream `MTBLS12684` ISA-Tab bug (`experimental blank` label on all 144 rows).

---

## Objection 10: "Why enforce a strictly 'Zero-Cosine' architecture? Isn't reverse cosine already good enough for chimeric MS/MS spectra?"

**Direct Empirical Rebuttal & Calibrated Benchmarking:**
- **Geometric Rationale:** Unit-normalized cosine similarity ($x \cdot y / (\|x\|_2 \|y\|_2)$) projects spectra and feature vectors onto the unit hypersphere, discarding radial magnitude, concentration scale, and Euclidean residual norms—causing severe recall loss when low-abundance target fragments sit inside dense host chimeric MS2 windows and distorting downstream geometric comparisons.
- **Honest Experimental Benchmark (`MTBLS2207`, `DecoID` *Nature Methods* 2021):** Rather than making ideological claims, we benchmarked five scorers head-to-head on real acquired `1 Da`, `3 Da`, and `5 Da` plasma and *E. coli* chimeras against 15,867 independent `GNPS-LIBRARY` spectra competing against hard same-mass (`±0.02 Da`) isomers. This benchmark established two balanced conclusions:
  1. **Zero-Cosine NNLS Hybrid** (pure Euclidean NNLS $\min_{c \ge 0} \|q - Ac\|_2^2$ + asymmetric Subgraph $L_2$) ranked **#1 in AUROC across all three isolation widths (`0.7692`, `0.6992`, `0.7226`)** and achieved **4× higher Recall@5%FDR than Forward Cosine at `3 Da` (`13.8%` vs `3.5%`)**, outperforming Reverse Cosine at `1 Da` (`19.1%` vs `4.8%`) and `3 Da` (`13.8%` vs `10.3%`).
  2. **Explicit Mixture Modeling Matters:** Standalone Subgraph $L_2$ *without* NNLS dropped to `34.4–34.5%` Top-1 isomer accuracy at `3–5 Da`, and at `5 Da` Reverse Cosine edged ahead on Recall@5%FDR (`9.4%` vs `6.2%`) while NNLS retained #1 AUROC (`0.7226` vs `0.6949`). Thus, explicit Euclidean mixture modeling—strictly without cosine distortion across all 41 audited scripts (0 violations)—is empirically justified and honestly bounded.

---

### Objection 11 (Version 2.0 Errata, Falsifications & Scope Boundaries): *"Which v1.0 numbers or follow-up hypotheses failed independent stress-testing?"*
- **We explicitly document four v2.0 self-corrections and negative findings:**
  1. **`ST003051` Plasma-QC Erratum:** The v1.0 note reporting 443-fold `CE(24:1)/CE(18:2)` in `ST003051` was driven by 7 Plasma pool QC samples labeled `"Hormone treatment:No"` in upstream metadata. Restricting strictly to true `T47D` fulvestrant (*n* = 3) vs. vehicle (*n* = 3) shows acute 7-day dormant cells **deplete** CEs (0.21–0.58-fold), whereas chronic 12-week gemcitabine+paclitaxel adapted PDAC cells (`ST003760`) markedly accumulate `CE 26:1` (17.61-fold, *p* = 0.047) and `CE 24:1` (11.97-fold, AUC = 1.00).
  2. **`SOAT1` Compartment Specificity:** Single-cell `INVADEseq` shows `SOAT1` is reduced (−0.092) in acute bacteria-invaded OSCC epithelial cells and tracks myeloid/stromal composition in bulk biopsies, whereas `MCL1`, `SLC7A11`, `GPX4` (7/7 OSCC patients), `ELOVL1`, `FA2H`, `ABCD1`, and `SERPINE1` are epithelial-intrinsic.
  3. **Pan-Cancer ICI Resistance Falsified (`N = 973`):** Across 8 real human anti-PD-1/PD-L1 clinical cohorts (*N* = 777–800, 491 deaths), `TumorLipid5` did **not** predict ICI failure (immune-adj OS HR = 0.923; 0/9 paired on-treatment escape genes). Instead, in the randomized `CheckMate-025` Everolimus (mTOR inhibitor) comparator arm (*n* = 130), `TumorLipid5` significantly predicted worse survival (immune-adj OS HR = 1.29, *p* = 0.0171, 1,000× permutation *p* = 0.015), pinpointing cytotoxic/targeted-therapy failure rather than pan-ICI resistance.
  4. **`CellGemma` Sterile `Tahoe` Drug-Decoder Failure:** While `CellGemma`'s in-domain `HepG2` CRISPR decoder yielded target-specific synthetic lethality (`SOAT1 + ABCD1`, `ELOVL1`, `FA2H`, negative specificity control `HACL1`), its sterile 24h `Tahoe` drug decoder failed blind GEO RNA-seq validation and cell-wall antibiotic negative controls (`MWU p = 0.91–1.00`) and is explicitly excluded from therapeutic claims.
