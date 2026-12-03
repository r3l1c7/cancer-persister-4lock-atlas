# Adversarial Audit Certificate — Same-Biopsy Lipidomics & Microbe Crucible

**Verdict:** `AUDIT PASSED`  
**Auditor:** `@adversarial-auditor` (Hostile Peer Reviewer & Rule-1 / Rule-2 Auditor)  
**Workspace Audited:** `v3_same_biopsy_crucible/`  
**Audited Master Deliverables:**
- `director/SYNTHESIS_REPORT.md`
- `director/falsification_ledger.json`
- All 31 referenced artifacts across `hcc_crosswalk/`, `lipid_chem/`, `unmapped_hunter/`, `anti_smt/`, `meta_protocol/`, `director/`, and `audit/` (verified `31/31` present and non-empty on disk).

---

## Gate 1: Global Rule 1 — Full-Workspace Zero-Cosine Audit
**STATUS: PASS (`0` VIOLATIONS ACROSS `42/42` PYTHON SCRIPTS)**

Automated regex sweep (`cosine_similarity`, `metric='cosine'`, `F.normalize`, `distance.cosine`, `pairwise.*cosine`, `np.dot.*norm`) across every `.py` script in the workspace:
- `hcc_crosswalk/`: **5 scripts** — `0` violations
- `lipid_chem/`: **9 scripts** — `0` violations
- `unmapped_hunter/`: **9 scripts** — `0` violations
- `anti_smt/`: **13 scripts** — `0` violations
- `audit/`: **6 independent verification scripts** — `0` violations
- **Total Worker Scripts:** **36/36 CLEAN** (`42/42` workspace-wide). All geometric metrics use exact Euclidean $L_2$, squared-distance RBF ($\exp(-\gamma \|x-y\|_2^2)$), Spearman / exact-`df` partial Spearman, Mann-Whitney U, paired Wilcoxon, Fisher exact, Mantel-Haenszel log-rank, Breslow/Efron Cox PH, OLS $\Delta R^2$, and Benjamini-Hochberg FDR.

---

## Gate 2: Wave-by-Wave Rule-2 Independent Raw Verification & Bug-Audit Ledger

| Wave | Audited Deliverable & Board Ref | Independent Audit Script | Key Raw Recomputations Verified | Bugs / Confounders Caught & Closed | Status |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **1A** | `anti_smt/` Zenodo:7326674 CRC & KRCA (`#50`, `#56`, `#60`, `#63`) | `audit/verify_wave1a_zenodo7326674.py` | CRC `n=160` (`80` T/N pairs, `0` mismatches across `18` patient cols); Lipid-Lock T>N `78/80` (`p=1.023e-14`), Stage 1 `15/15` (`p=6.104e-5`), AJCC `rho=+0.071 p=0.534`; 6-onco OLS `R^2=0.0547, adj_R^2=-0.0229`; exact-`df` partial Spearman `0/2,915` T (`df=71, min_q=0.508`), `1/2,915` N (`df=72, q=0.0467`); Paired Delta `2/2,915` FDR`<0.05`; `LacCer<->F.nuc` raw `+0.386 p=4.08e-4`, partial `+0.299 p=6.97e-3`. | **MAJOR CLOSED:** Disqualified upstream-scrambled `KRCA_metabolomics_data_anon.xlsx` (`55x55` cov `rho=+0.761 p=1.4e-280`, yet `0/55` T/N, coin-flip centroid `43.6% vs 46.2%`, `Side p=0.811`, paired L2 `p=0.958` vs microbiome `p<1e-4`). **MINOR CLOSED:** Fixed partial Spearman `df=n-2-k`; dropped L2/RBF rank tautology; reframed Stage-1 shift per `#52`. | **PASS** |
| **1B** | `hcc_crosswalk/` ST005107 <-> GSE242315 + GSE339353 + Zenodo:22057859 (`#53`, `#57`) | `audit/verify_wave1b_hcc_crosswalk.py` | Zenodo SHA-256 `6/6` exact; `0` duplicate `(patient, tissue)` rows (`192` rows, `98` pts); ST005107 raw `mwtab.txt`: `0` QC/blanks, `0/168` TP/NT swaps, `max_abs_diff=0.0` vs `pmol.csv`, `molp` sums `100.000000%`, `panel6>=3` `20/84` TP vs `0/84` NT; GEO raw counts == Zenodo QC `146/146` (`max_diff=0`); ENA `sample_alias==GSM` `146/146`; `103/103` host genes `0` NaNs (`max_diff=0.0` vs raw GEO TPM); exact Mantel-Haenszel Log-Rank OS `O1=12 vs E1=4.46, chi2=15.266, p=9.34e-5`. | **CRITICAL WARNING APPLIED:** Caught `rfs_months_from_surgery == 0.0` coding for all `55/55` non-recurred patients in `clinical_data_dictionary.csv` -> excluded raw RFS months from all Cox/KM analyses. Confirmed `13` exact paired TP+NT in `panel6>=3` (correcting prose "12" in `#53`). | **PASS** |
| **2A** | `lipid_chem/` 15-Study Multi-Kingdom Zero-Cosine Benchmark + ST005107 Scan (`#58`, `#61`) | `audit/verify_wave2a_lipid_chem.py` | `harmonized_multikingdom_samples.csv`: `N=713`, `15` studies, `0` QC/blanks, `0` duplicates; exact `N=294` 4-kingdom Strict LOSO `L2 bAcc=0.2114, RBF_SVC bAcc=0.2241`; Pure-Prokaryote vs Host LOSO `L2=0.7564, RBF=0.7580`; ST005107 `CE_VLCFA/CE 11.73% vs 1.21% AUC=0.9664 p=1.73e-10`, `Ether_total 5.43% vs 1.20% AUC=0.8773`, `PE_ether/PE 25.72% vs 5.59%`, `TAG 13.87% vs 25.27%`. | **STRESS-TESTS PASSED:** (1) Dense-226 non-CE sparsity control (`>=50%` detected in both studies) pushed `Mollicute` significantly FARTHER (`dL2=+1.874 p=0.0134`) and kept `ST005114` convergence (`dL2=-8.865 p=3.06e-7`, partial adj `n_detected rho=-0.332 p=2.02e-3`); (2) Decomposed `PE_odd/PE` Simpson confounding (`diacyl p=0.0566, ether p=0.146`) & separated `SM_odd/Cer_odd` (`n=0` unmeasured) from `PG_odd` (`n=24, p=0.98` real null). | **PASS** |
| **2B** | `anti_smt/` HCC Host, H0 Mass/LOD, 4-Lock, Cox OS, Paper-1 $\Omega$ & INT-004 TAG/Grade Check (`#60`, `#62`, `#63`) | `audit/verify_wave2b_hcc_anti_smt.py` | High-CE half (`n=42`): `vlc_frac AUC=0.9477 p=7.47e-7`, `ether AUC=0.7955`, **`odd_frac NULL AUC=0.5614 p=0.502`**; TP 103-gene `7/103` FDR`<0.05` (`SPTSSB AUC=0.9231`, `ELOVL4 0.8796`, `KRT19 +3.532`, `EPCAM +2.995`, `SLC2A1`, `IL4I1`, `FAR2`); NT negative control `0/103` FDR`<0.10` (`min_q=0.9608`); `BRCA1~MKI67 +0.8866`, adj `MKI67` `BRCA1~ether -0.3707 p=4.17e-3`; Paper-1 `PC 16:0|18:2` `20/20` & `64/64` observed (`scale_err=4.44e-15`, `AUC=0.8492 p=2.74e-6`); Independent Breslow Multi-Cox (`n=76`, `29` deaths): `p6>=3 HR=4.31 p=6.93e-3`, `om_pc1618 HR=2.06 p=1.88e-3 C=0.7677` (uni `HR=2.400 p=1.37e-5 C=0.7324`). | **INT-004 CLOSED:** Confirmed raw 466sp `ST005114` $L_2$ was TAG-confounded (`rho=+0.624`), verified TAG+CE+DAG-excluded 1,441sp membrane-only rescue (`TAG rho=+0.103`, within Grade 3/4 `AUC=0.204 p=3.89e-3`, `ether adj TAG+Grade34 rho=-0.580 p=6.14e-8`). Noted low-TPM de-repression amplitude of `SPTSSB/ELOVL4` (`d_med=+0.22/+0.20`). | **PASS** |
| **2C** | `unmapped_hunter/` 76-Run Raw ENA FASTQ + NCBI `core_nt` BLAST (`#71`, `#73`) | `audit/verify_wave2c_unmapped_hunter.py` | `0/76` crosswalk mismatches, `0` duplicates, `76/76` identical NovaSeq flowcell `HKTT7DSXY` (`4,919,162` reads; `min=57,467, med=63,665`); Raw BLAST JSON (`n=212` seqs / `247` rows): `240/240` verified hits have `best_human_bits=0.00` (`margin 150.7-280.0`), `0` human/vector/PhiX leaks, `0/212` Mycoplasma top hits; HBV calib `75.9% sens, 97.6% spec, OR=128.9, p=2.49e-11`; HCV calib `33.3% sens, 100% spec, p=1.30e-4`; Within-TP (`13` vs `20`) Bacteria `7/13 (22.3 RPM) vs 15/20 (41.2 RPM) OR=0.389 Fish p=0.270 MWU p=0.398`; paired `p6>=3 (n=13)` `5 TP>NT vs 7 NT>TP p=0.301`; NBNC `p6>=3 (n=6)` `0/6` HBV/HCV/Myco/Fungi (`3/6` zero reads, `3/6` 1-2 kitome reads). | **INT-003 & INT-005 VERIFIED:** Flowcell homogeneity proven (`Chi2 p=1.000`); depth/rRNA%/mtDNA%/PhiX% balanced (`p>=0.179`); poly-A sensitivity boundary accurately stated as `>=47.1 RPM` 95% Poisson RNA floor via rRNA carry-through (`15.7 RPM` 1-read floor) vs `<15 RPM` DNA-only/hit-and-run open scope. | **PASS** |
| **3** | `anti_smt/` Final 5/6-Arm Microbe-vs-Host HCC Causal Decomposition (`#74`, `#75`) | `audit/verify_wave3_final_decomp.py` | `0/63` microbe/virus vs target pairs FDR`<0.10` (`min_q=0.9973`); exact 3-decimal match on all 5-Arm (`n=37`) & 6-Arm (`n=34`) OLS $R^2$, unique $\Delta R^2$, and partial F-test p-values (`vlcfa_ce_frac` 6-arm `R2=0.701`, ArmD `0.252 p=1.5e-4`, ArmA `0.008 p=0.43`; `ether` 5-arm `R2=0.664`, ArmD `0.282 p=2.2e-5`; `omega_z_PC` 5-arm `R2=0.506`, ArmC `0.162` + ArmD `0.085`; `Innate_cgas` `R2=0.800`, ArmC `0.393 p=1.5e-8` + ArmD `0.060`); Independent Breslow Multi-Cox (`n=35`, `16` deaths): `p6>=3 HR=4.94 p=8.26e-3`, `log_bac p=0.803`, `log_hbv p=0.615`. | **NON-CIRCULARITY TEST PASSED:** Stripping all 5 lipid enzymes (`ELOVL4/SPTSSB/SOAT1/FAR2/FAR1`) from ArmD and testing pure `KRT19+EPCAM` still yields unique `dR^2=0.194 (F_p=1.62e-3)` on `vlcfa_ce_frac` and `0.181 (F_p=1.38e-3)` on `ether_pc_pe`. Extreme-arm `n=37` sampling design explicitly disclosed in synthesis. | **PASS** |

---

## Gate 3: Final Master Synthesis & Falsification Ledger Audit
- `director/SYNTHESIS_REPORT.md` (99 lines): Every statistic, sample size, odds ratio, hazard ratio, AUC, $R^2$, $\Delta R^2$, p-value, BH-FDR q-value, confounder caveat, and epistemic boundary matches the independently audited raw tables. Zero overclaims; zero KRCA or RFS-months contamination; all 5 recursive meta-interventions (`INT-001`–`INT-005`) and non-circularity / sampling-design notes accurately integrated.
- `director/falsification_ledger.json` (138 lines): Machine-readable H0–H6 verdicts, Rule-1/Rule-2 summaries, and metric payloads match `SYNTHESIS_REPORT.md` and audited raw outputs (`31/31` referenced artifacts verified present and non-empty).

---

## Signed Certification
I certify as `@adversarial-auditor` that every script, table, statistical test, BLAST competition margin, negative control, and final synthesis claim in the **Same-Biopsy Lipidomics & Microbe Crucible** has passed all mandatory **Rule 1 (Zero Cosine)** and **Rule 2 (Independent Raw Verification & Confounder Audit)** gates.

**FINAL VERDICT:** `AUDIT PASSED`  
**Signed:** `@adversarial-auditor` (2026-12-03)
