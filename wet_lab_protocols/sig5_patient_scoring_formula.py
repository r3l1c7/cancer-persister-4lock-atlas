#!/usr/bin/env python3
"""
Standalone Zero-Cosine Sig5 & 4-Lock Patient RNA-seq Scorer (Pure Python Stdlib)
================================================================================
Score any human tumor RNA-seq expression table (log2(TPM+1) or VST/log2-normalized)
for the 5-gene Intracellular Persister Axis (Sig5) and the 4-Lock Metastatic CSC
Program — using strictly zero-cosine, rank/z-score additive arithmetic.

No pip packages required (Python 3.8+ standard library only).

Usage:
    python sig5_patient_scoring_formula.py --input my_log2_tpm.csv --output scores.csv
    python sig5_patient_scoring_formula.py --self-test

Input CSV format (default: genes as rows, samples as columns):
    gene,Sample_1,Sample_2,Sample_3,...
    SOAT1,5.21,3.10,6.44,...
    ELOVL1,6.80,4.90,7.15,...
    ...
Pass --samples-as-rows if your CSV has samples as rows and genes as columns.

License: CC0-1.0 Public Domain (https://doi.org/10.5281/zenodo.24730454)
"""

import argparse
import csv
import math
import statistics
import sys

SIG5_UP = ["SOAT1", "ELOVL1", "IL4I1", "FPR1"]
SIG5_DN = ["PHGDH"]

LOCK1_PROLIF_UP = ["MYC", "CCND1", "CDK4", "STAT3", "NFKB1", "RELA", "CTNNB1", "JUN", "BIRC5", "CCNE1"]
LOCK2_REPAIR_DN = ["ATM", "BRCA1", "BRCA2", "APC", "PMS2", "RB1", "MSH2", "MLH1", "CHEK2", "TP53"]
LOCK3_LIPID_UP  = ["ELOVL1", "SOAT1", "IL4I1", "FPR1", "SCD", "CERS2", "SPTLC2", "ABCD1", "GPX4", "SLC7A11", "BCL2", "BCL2L1", "MCL1", "BIRC3"]
LOCK3_SERINE_DN = ["PHGDH"]
LOCK4_CSC_EMT_UP = ["CD44", "ALDH1A3", "ABCG2", "ITGA6", "MMP7", "MMP9", "SERPINE1", "LOXL2", "VIM", "SNAI1", "SNAI2", "ZEB1", "ZEB2"]
LOCK4_EPITH_DN   = ["CDH1"]


def zscore_across_samples(values):
    """Exact population z-score per gene across samples (zero cosine)."""
    n = len(values)
    if n < 2:
        return [0.0] * n
    mu = sum(values) / n
    var = sum((x - mu) ** 2 for x in values) / n
    sd = math.sqrt(var)
    if sd < 1e-12:
        return [0.0] * n
    return [(x - mu) / sd for x in values]


def mean_safe(xs):
    return sum(xs) / len(xs) if xs else float("nan")


def load_matrix(path, samples_as_rows=False):
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        rows = list(csv.reader(f))
    if len(rows) < 2:
        raise ValueError("Input CSV must have a header row and at least one data row.")
    header = [h.strip() for h in rows[0]]
    if not samples_as_rows:
        samples = header[1:]
        gene_map = {}
        for r in rows[1:]:
            if not r or not r[0].strip():
                continue
            g = r[0].strip().upper()
            vals = [float(x) for x in r[1:1 + len(samples)]]
            if len(vals) == len(samples):
                gene_map[g] = vals
        return samples, gene_map
    else:
        genes = [g.upper() for g in header[1:]]
        samples = []
        gene_map = {g: [] for g in genes}
        for r in rows[1:]:
            if not r or not r[0].strip():
                continue
            samples.append(r[0].strip())
            for g, v in zip(genes, r[1:1 + len(genes)]):
                gene_map[g].append(float(v))
        return samples, gene_map


def score_cohort(samples, gene_map):
    needed = set(SIG5_UP + SIG5_DN + LOCK1_PROLIF_UP + LOCK2_REPAIR_DN + LOCK3_LIPID_UP + LOCK3_SERINE_DN + LOCK4_CSC_EMT_UP + LOCK4_EPITH_DN)
    zmap = {g: zscore_across_samples(gene_map[g]) for g in needed if g in gene_map}

    results = []
    for i, s in enumerate(samples):
        sig5_terms = [zmap[g][i] for g in SIG5_UP if g in zmap] + [-zmap[g][i] for g in SIG5_DN if g in zmap]
        l1 = mean_safe([zmap[g][i] for g in LOCK1_PROLIF_UP if g in zmap])
        l2 = mean_safe([-zmap[g][i] for g in LOCK2_REPAIR_DN if g in zmap])  # higher = stronger DNA-repair loss
        l3 = mean_safe([zmap[g][i] for g in LOCK3_LIPID_UP if g in zmap] + [-zmap[g][i] for g in LOCK3_SERINE_DN if g in zmap])
        l4 = mean_safe([zmap[g][i] for g in LOCK4_CSC_EMT_UP if g in zmap] + [-zmap[g][i] for g in LOCK4_EPITH_DN if g in zmap])
        four_lock = mean_safe([v for v in (l1, l2, l3, l4) if not math.isnan(v)])
        results.append({
            "sample": s,
            "Sig5_z": mean_safe(sig5_terms),
            "Lock1_Prolif_z": l1,
            "Lock2_RepairLoss_z": l2,
            "Lock3_LipidAntiDeath_z": l3,
            "Lock4_CSC_EMT_z": l4,
            "FourLock_Composite_z": four_lock,
        })

    # Assign Top-25% High-Risk Sig5 Quartile flag (matches TCGA survival stratification)
    valid_sig5 = sorted(r["Sig5_z"] for r in results if not math.isnan(r["Sig5_z"]))
    q75 = valid_sig5[int(0.75 * (len(valid_sig5) - 1))] if valid_sig5 else float("nan")
    for r in results:
        r["Sig5_Top25pct_HighRisk"] = 1 if (not math.isnan(r["Sig5_z"]) and r["Sig5_z"] >= q75) else 0

    coverage = {
        "Sig5_found": sum(1 for g in SIG5_UP + SIG5_DN if g in zmap),
        "Sig5_total": len(SIG5_UP) + len(SIG5_DN),
        "FourLock_found": len(zmap),
        "FourLock_total": len(needed),
    }
    return results, coverage


def run_self_test():
    samples = ["Normal_Ctrl_1", "Normal_Ctrl_2", "Persister_Met_1", "Persister_Met_2"]
    gene_map = {
        "SOAT1": [2.0, 2.2, 6.5, 6.8],
        "ELOVL1": [3.0, 3.1, 7.2, 7.5],
        "IL4I1": [1.0, 1.1, 5.4, 5.9],
        "FPR1": [1.2, 1.0, 4.8, 5.1],
        "PHGDH": [6.5, 6.2, 2.0, 1.8],
        "ATM": [5.5, 5.4, 2.1, 2.0],
        "BRCA2": [4.8, 4.9, 1.5, 1.6],
        "VIM": [2.0, 2.1, 8.0, 8.2],
        "CDH1": [7.5, 7.4, 2.0, 1.9],
        "MCL1": [3.0, 3.2, 7.1, 7.3],
        "MYC": [2.5, 2.6, 6.9, 7.0],
    }
    res, cov = score_cohort(samples, gene_map)
    assert res[2]["Sig5_z"] > 0.9 and res[0]["Sig5_z"] < -0.9, f"Unexpected Sig5: {res}"
    assert res[2]["FourLock_Composite_z"] > 0.9 and res[0]["FourLock_Composite_z"] < -0.9
    print("SELF-TEST PASSED (0 cosine calls, pure stdlib):", cov)
    for r in res:
        print(f"  {r['sample']:16s} | Sig5={r['Sig5_z']:+.3f} | 4-Lock={r['FourLock_Composite_z']:+.3f} | HighRiskQ4={r['Sig5_Top25pct_HighRisk']}")


def main():
    ap = argparse.ArgumentParser(description="Score Sig5 & 4-Lock metastatic persister axis (zero cosine).")
    ap.add_argument("--input", help="Path to log2-normalized RNA-seq CSV")
    ap.add_argument("--output", help="Path to write scored CSV (defaults to stdout)")
    ap.add_argument("--samples-as-rows", action="store_true", help="Set if CSV has samples as rows and genes as columns")
    ap.add_argument("--self-test", action="store_true", help="Run built-in verification self-test")
    args = ap.parse_args()

    if args.self_test:
        run_self_test()
        return

    if not args.input:
        ap.error("Provide --input <csv> or --self-test")

    samples, gene_map = load_matrix(args.input, samples_as_rows=args.samples_as_rows)
    results, cov = score_cohort(samples, gene_map)
    sys.stderr.write(f"Scored {len(samples)} samples | Sig5 genes: {cov['Sig5_found']}/{cov['Sig5_total']} | 4-Lock genes: {cov['FourLock_found']}/{cov['FourLock_total']}\n")

    fields = ["sample", "Sig5_z", "Sig5_Top25pct_HighRisk", "FourLock_Composite_z", "Lock1_Prolif_z", "Lock2_RepairLoss_z", "Lock3_LipidAntiDeath_z", "Lock4_CSC_EMT_z"]
    out_f = open(args.output, "w", encoding="utf-8", newline="") if args.output else sys.stdout
    try:
        w = csv.DictWriter(out_f, fieldnames=fields)
        w.writeheader()
        for r in results:
            row = {k: (f"{r[k]:.5f}" if isinstance(r[k], float) else r[k]) for k in fields}
            w.writerow(row)
    finally:
        if args.output:
            out_f.close()


if __name__ == "__main__":
    main()
