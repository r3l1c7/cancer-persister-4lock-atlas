import os, gzip, json, time
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import wilcoxon, t as t_dist
from scipy.spatial import cKDTree

BASE = r".\invadeseq_lform_audit"
MAT_DIR = os.path.join(BASE, "matrices")
BAC_CSV = os.path.join(BASE, "headneck_gex_16s_mix_dedup_updated.csv")
OUT_JSON = os.path.join(BASE, "invadeseq_step7_oscc11_12_pemt_controlled.json")

PATIENTS = [("OSCC_11", "sample_OSCC_11"), ("OSCC_12", "sample_OSCC_12")]
EPI_MARKERS = ["EPCAM","KRT5","KRT14","KRT17","KRT6A","KRT6B","KRT16","KRT19","SFN","DSP","CDH1","CLDN4","PERP"]
STRICT_DOUBLET = ["PTPRC","TYROBP","FCER1G","AIF1","CSF3R","FCGR3B","CD14","C1QA","C1QB","CD3D","CD3E","MS4A1","CD79A","PECAM1","VWF"]
PEMT_CORE = ["LAMB3","LAMA3","TGFB1"]
PEMT_BROAD = ["LAMB3","LAMA3","LAMC2","TGFB1","SERPINE1","MMP1","VIM","SNAI2"]

TARGET_GENES = [
    # Walled / PGN / Pyroptosis
    "NOD1","NOD2","GSDMD","CASP1","IL1B","IL18","TP53","CDKN1A","BAX",
    # Stealth TLR2/6 + NF-kB + Survival
    "TLR2","TLR6","NFKBIA","NFKB2","TNFAIP3","BIRC3","MCL1","BCL2L1","CXCL1","CXCL8","CCL20",
    # Iron starvation + Redox
    "TFRC","SLC11A2","IREB2","FTH1","FTL","HMOX1","SOD2","NQO1","TXNRD1","GPX4",
    # Proliferation & RRM2
    "MKI67","TOP2A","PCNA","CDK1","CCNB1","MCM2","UBE2C","BIRC5","RRM2","RRM1","TYMS","TK1",
    # Actin / pEMT check
    "RHOA","ROCK1","ROCK2","LAMB3","LAMA3","LAMC2","TGFB1","SERPINE1","MMP1","MMP9","POSTN","CDH1",
    # Housekeeping null
    "ACTB","GAPDH","RPL13A","RPS18","B2M","HPRT1","EEF1A1",
]
PANELS = {
    "A_Walled_PGN_Pyro": ["NOD1","NOD2","GSDMD","CASP1","IL1B","IL18","TP53","CDKN1A","BAX"],
    "B_Stealth_NFkB_Surv": ["TLR2","TLR6","NFKBIA","NFKB2","TNFAIP3","BIRC3","MCL1","BCL2L1","CXCL1","CXCL8","CCL20"],
    "C_Iron_Starv_Polarity": ["TFRC","SLC11A2","IREB2"],  # positive iron-starvation sensors (separate from repressed ferritin!)
    "C2_Ferritin_Storage": ["FTH1","FTL"],                # repressed under iron starvation
    "C3_Redox_ROS": ["HMOX1","SOD2","NQO1","TXNRD1","GPX4"],
    "D_Prolif_RRM2": ["MKI67","TOP2A","PCNA","CDK1","CCNB1","MCM2","UBE2C","BIRC5","RRM2","RRM1","TYMS","TK1"],
    "Z_Housekeeping": ["ACTB","GAPDH","RPL13A","RPS18","B2M","HPRT1","EEF1A1"],
}

def partial_ols(Y, x, C):
    N, G = Y.shape
    df = N - C.shape[1] - 1
    Q, _ = np.linalg.qr(C, mode="reduced")
    xr = x - Q @ (Q.T @ x)
    Yr = Y - Q @ (Q.T @ Y)
    xx = float(xr @ xr)
    beta = (xr @ Yr) / xx
    s2 = np.sum((Yr - np.outer(xr, beta)) ** 2, axis=0) / df
    t_stat = beta / np.sqrt(np.maximum(s2 / xx, 1e-18))
    return beta, t_stat, 2.0 * t_dist.sf(np.abs(t_stat), df)

def match_4d(df_sub, pos_mask, neg_mask, use_pemt=True, caliper=0.85):
    pos_idx = np.where(pos_mask)[0]
    neg_idx = np.where(neg_mask)[0]
    if len(pos_idx) < 5 or len(neg_idx) < 5:
        return np.array([], dtype=int), np.array([], dtype=int)
    cols = [np.log10(df_sub["umi"].values), np.log10(df_sub["nfeat"].values), df_sub["pct_mt"].values]
    if use_pemt:
        cols.append(df_sub["pemt_core"].values)
    F = np.column_stack(cols)
    Z = (F - F.mean(axis=0)) / np.maximum(F.std(axis=0), 1e-6)
    Z[:, 0] *= 1.5
    Z[:, 1] *= 1.5
    if use_pemt:
        Z[:, 3] *= 1.5
    tree = cKDTree(Z[neg_idx])
    k = min(80, len(neg_idx))
    dists, nbrs = tree.query(Z[pos_idx], k=k)
    if k == 1:
        dists, nbrs = dists[:, None], nbrs[:, None]
    order = np.argsort(dists[:, 0])
    used, pm, nm = set(), [], []
    for oi in order:
        for j in range(k):
            ni = int(nbrs[oi, j])
            if ni not in used and dists[oi, j] < caliper:
                used.add(ni)
                pm.append(int(pos_idx[oi]))
                nm.append(int(neg_idx[ni]))
                break
    return np.array(pm, dtype=int), np.array(nm, dtype=int)

def main():
    t0 = time.time()
    bac_df = pd.read_csv(BAC_CSV)
    bac_df["sample"] = bac_df["barcode"].str.rsplit("_", n=1).str[0]
    bac_df["tot"] = bac_df[[c for c in bac_df.columns if c not in ("barcode","sample")]].sum(axis=1)
    bac_df["cb16"] = bac_df["barcode"].str.rsplit("_", n=1).str[-1].str.replace("-1", "", regex=False)

    track = sorted(set(TARGET_GENES) | set(PEMT_BROAD) | {"CCL4","NLRP3"})
    tg2i = {g: i for i, g in enumerate(track)}

    metas, Ys = [], []
    for pat, pref in PATIENTS:
        pdir = os.path.join(MAT_DIR, pat)
        with gzip.open(os.path.join(pdir, "counts.mtx.gz"), "rb") as f:
            X = mmread(f).tocsr().astype(np.float32)
        bcs = [ln.strip() for ln in open(os.path.join(pdir, "barcodes.txt"))]
        genes = [ln.strip() for ln in open(os.path.join(pdir, "genes.txt"))]
        g2i = {g: i for i, g in enumerate(genes)}
        umi = np.asarray(X.sum(axis=1)).ravel()
        nfeat = np.asarray((X > 0).sum(axis=1)).ravel()
        mt_idx = [i for i, g in enumerate(genes) if g.startswith("MT-")]
        pct_mt = 100.0 * np.asarray(X[:, mt_idx].sum(axis=1)).ravel() / np.maximum(umi, 1.0)
        Xn = X.multiply((10000.0 / np.maximum(umi, 1.0)).astype(np.float32)[:, None]).tocsr()
        Xn.data = np.log1p(Xn.data)

        epi_s = np.asarray(Xn[:, [g2i[g] for g in EPI_MARKERS if g in g2i]].mean(axis=1)).ravel()
        strict_sum = np.asarray(X[:, [g2i[g] for g in STRICT_DOUBLET if g in g2i]].sum(axis=1)).ravel()
        amb_ok = (X[:, g2i["LYZ"]].toarray().ravel() <= 1) & (X[:, g2i["CD68"]].toarray().ravel() <= 1) & (X[:, g2i["COL1A1"]].toarray().ravel() <= 1) & (X[:, g2i["COL1A2"]].toarray().ravel() <= 1)
        clean_epi = (umi >= 500) & (umi <= 40000) & (nfeat >= 300) & (pct_mt < 20.0) & (epi_s >= 1.4) & (strict_sum == 0) & amb_ok

        sub = bac_df[bac_df["sample"] == pref].set_index("cb16")
        tot_map = sub["tot"].to_dict()
        fn_map = sub["Fusobacterium"].to_dict()
        bac = np.array([int(tot_map.get(bc, 0)) for bc in bcs], dtype=np.int32)
        fn = np.array([int(fn_map.get(bc, 0)) for bc in bcs], dtype=np.int32)

        idx = np.where(clean_epi)[0]
        Y_sub = Xn[idx, :][:, [g2i[g] for g in track]].toarray().astype(np.float32)
        pemt_core = Y_sub[:, [tg2i[g] for g in PEMT_CORE]].mean(axis=1)
        pemt_broad = Y_sub[:, [tg2i[g] for g in PEMT_BROAD]].mean(axis=1)
        metas.append(pd.DataFrame({
            "patient": pat, "umi": umi[idx], "nfeat": nfeat[idx], "pct_mt": pct_mt[idx],
            "bac_umi": bac[idx], "fn_umi": fn[idx], "pemt_core": pemt_core, "pemt_broad": pemt_broad,
        }))
        Ys.append(Y_sub)

    M = pd.concat(metas, ignore_index=True)
    Y = np.vstack(Ys)
    print(f"=== OSCC_11 + OSCC_12 CLEAN DOUBLET-FREE SINGLET MALIGNANT EPI: N={len(M)} ===")
    for p in ["OSCC_11", "OSCC_12"]:
        mp = M[M["patient"] == p]
        print(f"  {p}: total={len(mp):4d} | bac==0: {(mp['bac_umi']==0).sum():3d} | 1-4(soup gray): {((mp['bac_umi']>=1)&(mp['bac_umi']<=4)).sum():3d} | >=5(above-soup): {(mp['bac_umi']>=5).sum():3d} | >=10: {(mp['bac_umi']>=10).sum():3d}")

    out = {"counts": M.groupby("patient")["bac_umi"].agg(n="count", bac0=lambda s: int((s==0).sum()), bac5=lambda s: int((s>=5).sum())).to_dict(orient="index")}

    # =========================================================================
    # TEST A: STRICT BINARY ABOVE-SOUP (bac >= 5 UMI vs bac == 0, dropping 1-4 UMI soup gray zone!)
    # Compare Base covariates (Patient + depth + %MT) vs +pEMT_core vs +pEMT_broad!
    # =========================================================================
    mask_bin = (M["bac_umi"].values == 0) | (M["bac_umi"].values >= 5)
    Mb = M.iloc[np.where(mask_bin)[0]].reset_index(drop=True)
    Yb = Y[mask_bin]
    xb = (Mb["bac_umi"].values >= 5).astype(np.float64)

    lu, lf, mt = np.log10(Mb["umi"].values), np.log10(Mb["nfeat"].values), Mb["pct_mt"].values
    p12 = (Mb["patient"].values == "OSCC_12").astype(np.float64)
    C_base  = np.column_stack([np.ones(len(Mb)), p12, lu, lu**2, lf, lf**2, mt])
    C_pemt3 = np.column_stack([C_base, Mb["pemt_core"].values])
    C_pemt8 = np.column_stack([C_base, Mb["pemt_broad"].values])

    print("\n" + "="*105)
    print(f"TEST A: OSCC_11 + OSCC_12 ABOVE-SOUP (bac>=5 [n={int(xb.sum())}] vs bac==0 [n={int((xb==0).sum())}], DROPPING 1-4 UMI SOUP)")
    print("        Comparing: (1) Base [Patient+Depth+%MT] vs (2) +pEMT_core [LAMB3+LAMA3+TGFB1] vs (3) +pEMT_broad [8-gene]")
    print("="*105)
    # First check if bac>=5 correlates with pEMT_core itself in OSCC_11+12!
    bp_pemt, tp_pemt, pp_pemt = partial_ols(Mb[["pemt_core","pemt_broad"]].values, xb, C_base)
    print(f"  Check bac>=5 -> pEMT_core: beta={bp_pemt[0]:+.4f} t={tp_pemt[0]:+.2f} (p={pp_pemt[0]:.2e}) | "
          f"pEMT_broad: beta={bp_pemt[1]:+.4f} t={tp_pemt[1]:+.2f} (p={pp_pemt[1]:.2e})")

    Pmat_b = np.column_stack([Yb[:, [tg2i[g] for g in gl]].mean(axis=1) for gl in PANELS.values()])
    b0, t0s, p0s = partial_ols(Pmat_b, xb, C_base)
    b1, t1s, p1s = partial_ols(Pmat_b, xb, C_pemt3)
    b2, t2s, p2s = partial_ols(Pmat_b, xb, C_pemt8)
    print(f"\n  {'Panel (bac>=5 vs bac==0)':25s} | {'Base t (p)':>18s} | {'+pEMT_core t (p)':>18s} | {'+pEMT_broad t (p)':>18s}")
    out["testA_binary_panels"] = {}
    for j, pn in enumerate(PANELS):
        print(f"  {pn:25s} | {t0s[j]:+6.2f} ({p0s[j]:8.2e}) | {t1s[j]:+6.2f} ({p1s[j]:8.2e}) | {t2s[j]:+6.2f} ({p2s[j]:8.2e})")
        out["testA_binary_panels"][pn] = {"base_t": round(float(t0s[j]), 2), "base_p": float(p0s[j]),
                                          "pemt3_t": round(float(t1s[j]), 2), "pemt3_p": float(p1s[j]),
                                          "pemt8_t": round(float(t2s[j]), 2), "pemt8_p": float(p2s[j])}

    # Key genes in Test A
    gb0, gt0, gp0 = partial_ols(Yb, xb, C_base)
    gb1, gt1, gp1 = partial_ols(Yb, xb, C_pemt3)
    gb2, gt2, gp2 = partial_ols(Yb, xb, C_pemt8)
    focus = ["NOD1","NOD2","GSDMD","IL1B","TLR6","NFKBIA","TNFAIP3","BIRC3","CXCL1","CXCL8",
             "TFRC","SLC11A2","IREB2","FTH1","FTL","SOD2","HMOX1",
             "MKI67","TOP2A","UBE2C","RRM2","RRM1","TYMS","RHOA","ROCK1","LAMB3","LAMA3","TGFB1","SERPINE1","MMP9","ACTB","GAPDH"]
    print(f"\n  {'Gene (bac>=5 vs bac==0)':25s} | {'Base beta / t (p)':>25s} | {'+pEMT_core t (p)':>18s} | {'+pEMT_broad t (p)':>18s}")
    out["testA_binary_genes"] = {}
    for g in focus:
        i = tg2i[g]
        out["testA_binary_genes"][g] = {"base_beta": round(float(gb0[i]), 4), "base_t": round(float(gt0[i]), 2), "base_p": float(gp0[i]),
                                        "pemt3_beta": round(float(gb1[i]), 4), "pemt3_t": round(float(gt1[i]), 2), "pemt3_p": float(gp1[i]),
                                        "pemt8_t": round(float(gt2[i]), 2), "pemt8_p": float(gp2[i])}
        print(f"  {g:25s} | {gb0[i]:+7.3f} {gt0[i]:+6.2f} ({gp0[i]:8.2e}) | {gt1[i]:+6.2f} ({gp1[i]:8.2e}) | {gt2[i]:+6.2f} ({gp2[i]:8.2e})")

    # =========================================================================
    # TEST B: CONTINUOUS log1p(bac_umi) & Capture-Norm Bac/UMI ACROSS ALL OSCC_11+12 SINGLET EPI (N=821) WITH +pEMT_core!
    # =========================================================================
    lu_a, lf_a, mt_a = np.log10(M["umi"].values), np.log10(M["nfeat"].values), M["pct_mt"].values
    p12_a = (M["patient"].values == "OSCC_12").astype(np.float64)
    Ca_base = np.column_stack([np.ones(len(M)), p12_a, lu_a, lu_a**2, lf_a, lf_a**2, mt_a])
    Ca_pemt = np.column_stack([Ca_base, M["pemt_core"].values])
    xa_log = np.log1p(M["bac_umi"].values.astype(np.float64))
    xa_conc = np.log1p(1000.0 * M["bac_umi"].values.astype(np.float64) / M["umi"].values.astype(np.float64))

    print("\n" + "="*105)
    print(f"TEST B: ALL OSCC_11 + OSCC_12 SINGLET EPI (N={len(M)}) — CONTINUOUS log1p(bac) & Bac/UMI CONTROLLING FOR +pEMT_core")
    print("="*105)
    Pmat_a = np.column_stack([Y[:, [tg2i[g] for g in gl]].mean(axis=1) for gl in PANELS.values()])
    _, ta_b, pa_b = partial_ols(Pmat_a, xa_log, Ca_base)
    _, ta_p, pa_p = partial_ols(Pmat_a, xa_log, Ca_pemt)
    _, tc_p, pc_p = partial_ols(Pmat_a, xa_conc, Ca_pemt)
    # Per-patient OSCC_11 vs OSCC_12 with +pEMT_core
    per_pat = {}
    for pat in ["OSCC_11", "OSCC_12"]:
        pm = (M["patient"].values == pat)
        Cp = np.column_stack([np.ones(pm.sum()), lu_a[pm], lu_a[pm]**2, lf_a[pm], mt_a[pm], M["pemt_core"].values[pm]])
        _, tp, _ = partial_ols(Pmat_a[pm], xa_log[pm], Cp)
        per_pat[pat] = {pn: round(float(tp[j]), 2) for j, pn in enumerate(PANELS)}

    out["testB_cont_panels"] = {}
    for j, pn in enumerate(PANELS):
        print(f"  {pn:25s} | logBac Base t={ta_b[j]:+5.2f} -> +pEMT t={ta_p[j]:+5.2f} (p={pa_p[j]:.2e}) | Bac/UMI +pEMT t={tc_p[j]:+5.2f} (p={pc_p[j]:.2e}) | 11/12={per_pat['OSCC_11'][pn]:+.2f}/{per_pat['OSCC_12'][pn]:+.2f}")
        out["testB_cont_panels"][pn] = {"base_t": round(float(ta_b[j]), 2), "pemt_t": round(float(ta_p[j]), 2), "pemt_p": float(pa_p[j]),
                                        "conc_pemt_t": round(float(tc_p[j]), 2), "conc_pemt_p": float(pc_p[j]),
                                        "oscc11_t": per_pat["OSCC_11"][pn], "oscc12_t": per_pat["OSCC_12"][pn]}

    _, tga_b, pga_b = partial_ols(Y, xa_log, Ca_base)
    _, tga_p, pga_p = partial_ols(Y, xa_log, Ca_pemt)
    _, tgc_p, pgc_p = partial_ols(Y, xa_conc, Ca_pemt)
    print("\n  Key Genes (Continuous OSCC_11+12, controlling for Patient + Depth + %MT + pEMT_core):")
    out["testB_cont_genes"] = {}
    for g in ["NOD1","NOD2","TLR6","NFKBIA","TNFAIP3","BIRC3","CXCL1","TFRC","SLC11A2","FTH1","FTL","SOD2","MKI67","TOP2A","UBE2C","RRM2","RRM1","TYMS","RHOA","ROCK1","ACTB","GAPDH"]:
        i = tg2i[g]
        out["testB_cont_genes"][g] = {"base_t": round(float(tga_b[i]), 2), "pemt_t": round(float(tga_p[i]), 2), "pemt_p": float(pga_p[i]),
                                      "conc_pemt_t": round(float(tgc_p[i]), 2), "conc_pemt_p": float(pgc_p[i])}
        print(f"    {g:10s} | logBac Base t={tga_b[i]:+5.2f} -> +pEMT t={tga_p[i]:+5.2f} (p={pga_p[i]:8.2e}) | Bac/UMI +pEMT t={tgc_p[i]:+5.2f} (p={pgc_p[i]:8.2e})")

    # =========================================================================
    # TEST C: 1:1 WITHIN-PATIENT EXACT MATCHING ON [UMI, nFeat, %MT, pEMT_core] FOR bac>=5 vs bac==0!
    # =========================================================================
    pm_all, nm_all = [], []
    for pat in ["OSCC_11", "OSCC_12"]:
        idx_p = np.where(M["patient"].values == pat)[0]
        Mp = M.iloc[idx_p].reset_index(drop=True)
        pi, ni = match_4d(Mp, Mp["bac_umi"].values >= 5, Mp["bac_umi"].values == 0, use_pemt=True, caliper=1.0)
        if len(pi) > 0:
            pm_all.append(Y[idx_p[pi]])
            nm_all.append(Y[idx_p[ni]])
            print(f"\n  [4D Matched {pat}] bac>=5 vs bac==0 pairs={len(pi)} | pEMT_core: {Mp['pemt_core'].values[pi].mean():.2f} vs {Mp['pemt_core'].values[ni].mean():.2f} | medUMI: {np.median(Mp['umi'].values[pi]):.0f} vs {np.median(Mp['umi'].values[ni]):.0f}")
    if pm_all:
        Ep, En = np.vstack(pm_all), np.vstack(nm_all)
        D = Ep - En
        print(f"\n=== TEST C: 1:1 4D-MATCHED (UMI + nFeat + %MT + pEMT_core) ABOVE-SOUP bac>=5 vs bac==0 (N={len(D)} pairs) ===")
        out["testC_4d_matched"] = {"n_pairs": int(len(D)), "panels": {}, "genes": {}}
        for pn, gl in PANELS.items():
            dv = D[:, [tg2i[g] for g in gl]].mean(axis=1)
            _, pw = wilcoxon(dv) if np.any(dv != 0) else (0.0, 1.0)
            print(f"  [PANEL] {pn:24s}: Δ={dv.mean():+.4f} (Wilc p={pw:.2e})")
            out["testC_4d_matched"]["panels"][pn] = {"delta": round(float(dv.mean()), 4), "p": float(pw)}
        for g in ["NOD1","TLR6","NFKBIA","TNFAIP3","BIRC3","TFRC","SLC11A2","FTH1","FTL","SOD2","MKI67","TOP2A","UBE2C","RRM2","RRM1","TYMS","ACTB","GAPDH"]:
            dv = D[:, tg2i[g]]
            _, pw = wilcoxon(dv) if np.any(dv != 0) else (0.0, 1.0)
            out["testC_4d_matched"]["genes"][g] = {"delta": round(float(dv.mean()), 4), "p": float(pw)}
            if pw < 0.15 or g in ("TFRC","SLC11A2","FTH1","RRM2","TNFAIP3","NOD1","MKI67","TOP2A"):
                print(f"    {g:10s}: Δ={dv.mean():+.4f} (Wilc p={pw:.2e})")

    out["runtime_sec"] = round(time.time() - t0, 1)
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSTEP 7 COMPLETE in {out['runtime_sec']}s -> {OUT_JSON}")

if __name__ == "__main__":
    main()
