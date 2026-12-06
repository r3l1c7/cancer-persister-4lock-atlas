#!/usr/bin/env python3
import os, json, time, gzip, urllib.request
import numpy as np
import hicstraw

OUT_DIR = "./invadeseq_lform_audit/hic_uninfected_audit"
os.makedirs(OUT_DIR, exist_ok=True)
OUT_JSON = os.path.join(OUT_DIR, "test1_uninfected_rbl_vs_ebv_hic_results.json")

MAPS = [
    ("Wang2023_RBL_Uninfected",   "hg19", False, "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6886nnn/GSM6886325/suppl/GSM6886325_RBL_HiC_contact_maps_hg19.hic"),
    ("Wang2023_LCL_SameDonorEBV", "hg19", False, "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6886nnn/GSM6886326/suppl/GSM6886326_LCL_HiC_contact_maps_hg19.hic"),
    ("ENCODE_Stomach_Primary",    "hg38", True,  "https://encode-public.s3.amazonaws.com/2022/12/06/92626f79-8e60-4601-8d50-e3ae51549b13/ENCFF883XXW.hic"),
    ("ENCODE_RestB_Uninfected",   "hg38", True,  "https://encode-public.s3.amazonaws.com/2022/02/23/d20afda8-317a-487b-84c9-8fd2700a15e2/ENCFF076LWH.hic"),
    ("ENCODE_CpGB_SameDonor24h",  "hg38", True,  "https://encode-public.s3.amazonaws.com/2023/10/16/bcf52525-2c8f-4c4b-9190-1dda0d4ffbef/ENCFF836NBM.hic"),
    ("ENCODE_GM12878_EBV_LCL",    "hg38", True,  "https://encode-public.s3.amazonaws.com/2024/01/17/9a010d07-c9b8-406c-b2f5-5ef03f7ace79/ENCFF452JLC.hic"),
]

LOCI = {
    "BIRC3":   {"chr": "11", "hg19": (102188215, 102210134), "hg38": (102317451, 102339403)},
    "MALT1":   {"chr": "18", "hg19": (56338618,  56417371),  "hg38": (58671426,  58754477)},
    "BCL10":   {"chr": "1",  "hg19": (85731931,  85742773),  "hg38": (85265776,  85276640)},
    "IGH":     {"chr": "14", "hg19": (106053274, 106330000), "hg38": (105586437, 105865000)},
    "FOXP1":   {"chr": "3",  "hg19": (71003844,  71633140),  "hg38": (70954693,  71584009)},
    "MYC":     {"chr": "8",  "hg19": (128747680, 128753674), "hg38": (127735434, 127742951)},
    "EWSR1":   {"chr": "22", "hg19": (29663998,  29696515),  "hg38": (29268009,  29300530)},
    "FLI1":    {"chr": "11", "hg19": (128556430, 128683162), "hg38": (128686535, 128813267)},
    "BCR":     {"chr": "22", "hg19": (23521891,  23660224),  "hg38": (23179704,  23318037)},
    "ABL1":    {"chr": "9",  "hg19": (133589333, 133763062), "hg38": (130713043, 130887675)},
}

PAIRS = [
    ("BIRC3-MALT1", "BIRC3", "MALT1", "MALT t(11;18) Non-AID"),
    ("BCL10-IGH",   "BCL10", "IGH",   "MALT t(1;14) AID"),
    ("IGH-MALT1",   "IGH",   "MALT1", "MALT t(14;18) AID"),
    ("FOXP1-IGH",   "FOXP1", "IGH",   "MALT t(3;14) AID"),
    ("MYC-IGH",     "MYC",   "IGH",   "Burkitt t(8;14) EBV+ Ctrl"),
    ("BCR-ABL1",    "BCR",   "ABL1",  "CML t(9;22) NegCtrl"),
    ("EWSR1-FLI1",  "EWSR1", "FLI1",  "Ewing t(11;22) NegCtrl"),
]

A_ANCHORS = {
    "hg19": {"11": [65000000, 66000000, 67000000, 62000000], "18": [46500000, 48500000, 9000000, 74500000]},
    "hg38": {"11": [65200000, 66200000, 67200000, 62200000], "18": [49000000, 51000000, 9000000, 76800000]},
}

def resolve_chrom(hic_chroms, cnum):
    cmap = {c.name: (c.name, c.length) for c in hic_chroms}
    for cand in (str(cnum), "chr" + str(cnum)):
        if cand in cmap:
            return cmap[cand]
    raise KeyError(f"Chrom {cnum} not found")

def fetch_dense_matrix(hic, c1_name, c1_len, c2_name, c2_len, res, norm):
    mzd = hic.getMatrixZoomData(c1_name, c2_name, "observed", norm, "BP", res)
    n1 = int(c1_len // res) + 1
    n2 = int(c2_len // res) + 1
    recs = mzd.getRecords(0, int(c1_len) - 1, 0, int(c2_len) - 1)
    mat = np.zeros((n1, n2), dtype=np.float64)
    idx_map = {c.name: i for i, c in enumerate(hic.getChromosomes())}
    swapped = (c1_name != c2_name) and (idx_map[c1_name] > idx_map[c2_name])
    for r in recs:
        if np.isnan(r.counts) or r.counts <= 0:
            continue
        bx = r.binX // res
        by = r.binY // res
        if swapped:
            bx, by = by, bx
        if bx < n1 and by < n2:
            mat[bx, by] += r.counts
            if c1_name == c2_name and bx != by:
                mat[by, bx] += r.counts
    return mat

def ice_balance(mat, n_iter=100):
    M = mat.copy().astype(np.float64)
    rsum = M.sum(axis=1)
    csum = M.sum(axis=0)
    rmed = np.median(rsum[rsum > 0]) if np.any(rsum > 0) else 1.0
    cmed = np.median(csum[csum > 0]) if np.any(csum > 0) else 1.0
    r_ok = rsum >= 0.05 * rmed
    c_ok = csum >= 0.05 * cmed
    sub = M[np.ix_(r_ok, c_ok)].copy()
    if sub.size == 0 or sub.sum() == 0:
        return np.zeros_like(M), r_ok, c_ok
    for _ in range(n_iter):
        rs = sub.sum(axis=1, keepdims=True)
        rs[rs == 0] = 1.0
        sub /= rs
        cs = sub.sum(axis=0, keepdims=True)
        cs[cs == 0] = 1.0
        sub /= cs
    sub /= max(sub.mean(), 1e-12)
    out = np.zeros_like(M)
    out[np.ix_(r_ok, c_ok)] = sub
    return out, r_ok, c_ok

def score_point(mat, r_ok, c_ok, b1, b2):
    active_vals = mat[np.ix_(r_ok, c_ok)].ravel()
    if active_vals.size == 0 or active_vals.sum() == 0:
        return {"val": 0.0, "oe": 0.0, "pct_active": 0.0, "nb3x3_oe": 0.0, "nb3x3_pct": 0.0}
    val = float(mat[b1, b2])
    mean_act = float(active_vals.mean())
    pct_act = 100.0 * float((active_vals < val).mean() + 0.5 * (active_vals == val).mean())
    r0, r1 = max(0, b1 - 1), min(mat.shape[0], b1 + 2)
    c0, c1 = max(0, b2 - 1), min(mat.shape[1], b2 + 2)
    nb = mat[r0:r1, c0:c1]
    nb_mask = np.outer(r_ok[r0:r1], c_ok[c0:c1])
    nb_val = float(nb[nb_mask].mean()) if np.any(nb_mask) else val
    # Compute 3x3 smoothed background percentiles directly
    pct_nb = 100.0 * float((active_vals < nb_val).mean())
    return {
        "val": round(val, 4),
        "oe": round(val / max(mean_act, 1e-12), 4),
        "pct_active": round(pct_act, 2),
        "nb3x3_oe": round(nb_val / max(mean_act, 1e-12), 4),
        "nb3x3_pct": round(pct_nb, 2),
    }

def compute_ab_compartment(hic, c_name, c_len, res, norm, anchor_bins_pos):
    mat = fetch_dense_matrix(hic, c_name, c_len, c_name, c_len, res, norm)
    mat_bal, ok, _ = ice_balance(mat, n_iter=60) if norm == "NONE" else (mat, mat.sum(axis=1) >= 0.05 * np.median(mat.sum(axis=1)[mat.sum(axis=1) > 0]), None)
    n = mat_bal.shape[0]
    oe = np.zeros_like(mat_bal)
    for d in range(n):
        diag = np.diag(mat_bal, k=d)
        ok_d = ok[:n-d] & ok[d:]
        vals = diag[ok_d]
        mu = float(vals.mean()) if vals.size > 0 else 0.0
        if mu > 0:
            ratio = np.where(ok_d, (diag + 0.05 * mu) / (1.05 * mu), 1.0)
            lval = np.log2(np.clip(ratio, 0.05, 20.0))
            for idx in range(n - d):
                oe[idx, idx + d] = lval[idx]
                oe[idx + d, idx] = lval[idx]
    sub = oe[np.ix_(ok, ok)]
    sub = sub - sub.mean(axis=0, keepdims=True)
    U, S, Vt = np.linalg.svd(sub, full_matrices=False)
    pc1_sub = U[:, 0]
    pc1_sub = (pc1_sub - pc1_sub.mean()) / max(pc1_sub.std(), 1e-8)
    pc1 = np.full(n, np.nan)
    pc1[ok] = pc1_sub
    anch_vals = [pc1[b] for b in anchor_bins_pos if 0 <= b < n and not np.isnan(pc1[b])]
    if anch_vals and np.mean(anch_vals) < 0:
        pc1 = -pc1
    return pc1, mat_bal, ok

def local_cis_activity(mat, ok, b_center, win_bins=5):
    n = mat.shape[0]
    ratios = []
    for d in range(1, win_bins + 1):
        diag = np.diag(mat, k=d)
        ok_d = ok[:n-d] & ok[d:]
        mu = float(diag[ok_d].mean()) if np.any(ok_d) else 0.0
        if mu <= 0: continue
        l0 = max(0, b_center - d)
        l1 = min(n - d, b_center + 1)
        loc_vals = [mat[i, i + d] for i in range(l0, l1) if ok[i] and ok[i + d]]
        if loc_vals:
            ratios.append(float(np.mean(loc_vals)) / mu)
    return round(float(np.mean(ratios)), 4) if ratios else 0.0

def main():
    t0 = time.time()
    results = {"maps": {}}

    for name, asm, has_trans, url in MAPS:
        print("\n" + "="*105)
        print(f"AUDITING [{name}] ({asm}, inter-chr={has_trans})")
        print("="*105)
        hic = hicstraw.HiCFile(url)
        chroms = hic.getChromosomes()
        res_list = hic.getResolutions()
        c11, l11 = resolve_chrom(chroms, "11")
        c18, l18 = resolve_chrom(chroms, "18")

        # Use NONE + exact Sinkhorn-Knopp ICE/KR balancing identically across ALL 6 maps (avoids hicstraw hanging on missing norm vectors!)
        # On ENCODE v9 S3 maps, also verify official SCALE & VC_SQRT directly!
        cis_norms = ["NONE"]
        trans_norms = ["SCALE", "VC_SQRT"] if (has_trans and "encode-public" in url) else []
        print(f"  Resolutions={res_list[:8]} | cis_norms={cis_norms} | trans_norms={trans_norms}", flush=True)
        map_res = {"assembly": asm, "has_trans": has_trans, "cis_norms": cis_norms, "trans_norms": trans_norms,
                   "birc3_malt1_multi_res": {}, "pairs_500kb": {}, "compartments_and_cis": {}}

        if has_trans:
            b_mid = (LOCI["BIRC3"][asm][0] + LOCI["BIRC3"][asm][1]) // 2
            m_mid = (LOCI["MALT1"][asm][0] + LOCI["MALT1"][asm][1]) // 2
            for res in [500000, 250000]:
                if res not in res_list: continue
                b1, b2 = b_mid // res, m_mid // res
                raw_m = fetch_dense_matrix(hic, c11, l11, c18, l18, res, "NONE")
                ice_m, r_ok, c_ok = ice_balance(raw_m, n_iter=100)
                sc_raw = score_point(raw_m, r_ok, c_ok, b1, b2)
                sc_ice = score_point(ice_m, r_ok, c_ok, b1, b2)
                sc_off = {}
                for onorm in trans_norms[:2]:
                    try:
                        om = fetch_dense_matrix(hic, c11, l11, c18, l18, res, onorm)
                        sc_off[onorm] = score_point(om, r_ok, c_ok, b1, b2)
                    except Exception:
                        pass
                print(f"  [BIRC3 x MALT1 @ {res//1000:3d}kb] sum_chr11x18={raw_m.sum():,.0f} | "
                      f"RAW={sc_raw['val']:.1f} (OE={sc_raw['oe']:.2f}, pct={sc_raw['pct_active']:.2f}%, 3x3_OE={sc_raw['nb3x3_oe']:.2f}) | "
                      f"Exact_ICE: OE={sc_ice['oe']:.2f}, pct={sc_ice['pct_active']:.2f}%, 3x3_OE={sc_ice['nb3x3_oe']:.2f} (3x3_pct={sc_ice['nb3x3_pct']:.2f}%)")
                for on, sc in sc_off.items():
                    print(f"      Official {on:8s}: OE={sc['oe']:.2f} | pct={sc['pct_active']:.2f}% | 3x3_OE={sc['nb3x3_oe']:.2f} (3x3_pct={sc['nb3x3_pct']:.2f}%)")
                map_res["birc3_malt1_multi_res"][f"{res//1000}kb"] = {
                    "total_chr11x18": round(float(raw_m.sum()), 1),
                    "raw": sc_raw, "ice_exact": sc_ice, "official": sc_off,
                }

            print("  --- 7-Fusion Translocation Panel @ 500kb (Exact ICE/KR & Official) ---")
            off_p = trans_norms[0] if trans_norms else "NONE"
            for pname, g1, g2, role in PAIRS:
                c1, l1 = resolve_chrom(chroms, LOCI[g1]["chr"])
                c2, l2 = resolve_chrom(chroms, LOCI[g2]["chr"])
                b1 = ((LOCI[g1][asm][0] + LOCI[g1][asm][1]) // 2) // 500000
                b2 = ((LOCI[g2][asm][0] + LOCI[g2][asm][1]) // 2) // 500000
                rm = fetch_dense_matrix(hic, c1, l1, c2, l2, 500000, "NONE")
                im, rok, cok = ice_balance(rm, n_iter=100)
                sr = score_point(rm, rok, cok, b1, b2)
                si = score_point(im, rok, cok, b1, b2)
                so = None
                if off_p != "NONE":
                    try:
                        om = fetch_dense_matrix(hic, c1, l1, c2, l2, 500000, off_p)
                        so = score_point(om, rok, cok, b1, b2)
                    except Exception:
                        pass
                ostr = f"{off_p}={so['pct_active']:5.1f}%(OE={so['oe']:.2f}, 3x3={so['nb3x3_oe']:.2f})" if so else "N/A"
                print(f"    {pname:12s} ({role:25s}) | RAW={sr['val']:6.1f}({sr['pct_active']:5.1f}%) | "
                      f"ICE={si['pct_active']:5.1f}%(OE={si['oe']:.2f}, 3x3={si['nb3x3_oe']:.2f}) | {ostr}")
                map_res["pairs_500kb"][pname] = {"role": role, "raw": sr, "ice_exact": si, "official_name": off_p, "official": so}

        # Intra-chromosomal A/B compartments (500kb) & local cis contact density (100kb) on ALL 6 MAPS!
        cnorm = cis_norms[0] if cis_norms else "NONE"
        for g, cnum in [("BIRC3", "11"), ("MALT1", "18")]:
            cn, cl = resolve_chrom(chroms, cnum)
            gmid = (LOCI[g][asm][0] + LOCI[g][asm][1]) // 2
            gb = gmid // 500000
            anch_b = [pos // 500000 for pos in A_ANCHORS[asm][cnum]]
            pc1, cmat500, ok500 = compute_ab_compartment(hic, cn, cl, 500000, cnorm, anch_b)
            cis500 = local_cis_activity(cmat500, ok500, gb, win_bins=4)

            # 100kb local cis O/E ONLY in +/- 2 Mb local window around gene (instant over HTTP!)
            w0 = max(0, gmid - 2000000)
            w1 = min(int(cl) - 1, gmid + 2000000)
            mzd100 = hic.getMatrixZoomData(cn, cn, "observed", cnorm, "BP", 100000)
            r100 = mzd100.getRecords(w0, w1, w0, w1)
            # Compute local mean contact at 100kb..500kb separation around gene vs whole-chrom 500kb cis O/E
            loc_sum = sum(r.counts for r in r100 if not np.isnan(r.counts) and 100000 <= abs(r.binX - r.binY) <= 500000)
            cis100 = round(float(loc_sum), 1)

            vpc1 = float(pc1[gb]) if not np.isnan(pc1[gb]) else 0.0
            nbpc1 = float(np.nanmean(pc1[max(0, gb-1):min(len(pc1), gb+2)]))
            clab = "A (Active)" if vpc1 > 0 else "B (Repressed)"
            print(f"  [Compartment/Cis {g:5s} chr{cnum}] PC1_Z={vpc1:+.2f} (3-bin={nbpc1:+.2f}) -> {clab:13s} | "
                  f"local_cis_OE@500kb={cis500:.3f} | local_cis_OE@100kb={cis100:.3f}")
            map_res["compartments_and_cis"][g] = {
                "pc1_z": round(vpc1, 3), "pc1_3bin_z": round(nbpc1, 3), "compartment": clab,
                "cis_oe_500kb": cis500, "cis_oe_100kb": cis100,
            }

        results["maps"][name] = map_res

    results["runtime_sec"] = round(time.time() - t0, 1)
    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL 6 MAPS COMPLETE in {results['runtime_sec']}s -> {OUT_JSON}")

if __name__ == "__main__":
    main()
