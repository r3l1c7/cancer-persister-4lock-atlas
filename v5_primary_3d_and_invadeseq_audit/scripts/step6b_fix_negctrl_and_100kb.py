#!/usr/bin/env python3
import os, json
import numpy as np
import hicstraw

MAPS = [
    ("ENCODE_Stomach_Primary",   "https://encode-public.s3.amazonaws.com/2022/12/06/92626f79-8e60-4601-8d50-e3ae51549b13/ENCFF883XXW.hic"),
    ("ENCODE_RestB_Uninfected",  "https://encode-public.s3.amazonaws.com/2022/02/23/d20afda8-317a-487b-84c9-8fd2700a15e2/ENCFF076LWH.hic"),
    ("ENCODE_CpGB_SameDonor24h", "https://encode-public.s3.amazonaws.com/2023/10/16/bcf52525-2c8f-4c4b-9190-1dda0d4ffbef/ENCFF836NBM.hic"),
    ("ENCODE_GM12878_EBV_LCL",   "https://encode-public.s3.amazonaws.com/2024/01/17/9a010d07-c9b8-406c-b2f5-5ef03f7ace79/ENCFF452JLC.hic"),
]
# Ordered with lower chromosome index FIRST (chr9 < chr22, chr11 < chr22) so getRecords never clips!
FIXED_PAIRS = [
    ("BCR-ABL1",   "chr9",  130800359, "chr22", 23248870),
    ("EWSR1-FLI1", "chr11", 128749901, "chr22", 29284270),
]

def ice_balance(mat, n_iter=100):
    M = mat.copy().astype(np.float64)
    rs, cs = M.sum(axis=1), M.sum(axis=0)
    rok = rs >= 0.05 * np.median(rs[rs > 0])
    cok = cs >= 0.05 * np.median(cs[cs > 0])
    sub = M[np.ix_(rok, cok)].copy()
    for _ in range(n_iter):
        r = sub.sum(axis=1, keepdims=True); r[r == 0] = 1.0; sub /= r
        c = sub.sum(axis=0, keepdims=True); c[c == 0] = 1.0; sub /= c
    sub /= max(sub.mean(), 1e-12)
    out = np.zeros_like(M); out[np.ix_(rok, cok)] = sub
    return out, rok, cok

def score(mat, rok, cok, b1, b2):
    act = mat[np.ix_(rok, cok)].ravel()
    v = float(mat[b1, b2])
    mu = float(act.mean())
    pct = 100.0 * float((act < v).mean() + 0.5 * (act == v).mean())
    return round(v, 3), round(v / max(mu, 1e-12), 2), round(pct, 2)

out = {}
for name, url in MAPS:
    hic = hicstraw.HiCFile(url)
    clens = {c.name: c.length for c in hic.getChromosomes()}
    out[name] = {}
    print(f"\n[{name}]")
    for pname, c1, p1, c2, p2 in FIXED_PAIRS:
        res = 500000
        l1, l2 = clens[c1], clens[c2]
        n1, n2 = int(l1 // res) + 1, int(l2 // res) + 1
        mzd = hic.getMatrixZoomData(c1, c2, "observed", "NONE", "BP", res)
        rm = np.zeros((n1, n2), dtype=np.float64)
        for r in mzd.getRecords(0, int(l1) - 1, 0, int(l2) - 1):
            if not np.isnan(r.counts) and r.counts > 0:
                rm[r.binX // res, r.binY // res] += r.counts
        im, rok, cok = ice_balance(rm)
        b1, b2 = p1 // res, p2 // res
        vr, oer, pr = score(rm, rok, cok, b1, b2)
        vi, oei, pi = score(im, rok, cok, b1, b2)
        # Official SCALE
        mzd_s = hic.getMatrixZoomData(c1, c2, "observed", "SCALE", "BP", res)
        sm = np.zeros((n1, n2), dtype=np.float64)
        for r in mzd_s.getRecords(0, int(l1) - 1, 0, int(l2) - 1):
            if not np.isnan(r.counts) and r.counts > 0:
                sm[r.binX // res, r.binY // res] += r.counts
        vs, oes, ps = score(sm, rok, cok, b1, b2)
        print(f"  {pname:12s} | RAW={vr:6.1f}(OE={oer:.2f}, {pr:5.1f}%) | ICE={pi:5.1f}%(OE={oei:.2f}) | SCALE={ps:5.1f}%(OE={oes:.2f})")
        out[name][pname] = {"raw": [vr, oer, pr], "ice": [vi, oei, pi], "scale": [vs, oes, ps]}

    # Also check exact 100kb BIRC3 x MALT1 local zoom (+/- 500kb box = instant!) vs chromosome mean
    # Use total chr11x18 contacts from 500kb / (n_act_11_100k * n_act_18_100k)
    mzd100 = hic.getMatrixZoomData("chr11", "chr18", "observed", "SCALE", "BP", 100000)
    recs100 = mzd100.getRecords(102000000, 102700000, 58300000, 59100000)
    exact_100k = sum(r.counts for r in recs100 if not np.isnan(r.counts) and r.binX == 102300000 and r.binY == 58700000)
    box_100k = sum(r.counts for r in recs100 if not np.isnan(r.counts) and 102200000 <= r.binX <= 102400000 and 58600000 <= r.binY <= 58800000)
    mzd100_r = hic.getMatrixZoomData("chr11", "chr18", "observed", "NONE", "BP", 100000)
    recs100_r = mzd100_r.getRecords(102000000, 102700000, 58300000, 59100000)
    exact_100k_raw = sum(r.counts for r in recs100_r if not np.isnan(r.counts) and r.binX == 102300000 and r.binY == 58700000)
    print(f"  BIRC3xMALT1 @ 100kb exact bin (chr11:102.3Mb x chr18:58.7Mb): RAW={exact_100k_raw:.0f} | SCALE={exact_100k:.2f} | 300kb-box SCALE={box_100k:.2f}")
    out[name]["birc3_malt1_100kb"] = {"raw": round(float(exact_100k_raw), 1), "scale": round(float(exact_100k), 3), "box300k_scale": round(float(box_100k), 3)}

with open("./invadeseq_lform_audit/hic_uninfected_audit/fixed_negctrl_and_100kb.json", "w") as f:
    json.dump(out, f, indent=2)
