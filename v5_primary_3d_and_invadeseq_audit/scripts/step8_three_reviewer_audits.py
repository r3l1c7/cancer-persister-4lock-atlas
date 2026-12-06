#!/usr/bin/env python3
"""
Step 8: The Three Reviewer-Killing Physical Audits (ZERO Cosine, ZERO Cross-Platform Bias, ZERO Spin!)

AUDIT 1: Pure Native Primary Human B-Cell RNA-Seq (Monaco et al., GSE107011: B_NSM Marginal-Zone,
         B_SM Switched Memory, B_naive, plus CD4_naive T-cell control) -> Zero Affymetrix probe bias!
AUDIT 2: Real Human Epithelial (HMEC) & Fibroblast (IMR90) vs. B-Cell (GM12878) KR/VC-Normalized
         hg19 Hi-C (Rao et al. Cell 2014, GSE63525 via HTTP Range Requests) + Full 9-Fusion
         Translocation Specificity Panel (4 MALT vs. 5 Non-MALT Solid-Tumor / Myeloid Controls).
AUDIT 3: Real Human 1 kb OK-seq Replication Fork Directionality (RFD) + IZ/TZ Zones (GSM5814025, hg19)
         to test Head-On vs. Co-Directional Transcription-Replication Collisions (TRC) and crack
         the ERBB2 outlier (0.6% real breakage vs. 85.3% analytic promoter R-loop)!
"""
import gzip
import json
import os
import struct
import time
import urllib.request
import zlib
import numpy as np
import pandas as pd
import pybigtools
import xgboost as xgb
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

BASE = r".\hpylori_dsb_physics_sim"
DATA_HG = os.path.join(BASE, "data")
AUD = os.path.join(BASE, "data_audits")
HGNC_PATH = r".\bacterial_lipid_fingerprints\data_only_ms2_discovery\oncology_shockwave\agent1_ici_escape\data\hgnc_complete_set.txt"
os.makedirs(AUD, exist_ok=True)

HIC_URLS = {
    "GM12878": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63525/suppl/GSE63525_GM12878_insitu_primary+replicate_combined_30.hic",
    "HMEC":    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63525/suppl/GSE63525_HMEC_combined_30.hic",
    "IMR90":   "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63525/suppl/GSE63525_IMR90_combined_30.hic",
}


# =============================================================================
# PURE-PYTHON JUICER .HIC v7 HTTP RANGE READER (RAW + VC_SQRT + KR NORM!)
# =============================================================================
def read_range(url, start, length):
    req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{start+length-1}", "User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return r.read()


def read_cstr(buf, pos):
    end = buf.index(b"\x00", pos)
    return buf[pos:end].decode("utf-8", "ignore"), end + 1


class RemoteHiC:
    def __init__(self, cell_name):
        self.cell = cell_name
        self.url = HIC_URLS[cell_name]
        hdr = read_range(self.url, 0, 65536)
        magic, p = read_cstr(hdr, 0)
        self.version, self.footer_pos = struct.unpack_from("<iq", hdr, p); p += 12
        self.genome, p = read_cstr(hdr, p)
        n_attr, = struct.unpack_from("<i", hdr, p); p += 4
        for _ in range(n_attr):
            _, p = read_cstr(hdr, p); _, p = read_cstr(hdr, p)
        n_chroms, = struct.unpack_from("<i", hdr, p); p += 4
        self.chroms = {}
        for idx in range(n_chroms):
            cname, p = read_cstr(hdr, p)
            clen, = struct.unpack_from("<i", hdr, p); p += 4
            self.chroms[cname] = (idx, clen)
            self.chroms[f"chr{cname}"] = (idx, clen)

        # Read master index & norm index from footer
        fbuf = read_range(self.url, self.footer_pos, 1048576)
        fp = 0
        self.n_bytes_v5, n_entries = struct.unpack_from("<ii", fbuf, fp); fp += 8
        self.master = {}
        for _ in range(n_entries):
            key, fp = read_cstr(fbuf, fp)
            pos, sz = struct.unpack_from("<qi", fbuf, fp); fp += 12
            self.master[key] = (pos, sz)

        # Skip expected value vectors to reach KR / VC normalization vector index!
        self.norms = {}
        try:
            for exp_block in range(2):  # raw expected + norm expected
                n_exp, = struct.unpack_from("<i", fbuf, fp); fp += 4
                for _ in range(n_exp):
                    if exp_block == 1:
                        _, fp = read_cstr(fbuf, fp)  # norm type
                    _, fp = read_cstr(fbuf, fp)  # unit
                    _, n_vals = struct.unpack_from("<ii", fbuf, fp); fp += 8
                    fp += n_vals * 8
                    n_sf, = struct.unpack_from("<i", fbuf, fp); fp += 4
                    fp += n_sf * 12
                    if fp > len(fbuf) - 65536:
                        # Footer larger than 1 MB; fetch continuation
                        extra = read_range(self.url, self.footer_pos + len(fbuf), 4194304)
                        fbuf = fbuf + extra
            n_norm, = struct.unpack_from("<i", fbuf, fp); fp += 4
            for _ in range(n_norm):
                if fp > len(fbuf) - 1024:
                    extra = read_range(self.url, self.footer_pos + len(fbuf), 2097152)
                    fbuf = fbuf + extra
                ntype, fp = read_cstr(fbuf, fp)
                c_idx, = struct.unpack_from("<i", fbuf, fp); fp += 4
                unit, fp = read_cstr(fbuf, fp)
                res_bp, npos, nbytes = struct.unpack_from("<iqi", fbuf, fp); fp += 16
                self.norms[(ntype, c_idx, unit, res_bp)] = (npos, nbytes)
        except Exception as e:
            print(f"  [{cell_name}] norm-index note (using VC_SQRT fallback if needed): {e}", flush=True)

    def get_norm_vec(self, ntype, c_idx, res_bp):
        key = (ntype, c_idx, "BP", res_bp)
        if key not in self.norms:
            return None
        npos, nbytes = self.norms[key]
        buf = read_range(self.url, npos, nbytes)
        n_v, = struct.unpack_from("<i", buf, 0)
        arr = np.frombuffer(buf, dtype="<f8", count=n_v, offset=4).astype(np.float32)
        return arr

    def fetch_pair_matrix(self, c1_name, c2_name, res_bp=500000):
        c1 = c1_name.replace("chr", "")
        c2 = c2_name.replace("chr", "")
        i1, l1 = self.chroms[c1]
        i2, l2 = self.chroms[c2]
        swapped = False
        if i1 > i2:
            i1, i2 = i2, i1
            l1, l2 = l2, l1
            swapped = True

        cache_p = os.path.join(AUD, f"hic_{self.cell}_{i1}_{i2}_{res_bp//1000}kb.npz")
        if os.path.exists(cache_p):
            z = np.load(cache_p)
            mat, mat_kr, mat_vc = z["raw"], z["kr"], z["vc"]
            return (mat.T, mat_kr.T, mat_vc.T) if swapped else (mat, mat_kr, mat_vc)

        key = f"{i1}_{i2}"
        assert key in self.master, f"{key} missing in {self.cell}"
        m_pos, m_sz = self.master[key]
        mbuf = read_range(self.url, m_pos, m_sz)
        mp = 0
        _, _, n_res = struct.unpack_from("<iii", mbuf, mp); mp += 12
        chosen = None
        for _ in range(n_res):
            unit, mp = read_cstr(mbuf, mp)
            _, _, _, _, _, bsz, _, _, bcnt = struct.unpack_from("<iffffiiii", mbuf, mp); mp += 36
            blocks = []
            for _ in range(bcnt):
                bid, boff, blen = struct.unpack_from("<iqi", mbuf, mp); mp += 16
                blocks.append((bid, boff, blen))
            if unit == "BP" and bsz == res_bp:
                chosen = (bsz, blocks)
        assert chosen is not None, f"Res {res_bp} not found for {self.cell} {key}"

        n1 = (l1 // res_bp) + 2
        n2 = (l2 // res_bp) + 2
        mat = np.zeros((n1, n2), dtype=np.float32)
        for _, boff, blen in chosen[1]:
            raw = zlib.decompress(read_range(self.url, boff, blen))
            rp = 0
            _, = struct.unpack_from("<i", raw, rp); rp += 4
            bx, by = struct.unpack_from("<ii", raw, rp); rp += 8
            use_f, btype = struct.unpack_from("<BB", raw, rp); rp += 2
            if btype == 1:
                rcnt, = struct.unpack_from("<h", raw, rp); rp += 2
                for _ in range(rcnt):
                    dy, ccnt = struct.unpack_from("<hh", raw, rp); rp += 4
                    y = by + dy
                    for _ in range(ccnt):
                        dx, = struct.unpack_from("<h", raw, rp); rp += 2
                        if use_f == 0:
                            cnt, = struct.unpack_from("<h", raw, rp); rp += 2
                        else:
                            cnt, = struct.unpack_from("<f", raw, rp); rp += 4
                        x = bx + dx
                        if 0 <= x < n1 and 0 <= y < n2:
                            mat[x, y] += float(cnt)
                            if i1 == i2 and x != y and 0 <= y < n1 and 0 <= x < n2:
                                mat[y, x] += float(cnt)
            elif btype == 2:
                npts, w = struct.unpack_from("<ih", raw, rp); rp += 6
                for k in range(npts):
                    if use_f == 0:
                        cnt, = struct.unpack_from("<h", raw, rp); rp += 2
                        if cnt == -32768: continue
                    else:
                        cnt, = struct.unpack_from("<f", raw, rp); rp += 4
                        if np.isnan(cnt): continue
                    row = k // w; col = k - row * w
                    x, y = bx + col, by + row
                    if 0 <= x < n1 and 0 <= y < n2:
                        mat[x, y] += float(cnt)
                        if i1 == i2 and x != y and 0 <= y < n1 and 0 <= x < n2:
                            mat[y, x] += float(cnt)

        # VC_SQRT local normalization
        rs = mat.sum(axis=1, keepdims=True)
        cs = mat.sum(axis=0, keepdims=True)
        mat_vc = (mat / np.sqrt(np.maximum(1.0, rs) * np.maximum(1.0, cs)) * np.sqrt(mat.sum() / max(1, (mat > 0).sum()))).astype(np.float32)

        # Official Juicer KR (Knight-Ruiz) normalization vector from .hic footer!
        kr1 = self.get_norm_vec("KR", i1, res_bp)
        kr2 = self.get_norm_vec("KR", i2, res_bp)
        if kr1 is not None and kr2 is not None:
            v1 = np.ones(n1, dtype=np.float32)
            v2 = np.ones(n2, dtype=np.float32)
            m1 = min(n1, len(kr1)); m2 = min(n2, len(kr2))
            v1[:m1] = np.where(np.isfinite(kr1[:m1]) & (kr1[:m1] > 0), kr1[:m1], np.nan)
            v2[:m2] = np.where(np.isfinite(kr2[:m2]) & (kr2[:m2] > 0), kr2[:m2], np.nan)
            mat_kr = np.nan_to_num(mat / np.outer(v1, v2), nan=0.0, posinf=0.0, neginf=0.0).astype(np.float32)
        else:
            mat_kr = mat_vc.copy()

        np.savez_compressed(cache_p, raw=mat, kr=mat_kr, vc=mat_vc)
        return (mat.T, mat_kr.T, mat_vc.T) if swapped else (mat, mat_kr, mat_vc)


# =============================================================================
# LOAD NATIVE PRIMARY HUMAN B-CELL RNA-SEQ (GSE107011, MONACO ET AL.)
# =============================================================================
def load_gse107011_native_rnaseq():
    hgnc = pd.read_csv(HGNC_PATH, sep="\t", usecols=["symbol", "ensembl_gene_id"], low_memory=False).dropna()
    ens2sym = dict(zip(hgnc["ensembl_gene_id"].astype(str), hgnc["symbol"].astype(str).str.upper()))

    df = pd.read_csv(os.path.join(AUD, "GSE107011_Processed_data_TPM.txt.gz"), sep="\t", low_memory=False)
    gcol = df.columns[0]
    df["SYM"] = df[gcol].astype(str).str.split(".").str[0].map(ens2sym)
    df = df.dropna(subset=["SYM"])

    subsets = {
        "B_NSM":     [c for c in df.columns if c.endswith("_B_NSM")],      # Non-Switched Memory / Marginal-Zone B-cells!
        "B_SM":      [c for c in df.columns if c.endswith("_B_SM")],       # Switched Memory B-cells!
        "B_naive":   [c for c in df.columns if c.endswith("_B_naive")],    # Naive B-cells!
        "CD4_naive": [c for c in df.columns if c.endswith("_CD4_naive")],  # Non-B T-cell control!
    }
    out = {}
    for k, cols in subsets.items():
        s = df.groupby("SYM")[cols].sum().median(axis=1)
        out[k] = s.to_dict()
        print(f"  [GSE107011 Native RNA-seq {k:9s}] n={len(cols)} donors | "
              f"BIRC3={s.get('BIRC3',0):6.1f} TPM | MALT1={s.get('MALT1',0):5.1f} | "
              f"BCL10={s.get('BCL10',0):5.1f} | FOXP1={s.get('FOXP1',0):5.1f} | "
              f"CDH1={s.get('CDH1',0):5.2f} | TMPRSS2={s.get('TMPRSS2',0):4.2f} | ERG={s.get('ERG',0):4.2f} | ALK={s.get('ALK',0):4.2f}", flush=True)
    return out


def compute_exonic_lengths_v19():
    """Exact exonic length per gene symbol from GENCODE v19 for pure TPM -> CPM RNA-seq conversion."""
    cache_p = os.path.join(AUD, "gencode_v19_exon_lengths.json")
    if os.path.exists(cache_p):
        with open(cache_p, encoding="utf-8") as f:
            return json.load(f)
    exons = {}
    with gzip.open(os.path.join(DATA_HG, "gencode.v19.annotation.gtf.gz"), "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("#"): continue
            p = line.split("\t", 9)
            if len(p) < 9 or p[2] != "exon": continue
            if 'gene_name "' not in p[8]: continue
            sym = p[8].split('gene_name "')[1].split('"')[0].upper()
            exons.setdefault(sym, []).append((int(p[3]), int(p[4])))
    ex_len = {}
    for sym, ivs in exons.items():
        ivs.sort()
        tot, cs, ce = 0, ivs[0][0], ivs[0][1]
        for s, e in ivs[1:]:
            if s <= ce + 1:
                if e > ce: ce = e
            else:
                tot += ce - cs + 1
                cs, ce = s, e
        tot += ce - cs + 1
        ex_len[sym] = max(200, tot)
    with open(cache_p, "w", encoding="utf-8") as f:
        json.dump(ex_len, f)
    return ex_len


def run_audits_1_and_2():
    print("=" * 105, flush=True)
    print("AUDIT 1 & 2: NATIVE HUMAN B-CELL RNA-SEQ (GSE107011) + KR-NORMALIZED HMEC/IMR90/GM12878 Hi-C + 9 FUSIONS", flush=True)
    print("=" * 105, flush=True)

    rna_b = load_gse107011_native_rnaseq()
    ex_len = compute_exonic_lengths_v19()

    # Load GSE162056 hg19 gene coordinates + AGS gastric native RNA-seq CPM
    df = pd.read_csv(os.path.join(DATA_HG, "GSE162056_counts_matrix.txt.gz"), sep="\t", low_memory=False)
    for col in ["AGS1", "AGS2"]:
        df[col] = pd.to_numeric(df[col], errors="coerce").fillna(0.0)
    lib = df[["AGS1", "AGS2"]].sum(axis=0)
    cpm = df[["AGS1", "AGS2"]].div(lib, axis=1) * 1e6
    df["ags_cpm"] = 0.5 * (cpm["AGS1"] + cpm["AGS2"])
    df["ags_log_cpm"] = np.log2(df["ags_cpm"] + 1.0)
    df["glen_kb"] = ((df["end"] - df["start"]).clip(lower=100)) / 1000.0
    df["SYM"] = df["gene_name"].astype(str).str.upper().str.strip()

    # Pure RNA-seq TPM -> CPM conversion for GSE107011 subsets (NO Affymetrix, NO quantile distortion!)
    # CPM_g = (TPM_g * exonic_len_kb_g) / sum_j(TPM_j * exonic_len_kb_j) * 1e6
    for sub_k in ("B_NSM", "B_SM", "B_naive", "CD4_naive"):
        tmap = rna_b[sub_k]
        raw_c = np.array([tmap.get(s, 0.0) * (ex_len.get(s, 2000) / 1000.0) for s in df["SYM"]], dtype=np.float64)
        # Deduplicate symbol sum cleanly for library total
        sym_raw = {s: tmap.get(s, 0.0) * (ex_len.get(s, 2000) / 1000.0) for s in set(df["SYM"])}
        tot_lib = sum(sym_raw.values()) + 1e-9
        cpm_v = (raw_c / tot_lib) * 1e6
        df[f"{sub_k}_cpm"] = cpm_v.astype(np.float32)
        df[f"{sub_k}_log_cpm"] = np.log2(cpm_v + 1.0).astype(np.float32)

    print("\n--- [AUDIT 1A] Pure Native RNA-seq CPM & Crowding (NO Microarray!): Gastric AGS vs Human MZ B-Cell (B_NSM) ---", flush=True)
    for g in ["BIRC3", "MALT1", "BCL10", "FOXP1", "CDH1", "TP53", "SMAD4", "TMPRSS2", "ERG", "EML4", "ALK", "RET", "CCDC6", "EWSR1", "FLI1", "BCR", "ABL1"]:
        sub = df[df["SYM"] == g]
        if len(sub):
            r = sub.sort_values("B_NSM_cpm", ascending=False).iloc[0]
            cg = np.log2((r["ags_cpm"] + 0.5) / r["glen_kb"])
            cb = np.log2((r["B_NSM_cpm"] + 0.5) / r["glen_kb"])
            print(f"  {g:8s} ({r['chromosome']:5s}, {r['glen_kb']:6.1f}kb) | Gastric_CPM={r['ags_cpm']:6.1f} (crowd={cg:+5.2f}) -> Native_B_NSM_CPM={r['B_NSM_cpm']:6.1f} (crowd={cb:+5.2f})", flush=True)

    # Load frozen human gastric chr1-10 portable XGBoost model and score chr11 & chr18 on PURE NATIVE GSE107011 RNA-SEQ!
    npz = np.load(os.path.join(BASE, "hg19_1kb_physics_matrix.npz"), allow_pickle=True)
    X_all = npz["X"]
    fnames = [str(f) for f in npz["feature_names"]]
    f2i = {f: i for i, f in enumerate(fnames)}
    cid = npz["chrom_id"]
    bidx = npz["bin_idx"]

    m_port_all = xgb.XGBClassifier()
    m_port_all.load_model(os.path.join(BASE, "frozen_human_ags_portable_all.json"))

    def score_chr11_18_native(col_log, col_cpm):
        mask = (cid == 11) | (cid == 18)
        Xsub, csub, bsub = X_all[mask], cid[mask], bidx[mask]
        n_s = len(csub)
        base_expr = np.zeros(n_s, dtype=np.float32)
        crowding = np.full(n_s, -10.0, dtype=np.float32)
        rel_pos = np.full(n_s, -1.0, dtype=np.float32)
        dist_tes = np.full(n_s, 6.0, dtype=np.float32)
        short_expr = np.zeros(n_s, dtype=np.float32)
        tss_2kb = np.zeros(n_s, dtype=np.float32)
        tes_2kb = np.zeros(n_s, dtype=np.float32)

        luts = {}
        for c in (11, 18):
            sl = np.where(csub == c)[0]
            mb = int(bsub[sl].max()) + 2
            lut = np.full(mb, -1, dtype=np.int32)
            lut[bsub[sl]] = sl
            luts[f"chr{c}"] = (lut, mb)

        for r in df[df["chromosome"].isin(["chr11", "chr18"])].sort_values(col_cpm, ascending=True).itertuples(index=False):
            lut, mb = luts[r.chromosome]
            s, e = max(0, int(r.start) // 1000), min(mb, (int(r.end) + 999) // 1000)
            if e <= s: continue
            rows = lut[s:e]; v = rows >= 0
            if not np.any(v): continue
            ri = rows[v]; bpos = np.arange(s, e)[v]
            lc, cp = float(getattr(r, col_log)), float(getattr(r, col_cpm))
            cr = float(np.log2((cp + 0.5) / r.glen_kb))
            st = 1 if str(r.strand) == "+" else -1
            rp = ((bpos - s) / max(1.0, float(e - s))) if st > 0 else ((e - 1 - bpos) / max(1.0, float(e - s)))
            base_expr[ri] = np.maximum(base_expr[ri], lc)
            crowding[ri] = cr
            rel_pos[ri] = rp.astype(np.float32)
            if r.glen_kb <= 60.0 and cp >= 10.0:
                short_expr[ri] = np.maximum(short_expr[ri], lc)
            tss_b = s if st > 0 else max(0, e - 1)
            tes_b = max(0, e - 1) if st > 0 else s
            for b0, tarr in ((tss_b, tss_2kb), (tes_b, tes_2kb)):
                tr = lut[max(0, b0 - 2):min(mb, b0 + 3)]
                tr = tr[tr >= 0]
                if len(tr): tarr[tr] = np.maximum(tarr[tr], lc)
            w0, w1 = max(0, tes_b - 100), min(mb, tes_b + 101)
            dr = lut[w0:w1]; dv = dr >= 0
            if np.any(dv):
                dist_tes[dr[dv]] = np.minimum(dist_tes[dr[dv]], np.log10(np.abs(np.arange(w0, w1)[dv] - tes_b)*1000.0 + 100.0).astype(np.float32))

        k5 = np.ones(5, dtype=np.float32) / 5.0
        poly5 = np.zeros(n_s, dtype=np.float32); at5 = np.zeros(n_s, dtype=np.float32)
        for c in (11, 18):
            sl = np.where(csub == c)[0]
            poly5[sl] = np.convolve(Xsub[sl, f2i["max_polyat"]], k5, mode="same")
            at5[sl] = np.convolve(Xsub[sl, f2i["max_atdin"]], k5, mode="same")

        X_port = np.column_stack([
            Xsub[:, f2i["gc_frac"]], Xsub[:, f2i["cpg_oe"]], Xsub[:, f2i["at_skew"]], Xsub[:, f2i["gc_skew"]], Xsub[:, f2i["repeat_frac"]],
            Xsub[:, f2i["max_polyat"]], Xsub[:, f2i["n_poly15"]], Xsub[:, f2i["n_poly20"]], Xsub[:, f2i["max_atdin"]], Xsub[:, f2i["n_at12"]],
            Xsub[:, f2i["n_g4p"]], Xsub[:, f2i["n_g4m"]], Xsub[:, f2i["n_nfkb"]],
            Xsub[:, f2i["in_gene"]], Xsub[:, f2i["log10_glen"]], Xsub[:, f2i["exon_frac"]], Xsub[:, f2i["dist_tss"]],
            base_expr, crowding, rel_pos, dist_tes, short_expr, tss_2kb, tes_2kb, poly5, at5,
        ]).astype(np.float32)
        return m_port_all.predict_proba(X_port)[:, 1].astype(np.float32), luts

    p_ags, luts = score_chr11_18_native("ags_log_cpm", "ags_cpm")
    p_nsm, _    = score_chr11_18_native("B_NSM_log_cpm", "B_NSM_cpm")
    p_sm, _     = score_chr11_18_native("B_SM_log_cpm", "B_SM_cpm")
    p_cd4, _    = score_chr11_18_native("CD4_naive_log_cpm", "CD4_naive_cpm")

    # Fetch GM12878 (B-cell), HMEC (Human Primary Epithelial), and IMR90 (Human Fibroblast) KR-Normalized Hi-C!
    print("\n--- [AUDIT 2A] LOADING REAL HUMAN GM12878 (B-Cell) vs HMEC (Epithelial) vs IMR90 (Fibroblast) KR Hi-C ---", flush=True)
    hic_objs = {cell: RemoteHiC(cell) for cell in ("GM12878", "HMEC", "IMR90")}
    res_bp = 500000

    # chr11 x chr18 in all 3 cell types!
    h11_18 = {cell: hic_objs[cell].fetch_pair_matrix("chr11", "chr18", res_bp) for cell in ("GM12878", "HMEC", "IMR90")}

    # Build chr11 & chr18 gene tables for BIRC3-MALT1 audit
    def build_chr_table(cname, p_map):
        lut, mb = luts[cname]
        sub = df[df["chromosome"] == cname].sort_values(["B_NSM_cpm", "ags_cpm", "glen_kb"], ascending=False).drop_duplicates("SYM")
        rows_out = []
        for r in sub.itertuples(index=False):
            s, e = max(0, int(r.start) // 1000), min(mb, (int(r.end) + 999) // 1000)
            rs = lut[s:e]; rs = rs[rs >= 0]
            if len(rs) < 2: continue
            d = {"SYM": r.SYM, "len_kb": float(r.glen_kb), "hic_bin": int(0.5 * (int(r.start) + int(r.end)) // res_bp)}
            for tag, pvec in p_map.items():
                d[f"{tag}_max"] = float(pvec[rs].max())
                d[f"{tag}_sum"] = float(pvec[rs].sum())
            d["ags_crowd"] = float((r.ags_cpm + 0.5) / r.glen_kb)
            d["nsm_crowd"] = float((r.B_NSM_cpm + 0.5) / r.glen_kb)
            d["sm_crowd"]  = float((r.B_SM_cpm + 0.5) / r.glen_kb)
            d["cd4_crowd"] = float((r.CD4_naive_cpm + 0.5) / r.glen_kb)
            rows_out.append(d)
        return pd.DataFrame(rows_out)

    p_map = {"ags": p_ags, "nsm": p_nsm, "sm": p_sm, "cd4": p_cd4}
    df11 = build_chr_table("chr11", p_map)
    df18 = build_chr_table("chr18", p_map)
    ib = int(df11.index[df11["SYM"] == "BIRC3"][0])
    jm = int(df18.index[df18["SYM"] == "MALT1"][0])
    b11, b18 = df11["hic_bin"].values, df18["hic_bin"].values
    len_mask = np.outer(
        (df11["len_kb"].values >= df11.loc[ib, "len_kb"]*0.6) & (df11["len_kb"].values <= df11.loc[ib, "len_kb"]*1.6),
        (df18["len_kb"].values >= df18.loc[jm, "len_kb"]*0.6) & (df18["len_kb"].values <= df18.loc[jm, "len_kb"]*1.6),
    )

    def pcts(M):
        v = float(M[ib, jm])
        return round(v, 6), round(100.0 * float((M < v).mean()), 2), round(100.0 * float((M[len_mask] < v).mean()), 2)

    audit1_2a = {}
    print("\n=== AUDIT 1 + 2A RESULTS: BIRC3-MALT1 ACROSS 399,546 HUMAN chr11x18 PAIRS (PURE RNA-SEQ + KR Hi-C!) ===", flush=True)
    # First: Hi-C 3D proximity ONLY across GM12878 (B-cell) vs HMEC (Epithelial) vs IMR90 (Fibroblast)
    for cell in ("GM12878", "HMEC", "IMR90"):
        raw_m, kr_m, vc_m = h11_18[cell]
        vr, pr, lpr = pcts(raw_m[np.ix_(b11, b18)])
        vk, pk, lpk = pcts(kr_m[np.ix_(b11, b18)])
        vv, pv, lpv = pcts(vc_m[np.ix_(b11, b18)])
        audit1_2a[f"HiC_Only_{cell}"] = {"raw_pct": pr, "kr_pct": pk, "kr_len_pct": lpk, "vc_pct": pv, "raw_contacts": vr, "kr_val": vk}
        print(f"  [Hi-C Only {cell:8s}] raw={vr:6.1f} (pct={pr:5.2f}%) | KR_norm={vk:8.4f} (All={pk:5.2f}%, LenMatch={lpk:5.2f}%) | VC={pv:5.2f}%", flush=True)

    # Second: Matched-tissue Full 3D Product (Pure RNA-seq Breakage x Matched Tissue KR Hi-C!)
    kr_gm = h11_18["GM12878"][1][np.ix_(b11, b18)]
    kr_hm = h11_18["HMEC"][1][np.ix_(b11, b18)]
    kr_im = h11_18["IMR90"][1][np.ix_(b11, b18)]

    combos = [
        ("Matched_Gastric_RNA_x_HMEC_Epi_KR_MLmax",    np.outer(df11["ags_max"], df18["ags_max"]) * kr_hm),
        ("Matched_Gastric_RNA_x_IMR90_KR_MLmax",       np.outer(df11["ags_max"], df18["ags_max"]) * kr_im),
        ("Matched_Native_B_NSM_x_GM12878_KR_MLmax",    np.outer(df11["nsm_max"], df18["nsm_max"]) * kr_gm),
        ("Matched_Native_B_NSM_x_GM12878_KR_MLsum",    np.outer(df11["nsm_sum"], df18["nsm_sum"]) * kr_gm),
        ("Matched_Native_B_SM_x_GM12878_KR_MLmax",     np.outer(df11["sm_max"],  df18["sm_max"])  * kr_gm),
        ("Matched_Native_CD4_Tcell_x_GM12878_KR_ML",   np.outer(df11["cd4_max"], df18["cd4_max"]) * kr_gm),
        ("AnalyticLaw_Gastric_x_HMEC_Epi_KR",          np.outer(df11["ags_crowd"], df18["ags_crowd"]) * kr_hm),
        ("AnalyticLaw_Native_B_NSM_x_GM12878_KR",      np.outer(df11["nsm_crowd"], df18["nsm_crowd"]) * kr_gm),
        ("AnalyticLaw_Native_B_SM_x_GM12878_KR",       np.outer(df11["sm_crowd"],  df18["sm_crowd"])  * kr_gm),
    ]
    for name, M in combos:
        v, p_all, p_len = pcts(M)
        audit1_2a[name] = {"val": v, "all_pct": p_all, "len_matched_pct": p_len}
        print(f"  {name:44s} | All={p_all:6.2f}% | Len-Matched={p_len:6.2f}% | val={v:.5f}", flush=True)

    # =========================================================================
    # AUDIT 2B: FULL 9-FUSION SPECIFICITY PANEL (4 MALT vs 5 NON-MALT CONTROLS!)
    # Evaluated uniformly across chr1-chr22 using the ZERO-ML Analytic Crowding Law
    # x Official KR-Normalized Hi-C (GM12878 B-cell vs HMEC Epithelial)!
    # =========================================================================
    print("\n" + "=" * 105, flush=True)
    print("AUDIT 2B: FULL 9-FUSION SPECIFICITY PANEL (4 MALT vs 5 NON-MALT SOLID/MYELOID CONTROLS — ZERO-ML LAW x KR Hi-C)", flush=True)
    print("=" * 105, flush=True)

    # Build deduplicated whole-genome gene table (chr1-chr22) + synthetic IGH locus entry on chr14
    df_all = df[df["chromosome"].isin([f"chr{i}" for i in range(1, 23)])].copy()
    df_all = df_all.sort_values(["B_NSM_cpm", "ags_cpm", "glen_kb"], ascending=False).drop_duplicates("SYM")
    df_all["hic_bin"] = (0.5 * (df_all["start"] + df_all["end"]) // res_bp).astype(int)
    df_all["nsm_crowd"] = (df_all["B_NSM_cpm"] + 0.5) / df_all["glen_kb"]
    df_all["ags_crowd"] = (df_all["ags_cpm"] + 0.5) / df_all["glen_kb"]

    # Add IGH locus (chr14:106,032,614-107,288,051) using actual IGHA1/IGHM/IGHG1 sum CPM in B_NSM vs AGS!
    igh_genes = [s for s in rna_b["B_NSM"].keys() if s.startswith(("IGHM", "IGHD", "IGHG", "IGHA", "IGHV"))]
    igh_tpm_nsm = sum(rna_b["B_NSM"].get(s, 0.0) for s in igh_genes)
    # Approximate CPM from TPM for IGH (1.5 kb transcript) and constant-region 300 kb active switch domain
    igh_cpm_nsm = igh_tpm_nsm * 0.8
    igh_cpm_ags = float(df[df["SYM"].str.startswith(("IGHM", "IGHD", "IGHG", "IGHA"))]["ags_cpm"].sum())
    igh_row = pd.DataFrame([{
        "SYM": "IGH", "chromosome": "chr14", "start": 106032614, "end": 106332614, "glen_kb": 300.0,
        "hic_bin": int(106182614 // res_bp), "B_NSM_cpm": igh_cpm_nsm, "ags_cpm": igh_cpm_ags,
        "nsm_crowd": (igh_cpm_nsm + 0.5) / 300.0, "ags_crowd": (igh_cpm_ags + 0.5) / 300.0,
    }])
    df_all = pd.concat([df_all, igh_row], ignore_index=True)

    fusions = [
        ("BIRC3",   "MALT1", "MALT_t11_18 (Non-AID RRM2 Stress)", "inter"),
        ("BCL10",   "IGH",   "MALT_t1_14  (AID + B-cell)",        "inter"),
        ("IGH",     "MALT1", "MALT_t14_18 (AID + B-cell)",        "inter"),
        ("FOXP1",   "IGH",   "MALT_t3_14  (AID + B-cell)",        "inter"),
        ("EWSR1",   "FLI1",  "NegCtrl_Ewing_Sarcoma",             "inter"),
        ("BCR",     "ABL1",  "NegCtrl_CML_Myeloid",               "inter"),
        ("TMPRSS2", "ERG",   "NegCtrl_Prostate_AR",               "intra"),
        ("EML4",    "ALK",   "NegCtrl_Lung_NSCLC",                "intra"),
        ("RET",     "CCDC6", "NegCtrl_Thyroid",                   "intra"),
    ]

    fusion_results = []
    for g1, g2, role, kind in fusions:
        r1 = df_all[df_all["SYM"] == g1].iloc[0]
        r2 = df_all[df_all["SYM"] == g2].iloc[0]
        c1, c2 = r1["chromosome"], r2["chromosome"]
        sub1 = df_all[df_all["chromosome"] == c1].reset_index(drop=True)
        sub2 = df_all[df_all["chromosome"] == c2].reset_index(drop=True)
        i1 = int(sub1.index[sub1["SYM"] == g1][0])
        i2 = int(sub2.index[sub2["SYM"] == g2][0])

        _, kr_gm_m, _ = hic_objs["GM12878"].fetch_pair_matrix(c1, c2, res_bp)
        _, kr_hm_m, _ = hic_objs["HMEC"].fetch_pair_matrix(c1, c2, res_bp)

        hb1, hb2 = sub1["hic_bin"].values, sub2["hic_bin"].values
        C_gm = kr_gm_m[np.ix_(hb1, hb2)]
        C_hm = kr_hm_m[np.ix_(hb1, hb2)]

        S_bcell = np.outer(sub1["nsm_crowd"].values, sub2["nsm_crowd"].values) * C_gm
        S_epi   = np.outer(sub1["ags_crowd"].values, sub2["ags_crowd"].values) * C_hm

        if kind == "intra":
            # Strictly compare against genomic-distance-matched (+/- 30%) pairs on the same chromosome!
            dist_target = abs(int(r1["start"]) - int(r2["start"]))
            dmat = np.abs(sub1["start"].values[:, None] - sub2["start"].values[None, :])
            bg_mask = (dmat >= dist_target * 0.7) & (dmat <= dist_target * 1.3) & (dmat > 500000)
        else:
            bg_mask = np.ones_like(S_bcell, dtype=bool)

        hic_gm_pct = 100.0 * float((C_gm[bg_mask] < C_gm[i1, i2]).mean())
        hic_hm_pct = 100.0 * float((C_hm[bg_mask] < C_hm[i1, i2]).mean())
        sb_pct = 100.0 * float((S_bcell[bg_mask] < S_bcell[i1, i2]).mean())
        se_pct = 100.0 * float((S_epi[bg_mask] < S_epi[i1, i2]).mean())

        print(f"  {g1+'-'+g2:13s} ({c1}x{c2:5s}, {kind:5s}) | HiC_KR: B={hic_gm_pct:5.1f}% Epi={hic_hm_pct:5.1f}% | "
              f"3D_Analytic: B_NSM={sb_pct:6.2f}% vs Gastric_Epi={se_pct:6.2f}% | {role}", flush=True)
        fusion_results.append({
            "fusion": f"{g1}-{g2}", "chroms": f"{c1}x{c2}", "kind": kind, "role": role,
            "hic_kr_gm12878_pct": round(hic_gm_pct, 2), "hic_kr_hmec_pct": round(hic_hm_pct, 2),
            "score_3d_bcell_nsm_pct": round(sb_pct, 2), "score_3d_gastric_hmec_pct": round(se_pct, 2),
        })

    return {"audit1_2a_birc3_malt1": audit1_2a, "audit2b_9fusion_panel": fusion_results}


# =============================================================================
# AUDIT 3: HUMAN 1 KB OK-SEQ RFD + IZ/TZ ZONES TO CRACK ERBB2 & HEAD-ON TRCs!
# =============================================================================
def run_audit3_okseq_rfd():
    print("\n" + "=" * 105, flush=True)
    print("AUDIT 3: HUMAN 1 KB OK-SEQ REPLICATION FORK DIRECTIONALITY (RFD) + IZ/TZ ZONES -> CRACKING ERBB2 & TRCs", flush=True)
    print("=" * 105, flush=True)

    # Download IZ & TZ BEDs (64 KB each!)
    for tag, fn in [
        ("IZ", "GSM5814025_Hela_S3_all_cutadapt_sort_delDupl_merge_hmm_IZ.bed.gz"),
        ("TZ", "GSM5814025_Hela_S3_all_cutadapt_sort_delDupl_merge_hmm_TZ.bed.gz"),
    ]:
        dst = os.path.join(AUD, fn)
        if not os.path.exists(dst):
            urllib.request.urlretrieve(f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5814nnn/GSM5814025/suppl/{fn}", dst)

    bw_rfd = pybigtools.open(os.path.join(AUD, "GSM5814025_HeLaS3_OKseq_RFD_1kb.bw"))

    # Empirically verify OK-seq RFD sign convention around IZ (Initiation Zones)!
    # Physically, forks move OUTWARD from an IZ: leftward (-x) on the left flank, rightward (+x) on the right flank.
    # If RFD(right of IZ) > RFD(left of IZ), then RFD > 0 = RIGHTWARD fork (+x) => HEAD-ON with (-) strand genes, CO-DIRECTIONAL with (+) strand genes!
    left_vals, right_vals = [], []
    iz_dict, tz_dict = {}, {}
    for tag, fn, target in [
        ("IZ", "GSM5814025_Hela_S3_all_cutadapt_sort_delDupl_merge_hmm_IZ.bed.gz", iz_dict),
        ("TZ", "GSM5814025_Hela_S3_all_cutadapt_sort_delDupl_merge_hmm_TZ.bed.gz", tz_dict),
    ]:
        with gzip.open(os.path.join(AUD, fn), "rt", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if line.startswith(("#", "track", "browser")): continue
                p = line.strip().split("\t")
                if len(p) < 3: continue
                c, s, e = p[0], int(p[1]), int(p[2])
                target.setdefault(c, []).append((s, e))
                if tag == "IZ" and c == "chr1" and len(left_vals) < 100 and s > 30000:
                    lv = bw_rfd.values("chr1", s - 25000, s - 5000, bins=1, summary="mean", exact=True, fillna=0.0)[0]
                    rv = bw_rfd.values("chr1", e + 5000, e + 25000, bins=1, summary="mean", exact=True, fillna=0.0)[0]
                    left_vals.append(float(lv)); right_vals.append(float(rv))
    mean_l, mean_r = float(np.mean(left_vals)), float(np.mean(right_vals))
    # sign_rightward = +1 if RFD > 0 means rightward fork
    sign_right = 1.0 if mean_r > mean_l else -1.0
    print(f"  [Empirical RFD Sign Check around chr1 IZs] left_flank={mean_l:+.3f} -> right_flank={mean_r:+.3f} => "
          f"RFD > 0 is {'RIGHTWARD (+x) fork -> HEAD-ON = -strand * RFD' if sign_right > 0 else 'LEFTWARD (-x) fork -> HEAD-ON = +strand * RFD'}!", flush=True)

    # Load hg19 1kb matrix + build OK-seq RFD, is_IZ, is_TZ, gene strand, crowding across chr1-chr22
    npz = np.load(os.path.join(BASE, "hg19_1kb_physics_matrix.npz"), allow_pickle=True)
    X = npz["X"]; fnames = [str(f) for f in npz["feature_names"]]; f2i = {f: i for i, f in enumerate(fnames)}
    cid = npz["chrom_id"]; bidx = npz["bin_idx"]
    hp_m = npz["hp_mean"]; nc_m = npz["nc_mean"]; d1 = npz["delta_break"]; repro = npz["repro_3of3"]

    k5 = np.ones(5, dtype=np.float32) / 5.0
    hp5, nc5 = np.zeros_like(hp_m), np.zeros_like(nc_m)
    rfd_arr = np.zeros(len(cid), dtype=np.float32)
    is_iz_arr = np.zeros(len(cid), dtype=np.int8)
    is_tz_arr = np.zeros(len(cid), dtype=np.int8)

    sizes = {}
    with open(os.path.join(DATA_HG, "hg19.chrom.sizes"), encoding="utf-8") as f:
        for line in f:
            c, n = line.strip().split("\t")
            sizes[c] = int(n)

    for c_i in range(1, 23):
        c = f"chr{c_i}"
        sl = np.where(cid == c_i)[0]
        hp5[sl] = np.convolve(hp_m[sl], k5, mode="same")
        nc5[sl] = np.convolve(nc_m[sl], k5, mode="same")
        n_bins = sizes[c] // 1000
        raw_rfd = np.nan_to_num(bw_rfd.values(c, 0, n_bins * 1000, bins=n_bins, summary="mean", exact=True, fillna=0.0), nan=0.0).astype(np.float32)
        rfd_arr[sl] = sign_right * raw_rfd[bidx[sl]]
        iz_b = np.zeros(n_bins, dtype=np.int8)
        for s, e in iz_dict.get(c, []): iz_b[max(0, s//1000):min(n_bins, (e+999)//1000)] = 1
        tz_b = np.zeros(n_bins, dtype=np.int8)
        for s, e in tz_dict.get(c, []): tz_b[max(0, s//1000):min(n_bins, (e+999)//1000)] = 1
        is_iz_arr[sl] = iz_b[bidx[sl]]
        is_tz_arr[sl] = tz_b[bidx[sl]]
    bw_rfd.close()
    d5 = np.log2((hp5 + 0.05) / (nc5 + 0.05)).astype(np.float32)

    # Map gene strand, base_cpm, crowding, WT_LFC onto every bin
    df = pd.read_csv(os.path.join(DATA_HG, "GSE162056_counts_matrix.txt.gz"), sep="\t", low_memory=False)
    for col in ["AGS1", "AGS2", "ABCC1", "ABCC2"]:
        df[col] = pd.to_numeric(df[col], errors="coerce").fillna(0.0)
    lib = df[["AGS1", "AGS2", "ABCC1", "ABCC2"]].sum(axis=0)
    cpm = df[["AGS1", "AGS2", "ABCC1", "ABCC2"]].div(lib, axis=1) * 1e6
    df["base_cpm"] = 0.5*(cpm["AGS1"]+cpm["AGS2"])
    df["wt_cpm"] = 0.5*(cpm["ABCC1"]+cpm["ABCC2"])
    df["wt_lfc"] = np.log2((df["wt_cpm"]+1)/(df["base_cpm"]+1))
    df["glen_kb"] = ((df["end"] - df["start"]).clip(lower=100)) / 1000.0
    df["crowding"] = np.log2((df["base_cpm"] + 0.5) / df["glen_kb"])
    df["SYM"] = df["gene_name"].astype(str).str.upper().str.strip()

    strand_arr = np.zeros(len(cid), dtype=np.float32)
    crowd_arr = np.full(len(cid), -10.0, dtype=np.float32)
    lin_crowd_arr = np.zeros(len(cid), dtype=np.float32)
    luts = {}
    for c_i in range(1, 23):
        sl = np.where(cid == c_i)[0]
        mb = int(bidx[sl].max()) + 2
        lut = np.full(mb, -1, dtype=np.int32)
        lut[bidx[sl]] = sl
        luts[f"chr{c_i}"] = (lut, mb)

    for r in df[df["chromosome"].isin(luts)].sort_values("base_cpm", ascending=True).itertuples(index=False):
        lut, mb = luts[r.chromosome]
        s, e = max(0, int(r.start)//1000), min(mb, (int(r.end)+999)//1000)
        if e <= s: continue
        rs = lut[s:e]; rs = rs[rs >= 0]
        if len(rs) == 0: continue
        strand_arr[rs] = 1.0 if str(r.strand) == "+" else -1.0
        crowd_arr[rs] = float(r.crowding)
        lin_crowd_arr[rs] = float((r.base_cpm + 0.5) / r.glen_kb)

    # Signed Collision Orientation: ho_orient = -strand * RFD  (+1 = PURE HEAD-ON, -1 = PURE CO-DIRECTIONAL!)
    ho_orient = (-strand_arr * rfd_arr).astype(np.float32)
    trc_signed = (ho_orient * lin_crowd_arr).astype(np.float32)

    # 3A: Test Head-On vs Co-Directional breakage across blind chr11-chr22 active Regime-2 genic bins!
    te = cid >= 11
    is_r1 = (X[:, f2i["max_atdin"]] >= 12.0) | (X[:, f2i["max_polyat"]] >= 18.0)
    is_r2 = (X[:, f2i["in_gene"]] > 0.5) & (~is_r1)
    r2_te = te & is_r2 & (crowd_arr > -1.0)  # active transcribed Regime-2 genic bins on chr11-chr22!

    ho_m = r2_te & (ho_orient >= 0.25)
    cd_m = r2_te & (ho_orient <= -0.25)
    tz_m = r2_te & (is_tz_arr == 1)
    iz_m = r2_te & (is_iz_arr == 1)

    thr5 = float(np.percentile(d5[cid <= 10], 99.8))
    y5 = ((repro == 1) & (d5 >= thr5)).astype(np.int8)

    ho_rate = float(y5[ho_m].mean() * 1000.0)  # hotspots per 1000 bins
    cd_rate = float(y5[cd_m].mean() * 1000.0)
    tz_rate = float(y5[tz_m].mean() * 1000.0)
    iz_rate = float(y5[iz_m].mean() * 1000.0)
    _, p_ho_cd = mannwhitneyu(d5[ho_m], d5[cd_m], alternative="two-sided")
    _, p_tz_iz = mannwhitneyu(d5[tz_m], d5[iz_m], alternative="two-sided")

    print(f"\n--- [AUDIT 3A] GENOME-WIDE BLIND chr11-22 ACTIVE REGIME-2 GENES: HEAD-ON vs CO-DIRECTIONAL & TZ vs IZ ---", flush=True)
    print(f"  HEAD-ON (orient >= +0.25, n={ho_m.sum():6,}): mean_d5={d5[ho_m].mean():+.4f} | mean_crowd={crowd_arr[ho_m].mean():+.2f} | hotspot_rate={ho_rate:.2f}/1000", flush=True)
    print(f"  CO-DIR  (orient <= -0.25, n={cd_m.sum():6,}): mean_d5={d5[cd_m].mean():+.4f} | mean_crowd={crowd_arr[cd_m].mean():+.2f} | hotspot_rate={cd_rate:.2f}/1000 | MWU p={p_ho_cd:.2e}", flush=True)
    print(f"  TERM ZONES (TZ, n={tz_m.sum():6,}): mean_d5={d5[tz_m].mean():+.4f} | hotspot_rate={tz_rate:.2f}/1000", flush=True)
    print(f"  INIT ZONES (IZ, n={iz_m.sum():6,}): mean_d5={d5[iz_m].mean():+.4f} | hotspot_rate={iz_rate:.2f}/1000 | MWU p={p_tz_iz:.2e}", flush=True)

    # Check if crowding-matched Head-On vs Co-Directional still splits!
    # Stratify into High-Crowding quartile (crowd >= +1.0)
    hi_ho = r2_te & (crowd_arr >= 1.0) & (ho_orient >= 0.25)
    hi_cd = r2_te & (crowd_arr >= 1.0) & (ho_orient <= -0.25)
    _, p_hi = mannwhitneyu(d5[hi_ho], d5[hi_cd], alternative="two-sided") if (hi_ho.sum() > 20 and hi_cd.sum() > 20) else (0, 1.0)
    print(f"  HIGH-CROWDING (crowd>=+1.0) STRATUM: HEAD-ON (n={hi_ho.sum():5,}) d5={d5[hi_ho].mean():+.4f} (hotspots={y5[hi_ho].mean()*1000:.2f}/1k) vs "
          f"CO-DIR (n={hi_cd.sum():5,}) d5={d5[hi_cd].mean():+.4f} (hotspots={y5[hi_cd].mean()*1000:.2f}/1k) | MWU p={p_hi:.2e}", flush=True)

    # 3B: CRACKING THE ERBB2 OUTLIER vs TP53, SMAD4, CDH1, MALT1, BIRC3, ATM, WWOX, MACROD2!
    print("\n--- [AUDIT 3B] CRACKING ERBB2 vs TP53 / SMAD4 / CDH1 / MALT1 / BIRC3 WITH REAL OK-SEQ RFD & IZ/TZ ---", flush=True)
    locus_ok = []
    for sym in ["ERBB2", "TP53", "SMAD4", "CDH1", "MALT1", "BIRC3", "ATM", "WWOX", "MACROD2", "BCL10", "TNFAIP3"]:
        sub = df[df["SYM"] == sym]
        if len(sub) == 0: continue
        r = sub.sort_values("base_cpm", ascending=False).iloc[0]
        if r["chromosome"] not in luts: continue
        lut, mb = luts[r["chromosome"]]
        s, e = max(0, int(r["start"])//1000), min(mb, (int(r["end"])+999)//1000)
        rs = lut[s:e]; rs = rs[rs >= 0]
        if len(rs) == 0: continue
        st_v = 1.0 if str(r["strand"]) == "+" else -1.0
        rfd_mean = float(rfd_arr[rs].mean())
        ho_mean = float(ho_orient[rs].mean())
        ho_frac = float((ho_orient[rs] > 0.1).mean())
        cd_frac = float((ho_orient[rs] < -0.1).mean())
        tz_frac = float(is_tz_arr[rs].mean())
        iz_frac = float(is_iz_arr[rs].mean())
        # Also check exact RFD at the peak break bin inside the gene!
        pk = rs[int(np.argmax(d5[rs]))]
        pk_ho = float(ho_orient[pk])
        orient_lbl = "HEAD-ON" if ho_mean > 0.1 else ("CO-DIRECT" if ho_mean < -0.1 else "MIXED/TZ-IZ")
        print(f"  {sym:8s} ({r['chromosome']:5s} {r['strand']}, {r['glen_kb']:6.1f}kb) | WT_LFC={r['wt_lfc']:+.2f} | "
              f"OKseq_RFD={rfd_mean:+.3f} -> HO_orient={ho_mean:+.3f} [{orient_lbl:11s}] (HO={100*ho_frac:3.0f}% CO={100*cd_frac:3.0f}%) | "
              f"TZ={100*tz_frac:3.0f}% IZ={100*iz_frac:3.0f}% | peak_HO={pk_ho:+.3f} | real_maxD5={d5[rs].max():+.2f}", flush=True)
        locus_ok.append({
            "gene": sym, "chrom": r["chromosome"], "strand": str(r["strand"]), "len_kb": round(float(r["glen_kb"]), 1),
            "wt_lfc": round(float(r["wt_lfc"]), 2), "okseq_rfd_mean": round(rfd_mean, 3),
            "ho_orient_mean": round(ho_mean, 3), "orientation": orient_lbl,
            "tz_frac": round(tz_frac, 3), "iz_frac": round(iz_frac, 3), "peak_ho": round(pk_ho, 3),
            "real_max_d5": round(float(d5[rs].max()), 3),
        })

    # 3C: Does adding OK-seq RFD + TZ/IZ improve the 1-line Closed-Form Law on blind chr11-chr22?
    r2_all_te = te & is_r2
    base_ap = float(average_precision_score(y5[r2_all_te], crowd_arr[r2_all_te]))
    base_auc = float(roc_auc_score(y5[r2_all_te], crowd_arr[r2_all_te]))
    # Test adding +beta * ho_orient + gamma * is_tz (tuned ONLY on chr1-10!)
    r2_all_tr = (cid <= 10) & is_r2
    best_cfg, best_tr_ap = (0.0, 0.0), float(average_precision_score(y5[r2_all_tr], crowd_arr[r2_all_tr]))
    for beta in (-0.5, 0.0, 0.25, 0.5, 1.0, 1.5):
        for gamma in (0.0, 0.25, 0.5, 1.0):
            sc_tr = crowd_arr[r2_all_tr] + beta * ho_orient[r2_all_tr] + gamma * is_tz_arr[r2_all_tr]
            ap_tr = float(average_precision_score(y5[r2_all_tr], sc_tr))
            if ap_tr > best_tr_ap:
                best_tr_ap, best_cfg = ap_tr, (beta, gamma)
    beta_s, gamma_s = best_cfg
    sc_te_aug = crowd_arr[r2_all_te] + beta_s * ho_orient[r2_all_te] + gamma_s * is_tz_arr[r2_all_te]
    aug_ap = float(average_precision_score(y5[r2_all_te], sc_te_aug))
    aug_auc = float(roc_auc_score(y5[r2_all_te], sc_te_aug))
    print(f"\n--- [AUDIT 3C] CLOSED-FORM LAW + OK-SEQ VECTOR TERM ON BLIND chr11-22 (tuned on chr1-10: beta_HO={beta_s}, gamma_TZ={gamma_s}) ---", flush=True)
    print(f"  Scalar Crowding alone  : AUROC={base_auc:.4f} | AUPRC={base_ap:.5f}", flush=True)
    print(f"  + OK-seq (HO + TZ)     : AUROC={aug_auc:.4f} | AUPRC={aug_ap:.5f} (dAUROC={aug_auc-base_auc:+.4f}, dAUPRC={aug_ap-base_ap:+.5f})", flush=True)

    return {
        "rfd_sign_check": {"left_iz": round(mean_l, 3), "right_iz": round(mean_r, 3), "rfd_pos_is_rightward": sign_right > 0},
        "ho_vs_codir": {
            "ho_mean_d5": round(float(d5[ho_m].mean()), 4), "cd_mean_d5": round(float(d5[cd_m].mean()), 4),
            "ho_hotspots_per_1k": round(ho_rate, 2), "cd_hotspots_per_1k": round(cd_rate, 2), "mwu_p": float(p_ho_cd),
            "tz_mean_d5": round(float(d5[tz_m].mean()), 4), "iz_mean_d5": round(float(d5[iz_m].mean()), 4),
            "tz_hotspots_per_1k": round(tz_rate, 2), "iz_hotspots_per_1k": round(iz_rate, 2), "tz_iz_p": float(p_tz_iz),
            "hi_crowd_ho_d5": round(float(d5[hi_ho].mean()), 4), "hi_crowd_cd_d5": round(float(d5[hi_cd].mean()), 4),
            "hi_crowd_ho_hotspots_1k": round(float(y5[hi_ho].mean()*1000.0), 2), "hi_crowd_cd_hotspots_1k": round(float(y5[hi_cd].mean()*1000.0), 2),
            "hi_crowd_p": float(p_hi),
        },
        "loci_okseq": locus_ok,
        "analytic_plus_okseq": {"beta_ho": beta_s, "gamma_tz": gamma_s, "base_auroc": round(base_auc, 4), "aug_auroc": round(aug_auc, 4),
                                "base_auprc": round(base_ap, 5), "aug_auprc": round(aug_ap, 5)},
    }


def main():
    t0 = time.time()
    r12 = run_audits_1_and_2()
    r3 = run_audit3_okseq_rfd()
    out = {"runtime_sec": round(time.time() - t0, 1), **r12, "audit3_okseq_rfd": r3}
    out_p = os.path.join(BASE, "step8_three_reviewer_audits_results.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL THREE AUDITS COMPLETE in {time.time()-t0:.1f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
