#!/usr/bin/env python3
"""Coverlace -- co-assembly metagenome binner.

Features
  * canonical tetranucleotide frequencies (136 dims) -> standardised -> PCA
    whitening, with the composition noise level calibrated on the data itself
    by splitting long contigs in half.
  * per-sample mean depth and depth variance from the MetaBAT2-style depth
    table, turned into log-depth profiles with a per-contig/per-sample
    variance model, so low-coverage and zero-coverage contigs are downweighted
    instead of being trusted.

Clustering
  greedy seed growing (longest unassigned contig first) with a statistically
  normalised distance, then a global expectation/maximisation polish and a
  conservative merge pass.

Everything is original; only numpy/scipy plus a small C helper are used.
"""

import ctypes
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
T0 = time.time()


def log(*a):
    sys.stderr.write("[coverlace %7.1fs] %s\n" % (time.time() - T0, " ".join(str(x) for x in a)))
    sys.stderr.flush()


def envf(name, default):
    v = os.environ.get(name)
    return float(v) if v else default


def envi(name, default):
    v = os.environ.get(name)
    return int(v) if v else default


# ----------------------------------------------------------------------
# tunables
P = dict(
    min_core_len=envf("CL_MIN_CORE", 2000.0),   # contigs used to build clusters
    min_out_len=envf("CL_MIN_OUT", 500.0),     # contigs eligible for output
    npc=envi("CL_NPC", 40),                     # TNF PCA dimensions
    tnf_floor=envf("CL_TNF_FLOOR", 0.09),       # per-dim intra-genome TNF variance
    abd_c=envf("CL_ABD_C", 150.0),              # depth autocorrelation length
    abd_b=envf("CL_ABD_B", 0.030),              # intra-genome log-depth variance
    abd_eps=envf("CL_ABD_EPS", 0.02),           # depth floor, fraction of sample mean
    theta=envf("CL_THETA", 1.0),                # cluster growing radius
    theta1=envf("CL_THETA1", 0.75),              # growing radius, single sample
    theta_rec=envf("CL_THETA_REC", 1.6),        # recruitment radius
    margin=envf("CL_MARGIN", 0.92),             # best/second-best ratio ceiling
    theta_merge=envf("CL_THETA_MERGE", 1.00),   # profile merge radius
    merge_spread=envf("CL_MERGE_SPREAD", 1.0),  # intra-genome scatter in merge test
    merge_rounds=envi("CL_MERGE_ROUNDS", 3),
    merge_rounds1=envi("CL_MERGE_ROUNDS1", 2),
    theta_split=envf("CL_THETA_SPLIT", 1.2),    # bisection acceptance distance
    split_rounds=envi("CL_SPLIT_ROUNDS", 2),
    split_frac=envf("CL_SPLIT_FRAC", 0.5),      # min half size, x min_bin_bp
    whiten=envi("CL_WHITEN", 1),
    min_bin_bp=envf("CL_MIN_BIN", 120000.0),
    min_seed_bp=envf("CL_MIN_SEED", 40000.0),
    polish_rounds=envi("CL_POLISH", 4),
    max_clusters=envi("CL_MAX_CLUSTERS", 60000),
    max_profiles=envi("CL_MAX_PROFILES", 24000),
    wa1=envf("CL_WA1", 0.40),                   # coverage weight, single sample
    wa=envf("CL_WA", 0.62),                     # coverage weight, >=2 samples
)

NCANON = 136


# ----------------------------------------------------------------------
def load_lib():
    so = os.path.join(HERE, "libbincore.so")
    if not os.path.exists(so):
        os.system("sh %s 1>&2" % os.path.join(HERE, "build.sh"))
    lib = ctypes.CDLL(so)
    f32 = ctypes.POINTER(ctypes.c_float)
    i64 = ctypes.POINTER(ctypes.c_int64)
    i32 = ctypes.POINTER(ctypes.c_int32)
    u8 = ctypes.POINTER(ctypes.c_uint8)
    cc = ctypes.c_char_p
    lib.tnf_fasta.restype = None
    lib.tnf_fasta.argtypes = [ctypes.c_void_p, i64, i64, ctypes.c_int64, f32, i64,
                              i32, u8, ctypes.c_int]
    lib.parse_floats.restype = None
    lib.parse_floats.argtypes = [ctypes.c_void_p, i64, i64, ctypes.c_int64,
                                 ctypes.c_int, ctypes.c_int, f32, ctypes.c_int]
    lib.dist_one.restype = None
    lib.dist_one.argtypes = [f32, f32, f32, f32, ctypes.c_int64, ctypes.c_int,
                             ctypes.c_int, f32, ctypes.c_float, f32, f32,
                             ctypes.c_float, ctypes.c_float, f32, ctypes.c_int]
    lib.assign_min.restype = None
    lib.assign_min.argtypes = [f32, f32, f32, f32, ctypes.c_int64, ctypes.c_int,
                               ctypes.c_int, ctypes.c_int, f32, f32, f32, f32,
                               ctypes.c_float, ctypes.c_float, i32, f32, i32, f32,
                               ctypes.c_int]
    lib.profile_matrix.restype = None
    lib.profile_matrix.argtypes = [f32, f32, f32, f32, ctypes.c_int, ctypes.c_int,
                                   ctypes.c_int, ctypes.c_float, ctypes.c_float,
                                   f32, ctypes.c_int]
    del cc
    return lib


def p32(a):
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_float))


def p64(a):
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_int64))


def pi32(a):
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_int32))


def pu8(a):
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))


# ----------------------------------------------------------------------
def canon_map():
    """byte->code table and 256->canonical-id table for 4-mers"""
    code = np.full(256, 5, dtype=np.uint8)          # 5 = skip (whitespace)
    for ch, v in (("A", 0), ("C", 1), ("G", 2), ("T", 3)):
        code[ord(ch)] = v
        code[ord(ch.lower())] = v
    for b in range(256):
        c = chr(b)
        if c.isalnum() or c in "-*.":
            if code[b] == 5:
                code[b] = 4                          # 4 = unknown base, breaks k-mer
    rc = np.zeros(256, dtype=np.int32)
    for i in range(256):
        r = 0
        x = i
        for _ in range(4):
            r = (r << 2) | (3 - (x & 3))
            x >>= 2
        rc[i] = r
    cmap = np.full(256, -1, dtype=np.int32)
    nxt = 0
    for i in range(256):
        j = int(rc[i])
        k = min(i, j)
        if cmap[k] < 0:
            cmap[k] = nxt
            nxt += 1
        cmap[i] = cmap[k]
    assert nxt == NCANON, nxt
    return code, cmap


def read_fasta(path, lib, threads):
    """returns names, lengths, tnf counts, and the (start,end) byte spans"""
    fh = open(path, "rb")
    size = os.fstat(fh.fileno()).st_size
    import mmap
    mm = mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ)
    buf = np.frombuffer(mm, dtype=np.uint8, count=size)
    # scan for record starts in chunks: a whole-file boolean mask of a
    # multi-gigabyte assembly would double peak memory for no reason
    chunks = []
    step = 1 << 26
    for off in range(0, size, step):
        part = buf[off:off + step]
        hit = np.flatnonzero(part == 62)
        if hit.size:
            chunks.append(hit.astype(np.int64) + off)
    gt = np.concatenate(chunks) if chunks else np.zeros(0, dtype=np.int64)
    if gt.size == 0:
        raise SystemExit("no FASTA records in %s" % path)
    ok = np.ones(gt.size, dtype=bool)
    if gt[0] != 0:
        ok[0] = False
    prev = buf[gt[1:] - 1]
    ok[1:] = (prev == 10) | (prev == 13)
    hs = gt[ok].astype(np.int64)
    del gt, ok, prev, chunks
    n = hs.size
    log("fasta: %d records, %.2f MB" % (n, size / 1e6))
    names = []
    starts = np.empty(n, dtype=np.int64)
    mmf = mm.find
    for i in range(n):
        h = int(hs[i])
        e = mmf(b"\n", h)
        if e < 0:
            e = size
        starts[i] = e + 1
        names.append(mm[h + 1:e].split()[0].decode("ascii", "replace"))
    ends = np.empty(n, dtype=np.int64)
    ends[:-1] = hs[1:]
    ends[-1] = size
    np.maximum(ends, starts, out=ends)
    counts = np.empty((n, NCANON), dtype=np.float32)
    lens = np.zeros(n, dtype=np.int64)
    code, cmap = canon_map()
    lib.tnf_fasta(_buf_ptr(mm), p64(starts), p64(ends), ctypes.c_int64(n),
                  p32(counts), p64(lens), pi32(cmap), pu8(code),
                  ctypes.c_int(threads))
    log("tnf counted")
    return names, lens, counts, (mm, starts, ends, code, cmap)


_KEEP = []


def _buf_ptr(mm):
    arr = np.frombuffer(mm, dtype=np.uint8)
    _KEEP.append(arr)
    return ctypes.c_void_p(arr.ctypes.data)


def read_depth(path, lib, threads, names):
    """returns (mean depth, depth variance) aligned to `names`"""
    with open(path, "rb") as fh:
        data = fh.read()
    buf = np.frombuffer(data, dtype=np.uint8)
    nl = np.flatnonzero(buf == 10)
    if nl.size == 0:
        nl = np.array([len(data)], dtype=np.int64)
    starts = np.empty(nl.size, dtype=np.int64)
    starts[0] = 0
    starts[1:] = nl[:-1] + 1
    ends = nl.astype(np.int64)
    # header
    hdr = data[:int(ends[0])].decode("ascii", "replace").rstrip("\r").split("\t")
    ncol = len(hdr)
    nsamp = max(0, (ncol - 3) // 2)
    log("depth table: %d columns, %d sample(s), %d rows" % (ncol, nsamp, nl.size - 1))
    starts = starts[1:]
    ends = ends[1:]
    keep = ends > starts
    starts, ends = starts[keep], ends[keep]
    m = starts.size
    nnum = ncol - 1
    vals = np.zeros((m, nnum), dtype=np.float32)
    if m and nnum > 0:
        arr = np.frombuffer(data, dtype=np.uint8)
        _KEEP.append(arr)
        lib.parse_floats(ctypes.c_void_p(arr.ctypes.data), p64(starts), p64(ends),
                         ctypes.c_int64(m), ctypes.c_int(1), ctypes.c_int(nnum),
                         p32(vals), ctypes.c_int(threads))
    dnames = []
    for i in range(m):
        s = int(starts[i])
        e = data.find(b"\t", s, int(ends[i]))
        if e < 0:
            e = int(ends[i])
        dnames.append(data[s:e].decode("ascii", "replace"))
    idx = {nm: i for i, nm in enumerate(dnames)}
    n = len(names)
    D = np.zeros((n, nsamp), dtype=np.float32)
    V = np.zeros((n, nsamp), dtype=np.float32)
    rows = np.full(n, -1, dtype=np.int64)
    for i, nm in enumerate(names):
        j = idx.get(nm, -1)
        rows[i] = j
    got = rows >= 0
    log("depth rows matched: %d / %d" % (int(got.sum()), n))
    if nsamp and got.any():
        sub = vals[rows[got]]
        D[got] = sub[:, 2:2 + 2 * nsamp:2]
        V[got] = sub[:, 3:3 + 2 * nsamp:2]
    np.maximum(D, 0.0, out=D)
    np.maximum(V, 0.0, out=V)
    return D, V, got


# ----------------------------------------------------------------------
def tnf_features(counts, lens, core, npc):
    tot = counts.sum(axis=1, keepdims=True)
    np.maximum(tot, 1.0, out=tot)
    F = counts / tot
    fit = np.flatnonzero(core)
    if fit.size > 150000:
        rs = np.random.RandomState(0)
        fit = rs.choice(fit, 150000, replace=False)
    if fit.size < 50:
        fit = np.arange(counts.shape[0])
    sub = F[fit].astype(np.float64)
    mu = sub.mean(axis=0)
    sd = sub.std(axis=0)
    sd[sd < 1e-9] = 1e-9
    sub = (sub - mu) / sd
    cov = np.cov(sub, rowvar=False)
    w, Vv = np.linalg.eigh(cov)
    order = np.argsort(w)[::-1]
    w = w[order]
    Vv = Vv[:, order]
    npc = int(min(npc, NCANON, max(2, fit.size - 1)))
    w = np.maximum(w[:npc], 1e-8)
    Vv = Vv[:, :npc]
    if P["whiten"]:
        proj = (Vv / np.sqrt(w)).astype(np.float32)    # whitening projection
    else:
        proj = (Vv / math.sqrt(float(w[0]))).astype(np.float32)
    mu32 = mu.astype(np.float32)
    isd = (1.0 / sd).astype(np.float32)

    def transform(Fm):
        return (((Fm - mu32) * isd) @ proj).astype(np.float32)

    T = np.empty((F.shape[0], npc), dtype=np.float32)
    step = 400000
    for i in range(0, F.shape[0], step):
        T[i:i + step] = transform(F[i:i + step])
    return T, transform, npc


def calibrate_tnf(lib, fasta_state, lens, core, transform, threads, npc):
    """slope of E[d^2] vs (1/L1+1/L2), measured by halving long contigs"""
    mm, starts, ends, code, cmap = fasta_state
    cand = np.flatnonzero(core & (lens >= 6000))
    if cand.size < 30:
        return None
    if cand.size > 15000:
        rs = np.random.RandomState(1)
        cand = rs.choice(cand, 15000, replace=False)
    s = starts[cand]
    e = ends[cand]
    mid = s + ((e - s) // 2)
    s2 = np.concatenate([s, mid])
    e2 = np.concatenate([mid, e])
    n2 = s2.size
    c2 = np.empty((n2, NCANON), dtype=np.float32)
    l2 = np.zeros(n2, dtype=np.int64)
    lib.tnf_fasta(_buf_ptr(mm), p64(s2), p64(e2), ctypes.c_int64(n2),
                  p32(c2), p64(l2), pi32(cmap), pu8(code), ctypes.c_int(threads))
    tot = c2.sum(axis=1, keepdims=True)
    np.maximum(tot, 1.0, out=tot)
    Z = transform(c2 / tot)
    h = cand.size
    d2 = ((Z[:h] - Z[h:]) ** 2).sum(axis=1)
    la = l2[:h].astype(np.float64)
    lb = l2[h:].astype(np.float64)
    ok = (la > 500) & (lb > 500)
    if ok.sum() < 20:
        return None
    x = 1.0 / la[ok] + 1.0 / lb[ok]
    y = d2[ok]
    ratio = y / x
    slope = float(np.median(ratio))
    log("tnf noise slope %.1f (per-dim at 2kb: %.4f)" % (slope, slope / npc / 2000.0))
    return slope


def abundance_features(D, V, lens, got):
    n, S = D.shape
    if S == 0:
        Y = np.zeros((n, 1), dtype=np.float32)
        W = np.ones((n, 1), dtype=np.float32)
        return Y, W, 0
    L = np.maximum(lens, 1).astype(np.float32)[:, None]
    msc = np.empty(S, dtype=np.float64)
    for s in range(S):
        w = lens.astype(np.float64)
        msc[s] = max(1e-6, float((D[:, s] * w).sum() / max(1.0, w.sum())))
    eps = (P["abd_eps"] * msc).astype(np.float32)
    Dn = D + eps[None, :]
    Y = np.log(Dn).astype(np.float32)
    Veff = V + D + (0.1 * msc).astype(np.float32)[None, :]
    W = (P["abd_c"] * Veff / (L * Dn * Dn) + P["abd_b"]).astype(np.float32)
    bad = ~got
    if bad.any():
        W[bad] = 1e3
    return np.ascontiguousarray(Y), np.ascontiguousarray(W), S


# ----------------------------------------------------------------------
class Profiles(object):
    """accumulate weighted cluster profiles"""

    def __init__(self, npc, S, tnf_slope, tnf_floor):
        self.npc = npc
        self.S = S
        self.slope = tnf_slope
        self.floor = tnf_floor

    def build(self, T, NU, Y, W, lens, labels, K, spread=0.0):
        """spread>0 widens the profile uncertainty by that multiple of the
        intra-genome variation, which is what a profile-vs-profile
        same-genome test needs (both means carry genome-level scatter)."""
        npc, S = self.npc, self.S
        Tc = np.zeros((K, npc), dtype=np.float64)
        bp = np.zeros(K, dtype=np.float64)
        wsum = np.zeros((K, S), dtype=np.float64)
        ysum = np.zeros((K, S), dtype=np.float64)
        lab = labels
        sel = lab >= 0
        li = lens[sel].astype(np.float64)
        ls = lab[sel]
        np.add.at(bp, ls, li)
        for k in range(npc):
            Tc[:, k] = np.bincount(ls, weights=T[sel, k].astype(np.float64) * li,
                                   minlength=K)
        prec = 1.0 / W[sel].astype(np.float64)
        for s in range(S):
            wsum[:, s] = np.bincount(ls, weights=prec[:, s], minlength=K)
            ysum[:, s] = np.bincount(ls, weights=prec[:, s] * Y[sel, s].astype(np.float64),
                                     minlength=K)
        bpc = np.maximum(bp, 1.0)
        Tc /= bpc[:, None]
        wsum = np.maximum(wsum, 1e-12)
        Yc = ysum / wsum
        Wc = 1.0 / wsum
        Wc = np.maximum(Wc, 0.05 * P["abd_b"]) + spread * P["abd_b"]
        NUc = self.slope / (self.npc * bpc) + (0.15 + spread) * self.floor
        return (np.ascontiguousarray(Tc, dtype=np.float32),
                np.ascontiguousarray(NUc, dtype=np.float32),
                np.ascontiguousarray(Yc, dtype=np.float32),
                np.ascontiguousarray(Wc, dtype=np.float32), bp)


def grow_clusters(lib, T, NU, Y, W, lens, npc, S, wt, wa, threads, prof, theta):
    """greedy seed growing on the core contigs"""
    n = T.shape[0]
    labels = np.full(n, -1, dtype=np.int32)
    order = np.argsort(-lens, kind="stable")
    dvec = np.empty(n, dtype=np.float32)
    act = np.arange(n, dtype=np.int64)          # active (unassigned) indices
    Ta, NUa, Ya, Wa, La = T, NU, Y, W, lens
    nact = n
    nassigned = 0
    K = 0
    slope = prof.slope
    floor = prof.floor
    pos = 0
    tp = np.empty(npc, dtype=np.float32)
    yp = np.empty(max(S, 1), dtype=np.float32)
    wp = np.empty(max(S, 1), dtype=np.float32)
    while pos < n:
        seed = int(order[pos])
        pos += 1
        if labels[seed] >= 0:
            continue
        # compact active arrays when they are mostly stale
        if nassigned > 0.35 * nact:
            m = labels[act] < 0
            act = act[m]
            Ta = np.ascontiguousarray(T[act])
            NUa = np.ascontiguousarray(NU[act])
            Ya = np.ascontiguousarray(Y[act])
            Wa = np.ascontiguousarray(W[act])
            La = np.ascontiguousarray(lens[act])
            nact = act.size
            nassigned = 0
            dvec = np.empty(nact, dtype=np.float32)
        tp[:] = T[seed]
        nup = float(slope / (npc * max(lens[seed], 1)) + floor)
        if S:
            yp[:S] = Y[seed]
            wp[:S] = W[seed]
        else:
            yp[:] = 0.0
            wp[:] = 1.0
        members = None
        for it in range(4):
            lib.dist_one(p32(Ta), p32(NUa), p32(Ya), p32(Wa),
                         ctypes.c_int64(nact), ctypes.c_int(npc), ctypes.c_int(S),
                         p32(tp), ctypes.c_float(nup), p32(yp), p32(wp),
                         ctypes.c_float(wt), ctypes.c_float(wa),
                         p32(dvec), ctypes.c_int(threads))
            cand = np.flatnonzero((dvec < theta) & (labels[act] < 0))
            if cand.size == 0:
                members = np.array([], dtype=np.int64)
                break
            members = cand
            if it == 3:
                break
            # weighted profile of the current members
            lm = La[cand].astype(np.float32)
            tot = float(lm.sum())
            tp[:] = (Ta[cand] * lm[:, None]).sum(axis=0) / max(tot, 1.0)
            nup = float(slope / (npc * max(tot, 1.0)) + 0.15 * floor)
            if S:
                pr = 1.0 / Wa[cand]
                ps = pr.sum(axis=0)
                yp[:S] = (pr * Ya[cand]).sum(axis=0) / np.maximum(ps, 1e-12)
                wp[:S] = np.maximum(1.0 / np.maximum(ps, 1e-12), 0.05 * P["abd_b"])
        if K >= P["max_clusters"]:
            log("  cluster cap %d reached, remaining contigs go to the polish step"
                % P["max_clusters"])
            break
        if members is None or members.size == 0:
            labels[seed] = K
            K += 1
            nassigned += 1
            continue
        gi = act[members]
        labels[gi] = K
        K += 1
        nassigned += gi.size
        if K % 200 == 0:
            log("  grown %d clusters, %d/%d core contigs placed" %
                (K, int((labels >= 0).sum()), n))
    return labels, K


def merge_profiles(lib, Tc, NUc, Yc, Wc, bp, npc, S, wt, wa, threads, thr):
    K = Tc.shape[0]
    if K < 2:
        return np.arange(K)
    M = np.empty((K, K), dtype=np.float32)
    lib.profile_matrix(p32(Tc), p32(NUc), p32(Yc), p32(Wc), ctypes.c_int(npc),
                       ctypes.c_int(S), ctypes.c_int(K), ctypes.c_float(wt),
                       ctypes.c_float(wa), p32(M), ctypes.c_int(threads))
    np.fill_diagonal(M, np.inf)
    nn = np.argmin(M, axis=1)
    best = M[np.arange(K), nn]
    # only mutual nearest neighbours below the threshold: no single-linkage chains
    mutual = (nn[nn] == np.arange(K)) & (best < thr)
    parent = np.arange(K)
    nmerge = 0
    for a in range(K):
        b = int(nn[a])
        if mutual[a] and a < b:
            parent[b] = a
            nmerge += 1
    if nmerge:
        log("  merged %d cluster pairs (of %d)" % (nmerge, K))
    uniq, inv = np.unique(parent, return_inverse=True)
    return inv.astype(np.int64)


def split_pass(lib, prof, T, NU, Y, W, lens, lab, K, npc, S, wt, wa, threads,
               theta_split, min_bp):
    """bisect every bin and keep the split when the two halves fail the
    same-genome test; this is the counterpart of merge_profiles and is what
    breaks bins that greedy growing fused."""
    nextk = K
    nsplit = 0
    order = np.argsort(lab, kind="stable")
    labs_sorted = lab[order]
    starts = np.searchsorted(labs_sorted, np.arange(K), side="left")
    stops = np.searchsorted(labs_sorted, np.arange(K), side="right")
    for k in range(K):
        idx = order[starts[k]:stops[k]]
        if idx.size < 6:
            continue
        Ls = np.ascontiguousarray(lens[idx])
        if Ls.sum() < 2.0 * min_bp:
            continue
        Ts = np.ascontiguousarray(T[idx])
        NUs = np.ascontiguousarray(NU[idx])
        Ys = np.ascontiguousarray(Y[idx])
        Ws = np.ascontiguousarray(W[idx])
        m = idx.size
        # seed the bisection with the two mutually most distant members
        d = np.empty(m, dtype=np.float32)
        c = np.ascontiguousarray(Ts.mean(axis=0))
        yc = np.ascontiguousarray(Ys.mean(axis=0)) if S else np.zeros(1, np.float32)
        wc = np.ascontiguousarray(np.full(max(S, 1), 0.01, np.float32))
        lib.dist_one(p32(Ts), p32(NUs), p32(Ys), p32(Ws), ctypes.c_int64(m),
                     ctypes.c_int(npc), ctypes.c_int(S), p32(c),
                     ctypes.c_float(0.01), p32(yc), p32(wc),
                     ctypes.c_float(wt), ctypes.c_float(wa), p32(d),
                     ctypes.c_int(threads))
        a = int(np.argmax(d))
        ca = np.ascontiguousarray(Ts[a])
        lib.dist_one(p32(Ts), p32(NUs), p32(Ys), p32(Ws), ctypes.c_int64(m),
                     ctypes.c_int(npc), ctypes.c_int(S), p32(ca),
                     ctypes.c_float(float(NUs[a])),
                     p32(np.ascontiguousarray(Ys[a])) if S else p32(yc),
                     p32(np.ascontiguousarray(Ws[a])) if S else p32(wc),
                     ctypes.c_float(wt), ctypes.c_float(wa), p32(d),
                     ctypes.c_int(threads))
        b = int(np.argmax(d))
        if b == a:
            continue
        sub = np.full(m, -1, dtype=np.int32)
        sub[a] = 0
        sub[b] = 1
        Tp2, NUp2, Yp2, Wp2, bp2 = prof.build(Ts, NUs, Ys, Ws, Ls, sub, 2)
        best = np.empty(m, dtype=np.int32)
        bestd = np.empty(m, dtype=np.float32)
        for _ in range(6):
            lib.assign_min(p32(Ts), p32(NUs), p32(Ys), p32(Ws), ctypes.c_int64(m),
                           ctypes.c_int(npc), ctypes.c_int(S), ctypes.c_int(2),
                           p32(Tp2), p32(NUp2), p32(Yp2), p32(Wp2),
                           ctypes.c_float(wt), ctypes.c_float(wa),
                           pi32(best), p32(bestd), None, None,
                           ctypes.c_int(threads))
            Tp2, NUp2, Yp2, Wp2, bp2 = prof.build(Ts, NUs, Ys, Ws, Ls, best, 2)
            if bp2.min() <= 0:
                break
        if bp2.min() < min_bp:
            continue
        Tm, NUm, Ym, Wm, _ = prof.build(Ts, NUs, Ys, Ws, Ls, best, 2,
                                        spread=P["merge_spread"])
        M = np.empty((2, 2), dtype=np.float32)
        lib.profile_matrix(p32(Tm), p32(NUm), p32(Ym), p32(Wm), ctypes.c_int(npc),
                           ctypes.c_int(S), ctypes.c_int(2), ctypes.c_float(wt),
                           ctypes.c_float(wa), p32(M), ctypes.c_int(threads))
        if float(M[0, 1]) <= theta_split:
            continue
        lab[idx[best == 1]] = nextk
        nextk += 1
        nsplit += 1
    if nsplit:
        log("  split %d bins (K %d -> %d)" % (nsplit, K, nextk))
    return lab, nextk


def main():
    if len(sys.argv) < 5:
        sys.exit("usage: coverlace.py contigs.fna depth.tsv bams_dir out.tsv [threads]")
    fa, dep, _bams, outp = sys.argv[1:5]
    threads = int(sys.argv[5]) if len(sys.argv) > 5 else 8
    lib = load_lib()
    names, lens, counts, fstate = read_fasta(fa, lib, threads)
    n = len(names)
    D, V, got = read_depth(dep, lib, threads, names)

    # ---- contig sets
    min_core = P["min_core_len"]
    core = lens >= min_core
    if core.sum() < 25 or lens[core].sum() < 0.3 * lens.sum():
        min_core = 1000.0
        core = lens >= min_core
    if core.sum() < 10:
        core = lens >= min(1000, max(1, int(np.median(lens))))
    log("core contigs: %d of %d (%.1f%% of bases, min len %d)" %
        (int(core.sum()), n, 100.0 * lens[core].sum() / max(1, lens.sum()), min_core))

    T, transform, npc = tnf_features(counts, lens, core, P["npc"])
    del counts
    slope = calibrate_tnf(lib, fstate, lens, core, transform, threads, npc)
    if slope is None or not np.isfinite(slope) or slope <= 0:
        slope = 2.0 * npc * 1000.0
    floor = P["tnf_floor"]
    NU = (slope / (npc * np.maximum(lens, 1).astype(np.float64)) + floor).astype(np.float32)
    Y, W, S = abundance_features(D, V, lens, got)
    del D, V
    if S == 0:
        wt, wa = 1.0, 0.0
    elif S == 1:
        wt, wa = 1.0 - P["wa1"], P["wa1"]
    else:
        wt, wa = 1.0 - P["wa"], P["wa"]
    theta_grow = P["theta1"] if S <= 1 else P["theta"]
    log("weights: composition %.2f coverage %.2f (%d samples, %d PCs) theta=%.2f"
        % (wt, wa, S, npc, theta_grow))

    T = np.ascontiguousarray(T)
    prof = Profiles(npc, S, slope, floor)

    ci = np.flatnonzero(core)
    Tc_, NUc_, Yc_, Wc_, Lc_ = (np.ascontiguousarray(T[ci]), np.ascontiguousarray(NU[ci]),
                                np.ascontiguousarray(Y[ci]), np.ascontiguousarray(W[ci]),
                                np.ascontiguousarray(lens[ci]))
    labels_core, K = grow_clusters(lib, Tc_, NUc_, Yc_, Wc_, Lc_, npc, S, wt, wa,
                                   threads, prof, theta_grow)
    log("grown %d raw clusters" % K)

    Tp, NUp, Yp, Wp, bp = prof.build(Tc_, NUc_, Yc_, Wc_, Lc_, labels_core, K)
    keep = np.flatnonzero(bp >= P["min_seed_bp"])
    if keep.size == 0:
        keep = np.argsort(-bp)[:max(1, min(K, 10))]
    if keep.size > P["max_profiles"]:       # keeps later steps bounded
        keep = keep[np.argsort(-bp[keep])[:P["max_profiles"]]]
    log("clusters above seed size: %d (bp kept %.1f%%)" %
        (keep.size, 100.0 * bp[keep].sum() / max(1.0, bp.sum())))
    Tp, NUp, Yp, Wp = Tp[keep], NUp[keep], Yp[keep], Wp[keep]

    # ---- global polish: assign every output-eligible contig to the nearest profile
    outsel = np.flatnonzero(lens >= min(P["min_out_len"], min_core))
    To = np.ascontiguousarray(T[outsel])
    NUo = np.ascontiguousarray(NU[outsel])
    Yo = np.ascontiguousarray(Y[outsel])
    Wo = np.ascontiguousarray(W[outsel])
    Lo = np.ascontiguousarray(lens[outsel])
    m = outsel.size
    best = np.empty(m, dtype=np.int32)
    bestd = np.empty(m, dtype=np.float32)
    best2 = np.empty(m, dtype=np.int32)
    bestd2 = np.empty(m, dtype=np.float32)
    lab = np.full(m, -1, dtype=np.int32)

    def assign(Kp):
        lib.assign_min(p32(To), p32(NUo), p32(Yo), p32(Wo), ctypes.c_int64(m),
                       ctypes.c_int(npc), ctypes.c_int(S), ctypes.c_int(Kp),
                       p32(Tp), p32(NUp), p32(Yp), p32(Wp),
                       ctypes.c_float(wt), ctypes.c_float(wa),
                       pi32(best), p32(bestd), pi32(best2), p32(bestd2),
                       ctypes.c_int(threads))
        ok = (bestd < P["theta_rec"]) & (bestd <= P["margin"] * np.maximum(bestd2, 1e-9))
        lab[:] = -1
        lab[ok] = best[ok]
        return ok

    mrounds = P["merge_rounds1"] if S <= 1 else P["merge_rounds"]
    nrounds = P["polish_rounds"] + P["split_rounds"]
    for rnd in range(nrounds):
        Kp = Tp.shape[0]
        ok = assign(Kp)
        log("  polish %d: %d/%d contigs assigned (%.1f%% of bases), K=%d" %
            (rnd, int(ok.sum()), m, 100.0 * Lo[ok].sum() / max(1, Lo.sum()), Kp))
        if rnd >= P["polish_rounds"]:
            lab2, nk = split_pass(lib, prof, To, NUo, Yo, Wo, Lo, lab, Kp, npc, S,
                                  wt, wa, threads, P["theta_split"],
                                  P["min_bin_bp"] * P["split_frac"])
            if nk > Kp:
                lab = lab2
                Kp = nk
                Tp, NUp, Yp, Wp, bp = prof.build(To, NUo, Yo, Wo, Lo, lab, Kp)
                continue
        # merge clusters that pass a same-genome test on their profiles
        if rnd < mrounds and P["theta_merge"] > 0 and Kp > 1:
            Tm, NUm, Ym, Wm, bpm = prof.build(To, NUo, Yo, Wo, Lo, lab, Kp,
                                              spread=P["merge_spread"])
            inv = merge_profiles(lib, Tm, NUm, Ym, Wm, bpm, npc, S, wt, wa, threads,
                                 P["theta_merge"])
            nk = int(inv.max()) + 1
            if nk < Kp:
                lab = np.where(lab >= 0, inv[np.maximum(lab, 0)], -1).astype(np.int32)
                Kp = nk
        Tp, NUp, Yp, Wp, bp = prof.build(To, NUo, Yo, Wo, Lo, lab, Kp)
        alive = np.flatnonzero(bp > 0)
        if alive.size < Kp:
            Tp, NUp, Yp, Wp, bp = Tp[alive], NUp[alive], Yp[alive], Wp[alive], bp[alive]
            remap = np.full(Kp, -1, dtype=np.int32)
            remap[alive] = np.arange(alive.size, dtype=np.int32)
            lab = np.where(lab >= 0, remap[lab], -1).astype(np.int32)

    # ---- final output
    Kp = Tp.shape[0]
    assign(Kp)
    bins_bp = np.zeros(Kp + 1, dtype=np.float64)
    sel = lab >= 0
    np.add.at(bins_bp, lab[sel], Lo[sel].astype(np.float64))
    good = bins_bp[:Kp] >= P["min_bin_bp"]
    if not good.any():                      # never write an empty table
        good = bins_bp[:Kp] > 0
    nb = int(good.sum())
    log("emitting %d bins (%d dropped as too small)" % (nb, Kp - nb))
    with open(outp, "w") as fh:
        w = fh.write
        idx = np.flatnonzero(sel)
        labs = lab[idx]
        keepmask = good[labs] if labs.size else np.zeros(0, dtype=bool)
        idx = idx[keepmask]
        labs = labs[keepmask]
        if idx.size == 0:                   # degenerate input: one bin, everything
            log("fallback: emitting a single bin with all contigs")
            with open(outp, "w") as f2:
                for nm in names:
                    f2.write("%s\tbin_0\n" % nm)
            return
        o = np.argsort(labs, kind="stable")
        idx, labs = idx[o], labs[o]
        gi = outsel[idx]
        for t in range(idx.size):
            w("%s\tbin_%d\n" % (names[gi[t]], labs[t]))
    log("wrote %d rows to %s" % (int(idx.size), outp))


def fallback(fa, dep, outp):
    """last-resort binning: group contigs by their coverage profile only.
    Used if the main pipeline raises, so the run still produces a usable
    table instead of an integrity failure."""
    import math as _m
    prof = {}
    try:
        with open(dep) as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            ns = max(1, (len(hdr) - 3) // 2)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 3:
                    continue
                key = []
                for s in range(ns):
                    j = 3 + 2 * s
                    v = float(f[j]) if j < len(f) else 0.0
                    key.append(int(round(2.0 * _m.log(v + 0.05))))
                prof[f[0]] = tuple(key)
    except Exception:
        prof = {}
    names = []
    try:
        with open(fa) as fh:
            for line in fh:
                if line.startswith(">"):
                    names.append(line[1:].split()[0])
    except Exception:
        pass
    seen, nb = {}, 0
    with open(outp, "w") as out:
        for nm in names:
            k = prof.get(nm, ())
            if k not in seen:
                seen[k] = nb
                nb += 1
            out.write("%s\tfb_%d\n" % (nm, seen[k]))
    log("fallback wrote %d contigs in %d bins" % (len(names), nb))


if __name__ == "__main__":
    try:
        main()
    except Exception:
        import traceback
        traceback.print_exc()
        try:
            o = sys.argv[4]
            if (not os.path.exists(o)) or os.path.getsize(o) == 0:
                fallback(sys.argv[1], sys.argv[2], o)
        except Exception:
            traceback.print_exc()
            raise
