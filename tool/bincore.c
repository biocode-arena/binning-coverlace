/* bincore.c -- fast primitives for the Coverlace metagenome binner.
 *
 * Everything here is original code written for this tool: FASTA scanning +
 * canonical tetranucleotide counting, whitespace-tolerant depth-table
 * parsing, and the blocked composition/coverage distance kernels used by the
 * clustering stage.  Threading uses raw pthreads so the shared object has no
 * dependency beyond libc/libm.
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <pthread.h>

#define NCANON 136

/* ------------------------------------------------------------------ */
/* generic thread fan-out over a range [0,n)                          */
typedef void (*range_fn)(void *ctx, int64_t lo, int64_t hi);

typedef struct {
    range_fn fn;
    void *ctx;
    int64_t lo, hi;
} slice_t;

static void *slice_run(void *p)
{
    slice_t *s = (slice_t *)p;
    s->fn(s->ctx, s->lo, s->hi);
    return NULL;
}

static void fan_out(range_fn fn, void *ctx, int64_t n, int nthreads)
{
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 64) nthreads = 64;
    if (n <= 0) return;
    if (nthreads == 1 || n < 2) { fn(ctx, 0, n); return; }
    pthread_t th[64];
    slice_t sl[64];
    int64_t chunk = (n + nthreads - 1) / nthreads;
    int nt = 0;
    for (int i = 0; i < nthreads; i++) {
        int64_t lo = (int64_t)i * chunk;
        if (lo >= n) break;
        int64_t hi = lo + chunk; if (hi > n) hi = n;
        sl[nt].fn = fn; sl[nt].ctx = ctx; sl[nt].lo = lo; sl[nt].hi = hi;
        if (pthread_create(&th[nt], NULL, slice_run, &sl[nt]) != 0) {
            fn(ctx, lo, hi);           /* fall back to inline execution */
            continue;
        }
        nt++;
    }
    for (int i = 0; i < nt; i++) pthread_join(th[i], NULL);
}

/* ------------------------------------------------------------------ */
/* tetranucleotide counting straight out of the FASTA buffer           */
typedef struct {
    const char *buf;
    const int64_t *starts;
    const int64_t *ends;
    float *out;          /* n x NCANON */
    int64_t *lens;       /* n */
    const int32_t *cmap; /* 256 -> canonical id */
    const uint8_t *code; /* byte -> 0..3 base, 4 = other, 5 = skip */
} tnf_ctx;

static void tnf_range(void *p, int64_t lo, int64_t hi)
{
    tnf_ctx *A = (tnf_ctx *)p;
    int32_t cnt[NCANON];
    for (int64_t ci = lo; ci < hi; ci++) {
        memset(cnt, 0, sizeof(cnt));
        const char *q = A->buf + A->starts[ci];
        const char *e = A->buf + A->ends[ci];
        int64_t len = 0;
        unsigned idx = 0;
        int k = 0;
        for (; q < e; q++) {
            uint8_t c = A->code[(uint8_t)*q];
            if (c == 5) continue;
            len++;
            if (c == 4) { k = 0; continue; }
            idx = ((idx << 2) | c) & 0xFFu;
            if (++k >= 4) cnt[A->cmap[idx]]++;
        }
        A->lens[ci] = len;
        float *o = A->out + ci * (int64_t)NCANON;
        for (int j = 0; j < NCANON; j++) o[j] = (float)cnt[j];
    }
}

void tnf_fasta(const char *buf, const int64_t *starts, const int64_t *ends,
               int64_t n, float *out, int64_t *lens,
               const int32_t *cmap, const uint8_t *code, int nthreads)
{
    tnf_ctx A = { buf, starts, ends, out, lens, cmap, code };
    fan_out(tnf_range, &A, n, nthreads);
}

/* ------------------------------------------------------------------ */
/* parse `ncol` floats per line, skipping the first `nskip` fields      */
typedef struct {
    const char *buf;
    const int64_t *lstart;
    const int64_t *lend;
    float *out;
    int nskip, ncol;
} pf_ctx;

static void pf_range(void *p, int64_t lo, int64_t hi)
{
    pf_ctx *A = (pf_ctx *)p;
    for (int64_t i = lo; i < hi; i++) {
        const char *q = A->buf + A->lstart[i];
        const char *e = A->buf + A->lend[i];
        float *o = A->out + i * (int64_t)A->ncol;
        for (int j = 0; j < A->ncol; j++) o[j] = 0.0f;
        int field = 0, col = 0;
        while (q < e && col < A->ncol) {
            /* skip to start of field content */
            while (q < e && (*q == '\t' || *q == ' ' || *q == '\r')) q++;
            if (q >= e) break;
            const char *fs = q;
            while (q < e && *q != '\t' && *q != ' ' && *q != '\r') q++;
            if (field >= A->nskip) {
                char tmp[64];
                size_t L = (size_t)(q - fs);
                if (L > 63) L = 63;
                memcpy(tmp, fs, L);
                tmp[L] = 0;
                o[col++] = strtof(tmp, NULL);
            }
            field++;
        }
    }
}

void parse_floats(const char *buf, const int64_t *lstart, const int64_t *lend,
                  int64_t n, int nskip, int ncol, float *out, int nthreads)
{
    pf_ctx A = { buf, lstart, lend, out, nskip, ncol };
    fan_out(pf_range, &A, n, nthreads);
}

/* ------------------------------------------------------------------ */
/* distance kernels                                                    */
/*
 * Composition term: squared euclidean distance in the whitened TNF space,
 * divided by the pair's expected noise variance (nu_i + nu_j) and by the
 * number of dimensions, so a same-genome pair scores ~1.
 * Coverage term: mean over samples of (dy^2 / (w_i + w_j)), same scaling.
 * Combined: wt * Ztnf + wa * Zabd.
 */
typedef struct {
    const float *T; const float *NU; const float *Y; const float *W;
    int64_t n; int d; int S;
    const float *tp; float nup; const float *yp; const float *wp;
    float wt, wa;
    float *out;
} d1_ctx;

static void d1_range(void *p, int64_t lo, int64_t hi)
{
    d1_ctx *A = (d1_ctx *)p;
    int d = A->d, S = A->S;
    float invd = 1.0f / (float)d, invS = (S > 0) ? 1.0f / (float)S : 0.0f;
    for (int64_t i = lo; i < hi; i++) {
        const float *t = A->T + i * (int64_t)d;
        float ss = 0.0f;
        for (int k = 0; k < d; k++) { float u = t[k] - A->tp[k]; ss += u * u; }
        float zt = ss * invd / (A->NU[i] + A->nup);
        float za = 0.0f;
        if (S > 0) {
            const float *y = A->Y + i * (int64_t)S;
            const float *w = A->W + i * (int64_t)S;
            for (int s = 0; s < S; s++) {
                float u = y[s] - A->yp[s];
                za += u * u / (w[s] + A->wp[s]);
            }
            za *= invS;
        }
        A->out[i] = A->wt * zt + A->wa * za;
    }
}

void dist_one(const float *T, const float *NU, const float *Y, const float *W,
              int64_t n, int d, int S,
              const float *tp, float nup, const float *yp, const float *wp,
              float wt, float wa, float *out, int nthreads)
{
    d1_ctx A = { T, NU, Y, W, n, d, S, tp, nup, yp, wp, wt, wa, out };
    fan_out(d1_range, &A, n, nthreads);
}

/* nearest profile among K, for every contig */
typedef struct {
    const float *T; const float *NU; const float *Y; const float *W;
    int d; int S; int K;
    const float *Tc; const float *NUc; const float *Yc; const float *Wc;
    float wt, wa;
    int32_t *best; float *bestd;
    int32_t *best2; float *bestd2;
} amin_ctx;

static void amin_range(void *p, int64_t lo, int64_t hi)
{
    amin_ctx *A = (amin_ctx *)p;
    int d = A->d, S = A->S, K = A->K;
    float invd = 1.0f / (float)d, invS = (S > 0) ? 1.0f / (float)S : 0.0f;
    for (int64_t i = lo; i < hi; i++) {
        const float *t = A->T + i * (int64_t)d;
        const float *y = A->Y + i * (int64_t)S;
        const float *w = A->W + i * (int64_t)S;
        float nu = A->NU[i];
        float b1 = 1e30f, b2 = 1e30f;
        int i1 = -1, i2 = -1;
        for (int c = 0; c < K; c++) {
            const float *tc = A->Tc + (int64_t)c * d;
            float ss = 0.0f;
            for (int k = 0; k < d; k++) { float u = t[k] - tc[k]; ss += u * u; }
            float val = A->wt * (ss * invd / (nu + A->NUc[c]));
            if (val >= b2) continue;              /* early out */
            if (S > 0) {
                const float *yc = A->Yc + (int64_t)c * S;
                const float *wc = A->Wc + (int64_t)c * S;
                float za = 0.0f;
                for (int s = 0; s < S; s++) {
                    float u = y[s] - yc[s];
                    za += u * u / (w[s] + wc[s]);
                }
                val += A->wa * za * invS;
            }
            if (val < b1) { b2 = b1; i2 = i1; b1 = val; i1 = c; }
            else if (val < b2) { b2 = val; i2 = c; }
        }
        A->best[i] = i1; A->bestd[i] = b1;
        if (A->best2) { A->best2[i] = i2; A->bestd2[i] = b2; }
    }
}

void assign_min(const float *T, const float *NU, const float *Y, const float *W,
                int64_t n, int d, int S, int K,
                const float *Tc, const float *NUc, const float *Yc, const float *Wc,
                float wt, float wa,
                int32_t *best, float *bestd, int32_t *best2, float *bestd2,
                int nthreads)
{
    amin_ctx A = { T, NU, Y, W, d, S, K, Tc, NUc, Yc, Wc, wt, wa,
                   best, bestd, best2, bestd2 };
    fan_out(amin_range, &A, n, nthreads);
}

/* full K x K profile distance matrix (K is small) */
typedef struct {
    const float *Tc; const float *NUc; const float *Yc; const float *Wc;
    int d, S, K; float wt, wa; float *out;
} pm_ctx;

static void pm_range(void *p, int64_t lo, int64_t hi)
{
    pm_ctx *A = (pm_ctx *)p;
    int d = A->d, S = A->S, K = A->K;
    float invd = 1.0f / (float)d, invS = (S > 0) ? 1.0f / (float)S : 0.0f;
    for (int64_t a = lo; a < hi; a++) {
        const float *ta = A->Tc + a * (int64_t)d;
        const float *ya = A->Yc + a * (int64_t)S;
        const float *wa_ = A->Wc + a * (int64_t)S;
        for (int b = 0; b < K; b++) {
            const float *tb = A->Tc + (int64_t)b * d;
            float ss = 0.0f;
            for (int k = 0; k < d; k++) { float u = ta[k] - tb[k]; ss += u * u; }
            float val = A->wt * (ss * invd / (A->NUc[a] + A->NUc[b]));
            if (S > 0) {
                const float *yb = A->Yc + (int64_t)b * S;
                const float *wb = A->Wc + (int64_t)b * S;
                float za = 0.0f;
                for (int s = 0; s < S; s++) {
                    float u = ya[s] - yb[s];
                    za += u * u / (wa_[s] + wb[s]);
                }
                val += A->wa * za * invS;
            }
            A->out[a * (int64_t)K + b] = val;
        }
    }
}

void profile_matrix(const float *Tc, const float *NUc, const float *Yc,
                    const float *Wc, int d, int S, int K,
                    float wt, float wa, float *out, int nthreads)
{
    pm_ctx A = { Tc, NUc, Yc, Wc, d, S, K, wt, wa, out };
    fan_out(pm_range, &A, K, nthreads);
}
