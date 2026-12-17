/* mod8.c - exact test: does a GF(2) matrix multiplication scheme S0 (consistent mod 4) lift to Z/8?
 *
 * S = S0 + 2a + 4c (a,c in {0,1}^N). Conditions (mod 2):  J a = b ,  J c = g(a),
 *   g_e(a) = d1_e + sum_{i<j in supp J_e} a_i a_j + Q_e(a),   Q_e = sum_r [a_U a_V W + a_U V a_W + U a_V a_W],
 *   D = T - B(S0), d = D/2, b = d & 1, d1 = (d >> 1) & 1 (floor).
 * a = p + sum_s z_s kappa_s (RREF of [J|b]); Sigma (sign flips, GL tangents) in ker J is quotiented out (z_s = 0 on pivots of Sigma_z).
 * Linearisation over GF(2): unknowns [c (N) | z (n_eff) | m_st, s<t (n_eff choose 2)], rhs const. Consistency by RREF of M^T.
 * Quadratic part per equation via Gram trick: sum_{i<j} (k_is k_jt + k_it k_js) = sum_{i!=j} k_is k_jt.
 * Layout: U (R x nA, a=i*n2+j), V (R x nB, b=j*n3+k), W (R x nC, c=k*n1+i); var idx U_r[a]=r*nA+a, V_r[b]=R*nA+r*nB+b, W_r[c]=R*(nA+nB)+r*nC+c;
 * eq idx e=(a*nB+b)*nC+c; T[e]=1 iff a=(i,j), b=(j,k), c=(k,i).
 * Usage: mod8 <pk1 base> <id> <outdir> [--tadd e1,e2,...]     (adds 4 to T at those equations: controls)
 */
#include <m4ri/m4ri.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <sys/stat.h>

typedef uint64_t u64;
static int n1, n2, n3, R, nA, nB, nC;
static long NV, NE;
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static int json_int(const char *buf, const char *key) {
    char pat[64]; snprintf(pat, sizeof pat, "\"%s\":", key);
    const char *p = strstr(buf, pat); if (!p) { fprintf(stderr, "no key %s\n", key); exit(2); }
    return atoi(p + strlen(pat));
}
static int lead_bit(mzd_t const *M, rci_t i) {
    word const *row = mzd_row_const(M, i);
    for (wi_t w = 0; w < M->width; w++) if (row[w]) return (int)(w * m4ri_radix + __builtin_ctzll(row[w]));
    return -1;
}
static u64 splitmix(u64 *x) { u64 z = (*x += 0x9e3779b97f4a7c15ULL); z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; return z ^ (z >> 31); }

#define IU(r, a) ((long)(r) * nA + (a))
#define IVv(Rr, r, b) ((long)(Rr) * nA + (long)(r) * nB + (b))
#define IWw(Rr, r, c) ((long)(Rr) * (nA + nB) + (long)(r) * nC + (c))
#define IV(r, b) IVv(R, r, b)
#define IW(r, c) IWw(R, r, c)

/* ---- supports of S0 ---- */
static uint8_t *S0, *U0, *V0, *W0;
static int *Usup, *Vsup, *Wsup, *nUs, *nVs, *nWs;   /* Usup[r*nA + k] ... */

static void bcompute(const u64 *S, int Rr, u64 *E) {  /* E = B(S) over Z (u64, wraps mod 2^64, fine for mod 8) */
    const u64 *U = S, *V = S + (long)Rr * nA, *W = S + (long)Rr * (nA + nB);
    memset(E, 0, NE * 8);
    for (int r = 0; r < Rr; r++) for (int a = 0; a < nA; a++) { u64 ua = U[(long)r * nA + a]; if (!ua) continue;
        for (int b = 0; b < nB; b++) { u64 uv = ua * V[(long)r * nB + b]; if (!uv) continue;
            u64 *Er = E + ((long)a * nB + b) * nC; const u64 *wr = W + (long)r * nC;
            for (int c = 0; c < nC; c++) Er[c] += uv * wr[c]; } }
}
/* out[e] = (J t)_e mod 2 */
static void applyJ(const uint8_t *t, uint8_t *out) {
    memset(out, 0, NE);
    for (int r = 0; r < R; r++) {
        int su = nUs[r], sv = nVs[r], sw = nWs[r]; const int *Us = Usup + (long)r * nA, *Vs = Vsup + (long)r * nB, *Ws = Wsup + (long)r * nC;
        for (int a = 0; a < nA; a++) if (t[IU(r, a)]) for (int y = 0; y < sv; y++) for (int z = 0; z < sw; z++) out[((long)a * nB + Vs[y]) * nC + Ws[z]] ^= 1;
        for (int b = 0; b < nB; b++) if (t[IV(r, b)]) for (int x = 0; x < su; x++) for (int z = 0; z < sw; z++) out[((long)Us[x] * nB + b) * nC + Ws[z]] ^= 1;
        for (int c = 0; c < nC; c++) if (t[IW(r, c)]) for (int x = 0; x < su; x++) for (int y = 0; y < sv; y++) out[((long)Us[x] * nB + Vs[y]) * nC + c] ^= 1;
    }
}
/* mod-2 tangent of the exact Z/8 symmetry (I+2E_pq) on side kind (0: P on n1, 1: Q on n2, 2: R on n3), computed from S mod 2 */
static void tangent(const uint8_t *s, int Rr, int kind, int p, int q, uint8_t *out) {
    memset(out, 0, (long)Rr * (nA + nB + nC));
    const uint8_t *U = s, *V = s + (long)Rr * nA, *W = s + (long)Rr * (nA + nB);
    for (int r = 0; r < Rr; r++) {
        const uint8_t *u = U + (long)r * nA, *v = V + (long)r * nB, *w = W + (long)r * nC;
        if (kind == 0) {          /* du = X u : du[p][j] = u[q][j];  dw = w X : dw[k][q] = w[k][p] */
            for (int j = 0; j < n2; j++) out[IU(r, p * n2 + j)] ^= u[q * n2 + j];
            for (int k = 0; k < n3; k++) out[IWw(Rr, r, k * n1 + q)] ^= w[k * n1 + p];
        } else if (kind == 1) {   /* du = u X : du[i][q] = u[i][p];  dv = X v : dv[p][k] = v[q][k] */
            for (int i = 0; i < n1; i++) out[IU(r, i * n2 + q)] ^= u[i * n2 + p];
            for (int k = 0; k < n3; k++) out[IVv(Rr, r, p * n3 + k)] ^= v[q * n3 + k];
        } else {                  /* dv = v X : dv[j][q] = v[j][p];  dw = X w : dw[p][i] = w[q][i] */
            for (int j = 0; j < n2; j++) out[IVv(Rr, r, j * n3 + q)] ^= v[j * n3 + p];
            for (int i = 0; i < n1; i++) out[IWw(Rr, r, p * n1 + i)] ^= w[q * n1 + i];
        }
    }
}
static void mm8(const int *A, const int *B, int n, int m, int p, int *C) {
    for (int i = 0; i < n; i++) for (int k = 0; k < p; k++) { int s = 0; for (int j = 0; j < m; j++) s += A[i * m + j] * B[j * p + k]; C[i * p + k] = s & 7; }
}
/* exact action of g = (I+2X) on side `kind` on an integer scheme mod 8: u->P u Q^-1, v->Q v R^-1, w->R w P^-1 */
static void exact_action(int kind, int p, int q, const u64 *Sin, int Rr, u64 *Sout) {
    memcpy(Sout, Sin, (long)Rr * (nA + nB + nC) * 8);
    int n = kind == 0 ? n1 : kind == 1 ? n2 : n3;
    int *P = calloc(n * n, sizeof(int)), *Pi = calloc(n * n, sizeof(int));
    for (int i = 0; i < n; i++) { P[i * n + i] = 1; Pi[i * n + i] = 1; }
    P[p * n + q] += 2; Pi[p * n + q] += 6 /* -2 mod 8 */; if (p == q) Pi[p * n + q] += 4;   /* (I+2X)^-1 = I - 2X + 4X^2, X^2 = X iff p==q */
    for (int i = 0; i < n * n; i++) { P[i] &= 7; Pi[i] &= 7; }
    const u64 *U = Sin, *V = Sin + (long)Rr * nA, *W = Sin + (long)Rr * (nA + nB);
    u64 *Uo = Sout, *Vo = Sout + (long)Rr * nA, *Wo = Sout + (long)Rr * (nA + nB);
    int ui[64 * 64], vi[64 * 64], wi[64 * 64], ro[64 * 64];
    for (int r = 0; r < Rr; r++) {
        for (int x = 0; x < nA; x++) ui[x] = (int)(U[(long)r * nA + x] & 7);
        for (int x = 0; x < nB; x++) vi[x] = (int)(V[(long)r * nB + x] & 7);
        for (int x = 0; x < nC; x++) wi[x] = (int)(W[(long)r * nC + x] & 7);
        if (kind == 0) {
            mm8(P, ui, n1, n1, n2, ro); for (int x = 0; x < nA; x++) Uo[(long)r * nA + x] = ro[x];
            mm8(wi, Pi, n3, n1, n1, ro); for (int x = 0; x < nC; x++) Wo[(long)r * nC + x] = ro[x];
        } else if (kind == 1) {
            mm8(ui, Pi, n1, n2, n2, ro); for (int x = 0; x < nA; x++) Uo[(long)r * nA + x] = ro[x];
            mm8(P, vi, n2, n2, n3, ro); for (int x = 0; x < nB; x++) Vo[(long)r * nB + x] = ro[x];
        } else {
            mm8(vi, Pi, n2, n3, n3, ro); for (int x = 0; x < nB; x++) Vo[(long)r * nB + x] = ro[x];
            mm8(P, wi, n3, n3, n1, ro); for (int x = 0; x < nC; x++) Wo[(long)r * nC + x] = ro[x];
        }
    }
    free(P); free(Pi);
}

/* ---- put_range: XOR `len` bits of src starting at bit spos into dst at bit dpos ---- */
static inline void put_range(u64 *dst, long dpos, const u64 *src, long spos, long len) {
    while (len > 0) {
        int sb = spos & 63; int n = 64 - sb; if (n > len) n = (int)len;
        u64 x = src[spos >> 6] >> sb; if (n < 64) x &= ((1ULL << n) - 1);
        int db = dpos & 63; dst[dpos >> 6] ^= x << db; if (db + n > 64) dst[(dpos >> 6) + 1] ^= x >> (64 - db);
        spos += n; dpos += n; len -= n;
    }
}

/* ---- globals of the linearisation ---- */
static int neff, We;
static long npairs, Cz, Cm, Cc, Ctot;       /* column offsets: c at Cc=0, z at Cz, m at Cm; Ctot columns */
static long *poff;
static u64 *kape;                           /* NV x We */
static uint16_t *supl; static long *supo;   /* CSR support lists of kape rows */
static uint8_t *pvec, *d1vec;

/* build row e of [c | z | m] and return const bit */
static int build_row(long e, u64 *row, int *vars, uint16_t *cnt, u64 *rb, u64 *lin, u64 *K) {
    int a = (int)(e / ((long)nB * nC)), b = (int)((e / nC) % nB), c = (int)(e % nC);
    int nv = 0, cst = d1vec[e];
    if (neff > 0) { memset(rb, 0, (size_t)neff * We * 8); memset(lin, 0, We * 8); memset(K, 0, We * 8); memset(cnt, 0, neff * sizeof(uint16_t)); }
    #define ADDPAIR(i_, j_) do { long i = (i_), j = (j_); cst ^= pvec[i] & pvec[j]; \
        if (neff > 0) { const u64 *ki = kape + i * We, *kj = kape + j * We; \
            for (long x = supo[i]; x < supo[i + 1]; x++) { u64 *rs = rb + (long)supl[x] * We; for (int w = 0; w < We; w++) rs[w] ^= kj[w]; } \
            for (long x = supo[j]; x < supo[j + 1]; x++) { u64 *rs = rb + (long)supl[x] * We; for (int w = 0; w < We; w++) rs[w] ^= ki[w]; } \
            for (int w = 0; w < We; w++) lin[w] ^= (ki[w] & kj[w]) ^ (pvec[i] ? kj[w] : 0) ^ (pvec[j] ? ki[w] : 0); } } while (0)
    for (int r = 0; r < R; r++) {
        int u = U0[(long)r * nA + a], v = V0[(long)r * nB + b], w = W0[(long)r * nC + c];
        if (v && w) vars[nv++] = (int)IU(r, a);
        if (u && w) vars[nv++] = (int)IV(r, b);
        if (u && v) vars[nv++] = (int)IW(r, c);
        if (w) ADDPAIR(IU(r, a), IV(r, b));
        if (v) ADDPAIR(IU(r, a), IW(r, c));
        if (u) ADDPAIR(IV(r, b), IW(r, c));
    }
    #undef ADDPAIR
    int P = 0;
    for (int x = 0; x < nv; x++) { long i = vars[x]; row[(Cc + i) >> 6] ^= 1ULL << ((Cc + i) & 63); P += pvec[i]; }
    cst ^= (P >> 1) & 1;
    if (neff > 0) {
        for (int x = 0; x < nv; x++) { long i = vars[x]; const u64 *ki = kape + i * We;
            for (long y = supo[i]; y < supo[i + 1]; y++) { int s = supl[y]; u64 *rs = rb + (long)s * We; for (int w = 0; w < We; w++) rs[w] ^= ki[w]; cnt[s]++; }
            for (int w = 0; w < We; w++) { K[w] ^= ki[w]; if ((P - pvec[i]) & 1) lin[w] ^= ki[w]; } }
        for (int s = 0; s < neff; s++) {
            if (cnt[s] & 1) { u64 *rs = rb + (long)s * We; for (int w = 0; w < We; w++) rs[w] ^= K[w]; }
            if ((cnt[s] >> 1) & 1) lin[s >> 6] ^= 1ULL << (s & 63);
        }
        for (int s = 0; s + 1 < neff; s++) put_range(row, Cm + poff[s], rb + (long)s * We, s + 1, neff - 1 - s);
        put_range(row, Cz, lin, 0, neff);                  /* z columns at offset Cz */
    }
    return cst & 1;
}

static void build_matrix(mzd_t *M, uint8_t *cvec, int with_const) {
    #pragma omp parallel
    {
        int *vars = malloc(3 * (size_t)R * sizeof(int)); uint16_t *cnt = malloc((neff + 1) * sizeof(uint16_t));
        u64 *rb = malloc(((size_t)neff * We + 1) * 8), *lin = malloc((We + 1) * 8), *K = malloc((We + 1) * 8);
        #pragma omp for schedule(dynamic, 32)
        for (long e = 0; e < NE; e++) {
            u64 *row = mzd_row(M, (rci_t)e);
            int cs = build_row(e, row, vars, cnt, rb, lin, K);
            if (with_const) { if (cs) row[Ctot >> 6] ^= 1ULL << (Ctot & 63); } else cvec[e] = (uint8_t)cs;
        }
        free(vars); free(cnt); free(rb); free(lin); free(K);
    }
}

static void write_bits_le(FILE *f, const uint8_t *bits, long n) {  /* numpy.packbits(bitorder='little') of n bits, padded to whole bytes */
    long nb = (n + 7) / 8; uint8_t *buf = calloc(nb, 1);
    for (long i = 0; i < n; i++) if (bits[i]) buf[i >> 3] |= (uint8_t)(1u << (i & 7));
    fwrite(buf, 1, nb, f); free(buf);
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: mod8 base id outdir [--tadd e1,e2,...]\n"); return 2; }
    const char *base = argv[1]; long id = atol(argv[2]); const char *outdir = argv[3]; char *taddspec = NULL;
    for (int i = 4; i < argc; i++) { if (!strcmp(argv[i], "--tadd") && i + 1 < argc) taddspec = argv[++i]; else { fprintf(stderr, "bad arg %s\n", argv[i]); return 2; } }
    double T0 = now(), t;
    mkdir(outdir, 0755);
    char path[4096]; snprintf(path, sizeof path, "%s.json", base);
    FILE *fj = fopen(path, "r"); if (!fj) { perror(path); return 2; }
    char hdr[512] = {0}; size_t nr = fread(hdr, 1, sizeof hdr - 1, fj); hdr[nr] = 0; fclose(fj);
    n1 = json_int(hdr, "n1"); n2 = json_int(hdr, "n2"); n3 = json_int(hdr, "n3"); R = json_int(hdr, "R");
    nA = n1 * n2; nB = n2 * n3; nC = n3 * n1;
    if (nA > 64 || nB > 64 || nC > 64) { fprintf(stderr, "dims too big for exact_action buffers\n"); return 2; }
    NV = (long)R * (nA + nB + nC); NE = (long)nA * nB * nC; long recbytes = (NV + 7) / 8;
    snprintf(path, sizeof path, "%s.bin", base);
    FILE *fb = fopen(path, "rb"); if (!fb) { perror(path); return 2; }
    uint8_t *rec = malloc(recbytes); S0 = malloc(NV);
    if (fseek(fb, id * recbytes, SEEK_SET) || fread(rec, 1, recbytes, fb) != (size_t)recbytes) { fprintf(stderr, "read error\n"); return 3; }
    fclose(fb);
    for (long q = 0; q < NV; q++) S0[q] = (rec[q >> 3] >> (7 - (q & 7))) & 1;
    U0 = S0; V0 = S0 + (long)R * nA; W0 = S0 + (long)R * (nA + nB);
    Usup = malloc((long)R * nA * sizeof(int)); Vsup = malloc((long)R * nB * sizeof(int)); Wsup = malloc((long)R * nC * sizeof(int));
    nUs = calloc(R, sizeof(int)); nVs = calloc(R, sizeof(int)); nWs = calloc(R, sizeof(int));
    for (int r = 0; r < R; r++) {
        for (int a = 0; a < nA; a++) if (U0[(long)r * nA + a]) Usup[(long)r * nA + nUs[r]++] = a;
        for (int b = 0; b < nB; b++) if (V0[(long)r * nB + b]) Vsup[(long)r * nB + nVs[r]++] = b;
        for (int c = 0; c < nC; c++) if (W0[(long)r * nC + c]) Wsup[(long)r * nC + nWs[r]++] = c;
    }
    int64_t *T = calloc(NE, 8);
    for (int i = 0; i < n1; i++) for (int j = 0; j < n2; j++) for (int k = 0; k < n3; k++) T[((long)(i * n2 + j) * nB + (j * n3 + k)) * nC + (k * n1 + i)] = 1;
    long ntadd = 0;
    if (taddspec) { char *dup = strdup(taddspec); for (char *tk = strtok(dup, ","); tk; tk = strtok(NULL, ",")) { long e = atol(tk); if (e >= 0 && e < NE) { T[e] += 4; ntadd++; } } free(dup); }

    /* ---- exact Z/8 spot-check of the symmetry conventions on the naive scheme of the same dimensions ---- */
    {
        int Rn = n1 * n2 * n3; long Nn = (long)Rn * (nA + nB + nC);
        u64 *Sn = calloc(Nn, 8), *Sx = malloc(Nn * 8), *En = malloc(NE * 8); uint8_t *Sb = malloc(Nn), *tg = malloc(Nn);
        int r = 0;
        for (int i = 0; i < n1; i++) for (int j = 0; j < n2; j++) for (int k = 0; k < n3; k++, r++) {
            Sn[IU(r, i * n2 + j)] = 1; Sn[IVv(Rn, r, j * n3 + k)] = 1; Sn[IWw(Rn, r, k * n1 + i)] = 1; }
        for (long q = 0; q < Nn; q++) Sb[q] = (uint8_t)(Sn[q] & 1);
        bcompute(Sn, Rn, En); long bad0 = 0; for (long e = 0; e < NE; e++) if (((En[e] - (u64)(T[e] & 1)) & 7) != 0) bad0++;
        if (bad0) { printf("{\"verdict\":\"ABORT_SPOTCHECK\",\"reason\":\"naive scheme not exact\"}\n"); return 5; }
        u64 rs = 12345; long ntan = 0, nbc = 0;
        for (int kind = 0; kind < 3; kind++) { int n = kind == 0 ? n1 : kind == 1 ? n2 : n3;
            for (int p = 0; p < n; p++) for (int q = 0; q < n; q++) {
                exact_action(kind, p, q, Sn, Rn, Sx); tangent(Sb, Rn, kind, p, q, tg);
                for (long x = 0; x < Nn; x++) if ((((Sx[x] - Sn[x]) & 3)) != (u64)(2 * tg[x])) { printf("{\"verdict\":\"ABORT_SPOTCHECK\",\"reason\":\"tangent mismatch kind %d p %d q %d\"}\n", kind, p, q); return 5; }
                ntan++;
                if ((splitmix(&rs) % 13) == 0 || (p == 0 && q == (n > 1 ? 1 : 0))) {
                    bcompute(Sx, Rn, En);
                    for (long e = 0; e < NE; e++) if (((En[e] - (u64)(T[e] & 1)) & 7) != 0) { printf("{\"verdict\":\"ABORT_SPOTCHECK\",\"reason\":\"B mod 8 changed kind %d p %d q %d\"}\n", kind, p, q); return 5; }
                    nbc++; } } }
        /* sign flips on the naive scheme: (u,v) and (u,w) of term r negated mod 8 */
        for (int tr = 0; tr < 6; tr++) { int rr = (int)(splitmix(&rs) % Rn), which = tr & 1; memcpy(Sx, Sn, Nn * 8);
            for (int a = 0; a < nA; a++) Sx[IU(rr, a)] = (8 - Sx[IU(rr, a)]) & 7;
            if (which == 0) for (int b = 0; b < nB; b++) Sx[IVv(Rn, rr, b)] = (8 - Sx[IVv(Rn, rr, b)]) & 7;
            else for (int c = 0; c < nC; c++) Sx[IWw(Rn, rr, c)] = (8 - Sx[IWw(Rn, rr, c)]) & 7;
            bcompute(Sx, Rn, En); for (long e = 0; e < NE; e++) if (((En[e] - (u64)(T[e] & 1)) & 7) != 0) { printf("{\"verdict\":\"ABORT_SPOTCHECK\",\"reason\":\"sign flip\"}\n"); return 5; }
            for (long x = 0; x < Nn; x++) { int inr = 0; long lo = (long)rr * nA; if (x >= lo && x < lo + nA) inr = 1;
                if (which == 0) { long l2 = (long)Rn * nA + (long)rr * nB; if (x >= l2 && x < l2 + nB) inr = 1; } else { long l2 = (long)Rn * (nA + nB) + (long)rr * nC; if (x >= l2 && x < l2 + nC) inr = 1; }
                if (((Sx[x] - Sn[x]) & 3) != (u64)(2 * (inr ? Sb[x] : 0))) { printf("{\"verdict\":\"ABORT_SPOTCHECK\",\"reason\":\"sign tangent\"}\n"); return 5; } } }
        fprintf(stderr, "spot-check Z/8 ok: %ld tangents compared, %ld exact B checks, 6 sign flips\n", ntan, nbc);
        free(Sn); free(Sx); free(En); free(Sb); free(tg);
    }

    /* ---- b, d1 ---- */
    int32_t *cnt32 = calloc(NE, sizeof(int32_t));
    for (int r = 0; r < R; r++) for (int x = 0; x < nUs[r]; x++) for (int y = 0; y < nVs[r]; y++) for (int z = 0; z < nWs[r]; z++)
        cnt32[((long)Usup[(long)r * nA + x] * nB + Vsup[(long)r * nB + y]) * nC + Wsup[(long)r * nC + z]]++;
    uint8_t *bvec = malloc(NE); d1vec = malloc(NE);
    long viol = 0, bones = 0, d1ones = 0;
    for (long e = 0; e < NE; e++) { int64_t D = T[e] - cnt32[e]; if (D & 1) { viol++; bvec[e] = 0; d1vec[e] = 0; continue; }
        int64_t d = D / 2; bvec[e] = (uint8_t)(d & 1); d1vec[e] = (uint8_t)((d >> 1) & 1); bones += bvec[e]; d1ones += d1vec[e]; }
    if (viol) { printf("{\"verdict\":\"INVALID_MOD2\",\"violations\":%ld}\n", viol); return 4; }
    /* a row of J that is zero and has no Q pairs: no term has u, v or w equal to 1 at e */
    long null_row = -1, nnull = 0;
    for (long e = 0; e < NE; e++) { int a = (int)(e / ((long)nB * nC)), b = (int)((e / nC) % nB), c = (int)(e % nC), hit = 0;
        for (int r = 0; r < R && !hit; r++) hit = U0[(long)r * nA + a] | V0[(long)r * nB + b] | W0[(long)r * nC + c];
        if (!hit) { nnull++; if (null_row < 0) null_row = e; } }

    /* ---- step 1: RREF of [J | b] ---- */
    t = now();
    mzd_t *A = mzd_init(NE, NV + 1);
    for (int r = 0; r < R; r++) {
        int su = nUs[r], sv = nVs[r], sw = nWs[r]; const int *Us = Usup + (long)r * nA, *Vs = Vsup + (long)r * nB, *Ws = Wsup + (long)r * nC;
        for (int a = 0; a < nA; a++) for (int y = 0; y < sv; y++) for (int z = 0; z < sw; z++) mzd_write_bit(A, ((long)a * nB + Vs[y]) * nC + Ws[z], IU(r, a), 1);
        for (int b = 0; b < nB; b++) for (int x = 0; x < su; x++) for (int z = 0; z < sw; z++) mzd_write_bit(A, ((long)Us[x] * nB + b) * nC + Ws[z], IV(r, b), 1);
        for (int c = 0; c < nC; c++) for (int x = 0; x < su; x++) for (int y = 0; y < sv; y++) mzd_write_bit(A, ((long)Us[x] * nB + Vs[y]) * nC + c, IW(r, c), 1);
    }
    for (long e = 0; e < NE; e++) if (bvec[e]) mzd_write_bit(A, e, NV, 1);
    rci_t rkJ = mzd_echelonize_pluq(A, 1);
    double t_rref1 = now() - t;
    uint8_t *ispiv = calloc(NV + 1, 1); int *piv = malloc(((long)rkJ + 1) * sizeof(int));
    for (rci_t i = 0; i < rkJ; i++) { piv[i] = lead_bit(A, i); if (piv[i] == NV) { printf("{\"verdict\":\"OBSTRUCTED_M4\",\"N\":%ld,\"E\":%ld,\"rankJ\":%d}\n", NV, NE, (int)rkJ); return 0; } ispiv[piv[i]] = 1; }
    long nfree = NV - rkJ; long *F = malloc((nfree + 1) * sizeof(long)), *fidx = malloc(NV * sizeof(long)); { long k = 0; for (long q = 0; q < NV; q++) { fidx[q] = -1; if (!ispiv[q]) { fidx[q] = k; F[k++] = q; } } }
    int Wf = (int)((nfree + 63) / 64); if (Wf < 1) Wf = 1;
    pvec = calloc(NV, 1);
    u64 *kap = calloc((size_t)NV * Wf, 8);
    for (rci_t i = 0; i < rkJ; i++) { long v = piv[i]; pvec[v] = (uint8_t)mzd_read_bit(A, i, NV);
        for (long s = 0; s < nfree; s++) if (mzd_read_bit(A, i, F[s])) kap[v * Wf + (s >> 6)] |= 1ULL << (s & 63); }
    for (long s = 0; s < nfree; s++) kap[F[s] * Wf + (s >> 6)] |= 1ULL << (s & 63);
    mzd_free(A); free(piv); free(ispiv);
    fprintf(stderr, "step1: rankJ=%d nfree=%ld rref %.1fs\n", (int)rkJ, nfree, t_rref1);

    /* ---- step 2: Sigma ---- */
    t = now();
    int nS = 2 * R + n1 * n1 + n2 * n2 + n3 * n3; uint8_t *Sig = calloc((size_t)nS * NV, 1); long ns = 0;
    for (int r = 0; r < R; r++) {
        uint8_t *v1 = Sig + ns++ * NV, *v2 = Sig + ns++ * NV;
        for (int a = 0; a < nA; a++) if (U0[(long)r * nA + a]) { v1[IU(r, a)] = 1; v2[IU(r, a)] = 1; }
        for (int b = 0; b < nB; b++) if (V0[(long)r * nB + b]) v1[IV(r, b)] = 1;
        for (int c = 0; c < nC; c++) if (W0[(long)r * nC + c]) v2[IW(r, c)] = 1;
    }
    for (int kind = 0; kind < 3; kind++) { int n = kind == 0 ? n1 : kind == 1 ? n2 : n3;
        for (int p = 0; p < n; p++) for (int q = 0; q < n; q++) tangent(S0, R, kind, p, q, Sig + ns++ * NV); }
    if (ns != nS) { fprintf(stderr, "Sigma count mismatch\n"); return 5; }
    uint8_t *Jt = malloc(NE); long sig_bad = 0, sig_inker = 0, sig_zero = 0;
    for (long k = 0; k < nS; k++) { uint8_t *tv = Sig + k * NV; applyJ(tv, Jt); long nz = 0; for (long e = 0; e < NE; e++) nz += Jt[e];
        if (nz) { sig_bad++; fprintf(stderr, "Sigma vector %ld not in ker J (%ld rows)\n", k, nz); }
        else sig_inker++;
        long w = 0; for (long q = 0; q < NV; q++) w += tv[q]; if (!w) sig_zero++;
        /* kernel vector must be reproduced by its free coordinates */
        u64 *z = calloc(Wf, 8); for (long s = 0; s < nfree; s++) if (tv[F[s]]) z[s >> 6] |= 1ULL << (s & 63);
        for (long q = 0; q < NV; q++) { int par = 0; for (int w2 = 0; w2 < Wf; w2++) par ^= __builtin_parityll(kap[q * Wf + w2] & z[w2]); if (par != tv[q]) { fprintf(stderr, "Sigma vector %ld not reproduced by kappa at var %ld\n", k, q); sig_bad++; break; } }
        free(z); }
    if (sig_bad) { printf("{\"verdict\":\"ABORT_SIGMA\",\"sigma_bad\":%ld,\"sigma_total\":%ld}\n", sig_bad, ns); return 5; }
    mzd_t *Sz = mzd_init(nS, nfree > 0 ? nfree : 1);
    for (long k = 0; k < nS; k++) for (long s = 0; s < nfree; s++) if (Sig[k * NV + F[s]]) mzd_write_bit(Sz, k, s, 1);
    rci_t sigma = mzd_echelonize_pluq(Sz, 1);
    uint8_t *fixed = calloc(nfree + 1, 1);
    for (rci_t i = 0; i < sigma; i++) { int l = lead_bit(Sz, i); if (l >= 0) fixed[l] = 1; }
    mzd_free(Sz);
    long *effvar = malloc((nfree + 1) * sizeof(long)), *effof = malloc((nfree + 1) * sizeof(long)); neff = 0;
    for (long s = 0; s < nfree; s++) { effof[s] = -1; if (!fixed[s]) { effof[s] = neff; effvar[neff++] = F[s]; } }
    We = (neff + 63) / 64; if (We < 1) We = 1;
    npairs = (long)neff * (neff - 1) / 2;
    poff = malloc((neff + 1) * sizeof(long)); { long o = 0; for (int s = 0; s < neff; s++) { poff[s] = o; o += neff - 1 - s; } }
    Cc = 0; Cz = NV; Cm = NV + neff; Ctot = Cm + npairs;   /* order [c | z | m]: c takes pivots first, so free z/m default to 0 */
    kape = calloc((size_t)NV * We, 8); supo = malloc((NV + 1) * sizeof(long)); long totsup = 0;
    for (long q = 0; q < NV; q++) for (long s = 0; s < nfree; s++) if (effof[s] >= 0 && ((kap[q * Wf + (s >> 6)] >> (s & 63)) & 1)) { long e2 = effof[s]; kape[q * We + (e2 >> 6)] |= 1ULL << (e2 & 63); totsup++; }
    supl = malloc((totsup + 1) * sizeof(uint16_t)); { long o = 0; for (long q = 0; q < NV; q++) { supo[q] = o; for (int s = 0; s < neff; s++) if ((kape[q * We + (s >> 6)] >> (s & 63)) & 1) supl[o++] = (uint16_t)s; } supo[NV] = o; }
    double t_sigma = now() - t;
    fprintf(stderr, "step2: sigma=%d n_eff=%d npairs=%ld cols=%ld (%.1fs)\n", (int)sigma, neff, npairs, Ctot, t_sigma);

    /* ---- outputs: sigma.txt, sigma.bin, kbasis.bin, p.bin, slice.txt ---- */
    char fp[4096];
    snprintf(fp, sizeof fp, "%s/sigma.bin", outdir); FILE *fo = fopen(fp, "wb"); for (long k = 0; k < nS; k++) write_bits_le(fo, Sig + k * NV, NV); fclose(fo);
    snprintf(fp, sizeof fp, "%s/p.bin", outdir); fo = fopen(fp, "wb"); write_bits_le(fo, pvec, NV); fclose(fo);
    snprintf(fp, sizeof fp, "%s/kbasis.bin", outdir); fo = fopen(fp, "wb");
    { uint8_t *col = malloc(NV); for (int s = 0; s < neff; s++) { for (long q = 0; q < NV; q++) col[q] = (kape[q * We + (s >> 6)] >> (s & 63)) & 1; write_bits_le(fo, col, NV); } free(col); }
    fclose(fo);
    snprintf(fp, sizeof fp, "%s/sigma.txt", outdir); fo = fopen(fp, "w");
    fprintf(fo, "# Sigma = span of %ld generated vectors (sign flips: 2R=%d ; GL tangents: %d,%d,%d for P,Q,R); all in ker J mod 2 (checked); zero vectors: %ld\n", ns, 2 * R, n1 * n1, n2 * n2, n3 * n3, sig_zero);
    fprintf(fo, "# rank of projection onto free coords sigma=%d ; nfree=%ld ; n_eff=%d\n", (int)sigma, nfree, neff);
    fprintf(fo, "# Lemma: good a (those admitting c with Jc=g(a)) is invariant under translation by Sigma, so z may be restricted to eff coords (z=0 on fixed).\n");
    fprintf(fo, "# order: sigma.bin rows = [sign (u,v) of r, sign (u,w) of r for r<R] then tangents P(p,q), Q(p,q), R(p,q) in row-major (p,q)\n");
    fclose(fo);
    snprintf(fp, sizeof fp, "%s/slice.txt", outdir); fo = fopen(fp, "w");
    fprintf(fo, "fixed_free_vars"); for (long s = 0; s < nfree; s++) if (fixed[s]) fprintf(fo, " %ld", F[s]); fprintf(fo, "\neff_vars");
    for (int s = 0; s < neff; s++) fprintf(fo, " %ld", effvar[s]); fprintf(fo, "\nparticular_ones"); for (long q = 0; q < NV; q++) if (pvec[q]) fprintf(fo, " %ld", q); fprintf(fo, "\n"); fclose(fo);
    free(Sig); free(kap);

    /* ---- steps 3-4: M = [c | z | m] and consistency via RREF of M^T ---- */
    t = now();
    uint8_t *cvec = malloc(NE);
    mzd_t *M = mzd_init(NE, Ctot);
    build_matrix(M, cvec, 0);
    double t_build = now() - t; t = now();
    mzd_t *Mt = mzd_transpose(NULL, M); mzd_free(M);
    double t_tr = now() - t; t = now();
    rci_t rkM = mzd_echelonize_pluq(Mt, 1);
    double t_rref2 = now() - t;
    mzd_t *rv = mzd_init(1, NE); for (long e = 0; e < NE; e++) if (cvec[e]) mzd_write_bit(rv, 0, e, 1);
    int *pv2 = malloc(((long)rkM + 1) * sizeof(int));
    for (rci_t i = 0; i < rkM; i++) { pv2[i] = lead_bit(Mt, i);
        if (pv2[i] >= 0 && mzd_read_bit(rv, 0, pv2[i])) { word *dst = mzd_row(rv, 0); word const *src = mzd_row_const(Mt, i); for (wi_t w = 0; w < Mt->width; w++) dst[w] ^= src[w]; } }
    long rem = 0; for (long e = 0; e < NE; e++) if (mzd_read_bit(rv, 0, e)) rem++;
    const char *verdict; long cert_size = 0; long kernel_dim = Ctot - rkM, n_free_mz = -1, mz_dep = -1, prod_bad = -1; int particular_used = 0, selfcheck = -1;
    double t_rref3 = 0; char certpath[4096] = "", s8path[4096] = "";
    if (rem) {
        long best_c = -1, best_w = -1; int seen = 0;
        for (long j = 0; j < NE && seen < 256; j++) if (mzd_read_bit(rv, 0, j)) { seen++; long wgt = 1; for (rci_t i = 0; i < rkM; i++) wgt += mzd_read_bit(Mt, i, j); if (best_w < 0 || wgt < best_w) { best_w = wgt; best_c = j; } }
        snprintf(certpath, sizeof certpath, "%s/cert_m8.txt", outdir); FILE *fc = fopen(certpath, "w");
        fprintf(fc, "%ld\n", best_c); for (rci_t i = 0; i < rkM; i++) if (mzd_read_bit(Mt, i, best_c)) fprintf(fc, "%d\n", pv2[i]); fclose(fc);
        cert_size = best_w; verdict = "OBSTRUCTED_M8";
    } else {
        mzd_free(Mt);
        t = now();
        Ctot += 0; mzd_t *A2 = mzd_init(NE, Ctot + 1);
        build_matrix(A2, NULL, 1);
        rci_t rk2 = mzd_echelonize_pluq(A2, 1);
        t_rref3 = now() - t;
        uint8_t *x = calloc(Ctot + 1, 1); uint8_t *isp = calloc(Ctot + 1, 1); long npiv_mz = 0; n_free_mz = 0; mz_dep = 0; int internal_bad = 0;
        int *lead = malloc(((long)rk2 + 1) * sizeof(int));
        for (rci_t i = 0; i < rk2; i++) { int l = lead_bit(A2, i); lead[i] = l; if (l == Ctot) { internal_bad = 1; continue; } if (l < 0) continue; isp[l] = 1; x[l] = (uint8_t)mzd_read_bit(A2, i, Ctot); if (l >= Cz) npiv_mz++; }
        /* a z/m pivot row depends on a free column only to its right (RREF), i.e. on a free z/m column */
        { long nw = (Ctot + 63) / 64; u64 *fm = calloc(nw, 8);   /* mask of free (non-pivot) columns < Ctot */
          for (long cc = 0; cc < Ctot; cc++) if (!isp[cc]) fm[cc >> 6] |= 1ULL << (cc & 63);
          for (rci_t i = 0; i < rk2; i++) { int l = lead[i]; if (l < Cz || l >= Ctot) continue; word const *rw = mzd_row_const(A2, i); int dep = 0;
              for (long w = (l + 1) >> 6; w < nw && !dep; w++) { u64 m = fm[w]; if (w == ((l + 1) >> 6)) m &= ~0ULL << ((l + 1) & 63); if (rw[w] & m) dep = 1; }
              mz_dep += dep; }
          free(fm); }
        free(lead);
        n_free_mz = (neff + npairs) - npiv_mz;
        prod_bad = 0; for (int s = 0; s + 1 < neff; s++) for (int tt = s + 1; tt < neff; tt++) if (x[Cm + poff[s] + (tt - s - 1)] != (x[Cz + s] & x[Cz + tt])) prod_bad++;
        int unique = (n_free_mz == 0);
        if (internal_bad) verdict = "INTERNAL_INCONSISTENT";
        else if (unique && prod_bad) verdict = "UNIQUE_NONPRODUCT";
        else if (!prod_bad) { verdict = "SOLVED_M8"; particular_used = !unique; }
        else verdict = "INCONCLUSIVE";
        if (!strcmp(verdict, "SOLVED_M8")) {
            u64 *S8 = malloc(NV * 8), *E8 = malloc(NE * 8);
            for (long q = 0; q < NV; q++) { int aq = pvec[q]; for (int s = 0; s < neff; s++) if (x[Cz + s] && ((kape[q * We + (s >> 6)] >> (s & 63)) & 1)) aq ^= 1;
                S8[q] = ((u64)S0[q] + 2 * (u64)aq + 4 * (u64)x[Cc + q]) & 7; }
            bcompute(S8, R, E8); selfcheck = 1; for (long e = 0; e < NE; e++) if (((E8[e] - (u64)T[e]) & 7) != 0) { selfcheck = 0; break; }
            if (!selfcheck) verdict = "SELFCHECK_FAILED";
            if (selfcheck) {  /* s8.json is written only for a scheme that passed the exact check modulo 8 */
            snprintf(s8path, sizeof s8path, "%s/s8.json", outdir); FILE *f8 = fopen(s8path, "w");
            if (!f8) { fprintf(stderr, "cannot write %s\n", s8path); return 6; }
            fprintf(f8, "{\"n\":[%d,%d,%d],\"R\":%d,\"modulus\":8,\"tadd\":\"%s\",\"layout\":\"U[r][a=i*n2+j], V[r][b=j*n3+k], W[r][c=k*n1+i]; T[a,b,c]=1 iff a=(i,j),b=(j,k),c=(k,i)\",\n", n1, n2, n3, R, taddspec ? taddspec : "");
            const char *nm[3] = {"u", "v", "w"}; long off[3] = {0, (long)R * nA, (long)R * (nA + nB)}; int sz[3] = {nA, nB, nC};
            for (int tt = 0; tt < 3; tt++) { fprintf(f8, "\"%s\":[\n", nm[tt]);
                for (int r = 0; r < R; r++) { fprintf(f8, "["); for (int i = 0; i < sz[tt]; i++) fprintf(f8, "%s%d", i ? "," : "", (int)S8[off[tt] + (long)r * sz[tt] + i]); fprintf(f8, "]%s\n", r + 1 < R ? "," : ""); }
                fprintf(f8, "]%s\n", tt < 2 ? "," : ""); }
            fprintf(f8, "}\n"); fclose(f8);
            }
            free(S8); free(E8);
        }
        mzd_free(A2); free(x); free(isp);
    }
    printf("{\"verdict\":\"%s\",\"id\":%ld,\"N\":%ld,\"E\":%ld,\"rankJ\":%d,\"nfree\":%ld,\"sigma\":%d,\"n_eff\":%d,\"sigma_rows\":%ld,\"kbasis_rows\":%d,\"row_bytes\":%ld,"
           "\"ncols\":%ld,\"rankM\":%d,\"kernel_dim\":%ld,\"n_free_mz\":%ld,\"mz_dep_rows\":%ld,\"prod_bad\":%ld,\"particular_used\":%d,\"selfcheck\":%d,\"cert_size\":%ld,"
           "\"b_ones\":%ld,\"d1_ones\":%ld,\"tadd\":\"%s\",\"ntadd\":%ld,\"null_row\":%ld,\"n_null_rows\":%ld,"
           "\"secs\":{\"rref1\":%.1f,\"sigma\":%.1f,\"build\":%.1f,\"transpose\":%.1f,\"rrefMt\":%.1f,\"rref_solve\":%.1f,\"total\":%.1f},\"outdir\":\"%s\",\"cert\":\"%s\",\"s8\":\"%s\"}\n",
           verdict, id, NV, NE, (int)rkJ, nfree, (int)sigma, neff, ns, neff, (NV + 7) / 8, Ctot, (int)rkM, kernel_dim, n_free_mz, mz_dep, prod_bad, particular_used, selfcheck, cert_size,
           bones, d1ones, taddspec ? taddspec : "", ntadd, null_row, nnull, t_rref1, t_sigma, t_build, t_tr, t_rref2, t_rref3, now() - T0, outdir, certpath, s8path);
    return 0;
}
