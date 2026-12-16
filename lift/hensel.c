/* hensel.c - 2-adic Hensel lifting + rational reconstruction of a GF(2) matrix multiplication scheme.
 * Mirrors ternary_flip_graph @1ab814b BinaryLifter (lift(), addConstraints(), solve(), reconstruct()), with the
 * linear algebra done by M4RI RREF and optional random choices for the free variables.
 *
 * The lifting and reconstruction logic follows the BinaryLifter of ternary_flip_graph
 * (https://github.com/dronperminov/ternary_flip_graph), which is distributed under this licence:
 *
 *   MIT License
 *
 *   Copyright (c) 2025 Andrew Perminov
 *
 *   Permission is hereby granted, free of charge, to any person obtaining a copy
 *   of this software and associated documentation files (the "Software"), to deal
 *   in the Software without restriction, including without limitation the rights
 *   to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *   copies of the Software, and to permit persons to whom the Software is
 *   furnished to do so, subject to the following conditions:
 *
 *   The above copyright notice and this permission notice shall be included in all
 *   copies or substantial portions of the Software.
 *
 *   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *   IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *   FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *   AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *   LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *   OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *   SOFTWARE.
 *
 * State: S[q] (uint64, valid mod 2^k), k = current exponent. Step at exponent k:
 *   b[e] = ((T[e] - B(S)[e]) >> k) & 1   (requires T - B(S) = 0 mod 2^k)
 *   constraints (unless --noconstr): a0 = S[q], a1 = a0 + 2^k; at modulus 2^(k+1), bound floor(sqrt(2^(k+1)/2)):
 *     neither reconstructable -> no constraints at all this step; only a0 -> x_q = 0; only a1 -> x_q = 1.
 *   solve J(S0) x = b mod 2 with constrained variables fixed; if inconsistent, retry with no constraints;
 *   if still inconsistent -> OBSTRUCTED at exponent k (stop).
 *   free variables: 0 (--free zero) or pseudo-random bits seeded by (seed, k) (--free random).
 *   S += x * 2^k ; k += 1 ; try rational reconstruction of every entry (bound floor(sqrt(2^k/2)));
 *   if all reconstruct and the scheme satisfies every Brent equation modulo two large primes -> write candidate JSON.
 * Checkpoint: outdir/state.bin (k + S) after every step; a restart resumes from it.
 * Usage: hensel <pk1 base> <id> <outdir> [--kmax 40] [--free zero|random] [--seed s] [--noconstr]
 */
#include <m4ri/m4ri.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#include <sys/stat.h>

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
static int64_t gcd64(int64_t a, int64_t b) { if (a < 0) a = -a; if (b < 0) b = -b; while (b) { int64_t t = a % b; a = b; b = t; } return a; }
/* tfg Fraction::reconstruct / canReconstruct, same arithmetic */
static int recon(uint64_t a, int64_t mod, int64_t bound, int64_t *num, int64_t *den) {
    int64_t r0 = mod, r1 = (int64_t)(a % (uint64_t)mod), t0 = 0, t1 = 1;
    while (r1 != 0 && r1 > bound) { int64_t q = r0 / r1, r2 = r0 - q * r1, t2 = t0 - q * t1; r0 = r1; r1 = r2; t0 = t1; t1 = t2; }
    if (llabs(r1) > bound || llabs(t1) > bound || t1 == 0) return 0;
    if (t1 < 0) { r1 = -r1; t1 = -t1; }
    if (gcd64(r1, t1) != 1) return 0;
    if (num) { *num = r1; *den = t1; }
    return 1;
}
static uint64_t splitmix(uint64_t x) { x += 0x9e3779b97f4a7c15ULL; x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL; x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL; return x ^ (x >> 31); }
static uint64_t mulmod(uint64_t a, uint64_t b, uint64_t p) { return (uint64_t)((__uint128_t)a * b % p); }
static uint64_t powmod(uint64_t a, uint64_t e, uint64_t p) { uint64_t r = 1; a %= p; while (e) { if (e & 1) r = mulmod(r, a, p); a = mulmod(a, a, p); e >>= 1; } return r; }
static uint64_t frac_mod(int64_t n, int64_t d, uint64_t p) {
    uint64_t nn = n >= 0 ? (uint64_t)n % p : (p - ((uint64_t)(-n) % p)) % p;
    return mulmod(nn, powmod((uint64_t)d % p, p - 2, p), p);
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: hensel base id outdir [--kmax K] [--free zero|random] [--seed s] [--noconstr]\n"); return 2; }
    const char *base = argv[1]; long id = atol(argv[2]); const char *outdir = argv[3];
    int kmax = 40, frand = 0, noconstr = 0; uint64_t seed = 1;
    for (int i = 4; i < argc; i++) {
        if (!strcmp(argv[i], "--kmax") && i + 1 < argc) kmax = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--free") && i + 1 < argc) frand = !strcmp(argv[++i], "random");
        else if (!strcmp(argv[i], "--seed") && i + 1 < argc) seed = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "--noconstr")) noconstr = 1;
        else { fprintf(stderr, "bad arg %s\n", argv[i]); return 2; }
    }
    if (kmax > 61) kmax = 61;  /* last step k=60: modNext = 2^61 fits int64 */
    mkdir(outdir, 0755);
    char path[4096]; snprintf(path, sizeof path, "%s.json", base);
    FILE *fj = fopen(path, "r"); if (!fj) { perror(path); return 2; }
    char hdr[512] = {0}; size_t nr = fread(hdr, 1, sizeof hdr - 1, fj); hdr[nr] = 0; fclose(fj);
    int n1 = json_int(hdr, "n1"), n2 = json_int(hdr, "n2"), n3 = json_int(hdr, "n3"), R = json_int(hdr, "R");
    int nA = n1 * n2, nB = n2 * n3, nC = n3 * n1;
    long NV = (long)R * (nA + nB + nC), NE = (long)nA * nB * nC, recbytes = (NV + 7) / 8;
    snprintf(path, sizeof path, "%s.bin", base);
    FILE *fb = fopen(path, "rb"); if (!fb) { perror(path); return 2; }
    uint8_t *rec = malloc(recbytes), *s0 = malloc(NV);
    if (fseek(fb, id * recbytes, SEEK_SET) || fread(rec, 1, recbytes, fb) != (size_t)recbytes) { fprintf(stderr, "read error\n"); return 3; }
    fclose(fb);
    for (long q = 0; q < NV; q++) s0[q] = (rec[q >> 3] >> (7 - (q & 7))) & 1;
    uint8_t *U0 = s0, *V0 = s0 + (long)R * nA, *W0 = s0 + (long)R * (nA + nB);

    uint64_t *T = calloc(NE, 8);
    for (int i = 0; i < n1; i++) for (int j = 0; j < n2; j++) for (int k = 0; k < n3; k++)
        T[((long)(i * n2 + j) * nB + (j * n3 + k)) * nC + (k * n1 + i)] = 1;

    /* Jacobian structure of S0: equation columns with a nonzero entry */
    uint8_t *colnz = calloc(NE, 1); long *colmap = malloc(NE * sizeof(long)), *colinv = malloc(NE * sizeof(long));
    int *Us = malloc(nA * sizeof(int)), *Vs = malloc(nB * sizeof(int)), *Ws = malloc(nC * sizeof(int));
    #define SUPPS(r) int su = 0, sv = 0, sw = 0; \
        for (int a = 0; a < nA; a++) if (U0[(long)(r) * nA + a]) Us[su++] = a; \
        for (int b = 0; b < nB; b++) if (V0[(long)(r) * nB + b]) Vs[sv++] = b; \
        for (int c = 0; c < nC; c++) if (W0[(long)(r) * nC + c]) Ws[sw++] = c;
    for (int r = 0; r < R; r++) {
        SUPPS(r)
        for (int a = 0; a < nA; a++) for (int y = 0; y < sv; y++) for (int z = 0; z < sw; z++) colnz[((long)a * nB + Vs[y]) * nC + Ws[z]] = 1;
        for (int b = 0; b < nB; b++) for (int x = 0; x < su; x++) for (int z = 0; z < sw; z++) colnz[((long)Us[x] * nB + b) * nC + Ws[z]] = 1;
        for (int c = 0; c < nC; c++) for (int x = 0; x < su; x++) for (int y = 0; y < sv; y++) colnz[((long)Us[x] * nB + Vs[y]) * nC + c] = 1;
    }
    long ne = 0; for (long e = 0; e < NE; e++) { if (colnz[e]) { colmap[e] = ne; colinv[ne] = e; ne++; } else colmap[e] = -1; }

    /* state */
    uint64_t *S = malloc(NV * 8); int k = 1;
    char stp[4096]; snprintf(stp, sizeof stp, "%s/state.bin", outdir);
    FILE *fs = fopen(stp, "rb");
    if (fs && fread(&k, sizeof k, 1, fs) == 1 && fread(S, 8, NV, fs) == (size_t)NV) { fprintf(stderr, "resumed at k=%d\n", k); }
    else { k = 1; for (long q = 0; q < NV; q++) S[q] = s0[q]; }
    if (fs) fclose(fs);

    uint64_t *E = malloc(NE * 8); uint8_t *bvec = malloc(NE), *fixed = malloc(NV), *xv = malloc(NV);
    long *varcol = malloc(NV * sizeof(long)), *colvar = malloc(NV * sizeof(long));
    int64_t *num = malloc(NV * 8), *den = malloc(NV * 8);
    const uint64_t P1 = 2305843009213693951ULL, P2 = 2147483647ULL;
    int status = 0; /* 0 running, 1 candidate, 2 obstructed, 3 kmax */

    while (k < kmax) {
        double t0 = now();
        uint64_t *U = S, *V = S + (long)R * nA, *W = S + (long)R * (nA + nB);
        memset(E, 0, NE * 8);
        for (int r = 0; r < R; r++) for (int a = 0; a < nA; a++) { uint64_t ua = U[(long)r * nA + a]; if (!ua) continue;
            for (int b = 0; b < nB; b++) { uint64_t uv = ua * V[(long)r * nB + b]; if (!uv) continue;
                uint64_t *Er = E + ((long)a * nB + b) * nC; uint64_t const *wr = W + (long)r * nC;
                for (int c = 0; c < nC; c++) Er[c] += uv * wr[c]; } }
        uint64_t lowmask = (k >= 64) ? ~0ULL : ((1ULL << k) - 1);
        long bad = 0, bones = 0;
        for (long e = 0; e < NE; e++) { uint64_t d = T[e] - E[e]; if (d & lowmask) bad++; bvec[e] = (d >> k) & 1; bones += bvec[e]; }
        if (bad) { printf("{\"k\":%d,\"error\":\"not a solution mod 2^k\",\"bad\":%ld}\n", k, bad); return 4; }
        /* zero Jacobian column with b=1 -> obstructed directly */
        long triv = -1; for (long e = 0; e < NE; e++) if (bvec[e] && !colnz[e]) { triv = e; break; }

        int64_t mod = (int64_t)1 << k, modNext = mod << 1, boundNext = (int64_t)sqrt(modNext / 2.0);
        uint64_t mask = (uint64_t)modNext - 1;
        long nfix = 0; int constrained = !noconstr;
        memset(fixed, 0xff, NV);  /* 0xff = free */
        if (constrained) {
            for (long q = 0; q < NV && constrained; q++) {
                uint64_t a0 = S[q] & mask, a1 = (a0 + (uint64_t)mod) & mask;
                int r0 = recon(a0, modNext, boundNext, 0, 0), r1 = recon(a1, modNext, boundNext, 0, 0);
                if (!r0 && !r1) { constrained = 0; break; }
                if (!r1) { fixed[q] = 0; nfix++; } else if (!r0) { fixed[q] = 1; nfix++; }
            }
            if (!constrained) { memset(fixed, 0xff, NV); nfix = 0; }
        }
        int used_constraints = 0, consistent = 0; rci_t rk = 0; long nfree = 0;
        for (int attempt = 0; attempt < 2 && !consistent; attempt++) {
            if (attempt == 1) { if (!constrained) break; memset(fixed, 0xff, NV); nfix = 0; }
            if (triv >= 0 && attempt == 1) break;
            long nu = 0; for (long q = 0; q < NV; q++) { if (fixed[q] == 0xff) { varcol[q] = nu; colvar[nu] = q; nu++; } else varcol[q] = -1; }
            mzd_t *A = mzd_init(ne, nu + 1);
            uint8_t *rhs = malloc(ne); for (long j = 0; j < ne; j++) rhs[j] = bvec[colinv[j]];
            for (int r = 0; r < R; r++) {
                SUPPS(r)
                /* column of U_r[a]: rows (a, Vs, Ws); fixed var with value 1 moves into the right-hand side */
                for (int a = 0; a < nA; a++) { long q = (long)r * nA + a; long col = varcol[q]; if (col < 0 && fixed[q] != 1) continue;
                    for (int y = 0; y < sv; y++) for (int z = 0; z < sw; z++) { long row = colmap[((long)a * nB + Vs[y]) * nC + Ws[z]];
                        if (col >= 0) mzd_write_bit(A, row, col, 1); else rhs[row] ^= 1; } }
                for (int b = 0; b < nB; b++) { long q = (long)R * nA + (long)r * nB + b; long col = varcol[q]; if (col < 0 && fixed[q] != 1) continue;
                    for (int x = 0; x < su; x++) for (int z = 0; z < sw; z++) { long row = colmap[((long)Us[x] * nB + b) * nC + Ws[z]];
                        if (col >= 0) mzd_write_bit(A, row, col, 1); else rhs[row] ^= 1; } }
                for (int c = 0; c < nC; c++) { long q = (long)R * (nA + nB) + (long)r * nC + c; long col = varcol[q]; if (col < 0 && fixed[q] != 1) continue;
                    for (int x = 0; x < su; x++) for (int y = 0; y < sv; y++) { long row = colmap[((long)Us[x] * nB + Vs[y]) * nC + c];
                        if (col >= 0) mzd_write_bit(A, row, col, 1); else rhs[row] ^= 1; } }
            }
            for (long j = 0; j < ne; j++) if (rhs[j]) mzd_write_bit(A, j, nu, 1);
            free(rhs);
            rk = mzd_echelonize_pluq(A, 1);
            int incons = (triv >= 0);
            uint8_t *ispiv = calloc(nu + 1, 1); int *piv = malloc((rk + 1) * sizeof(int));
            for (rci_t i = 0; i < rk; i++) { piv[i] = lead_bit(A, i); if (piv[i] == nu) incons = 1; else if (piv[i] >= 0) ispiv[piv[i]] = 1; }
            if (!incons) {
                consistent = 1; used_constraints = (attempt == 0 && constrained);
                /* free columns: zero or random; pivots from RREF rows */
                mzd_t *z = mzd_init(1, nu + 1);
                nfree = 0;
                for (long j = 0; j < nu; j++) if (!ispiv[j]) { nfree++;
                    int bit = frand ? (int)(splitmix(seed * 0x100000001b3ULL ^ ((uint64_t)k << 40) ^ (uint64_t)j) & 1) : 0;
                    if (bit) mzd_write_bit(z, 0, j, 1); }
                memset(xv, 0, NV);
                for (long q = 0; q < NV; q++) if (fixed[q] != 0xff) xv[q] = fixed[q];
                for (long j = 0; j < nu; j++) if (!ispiv[j] && mzd_read_bit(z, 0, j)) xv[colvar[j]] = 1;
                word const *zr = mzd_row_const(z, 0);
                for (rci_t i = 0; i < rk; i++) {
                    word const *ar = mzd_row_const(A, i); int par = mzd_read_bit(A, i, nu);
                    for (wi_t w = 0; w < A->width; w++) par ^= __builtin_parityll(ar[w] & zr[w]);  /* z has no bit at pivots or at column nu */
                    xv[colvar[piv[i]]] = (uint8_t)(par & 1);
                }
                mzd_free(z);
            }
            free(ispiv); free(piv); mzd_free(A);
        }
        if (!consistent) {
            printf("{\"k\":%d,\"verdict\":\"OBSTRUCTED\",\"trivial\":%s,\"b_ones\":%ld,\"secs\":%.1f}\n", k, triv >= 0 ? "true" : "false", bones, now() - t0);
            status = 2; break;
        }
        for (long q = 0; q < NV; q++) if (xv[q]) S[q] = (S[q] + ((uint64_t)1 << k));
        k++;
        uint64_t m2 = (k >= 64) ? ~0ULL : ((1ULL << k) - 1);
        for (long q = 0; q < NV; q++) S[q] &= m2;
        /* checkpoint */
        char tmp[4096]; snprintf(tmp, sizeof tmp, "%s.tmp", stp);
        FILE *fo = fopen(tmp, "wb"); fwrite(&k, sizeof k, 1, fo); fwrite(S, 8, NV, fo); fclose(fo); rename(tmp, stp);
        /* reconstruction at modulus 2^k */
        int64_t M = (int64_t)1 << k, bound = (int64_t)sqrt(M / 2.0); long nrec = 0; int64_t hmax = 0; long nonint = 0;
        for (long q = 0; q < NV; q++) if (recon(S[q], M, bound, &num[q], &den[q])) { nrec++; if (llabs(num[q]) > hmax) hmax = llabs(num[q]); if (den[q] > hmax) hmax = den[q]; if (den[q] != 1) nonint++; }
        int modok = 0;
        if (nrec == NV) {
            modok = 1;
            uint64_t PS[2] = {P1, P2};
            for (int pi = 0; pi < 2 && modok; pi++) {
                uint64_t p = PS[pi]; uint64_t *sm = malloc(NV * 8);
                for (long q = 0; q < NV; q++) sm[q] = frac_mod(num[q], den[q], p);
                uint64_t *Um = sm, *Vm = sm + (long)R * nA, *Wm = sm + (long)R * (nA + nB);
                for (int a = 0; a < nA && modok; a++) for (int b = 0; b < nB && modok; b++) for (int c = 0; c < nC && modok; c++) {
                    __uint128_t acc = 0;
                    for (int r = 0; r < R; r++) { uint64_t ua = Um[(long)r * nA + a]; if (!ua) continue; acc = (acc + (__uint128_t)mulmod(mulmod(ua, Vm[(long)r * nB + b], p), Wm[(long)r * nC + c], p)) % p; }
                    if ((uint64_t)acc != T[((long)a * nB + b) * nC + c] % p) modok = 0;
                }
                free(sm);
            }
        }
        printf("{\"k\":%d,\"constrained\":%d,\"used_constraints\":%d,\"nfix\":%ld,\"rank\":%d,\"nfree\":%ld,\"b_ones\":%ld,\"recon\":%ld,\"of\":%ld,\"hmax\":%lld,\"nonint\":%ld,\"modp_ok\":%d,\"secs\":%.1f}\n",
               k - 1, constrained, used_constraints, nfix, (int)rk, nfree, bones, nrec, NV, (long long)hmax, nonint, modok, now() - t0);
        fflush(stdout);
        if (modok) {
            char cp[4096]; snprintf(cp, sizeof cp, "%s/candidate_%dx%dx%d_m%d_%s.json", outdir, n1, n2, n3, R, nonint ? "Q" : "Z");
            FILE *fc = fopen(cp, "w");
            fprintf(fc, "{\n    \"n\": [%d, %d, %d],\n    \"m\": %d,\n    \"z2\": false,\n", n1, n2, n3, R);
            const char *nm[3] = {"u", "v", "w"}; long off[3] = {0, (long)R * nA, (long)R * (nA + nB)}; int sz[3] = {nA, nB, nC};
            for (int t = 0; t < 3; t++) {
                fprintf(fc, "    \"%s\": [\n", nm[t]);
                for (int r = 0; r < R; r++) {
                    fprintf(fc, "        [");
                    for (int i = 0; i < sz[t]; i++) { long q = off[t] + (long)r * sz[t] + i;
                        if (den[q] == 1) fprintf(fc, "%s%lld", i ? ", " : "", (long long)num[q]); else fprintf(fc, "%s\"%lld/%lld\"", i ? ", " : "", (long long)num[q], (long long)den[q]); }
                    fprintf(fc, "]%s\n", r + 1 < R ? "," : "");
                }
                fprintf(fc, "    ]%s\n", t < 2 ? "," : "");
            }
            fprintf(fc, "}\n"); fclose(fc);
            printf("{\"k\":%d,\"verdict\":\"CANDIDATE\",\"ring\":\"%s\",\"file\":\"%s\",\"hmax\":%lld}\n", k, nonint ? "Q" : "Z", cp, (long long)hmax);
            status = 1; break;
        }
    }
    if (status == 0) { printf("{\"k\":%d,\"verdict\":\"KMAX_NO_RECONSTRUCTION\"}\n", k); status = 3; }
    fflush(stdout);
    return 0;
}
