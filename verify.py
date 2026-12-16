#!/usr/bin/env python3
"""Exact verification of a matrix multiplication scheme.  Standard library only.
Usage: python3 verify.py SCHEME.json [--mod P]
File format: {"n": [n1, n2, n3], "u": [...], "v": [...], "w": [...]} with one row per product r:
u[r][i*n2+j], v[r][j*n3+k], w[r][k*n1+i]; entries are integers or strings "p/q".
Checks (1) all (n1 n2)(n2 n3)(n3 n1) Brent equations over Q, (2) ten random integer products,
(3) if the file also has the readable formulas "multiplications" and "elements", that they state exactly
the coefficients in u, v, w.
With --mod P (a prime), checks (1) and (2) are done modulo P instead (for example --mod 2 for a scheme over GF(2)).

Usage: python3 verify.py SCHEME.json --cert CERT.txt
checks a certificate that SCHEME, a scheme over GF(2) with entries 0 and 1, does not lift to a scheme modulo 4.
CERT lists equation indices e = (a * n2 n3 + b) * n3 n1 + c, one per line. The certificate is valid when the sum
of the listed equations of the linear system for the lift, J x = b over GF(2), reads 0 = 1."""
import json, random, re, sys
from fractions import Fraction as Fr

d = json.load(open(sys.argv[1]))
P = int(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[2] == "--mod" else 0
CERT = sys.argv[3] if len(sys.argv) > 3 and sys.argv[2] == "--cert" else None
if CERT:
    P = 2
n1, n2, n3 = d["n"]
def coef(x):
    x = Fr(x)
    return Fr(x.numerator * pow(x.denominator, -1, P) % P) if P else x
U, V, W = ([[coef(x) for x in row] for row in d[key]] for key in ("u", "v", "w"))
R = len(U)
assert len(V) == R and len(W) == R
assert all(len(row) == n1 * n2 for row in U) and all(len(row) == n2 * n3 for row in V)
assert all(len(row) == n3 * n1 for row in W) and d.get("m", R) == R

if CERT:
    # The lift S + 2X is a scheme modulo 4 iff J x = b over GF(2), with b = (T - B(S)) / 2 and J the derivative of B at S.
    # The sum of the equations in Y has coefficient sum_{e in Y} dB_e/dx for each unknown x and right-hand side sum_{e in Y} b_e.
    assert all(x in (0, 1) for row in d["u"] + d["v"] + d["w"] for x in row), "entries must be 0 and 1"
    nB, nC = n2 * n3, n3 * n1
    Y = [int(line) for line in open(CERT) if line.strip()]
    assert len(set(Y)) == len(Y) and all(0 <= e < n1 * n2 * nB * nC for e in Y)
    gU, gV, gW = ([[0] * len(row) for row in L] for L in (d["u"], d["v"], d["w"]))
    rhs = 0
    for e in Y:
        a, b, c = e // (nB * nC), e // nC % nB, e % nC
        i, j, jj, k, kk, ii = a // n2, a % n2, b // n3, b % n3, c // n1, c % n1
        t = 1 if (j == jj and k == kk and i == ii) else 0
        s_e = sum(d["u"][r][a] * d["v"][r][b] * d["w"][r][c] for r in range(R))
        assert (t - s_e) % 2 == 0, "not a scheme modulo 2 at equation %d" % e
        rhs += (t - s_e) // 2
        for r in range(R):
            gU[r][a] += d["v"][r][b] * d["w"][r][c]
            gV[r][b] += d["u"][r][a] * d["w"][r][c]
            gW[r][c] += d["u"][r][a] * d["v"][r][b]
    nonzero = sum(x % 2 for G in (gU, gV, gW) for row in G for x in row)
    ok = nonzero == 0 and rhs % 2 == 1
    print("certificate", CERT, "equations", len(Y), "nonzero coefficients in the sum", nonzero, "right-hand side", rhs % 2,
          "-> valid: no lift modulo 4" if ok else "-> NOT valid")
    sys.exit(0 if ok else 1)

# (1) Brent equations: sum_r U_r[i,j] V_r[j',k] W_r[k',i'] = [j=j'][k=k'][i=i']
acc = {}
for r in range(R):
    us = [(a, x) for a, x in enumerate(U[r]) if x]
    vs = [(b, y) for b, y in enumerate(V[r]) if y]
    ws = [(c, z) for c, z in enumerate(W[r]) if z]
    for a, x in us:
        for b, y in vs:
            xy = x * y
            for c, z in ws:
                acc[a, b, c] = acc.get((a, b, c), 0) + xy * z
bad = 0
for a in range(n1 * n2):
    for b in range(n2 * n3):
        for c in range(n3 * n1):
            i, j, jj, k, kk, ii = a // n2, a % n2, b // n3, b % n3, c // n1, c % n1
            want = 1 if (j == jj and k == kk and i == ii) else 0
            bad += (acc.get((a, b, c), 0) - want) % P != 0 if P else acc.get((a, b, c), 0) != want
print("rank", R, "format", (n1, n2, n3), "equations", n1 * n2 * n2 * n3 * n3 * n1, "violated", bad, *(["modulo", P] if P else []))

# (2) random products: C = sum_r <U_r, A> <V_r, B> W_r^T
rng = random.Random(1)
for _ in range(10):
    A = [[rng.randint(-99, 99) for _ in range(n2)] for _ in range(n1)]
    B = [[rng.randint(-99, 99) for _ in range(n3)] for _ in range(n2)]
    C = [[Fr(0)] * n3 for _ in range(n1)]
    for r in range(R):
        m = sum(U[r][i * n2 + j] * A[i][j] for i in range(n1) for j in range(n2)) * \
            sum(V[r][j * n3 + k] * B[j][k] for j in range(n2) for k in range(n3))
        for k in range(n3):
            for i in range(n1):
                C[i][k] += W[r][k * n1 + i] * m
    D = [[sum(A[i][j] * B[j][k] for j in range(n2)) for k in range(n3)] for i in range(n1)]
    assert all((C[i][k] - D[i][k]) % P == 0 if P else C[i][k] == D[i][k] for i in range(n1) for k in range(n3))
print("10 random products correct")

# (3) readable formulas, if present
if "multiplications" in d and "elements" in d:
    term = re.compile(r"([+-]?)(\d+(?:/\d+)?)?([abm])(\d+)")
    def parse(expr):
        expr = expr.replace(" ", "")
        out, pos = [], 0
        for t in term.finditer(expr):
            assert t.start() == pos, "cannot read %r" % expr
            pos = t.end()
            out.append((Fr(-1 if t.group(1) == "-" else 1) * Fr(t.group(2) or 1), t.group(3), t.group(4)))
        assert pos == len(expr), "cannot read %r" % expr
        return out
    def vec(terms, letter, rows, cols):
        x = [0] * (rows * cols)
        for cf, l, idx in terms:
            assert l == letter and len(idx) == 2
            x[(int(idx[0]) - 1) * cols + int(idx[1]) - 1] += coef(cf)
        return x
    assert len(d["multiplications"]) == R and len(d["elements"]) == n1 * n3
    mism = 0
    for r, f in enumerate(d["multiplications"]):
        name, rhs = f.split("=", 1)
        assert name.strip() == "m%d" % (r + 1)
        left, right = re.fullmatch(r"\((.*)\)\*\((.*)\)", rhs.replace(" ", "")).groups()
        mism += vec(parse(left), "a", n1, n2) != U[r]
        mism += vec(parse(right), "b", n2, n3) != V[r]
    Wf = [[0] * (n3 * n1) for _ in range(R)]
    seen = set()
    for f in d["elements"]:
        name, rhs = f.split("=", 1)
        i, k = int(name.strip()[1]) - 1, int(name.strip()[2]) - 1
        seen.add((i, k))
        for cf, l, idx in parse(rhs):
            assert l == "m"
            Wf[int(idx) - 1][k * n1 + i] += coef(cf)
    assert len(seen) == n1 * n3
    mism += sum(Wf[r] != W[r] for r in range(R))
    print("readable formulas", "match the coefficients" if mism == 0 else "DIFFER from the coefficients in %d places" % mism)
    bad += mism
sys.exit(1 if bad else 0)
