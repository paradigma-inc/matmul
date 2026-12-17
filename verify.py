#!/usr/bin/env python3
"""Exact verification of a matrix multiplication scheme.  Standard library only (Python 3.8 or later).
Usage: python3 verify.py SCHEME.json [--mod P]
File format: {"n": [n1, n2, n3], "u": [...], "v": [...], "w": [...]} with one row per product r:
u[r][i*n2+j], v[r][j*n3+k], w[r][k*n1+i]; entries are integers or strings "p/q".
Checks (1) all (n1 n2)(n2 n3)(n3 n1) Brent equations over Q, (2) ten random integer products,
(3) the readable formulas "multiplications" and "elements", when the file has them: that they state exactly
the coefficients in u, v, w.
With --mod P (a prime below 10^9), the checks are done modulo P instead (for example --mod 2 for a scheme over GF(2)).

Usage: python3 verify.py SCHEME.json --cert CERT.txt
checks a certificate that SCHEME, a scheme over GF(2) with entries 0 and 1, does not lift to a scheme modulo 4.
CERT lists equation indices e = (a * n2 n3 + b) * n3 n1 + c, one per line. The certificate is valid when the sum
of the listed equations of the linear system for the lift, J x = b over GF(2), reads 0 = 1.

The exit status is 0 only if every check passes."""
import argparse, json, random, re, sys
from fractions import Fraction as Fr


def fail(msg):
    print("ERROR:", msg)
    sys.exit(1)


def need(cond, msg):
    if not cond:
        fail(msg)


def no_duplicates(pairs):
    keys = [k for k, _ in pairs]
    need(len(set(keys)) == len(keys), "duplicate key in the JSON file")
    return dict(pairs)


ap = argparse.ArgumentParser(description="Exact verification of a matrix multiplication scheme.")
ap.add_argument("scheme")
ap.add_argument("--mod", type=int, default=None, metavar="P", help="check modulo the prime P (below 10^9) instead of over Q")
ap.add_argument("--cert", metavar="CERT.txt", help="check a certificate that a GF(2) scheme has no lift modulo 4")
args = ap.parse_args()
need(args.mod is None or not args.cert, "--mod and --cert cannot be used together")
need(args.mod is None or (2 <= args.mod < 10 ** 9 and all(args.mod % q for q in range(2, int(args.mod ** 0.5) + 1))),
     "--mod needs a prime below 10^9")
P, CERT = (2 if args.cert else (args.mod or 0)), args.cert  # P = 0 means: over Q

try:
    with open(args.scheme, encoding="utf-8") as fh:
        d = json.load(fh, object_pairs_hook=no_duplicates)
except (OSError, ValueError, RecursionError) as exc:
    fail("cannot read %s: %s" % (args.scheme, str(exc)[:200]))
need(isinstance(d, dict) and all(key in d for key in ("n", "u", "v", "w")), "the file needs the fields n, u, v, w")
need(isinstance(d["n"], list) and len(d["n"]) == 3 and all(type(x) is int and x > 0 for x in d["n"]),
     "n must be three positive integers")
n1, n2, n3 = d["n"]
NUMBER = re.compile(r"-?[0-9]{1,40}(/[0-9]{1,40})?")


def reduce(x):
    if not P:
        return x
    need(x.denominator % P != 0, "coefficient %s has no value modulo %d" % (x, P))
    return Fr(x.numerator * pow(x.denominator, -1, P) % P)


def coef(x):
    need(type(x) is int or (isinstance(x, str) and NUMBER.fullmatch(x)), "entry %s is not an integer or a string p/q" % repr(x)[:60])
    need(not isinstance(x, str) or "/" not in x or int(x.split("/")[1]) != 0, "entry %r has denominator 0" % (x,))
    return reduce(Fr(x))


for key, size in (("u", n1 * n2), ("v", n2 * n3), ("w", n3 * n1)):
    need(isinstance(d[key], list) and all(isinstance(row, list) and len(row) == size for row in d[key]),
         "%s must be a list of rows of length %d" % (key, size))
U, V, W = ([[coef(x) for x in row] for row in d[key]] for key in ("u", "v", "w"))
R = len(U)
need(R > 0 and len(V) == R and len(W) == R, "u, v and w must have the same number of rows")
need("m" not in d or (type(d["m"]) is int and d["m"] == R), "m does not match the number of products")

if CERT:
    # The lift S + 2X is a scheme modulo 4 iff J x = b over GF(2), with b = (T - B(S)) / 2 and J the derivative of B at S.
    # The sum of the equations in Y has coefficient sum_{e in Y} dB_e/dx for each unknown x and right-hand side sum_{e in Y} b_e.
    need(all(type(x) is int and x in (0, 1) for row in d["u"] + d["v"] + d["w"] for x in row), "entries must be 0 and 1")
    nB, nC = n2 * n3, n3 * n1
    try:
        with open(CERT, encoding="utf-8") as fh:
            lines = [line.strip() for line in fh if line.strip()]
    except (OSError, ValueError) as exc:
        fail("cannot read %s: %s" % (CERT, exc))
    need(all(re.fullmatch(r"[0-9]{1,18}", line) for line in lines), "the certificate must list one equation index per line")
    Y = [int(line) for line in lines]
    need(len(Y) > 0 and len(set(Y)) == len(Y), "the certificate must list distinct equations")
    need(all(0 <= e < n1 * n2 * nB * nC for e in Y), "equation index out of range")
    gU, gV, gW = ([[0] * len(row) for row in L] for L in (d["u"], d["v"], d["w"]))
    rhs = 0
    for e in Y:
        a, b, c = e // (nB * nC), e // nC % nB, e % nC
        i, j, jj, k, kk, ii = a // n2, a % n2, b // n3, b % n3, c // n1, c % n1
        t = 1 if (j == jj and k == kk and i == ii) else 0
        s_e = sum(d["u"][r][a] * d["v"][r][b] * d["w"][r][c] for r in range(R))
        need((t - s_e) % 2 == 0, "not a scheme modulo 2 at equation %d" % e)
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


def differs(x, y):
    return (x - y) % P != 0 if P else x != y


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
            bad += differs(acc.get((a, b, c), 0), want)
print("rank", R, "format", (n1, n2, n3), "equations", n1 * n2 * n2 * n3 * n3 * n1, "violated", bad, *(["modulo", P] if P else []))

# (2) random products: C = sum_r <U_r, A> <V_r, B> W_r^T
rng = random.Random(1)
wrong = 0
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
    wrong += any(differs(C[i][k], D[i][k]) for i in range(n1) for k in range(n3))
print("10 random products correct" if wrong == 0 else "%d of 10 random products WRONG" % wrong)
bad += wrong

# (3) readable formulas, each field checked when present. Indices are single digits, as in the catalogue format.
term = re.compile(r"([+-]?)([0-9]{1,40}(?:/[0-9]{1,40})?)?([abm])([0-9]{1,9})")


def parse(expr):
    expr = expr.replace(" ", "")
    if P == 2:
        expr = expr.replace("\u2295", "+")  # the catalogue writes sums over GF(2) with the XOR sign
    out, pos = [], 0
    for t in term.finditer(expr):
        need(t.start() == pos and (pos == 0 or t.group(1)), "cannot read %r" % expr)  # a sign between any two terms
        pos = t.end()
        need(t.group(2) is None or "/" not in t.group(2) or int(t.group(2).split("/")[1]) != 0, "cannot read %r" % expr)
        out.append((Fr(-1 if t.group(1) == "-" else 1) * Fr(t.group(2) or 1), t.group(3), t.group(4)))
    need(pos == len(expr), "cannot read %r" % expr)
    return out


def vec(terms, letter, rows, cols):
    x = [Fr(0)] * (rows * cols)
    for cf, l, idx in terms:
        need(l == letter and len(idx) == 2 and 1 <= int(idx[0]) <= rows and 1 <= int(idx[1]) <= cols,
             "unexpected term %s%s" % (l, idx))
        x[(int(idx[0]) - 1) * cols + int(idx[1]) - 1] += reduce(cf)
    return x


def same(x, y):
    return not any(differs(s, t) for s, t in zip(x, y))


checked, mism = [], 0
if "multiplications" in d:
    need(max(n1, n2, n3) <= 9, "readable formulas are supported for dimensions up to 9")
    F = d["multiplications"]
    need(isinstance(F, list) and len(F) == R and all(isinstance(f, str) and "=" in f for f in F),
         "multiplications must have one formula per product")
    for r, f in enumerate(F):
        name, rhs = f.split("=", 1)
        need(name.strip() == "m%d" % (r + 1), "expected m%d, found %r" % (r + 1, name.strip()))
        rhs = rhs.replace(" ", "")
        if P == 2:
            rhs = rhs.replace("\u2227", "*")  # and products with the AND sign
        parts = re.fullmatch(r"\((.*)\)\*\((.*)\)", rhs)
        need(parts is not None, "cannot read %r" % f)
        mism += not same(vec(parse(parts.group(1)), "a", n1, n2), U[r])
        mism += not same(vec(parse(parts.group(2)), "b", n2, n3), V[r])
    checked.append("multiplications")
if "elements" in d:
    need(max(n1, n2, n3) <= 9, "readable formulas are supported for dimensions up to 9")
    F = d["elements"]
    need(isinstance(F, list) and len(F) == n1 * n3 and all(isinstance(f, str) and "=" in f for f in F),
         "elements must have one formula per output entry")
    Wf = [[Fr(0)] * (n3 * n1) for _ in range(R)]
    seen = set()
    for f in F:
        name, rhs = f.split("=", 1)
        pos = re.fullmatch(r"c([0-9])([0-9])", name.strip())
        need(pos is not None, "cannot read the name %r" % name.strip())
        i, k = int(pos.group(1)) - 1, int(pos.group(2)) - 1
        need(0 <= i < n1 and 0 <= k < n3 and (i, k) not in seen, "unexpected output entry %r" % name.strip())
        seen.add((i, k))
        for cf, l, idx in parse(rhs):
            need(l == "m" and 1 <= int(idx) <= R, "unexpected term %s%s" % (l, idx))
            Wf[int(idx) - 1][k * n1 + i] += reduce(cf)
    mism += sum(not same(Wf[r], W[r]) for r in range(R))
    checked.append("elements")
if len(checked) == 2:
    print("readable formulas", "match the coefficients" if mism == 0 else "DIFFER from the coefficients in %d places" % mism)
elif checked:
    print("readable formulas: only", checked[0], "present;",
          "it matches the coefficients" if mism == 0 else "it DIFFERS from the coefficients in %d places" % mism)
else:
    print("no readable formulas in the file")
bad += mism
sys.exit(1 if bad else 0)
