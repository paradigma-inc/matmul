#!/usr/bin/env python3
"""prep.py - convert schemes to the packed 'pk1' format read by mod8 and hensel, reducing every coefficient mod 2.

pk1: <out>.bin = count records of ceil(R*(nA+nB+nC)/8) bytes (numpy packbits, big bit order).
     Element order per record: U[r][a] for r<R, a<nA; then V[r][b]; then W[r][c]   (term-major),
     with nA=n1*n2 (a=i*n2+j), nB=n2*n3 (b=j*n3+k), nC=n3*n1 (c=k*n1+i: W stored transposed, tfg/FMM layout).
     <out>.json = {n1,n2,n3,R,count,records:[{src,index,tok_sha,term_sha,fp}]}
       tok_sha  = sha256 of the reduced 0/1 element string in file order (identity of the record);
       term_sha = sha256 of the sorted list of term byte strings (identity up to term permutation);
       fp       = sha256 of the sorted multiset of (rank U_r as n1xn2, rank V_r as n2xn3, rank W_r as n3xn1)
                  over GF(2): invariant under GL(n1)xGL(n2)xGL(n3) over GF(2) and term permutation.
Inputs: --json FILE (FMM/tfg json), --txt FILE (tfg txt with count line), --pop FILE (tfg pop dump),
        --npz FILE:KEY (AlphaTensor factorizations; tries W as-is and W transposed, keeps the one valid mod 2).
--dedup drops records whose term_sha was already seen (first occurrence kept, in input order).
"""
import argparse, hashlib, json, sys
import numpy as np


def gf2_rank(M):
    M = (M.copy() & 1).astype(np.uint8)
    r = 0
    rows, cols = M.shape
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c]:
                piv = i; break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        for i in range(rows):
            if i != r and M[i, c]:
                M[i] ^= M[r]
        r += 1
        if r == rows:
            break
    return r


def valid_mod2(n1, n2, n3, U, V, W):
    nA, nB, nC = n1 * n2, n2 * n3, n3 * n1
    cnt = np.einsum('ra,rb,rc->abc', U.astype(np.int64), V.astype(np.int64), W.astype(np.int64))
    T = np.zeros((nA, nB, nC), dtype=np.int64)
    for i in range(n1):
        for j in range(n2):
            for k in range(n3):
                T[i * n2 + j, j * n3 + k, k * n1 + i] = 1
    return int(((cnt - T) % 2 != 0).sum())


class Out:
    def __init__(self):
        self.recs = []; self.blobs = []; self.dims = None; self.seen = set()

    def add(self, n1, n2, n3, U, V, W, src, index, dedup):
        U = (np.asarray(U) % 2).astype(np.uint8); V = (np.asarray(V) % 2).astype(np.uint8); W = (np.asarray(W) % 2).astype(np.uint8)
        R = U.shape[0]
        d = (n1, n2, n3, R)
        if self.dims is None: self.dims = d
        assert self.dims == d, (self.dims, d)
        flat = np.concatenate([U.ravel(), V.ravel(), W.ravel()])
        tok_sha = hashlib.sha256(flat.tobytes()).hexdigest()
        terms = sorted(np.concatenate([U, V, W], axis=1)[r].tobytes() for r in range(R))
        term_sha = hashlib.sha256(b''.join(terms)).hexdigest()
        if dedup and term_sha in self.seen:
            return False
        self.seen.add(term_sha)
        prof = sorted((gf2_rank(U[r].reshape(n1, n2)), gf2_rank(V[r].reshape(n2, n3)), gf2_rank(W[r].reshape(n3, n1))) for r in range(R))
        fp = hashlib.sha256(json.dumps(prof).encode()).hexdigest()
        self.recs.append(dict(src=src, index=index, tok_sha=tok_sha, term_sha=term_sha, fp=fp))
        self.blobs.append(np.packbits(flat).tobytes())
        return True

    def write(self, out):
        n1, n2, n3, R = self.dims
        with open(out + '.bin', 'wb') as f:
            for b in self.blobs: f.write(b)
        json.dump(dict(n1=n1, n2=n2, n3=n3, R=R, count=len(self.recs), records=self.recs), open(out + '.json', 'w'), indent=0)


def read_tokens_scheme(tok, pos):
    n1, n2, n3, R = (int(x) for x in tok[pos:pos + 4]); pos += 4
    nA, nB, nC = n1 * n2, n2 * n3, n3 * n1
    def take(k):
        nonlocal pos
        a = np.array([int(x) for x in tok[pos:pos + k]], dtype=np.int64); pos += k
        return a
    U = take(R * nA).reshape(R, nA); V = take(R * nB).reshape(R, nB); W = take(R * nC).reshape(R, nC)
    return (n1, n2, n3, U, V, W), pos


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--json', action='append', default=[])
    ap.add_argument('--txt', action='append', default=[])
    ap.add_argument('--pop', action='append', default=[])
    ap.add_argument('--npz', action='append', default=[])
    ap.add_argument('--flip', default=None, help='element index to flip (0/1) in every record: null control')
    ap.add_argument('--dedup', action='store_true')
    ap.add_argument('--check', action='store_true', help='mod-2 validity check of each record (slow for pops)')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    o = Out(); stats = dict(read=0, kept=0, invalid=0)

    def push(n1, n2, n3, U, V, W, src, idx):
        U = np.asarray(U) % 2; V = np.asarray(V) % 2; W = np.asarray(W) % 2
        if a.flip is not None:
            k = int(a.flip); flat = np.concatenate([U.ravel(), V.ravel(), W.ravel()]); flat[k] ^= 1
            R = U.shape[0]; nA, nB = U.shape[1], V.shape[1]
            U = flat[:R * nA].reshape(U.shape); V = flat[R * nA:R * (nA + nB)].reshape(V.shape); W = flat[R * (nA + nB):].reshape(W.shape)
        stats['read'] += 1
        if a.check:
            bad = valid_mod2(n1, n2, n3, U, V, W)
            if bad: stats['invalid'] += 1; print(f'invalid mod2: {src}#{idx} violations={bad}', file=sys.stderr)
        if o.add(n1, n2, n3, U, V, W, src, idx, a.dedup): stats['kept'] += 1

    for p in a.json:
        d = json.load(open(p)); n1, n2, n3 = d['n']
        def red(x):  # rational 'n/d' with odd d reduces mod 2 to n (d^-1 = 1 mod 2); only the mod-2 image is stored
            if isinstance(x, str) and '/' in x:
                n_, d_ = (int(t) for t in x.split('/')); assert d_ % 2, f'even denominator {x}'; return n_
            return int(x)
        def ints(L): return np.array([[red(x) for x in row] for row in L])
        push(n1, n2, n3, ints(d['u']), ints(d['v']), ints(d['w']), p, 0)
    for p in a.txt:
        tok = open(p).read().split()
        h = [int(t) for t in tok[:4]]
        if len(tok) == 4 + h[3] * (h[0] * h[1] + h[1] * h[2] + h[2] * h[0]):
            cnt, pos = 1, 0  # single scheme without a count line
        else:
            cnt, pos = int(tok[0]), 1
        for i in range(cnt):
            s, pos = read_tokens_scheme(tok, pos); push(*s, p, i)
    for p in a.pop:
        with open(p, 'rb') as f:
            cnt = int(f.readline()); i = 0
            while i < cnt:
                hdr = f.readline().split(); n1, n2, n3, R = map(int, hdr)
                mats = []
                for size in (n1 * n2, n2 * n3, n3 * n1):
                    rows = []
                    for r in range(R):
                        line = f.readline().rstrip(b'\n')
                        arr = np.frombuffer(line, dtype=np.uint8)[0::2] - 48
                        assert arr.size == size and arr.max() <= 1, (p, i, r, arr.size, size)
                        rows.append(arr)
                    mats.append(np.array(rows, dtype=np.int64))
                push(n1, n2, n3, *mats, p, i); i += 1
    for spec in a.npz:
        p, key = spec.rsplit(':', 1)
        f = np.load(p, allow_pickle=True)[key]
        n1, n2, n3 = (int(x) for x in key.split(','))
        U, V, W = (np.asarray(x).T % 2 for x in f)  # factors are (n*n, R) -> (R, n*n)
        # AlphaTensor layout: try W as given and with its (i,k) index transposed; keep the one valid mod 2
        Wt = W.reshape(-1, n1, n3).transpose(0, 2, 1).reshape(W.shape[0], -1)
        for name, WW in (('w_asis', W), ('w_T', Wt)):
            if valid_mod2(n1, n2, n3, U, V, WW) == 0:
                print(f'npz {key}: layout {name} valid mod 2', file=sys.stderr)
                push(n1, n2, n3, U, V, WW, f'{p}:{key}:{name}', 0); break
        else:
            print(f'npz {key}: no layout valid mod 2', file=sys.stderr)
    o.write(a.out)
    nfp = len(set(r['fp'] for r in o.recs))
    print(json.dumps(dict(out=a.out, **stats, distinct_fp=nfp)))
    if stats['invalid']:
        sys.exit(1)


if __name__ == '__main__':
    main()
