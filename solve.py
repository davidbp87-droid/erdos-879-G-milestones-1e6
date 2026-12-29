#!/usr/bin/env python3
"""Generate primal-dual certificates for G(n), Erdős #879 milestones.
Uses scipy/HiGHS LP for the pair-gain matching and its dual.
Checkpoint: one JSON per n in certs/, written atomically; existing certs skipped.
"""
import json, os, sys, math
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix

def primes_upto(n):
    is_p = bytearray(b'\x01')*(n+1); is_p[:2] = b'\x00\x00'
    for i in range(2, int(n**.5)+1):
        if is_p[i]: is_p[i*i::i] = b'\x00'*len(is_p[i*i::i])
    return [i for i in range(2, n+1) if is_p[i]]

def solve(n):
    primes = primes_upto(n)
    P = {}
    for p in primes:
        v = p
        while v*p <= n: v *= p
        P[p] = v
    base = 1 + sum(P.values())
    sq = int(n**.5)
    small = [p for p in primes if p <= sq]; large = [p for p in primes if p > sq]
    li = {p:i for i,p in enumerate(small)}; ri = {p:i for i,p in enumerate(large)}
    best = {}
    for p in small:
        a = p
        while True:
            if a > 1:
                qmin = max(sq+1, P[p]//(a-1)+1); qmax = n//a
                for q in large:
                    if q < qmin: continue
                    if q > qmax: break
                    g = a*q - P[p] - q
                    if g > 0 and ((p,q) not in best or g > best[(p,q)][1]):
                        best[(p,q)] = (a, g)
            if a > n//p: break
            a *= p
    edges = [(p,q,a,g) for (p,q),(a,g) in sorted(best.items())]
    # primal matching LP: max sum g x_e, x>=0, per-vertex sum<=1
    nv = len(small)+len(large)
    A = lil_matrix((nv, len(edges)), dtype=float)
    for e,(p,q,a,g) in enumerate(edges):
        A[li[p], e] = 1; A[len(small)+ri[q], e] = 1
    A = A.tocsr()
    primal = linprog(c=np.array([-g for *_,g in edges], dtype=float),
                     A_ub=A, b_ub=np.ones(nv), bounds=(0,1), method='highs')
    assert primal.success, primal.message
    gain = -primal.fun
    assert abs(gain-round(gain)) < 1e-6
    matching = []
    for e,(p,q,a,g) in enumerate(edges):
        x = primal.x[e]
        assert min(abs(x), abs(x-1)) < 1e-6, (e,x)
        if x > 0.5: matching.append([p,q,a,g])
    assert sum(g for *_,g in matching) == round(gain)
    # dual LP: min sum alpha+beta, alpha_p+beta_q>=g, >=0
    dual = linprog(c=np.ones(nv), A_ub=-A.T.tocsr(),
                   b_ub=np.array([-g for *_,g in edges], dtype=float),
                   bounds=(0,None), method='highs')
    assert dual.success, dual.message
    assert abs(dual.fun-gain) < 1e-6
    delta = {}
    for i,p in enumerate(small):
        v = dual.x[i]; assert abs(v-round(v)) < 1e-6
        if round(v): delta[str(p)] = int(round(v))
    for i,q in enumerate(large):
        v = dual.x[len(small)+i]; assert abs(v-round(v)) < 1e-6
        if round(v): delta[str(q)] = int(round(v))
    cert = {"n": n, "G": base+int(round(gain)), "base": base,
            "gain": int(round(gain)), "matching": matching, "delta": delta,
            "edges": len(edges)}
    return cert

def main(ns):
    os.makedirs('certs', exist_ok=True)
    for n in ns:
        path = f'certs/cert-{n}.json'
        if os.path.exists(path):
            print(n, 'checkpoint exists, skip', flush=True); continue
        cert = solve(n)
        tmp = path + '.tmp'
        with open(tmp,'w') as f: json.dump(cert,f,sort_keys=True)
        os.replace(tmp, path)
        print(n, cert['G'], 'gain', cert['gain'], 'matched', len(cert['matching']),
              'delta_nonzero', len(cert['delta']), flush=True)

if __name__ == '__main__':
    ns = [int(x) for x in sys.argv[1:]] or list(range(550000,1000001,50000))
    main(ns)
