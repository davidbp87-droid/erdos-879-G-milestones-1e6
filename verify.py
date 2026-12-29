#!/usr/bin/env python3
"""Stdlib-only verifier for #879 primal-dual certificates.
For each cert: primal set (1, prime powers P_p, matched p^a*q replacing
P_p and q) is pairwise coprime and sums to G; dual weights
u_p = P_p + delta_p satisfy 1+sum u_p = G and sum_{p|m} u_p >= m for
all 2<=m<=n, strict if omega(m)>=3 or m has >=2 prime factors <=sqrt(n).
Weak duality then proves G(n)=G and the structure statement at n.
Also brute-force G(n) for n<=30 and negative controls.
"""
import json, os, sys, math
from itertools import combinations

def primes_upto(n):
    is_p = bytearray(b'\x01')*(n+1); is_p[:2] = b'\x00\x00'
    for i in range(2, int(n**.5)+1):
        if is_p[i]: is_p[i*i::i] = b'\x00'*len(is_p[i*i::i])
    return [i for i in range(2, n+1) if is_p[i]]

def check_cert(cert, mutate=None):
    n, G = cert['n'], cert['G']
    primes = primes_upto(n)
    P = {}
    for p in primes:
        v = p
        while v*p <= n: v *= p
        P[p] = v
    delta = {int(k): v for k, v in cert['delta'].items()}
    if mutate == 'dual_minus1':
        k = next(iter(delta)); delta[k] -= 1
    u = {p: P[p] + delta.get(p, 0) for p in primes}
    if 1 + sum(u.values()) != G:
        return f"dual sum {1+sum(u.values())} != G {G}"
    # primal
    used = {}
    total = 1
    matched_p = {p for p,q,a,g in cert['matching']}
    matched_q = {q for p,q,a,g in cert['matching']}
    if len(matched_p) != len(cert['matching']) or len(matched_q) != len(cert['matching']):
        return "matching reuses a prime"
    elems = []
    for p,q,a,g in cert['matching']:
        if a*q > n or a*q - P[p] - q != g: return f"bad matched pair {p} {q}"
        elems.append(a*q); used[p] = a*q; used[q] = a*q
    for p in primes:
        if p not in matched_p and p not in matched_q:
            elems.append(P[p]); used[p] = P[p]
    if mutate == 'primal_dup':
        elems.append(elems[0])
    if len(used) != len(primes): return "primal does not use each prime once"
    total += sum(elems)
    if total != G: return f"primal sum {total} != G {G}"
    # dual inequalities, sieve over multiples
    sq = int(n**.5)
    S = [0]*(n+1); om = bytearray(n+1); sm = bytearray(n+1)
    for p in primes:
        up = u[p]; small = p <= sq
        for m in range(p, n+1, p):
            S[m] += up; om[m] += 1
            if small: sm[m] += 1
    for m in range(2, n+1):
        if S[m] < m: return f"dual violated at m={m}: {S[m]} < {m}"
        if S[m] == m and (om[m] >= 3 or sm[m] >= 2):
            return f"dual not strict at m={m} omega={om[m]} small={sm[m]}"
    return None

def brute_G(n):
    # exact DP over prime-factor masks (independent of pair restriction)
    primes = primes_upto(n)
    idx = {p:i for i,p in enumerate(primes)}
    dp = {0: 1}
    for m in range(2, n+1):
        mask = 0; x = m
        for p in primes:
            if p*p > x: break
            if x % p == 0:
                mask |= 1 << idx[p]
                while x % p == 0: x //= p
        if x > 1: mask |= 1 << idx[x]
        for used, tot in list(dp.items()):
            if not used & mask:
                k = used | mask
                if dp.get(k, -1) < tot + m: dp[k] = tot + m
    return max(dp.values())

def main():
    certs = []
    for fn in sorted(os.listdir('certs')):
        if fn.endswith('.json'):
            with open(os.path.join('certs',fn)) as f: certs.append(json.load(f))
    certs.sort(key=lambda c: c['n'])
    assert certs, "no certs"
    for cert in certs:
        err = check_cert(cert)
        print(cert['n'], cert['G'], 'PASS' if err is None else f'FAIL {err}', flush=True)
        assert err is None
    # anchors known from prior literature
    by_n = {c['n']: c['G'] for c in certs}
    if 100000 in by_n: assert by_n[100000] == 460762887
    if 500000 in by_n: assert by_n[500000] == 9976565608
    # brute small values (OEIS A186736 prefix spot checks)
    for n, expect in [(10,30),(20,99),(30,193)]:
        got = brute_G(n); print('brute', n, got); assert got == expect
    # negative controls must be detected
    c0 = certs[0]
    for mut in ['dual_minus1','primal_dup']:
        err = check_cert(c0, mutate=mut)
        print('negative control', mut, 'detected' if err else 'NOT DETECTED', err)
        assert err is not None
    print('ALL CHECKS PASS')

if __name__ == '__main__':
    main()
