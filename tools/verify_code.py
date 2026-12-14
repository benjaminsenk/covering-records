#!/usr/bin/env python3
"""Independent exact verification of a linear code over GF(q) (q in 2,3,4,5,7,8,9).

Input file: first line 'q=.. n=.. k=.. ...', then k rows of n integers (generator matrix).
Field elements as integers: prime q -> residues; q=4,8 -> polynomial basis over GF(2)
(moduli x^2+x+1, x^3+x+1); q=9 -> a0 + 3*a1 meaning a0 + a1*x with x^2+1=0.
Uses the `galois` library (written independently of the search code) for field arithmetic.
Enumerates ALL q^k codewords and prints the rank, minimum distance and weight distribution.
"""
import sys, re, itertools
import numpy as np
import galois

MOD = {4: "x^2 + x + 1", 8: "x^3 + x + 1", 9: "x^2 + 1"}

def load(path):
    lines = [l for l in open(path) if l.strip()]
    hdr = dict(re.findall(r"(\w+)=(\d+)", lines[0]))
    q, n, k = int(hdr["q"]), int(hdr["n"]), int(hdr["k"])
    G = [list(map(int, l.split())) for l in lines[1:1 + k]]
    assert len(G) == k and all(len(r) == n for r in G)
    return q, n, k, G

def main(path):
    q, n, k, G = load(path)
    F = galois.GF(q, irreducible_poly=MOD[q]) if q in MOD else galois.GF(q)
    G = F(np.array(G))
    rank = np.linalg.matrix_rank(G)
    # all messages, in chunks
    wd = np.zeros(n + 1, dtype=np.int64)
    msgs_all = np.array(list(itertools.product(range(q), repeat=k)), dtype=np.int64) if q ** k <= 2_000_000 else None
    if msgs_all is None:
        raise SystemExit("q^k too large for this simple verifier")
    for s in range(0, len(msgs_all), 200_000):
        M = F(msgs_all[s:s + 200_000])
        C = M @ G
        w = np.count_nonzero(np.asarray(C), axis=1)
        wd += np.bincount(w, minlength=n + 1)
    dmin = next(i for i in range(1, n + 1) if wd[i] > 0)
    print(f"q={q} n={n} k={k} rank={rank} d={dmin}")
    print("weight distribution:", {i: int(c) for i, c in enumerate(wd) if c})
    assert wd[0] == 1 and wd.sum() == q ** k
    return q, n, k, rank, dmin

if __name__ == "__main__":
    q, n, k, rank, dmin = main(sys.argv[1])
    sys.exit(0 if rank == k else 1)
