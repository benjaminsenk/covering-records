#!/usr/bin/env python3
"""Independent check of a cluster minimum for the Z1 or Dzugutov pair potentials.

usage: verify_cluster.py POT new.xyz published.xyz table_energy
  POT: Z1 | Dz | mDz
Computes, in numpy float64 AND in 50-digit mpmath (energy only):
  * total energy of the new structure and of the published structure, with identical parameters
  * the gradient norm of the new structure (should be ~0: it is a stationary point)
  * Hessian eigenvalues by finite differences of the analytic... (numerical, central differences
    of the numpy gradient): a minimum has 6 ~zero modes (translations/rotations) and the rest > 0
  * connectivity: every atom within the potential cutoff of the cluster's largest component
Written separately from dz_bh.c (no shared code).
"""
import sys
import numpy as np
import mpmath as mp

PAR = {
    "Z1": dict(kind="Z", a=1.58, al=-0.22, k=4.120, b=4.2e8, s=0.331, n=18.0, rc=2.64909, V0=0.04682632),
    "Dz": dict(kind="D", A=5.82, B=1.280, a=1.87, b=1.94, c=1.10, d=0.27, m=16),
    "mDz": dict(kind="D", A=3.00, B=2.109, a=1.65, b=1.94, c=0.52, d=0.55, m=4),
}

def V_np(r, p):
    if p["kind"] == "Z":
        v = p["a"] * np.exp(p["al"] * r) / r**3 * np.cos(2 * p["k"] * r) + p["b"] * (p["s"] / r) ** p["n"] + p["V0"]
        return np.where(r < p["rc"], v, 0.0)
    v = np.zeros_like(r)
    s = r < p["a"]; v[s] += p["A"] * (r[s] ** -p["m"] - p["B"]) * np.exp(p["c"] / (r[s] - p["a"]))
    s = r < p["b"]; v[s] += p["B"] * np.exp(p["d"] / (r[s] - p["b"]))
    return v

def cutoff(p):
    return p["rc"] if p["kind"] == "Z" else p["b"]

def E_np(X, p):
    i, j = np.triu_indices(len(X), 1)
    r = np.linalg.norm(X[i] - X[j], axis=1)
    return V_np(r, p).sum()

def E_mp(X, p):
    mp.mp.dps = 50
    P = {k: (mp.mpf(str(v)) if not isinstance(v, str) else v) for k, v in p.items()}
    tot = mp.mpf(0)
    Xm = [[mp.mpf(repr(float(c))) for c in row] for row in X]
    for i in range(len(X)):
        for j in range(i + 1, len(X)):
            r = mp.sqrt(sum((Xm[i][t] - Xm[j][t]) ** 2 for t in range(3)))
            if P["kind"] == "Z":
                if r < P["rc"]:
                    tot += P["a"] * mp.e ** (P["al"] * r) / r**3 * mp.cos(2 * P["k"] * r) + P["b"] * (P["s"] / r) ** P["n"] + P["V0"]
            else:
                if r < P["a"]:
                    tot += P["A"] * (r ** -P["m"] - P["B"]) * mp.e ** (P["c"] / (r - P["a"]))
                if r < P["b"]:
                    tot += P["B"] * mp.e ** (P["d"] / (r - P["b"]))
    return tot

def grad(X, p, h=1e-6):
    g = np.zeros_like(X)
    for a in range(len(X)):
        for t in range(3):
            Xp = X.copy(); Xp[a, t] += h; Xm = X.copy(); Xm[a, t] -= h
            g[a, t] = (E_np(Xp, p) - E_np(Xm, p)) / (2 * h)
    return g

def hessian_eigs(X, p, h=1e-4):
    n = X.size; H = np.zeros((n, n)); x0 = X.ravel()
    def gflat(x):
        return grad(x.reshape(-1, 3), p, 1e-6).ravel()
    for k in range(n):
        xp = x0.copy(); xp[k] += h; xm = x0.copy(); xm[k] -= h
        H[:, k] = (gflat(xp) - gflat(xm)) / (2 * h)
    H = (H + H.T) / 2
    return np.sort(np.linalg.eigvalsh(H))

def connected(X, p):
    n = len(X); rc = cutoff(p); D = np.linalg.norm(X[:, None] - X[None], axis=2)
    seen = {0}; stack = [0]
    while stack:
        a = stack.pop()
        for b in np.nonzero((D[a] < rc) & (D[a] > 0))[0]:
            if b not in seen:
                seen.add(b); stack.append(b)
    return len(seen) == n, D[np.triu_indices(n, 1)].min()

def main():
    pot, new, pub, tab = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
    p = PAR[pot]
    Xn = np.loadtxt(new); Xp = np.loadtxt(pub)
    assert len(Xn) == len(Xp), "atom counts differ"
    en, ep = E_np(Xn, p), E_np(Xp, p)
    emn = E_mp(Xn, p)
    g = grad(Xn, p)
    conn, dmin = connected(Xn, p)
    print(f"{pot} N={len(Xn)}")
    print(f"  published structure, recomputed : {ep:.8f}   (table: {tab:.6f})")
    print(f"  new structure (numpy)           : {en:.8f}")
    print(f"  new structure (mpmath, 50 dig.) : {mp.nstr(emn, 15)}")
    print(f"  improvement vs recomputed published: {ep - en:.6f}   vs table: {tab - en:.6f}")
    print(f"  max |gradient| (central diff.)  : {np.abs(g).max():.2e}")
    print(f"  connected within cutoff: {conn};  min pair distance {dmin:.4f}")
    if len(sys.argv) > 5 and sys.argv[5] == "hess":
        ev = hessian_eigs(Xn, p)
        print(f"  Hessian: 6 smallest |eig| {np.round(ev[:7], 6)} ... ; # negative beyond -1e-3: {(ev < -1e-3).sum()}")

if __name__ == "__main__":
    main()
