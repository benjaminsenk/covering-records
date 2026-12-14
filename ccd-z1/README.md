# Cambridge Cluster Database: Z1 clusters (Doye, Wales, Zetterling & Dzugutov 2003)

## Result: below the CCD, but NOT new

| N | CCD energy | ours | earlier public report |
|---|---|---|---|
| 74 | −202.558045 | −202.877364 | −202.877360, GitHub PR #375 (elder-plinius/V3R1T4S), 18 Oct 2026 |
| 75 | −205.448065 | −205.806225 | −205.806221, same PR |
| 76 | −208.375341 | −208.413858 | −208.618785, same PR (lower than ours) |

So N = 74 and 75 are independent rediscoveries (equal to the earlier report to within about 4×10⁻⁶,
which is the size of the difference caused by the rounded potential parameters).
N = 76 is beaten by the earlier report. Survey of prior 2026 reports: Thanh-Van-2001/cluster-minima-2026
(Zenodo doi:10.5281/zenodo.24760234), its `overlap.csv`, and A. Olivier, Zenodo doi:10.5281/zenodo.23775350.

## Verification (`tools/verify_cluster.py`, independent of the search code)
* Z1 potential: V(r) = a e^{αr} cos(2k_F r)/r³ + b(σ/r)ⁿ + V₀ for r < r_c, with a = 1.58, α = −0.22, k_F = 4.120,
  b = 4.2×10⁸, σ = 0.331, n = 18, r_c = 2.64909, V₀ = 0.04682632. These reproduce 74 of the 78 CCD energies to
  ≈4×10⁻⁶. **Note:** the CCD points files for N = 13, 25, 33, 37 give energies ≈7 units *above* the tabulated
  values (the files are not the tabulated structures; basin hopping does reach the tabulated value for N = 13).
* For each structure: energy in float64 and 50-digit mpmath; energy of the published CCD structure recomputed
  with identical parameters; gradient ≈ 0; Hessian with 6 zero modes and all others positive (true local minimum);
  cluster connected within the cutoff.

## Lesson
Since autumn 2026 several groups (likely AI-assisted) have been re-optimising CCD model-potential tables
(modified Dzugutov, Z1, Z2). Novelty must be checked against GitHub/Zenodo, not only the CCD and the literature.
