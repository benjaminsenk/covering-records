# covering-records

Attempts to improve entries in public record tables, by Benjamin Senk (FMF, University of Ljubljana),
with AI assistance (Anthropic's Claude wrote and ran most of the search and verification code).

Each verified improvement gets its own chapter folder with a README (old vs new value, how it was
verified), the construction, and the code to re-check it. Nothing is claimed as new unless it beats
the **live** table at the time of the check and passes an independent exact verification.

## Status

| Table | Status |
|---|---|
| La Jolla Covering Repository | Tools ready; site not reachable from the compute environment (Dec 2026), so no controls against the live table yet |
| codetables.de (Grassl) | Active: searching small-dimension gaps over GF(5), GF(7), GF(8), GF(9) |
| Packomania (triangle `crt`) | 5 verified packings above the published table, but probably duplicates of submissions in the maintainer's pending queue (see `packomania-crt/`) |
| Cambridge Cluster Database (Z1) | 3 verified minima below the CCD, but N = 74, 75 were already reported publicly in Oct 2026 and N = 76 was beaten (see `ccd-z1/`) |

## Tools (`tools/`)

| File | What it does |
|---|---|
| `cover_sa.c` | Simulated annealing for covering designs C(v,k,t) ≤ b |
| `verify_cover.py` | Independent exact check that every t-subset is covered |
| `proj_sa.c` | Local search for an [n,k,d]_q code as n points of PG(k−1,q) with ≤ n−d on every hyperplane |
| `orbit_sa.c` | Same, but the point set is required to be invariant under a cyclic subgroup of a Singer cycle (search over orbits) |
| `pack_bh.c`, `verify_packing.py` | Circle-packing basin hopping; exact rational-arithmetic packing check |
| `dz_bh.c`, `verify_cluster.py` | Basin hopping for Dzugutov / modified Dzugutov / Z1 clusters; independent energy, gradient and Hessian check |
| `verify_code.py` | Independent exact check of a linear code: rank, and the full weight distribution by enumerating all q^k codewords, using the `galois` library for field arithmetic (not the search code's arithmetic) |

Field representation used in generator-matrix files: for prime q, residues mod q; GF(4), GF(8): bit
patterns of polynomials over GF(2) modulo x²+x+1 and x³+x+1; GF(9): `a0 + 3*a1` meaning a0 + a1·x with x²+1 = 0.

Build: `gcc -O3 -march=native -o proj_sa proj_sa.c -lm` (same for the others). Verification needs
`pip install galois numpy`.

## Controls (`controls/`)

Before searching for improvements, the tools were run on known values to make sure they work:

- Covering designs (known optimal values from the literature, not yet compared with the live LJCR):
  C(7,3,2)=7, C(9,3,2)=12, C(8,4,3)=14, C(9,4,3)=25, C(10,4,3)=30, C(12,6,5)=132 (the Steiner system S(5,6,12)).
  All found by `cover_sa` and confirmed by `verify_cover.py`.
- Linear codes (lower bounds read from the live codetables.de on 14 Dec 2026), reproduced and verified:
  [20,4,15]₇, [30,4,24]₈, [30,4,24]₉, [25,5,17]₇, [30,5,20]₅ (point search);
  [130,4,112]₈, [55,4,46]₈, [44,5,34]₉ (orbit search).
  Not reached within 1–2 minutes: [25,5,18]₈, [26,5,19]₉, [78,4,68]₉, [57,4,48]₈, [42,6,30]₅,
  so the tools are weaker than the best methods behind some table entries.
