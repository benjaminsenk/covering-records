# Packomania: equal circles in an isosceles right triangle (`crt`)

Container: triangle with vertices (0,0), (1,0), (0,1), as in Packomania's `crt` section.
Goal: maximise the common radius r of N equal circles.

## Results (14 Dec 2026)

| N | live Packomania radius (14 Dec 2026) | our certified radius | relative gain |
|---|---|---|---|
| 265 | 0.022444160230695194823588056264 | 0.0224442377216377 | +3.45e-6 |
| 266 | 0.022398697814338573794248496356 | 0.0223999417955824 | +5.55e-5 |
| 297 | 0.021237377022300491080809459535 | 0.0212391529219258 | +8.36e-5 |
| 298 | 0.021208993940380620791808476959 | 0.0212091890660962 | +9.20e-6 |
| 299 | 0.021163661683864621636684778115 | 0.0211649443444368 | +6.06e-5 |

Coordinates: `data/crtN.txt` (format `i x y`, same as Packomania).

## Novelty: probably NOT new

These beat the **published** table, but Packomania's
[pending-requests page](https://www.packomania.com/pending-requests.html) (as of 13 Dec 2026) lists
unprocessed `crt` submissions covering these N, e.g. Zeeshan Tariq (191 candidates, N = 54–299, 14 Sep
2026), Moki & Julio (143, N = 54–299), Judah Craig (121, N = 96–299), and others. Their radii are not
public, so we cannot tell whether ours are better. Treat these as independent rediscoveries unless
the maintainer's processed table later shows otherwise.

## How they were found and verified

* `tools/pack_bh.c`: monotonic basin hopping. Penalty F = Σ max(0, 4R² − d²)² + boundary terms at a
  target radius R slightly above the current best, minimised with L-BFGS; perturbations
  (global jitter, local shake, relocating 1–2 circles); then a final polish. Started from the
  published record configuration, ~25 s per N on one CPU core.
* `tools/verify_packing.py`: reads the decimal coordinates as exact rationals and checks
  every pair (d² ≥ 4r²) and every boundary constraint (x ≥ r, y ≥ r, (1−x−y)² ≥ 2r² with 1−x−y ≥ 0)
  in exact rational arithmetic, so no tolerance is involved. The claimed r is the certified radius
  truncated to 16 decimals.
  Control: the published N = 299 record file passes at its published radius.

Reproduce: `python3 tools/verify_packing.py T packomania-crt/data/crt299.txt 0.0211649443444368 0.021163661683864621636684778115`

AI assistance: the code was written and run by Anthropic's Claude in a session directed by Benjamin Senk.
