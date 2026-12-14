#!/usr/bin/env python3
"""Exact (rational-arithmetic) verification of an equal-circle packing.

usage: verify_packing.py CONTAINER coords_file r_claim [record_radius]
  CONTAINER: T  = isosceles right triangle with vertices (0,0),(1,0),(0,1)  (Packomania 'crt')
             Q  = circular quadrant {x>=0, y>=0, x^2+y^2<=1}                 (Packomania 'ccq')
  coords_file: lines 'i x y' with decimal coordinates (read EXACTLY as rationals)
  r_claim: decimal radius to certify (read exactly)

Checks, in exact rational arithmetic (no floating point, no tolerance):
  * every pair of centres: dx^2+dy^2 >= (2 r)^2            (circles do not overlap)
  * every centre: x >= r, y >= r                            (legs / axes)
  * T: 1-x-y >= 0 and (1-x-y)^2 >= 2 r^2                    (distance to hypotenuse >= r)
  * Q: 1-r >= 0 and x^2+y^2 <= (1-r)^2                      (inside the unit arc)
If all hold, circles of radius r_claim at these centres form a valid packing.
Also prints the certified radius (min of half the smallest distance and the smallest boundary
distance) to 30 digits, computed with mpmath at 60 digits, for information only.
"""
import sys
from fractions import Fraction as Fr
from itertools import combinations
import mpmath as mp

def main():
    C, path, rc = sys.argv[1], sys.argv[2], Fr(sys.argv[3])
    rec = Fr(sys.argv[4]) if len(sys.argv) > 4 else None
    P = []
    for line in open(path):
        if line.strip():
            _, x, y = line.split()[:3]
            P.append((Fr(x), Fr(y)))
    N = len(P)
    four_r2 = 4 * rc * rc
    bad_pair = sum(1 for (a, b) in combinations(P, 2) if (a[0]-b[0])**2 + (a[1]-b[1])**2 < four_r2)
    bad_bd = 0
    for x, y in P:
        ok = x >= rc and y >= rc
        if C == 'T':
            s = 1 - x - y
            ok = ok and s >= 0 and s * s >= 2 * rc * rc
        elif C == 'Q':
            ok = ok and (1 - rc) >= 0 and x * x + y * y <= (1 - rc) ** 2
        else:
            raise SystemExit("unknown container")
        bad_bd += (not ok)
    mp.mp.dps = 60
    md = min((a[0]-b[0])**2 + (a[1]-b[1])**2 for (a, b) in combinations(P, 2))
    cert = mp.sqrt(mp.mpf(md.numerator) / md.denominator) / 2
    for x, y in P:
        X, Y = mp.mpf(x.numerator) / x.denominator, mp.mpf(y.numerator) / y.denominator
        bd = min(X, Y, (1 - X - Y) / mp.sqrt(2)) if C == 'T' else min(X, Y, 1 - mp.sqrt(X * X + Y * Y))
        cert = min(cert, bd)
    valid = bad_pair == 0 and bad_bd == 0
    print(f"container={C} N={N} r_claim={sys.argv[3]} overlapping_pairs={bad_pair} boundary_violations={bad_bd} VALID={valid}")
    print(f"certified radius (60-digit mpmath) = {mp.nstr(cert, 30)}")
    if rec is not None:
        print(f"record = {sys.argv[4]}  r_claim > record: {rc > rec}  relative gain = {float((rc - rec) / rec):.6e}")
    sys.exit(0 if valid and (rec is None or rc > rec) else 1)

if __name__ == "__main__":
    main()
