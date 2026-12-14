#!/usr/bin/env python3
"""Independent exact checker for a (v,k,t) covering design.
usage: verify_cover.py v k t file   (one block per line, points 1..v, whitespace-separated)
Checks: every block has k distinct points in 1..v; every t-subset of {1..v} lies in some block.
Prints the block count. Exit code 0 iff valid."""
import sys
from itertools import combinations

def main():
    v, k, t = map(int, sys.argv[1:4])
    blocks = []
    for line in open(sys.argv[4]):
        if line.strip():
            B = tuple(sorted(int(x) for x in line.split()))
            assert len(B) == k and len(set(B)) == k, f"bad block {B}"
            assert all(1 <= x <= v for x in B), f"point out of range {B}"
            blocks.append(B)
    covered = set()
    for B in blocks:
        covered.update(combinations(B, t))
    total = sum(1 for _ in combinations(range(1, v + 1), t))
    missing = total - len(covered)
    print(f"v={v} k={k} t={t} blocks={len(blocks)} t-subsets={total} uncovered={missing}"
          f" distinct_blocks={len(set(blocks))}")
    sys.exit(0 if missing == 0 else 1)

if __name__ == "__main__":
    main()
