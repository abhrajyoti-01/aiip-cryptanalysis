"""
aiip_branching.py -- branching behaviour of the backward preimage search.

The backward search of aiip_inversion.py extends a node by taking the two
square roots of (value - alpha) and keeping those that are quadratic
residues. Heuristically each node has expected branching

    2 * Pr[a uniform field element - alpha is a QR]  ~  2 * 1/2  =  1,

i.e. the live tree behaves like a CRITICAL Galton-Watson process (mean
offspring ~ 1). Such processes go extinct almost surely but have a
heavy-tailed total size: most instances are cheap, a few are large. This
script measures that empirically and contrasts it with the trivial
worst-case bound 2^n on the number of depth-n preimages.

This is an illustration of the heuristic inversion analysis -- it does NOT
prove polynomial-time inversion (the random-mapping independence it relies
on is exactly the heuristic the AIIP author themselves invoke).

Run:  python aiip_branching.py
"""

from __future__ import annotations

import argparse
import random
import statistics

from ff import f_iter, preimages
from aiip_inversion import _pick_demo_prime, invert


def count_all_preimages(y: int, alpha: int, p: int, n: int) -> int:
    """Full count of depth-n preimages of y (enumerates the whole tree)."""
    layer = [y]
    for _ in range(n):
        nxt = []
        for w in layer:
            nxt.extend(preimages(w, alpha, p))
        layer = nxt
    return len(layer)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, default=_pick_demo_prime())
    ap.add_argument("--n", type=int, default=18, help="iteration depth")
    ap.add_argument("--trials", type=int, default=400)
    ap.add_argument("--seed", type=int, default=7)
    args = ap.parse_args()

    p, n, trials = args.p, args.n, args.trials
    rng = random.Random(args.seed)

    print("Backward preimage-tree statistics for f(x) = x^2 + alpha over F_p")
    print(f"  p = {p}  (~{p.bit_length()} bits)")
    print(f"  depth n = {n}, trials = {trials}\n")

    nodes_to_find = []   # tree nodes explored to find ONE preimage (DFS)
    total_preimages = []  # number of depth-n preimages (full tree leaves)
    for _ in range(trials):
        alpha = rng.randrange(1, p)
        x_star = rng.randrange(0, p)
        y = f_iter(x_star, alpha, p, n)

        _, nodes = invert(y, alpha, p, n)
        nodes_to_find.append(nodes)
        total_preimages.append(count_all_preimages(y, alpha, p, n))

    def summary(name, xs):
        xs_sorted = sorted(xs)
        print(f"  {name:<28} mean={statistics.mean(xs):8.1f} "
              f"median={xs_sorted[len(xs)//2]:6d} "
              f"p95={xs_sorted[int(0.95*len(xs))]:6d} "
              f"max={max(xs):6d}")

    print(f"worst-case bound on depth-n preimages: 2^n = {2**n}\n")
    summary("nodes to find a preimage", nodes_to_find)
    summary("total depth-n preimages", total_preimages)

    mean_leaves = statistics.mean(total_preimages)
    print(f"\n  mean #preimages ~ {mean_leaves:.2f} at n = {n}  (grows ~ linearly in n)")
    print("  A genuine output guarantees the true chain survives to depth n, so by")
    print("  Yaglom-type asymptotics for a critical (mean-1) Galton-Watson process the")
    print("  conditioned generation-n size is Theta(n) -- polynomial, NOT 2^n.")
    print("  The search is self-limiting on average with a heavy tail; this is a")
    print("  heuristic (random-mapping) result, not a proof.")


if __name__ == "__main__":
    main()
