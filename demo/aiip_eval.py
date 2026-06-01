"""
aiip_eval.py -- quantitative evaluation of backward inversion of the AIIP map.

Two experiments:

  (A) DEPTH SCALING. For a fixed field, sweep the iteration depth n and report
      the size of the backward search tree (nodes explored to find a preimage)
      and the number of depth-n preimages. Confirms the critical-branching
      prediction: both grow ~ linearly in n (Theta(n)) on genuine outputs, with
      a heavy tail, rather than the 2^n worst case.

  (B) PER-STEP COST SCALING. Time one modular square root over primes of growing
      bit-length. Confirms the per-step cost is polylog in the field size.

Smoke/illustration code, not a hardened benchmark. Run:  python aiip_eval.py
"""

from __future__ import annotations

import argparse
import random
import statistics
import time

from ff import f_iter, sqrt_mod
from aiip_inversion import _is_probable_prime, invert
from aiip_branching import count_all_preimages


def random_prime(bits: int, rng: random.Random, mod8: int | None = None) -> int:
    """A random odd prime of the given bit-length (optionally fixed mod 8)."""
    while True:
        cand = rng.randrange(1 << (bits - 1), 1 << bits) | 1
        if mod8 is not None:
            cand = cand - (cand % 8) + mod8
            if cand.bit_length() != bits:
                continue
        if _is_probable_prime(cand):
            return cand


def depth_scaling(p: int, depths, trials: int, rng: random.Random):
    print(f"(A) Depth scaling over a {p.bit_length()}-bit prime, "
          f"{trials} trials per depth\n")
    header = f"  {'n':>3} | {'nodes:med':>9} {'nodes:p95':>9} {'nodes:max':>9} " \
             f"| {'preimg:mean':>11} {'preimg:max':>10} | {'2^n':>12}"
    print(header)
    print("  " + "-" * (len(header) - 2))
    rows = []
    for n in depths:
        nodes, preims = [], []
        for _ in range(trials):
            alpha = rng.randrange(1, p)
            x_star = rng.randrange(0, p)
            y = f_iter(x_star, alpha, p, n)
            _, k = invert(y, alpha, p, n)
            nodes.append(k)
            preims.append(count_all_preimages(y, alpha, p, n))
        ns = sorted(nodes)
        med = ns[len(ns) // 2]
        p95 = ns[int(0.95 * len(ns))]
        mx = max(nodes)
        pm_mean = statistics.mean(preims)
        pm_max = max(preims)
        rows.append((n, med, p95, mx, pm_mean, pm_max))
        print(f"  {n:>3} | {med:>9} {p95:>9} {mx:>9} "
              f"| {pm_mean:>11.2f} {pm_max:>10} | {2**n:>12}")
    # Crude linear-fit slope of median nodes vs n (least squares through the data).
    xs = [r[0] for r in rows]
    ys = [r[1] for r in rows]
    xbar, ybar = statistics.mean(xs), statistics.mean(ys)
    num = sum((x - xbar) * (y - ybar) for x, y in zip(xs, ys))
    den = sum((x - xbar) ** 2 for x in xs)
    slope = num / den if den else float("nan")
    print(f"\n  median-nodes vs n: least-squares slope ~ {slope:.2f} "
          f"(linear growth => Theta(n), not 2^n)")


def perstep_scaling(bit_sizes, reps: int, rng: random.Random):
    print(f"\n(B) Per-step cost: time of one modular square root, "
          f"averaged over {reps} reps\n")
    print(f"  {'bits':>5} | {'mean ms':>9} | note")
    print("  " + "-" * 34)
    for bits in bit_sizes:
        p = (2**255 - 19) if bits == 255 else random_prime(bits, rng)
        # time sqrt of perfect squares (always residues), as on a genuine chain
        samples = []
        for _ in range(reps):
            a = pow(rng.randrange(2, p), 2, p)
            t0 = time.perf_counter()
            r = sqrt_mod(a, p)
            samples.append((time.perf_counter() - t0) * 1e3)
            assert r is not None and r * r % p == a
        note = "Curve25519 prime" if bits == 255 else f"p = {p % 8} mod 8"
        print(f"  {bits:>5} | {statistics.mean(samples):>9.3f} | {note}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bits", type=int, default=80, help="field size for (A)")
    ap.add_argument("--trials", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20260601)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    p = random_prime(args.bits, rng, mod8=5)

    depth_scaling(p, [4, 8, 12, 16, 20, 24, 28, 32], args.trials, rng)
    perstep_scaling([64, 128, 255, 384, 512], 200, rng)


if __name__ == "__main__":
    main()
