"""
aiip_eval.py -- quantitative evaluation of backward inversion of the AIIP map.

The AIIP hardness conjecture is stated for f(x) = x^2 + alpha with alpha a
quadratic NON-residue, so all experiments here sample alpha from the
non-residues, matching that regime. We report two things.

  (A) DEPTH SCALING. For a fixed field, sweep the iteration depth n and report
      the size of the backward search tree (nodes explored to find a preimage)
      and the number of depth-n preimages. The MEDIAN search cost is observed to
      grow approximately LINEARLY in n -- compatible with, and empirically
      stronger than, the O(n^2) expected-node upper bound of the planted-spine
      analysis (Appendix A of the paper). The mean number of depth-n preimages
      tracks n, as expected for a size-biased critical branching model. Both stay
      far below the 2^n worst case.

  (A') ALPHA ROBUSTNESS. The same linear median behaviour is shown for alpha
      resampled per trial (regime A) and for several FIXED non-residues
      (regimes B, C, D), since a deployed parameter may be fixed globally.

  (B) PER-STEP COST. Time one modular square root over primes of growing
      bit-length, illustrating timing behavior consistent with polylogarithmic
      per-step complexity.

Smoke/illustration code, not a hardened benchmark. Run:  python aiip_eval.py

Pass --csv DIR to also write the raw per-table data as CSV files
table2_depth.csv, table3_alpha.csv, table4_perstep.csv under DIR. The depth and
alpha tables are deterministic in --seed and reproduce exactly; the per-step
timings are machine- and load-specific illustrative measurements.
"""

from __future__ import annotations

import argparse
import csv
import os
import random
import statistics

from ff import f_iter, sqrt_mod, legendre
from aiip_inversion import _is_probable_prime, invert
from aiip_branching import count_all_preimages


def _write_csv(path: str, header, rows) -> None:
    """Write `rows` (an iterable of tuples) with `header` to `path` as CSV."""
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
    print(f"  [csv] wrote {path}")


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


def random_nonresidue(p: int, rng: random.Random) -> int:
    """A uniform quadratic non-residue in F_p^* (the AIIP conjecture's regime)."""
    while True:
        a = rng.randrange(1, p)
        if legendre(a, p) == p - 1:
            return a


def _median(xs):
    return sorted(xs)[len(xs) // 2]


def depth_row(p, n, trials, rng, alpha=None):
    """Median/p95/max explored nodes and mean #preimages over `trials` genuine
    instances at depth n. If alpha is None, resample a non-residue each trial."""
    nodes, preims = [], []
    for _ in range(trials):
        a = alpha if alpha is not None else random_nonresidue(p, rng)
        x_star = rng.randrange(0, p)
        y = f_iter(x_star, a, p, n)
        _, k = invert(y, a, p, n)
        nodes.append(k)
        preims.append(count_all_preimages(y, a, p, n))
    ns = sorted(nodes)
    return (_median(nodes), ns[int(0.95 * len(ns))], max(nodes),
            statistics.mean(preims))


def depth_scaling(p, depths, trials, rng, csv_path=None):
    print(f"(A) Depth scaling, alpha a fresh non-residue each trial, "
          f"{p.bit_length()}-bit prime, {trials} trials/depth\n")
    hdr = f"  {'n':>3} | {'med nodes':>9} {'p95':>6} {'max':>6} | {'mean preimg':>11} | {'2^n':>13}"
    print(hdr); print("  " + "-" * (len(hdr) - 2))
    xs, ys, rows = [], [], []
    for n in depths:
        med, p95, mx, pm = depth_row(p, n, trials, rng)
        xs.append(n); ys.append(med)
        rows.append((n, med, p95, mx, f"{pm:.2f}", 2 ** n))
        print(f"  {n:>3} | {med:>9} {p95:>6} {mx:>6} | {pm:>11.2f} | {2**n:>13}")
    xbar, ybar = statistics.mean(xs), statistics.mean(ys)
    num = sum((x - xbar) * (y - ybar) for x, y in zip(xs, ys))
    den = sum((x - xbar) ** 2 for x in xs)
    print(f"\n  median-nodes vs n: least-squares slope ~ {num/den:.2f} "
          f"(approximately linear; O(n^2) is the expected-node upper bound)")
    if csv_path:
        _write_csv(csv_path,
                   ["n", "median_nodes", "p95_nodes", "max_nodes",
                    "mean_preimages", "two_pow_n"], rows)


def alpha_robustness(p, depths, trials, rng, csv_path=None):
    print(f"\n(A') Alpha robustness: median explored nodes for fixed non-residues "
          f"vs resampled, {trials} trials each\n")
    fixed = [random_nonresidue(p, rng) for _ in range(3)]
    print(f"  fixed non-residues: alpha_1={fixed[0]}  alpha_2={fixed[1]}  "
          f"alpha_3={fixed[2]}\n")
    regimes = [("A: resampled NR", None)] + [
        (f"{name}: fixed NR", a) for name, a in zip("BCD", fixed)]
    hdr = "  regime           " + "".join(f"  n={n:<4}" for n in depths)
    print(hdr); print("  " + "-" * (len(hdr) - 2))
    rows = []
    for name, a in regimes:
        meds = [depth_row(p, n, trials, rng, alpha=a)[0] for n in depths]
        rows.append((name, "" if a is None else a, *meds))
        print(f"  {name:<16}" + "".join(f"  {m:<5}" for m in meds))
    if csv_path:
        _write_csv(csv_path, ["regime", "alpha"] + [f"n={n}" for n in depths], rows)


def perstep_scaling(bit_sizes, reps, rng, csv_path=None):
    print(f"\n(B) Per-step cost: time of one modular square root, "
          f"mean of {reps} reps\n")
    print(f"  {'bits':>5} | {'mean ms':>9} | note"); print("  " + "-" * 34)
    import time
    rows = []
    for bits in bit_sizes:
        p = (2**255 - 19) if bits == 255 else random_prime(bits, rng)
        samples = []
        for _ in range(reps):
            a = pow(rng.randrange(2, p), 2, p)
            t0 = time.perf_counter(); r = sqrt_mod(a, p)
            samples.append((time.perf_counter() - t0) * 1e3)
            assert r is not None and r * r % p == a
        note = "Curve25519 prime" if bits == 255 else f"p = {p % 8} mod 8"
        mean_ms = statistics.mean(samples)
        rows.append((bits, f"{mean_ms:.3f}", note))
        print(f"  {bits:>5} | {mean_ms:>9.3f} | {note}")
    if csv_path:
        _write_csv(csv_path, ["field_bits", "mean_ms", "note"], rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bits", type=int, default=80)
    ap.add_argument("--trials", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20260601)
    ap.add_argument("--csv", type=str, default=None,
                    help="directory to write raw CSVs for Tables 2-4")
    args = ap.parse_args()
    rng = random.Random(args.seed)
    p = random_prime(args.bits, rng, mod8=5)
    depths = [4, 8, 12, 16, 20, 24, 28, 32]
    csv_dir = args.csv
    if csv_dir:
        os.makedirs(csv_dir, exist_ok=True)

    def _p(name):
        return os.path.join(csv_dir, name) if csv_dir else None

    print(f"AIIP backward-inversion evaluation; prime p = {p} ({p.bit_length()} bits)\n")
    depth_scaling(p, depths, args.trials, rng, csv_path=_p("table2_depth.csv"))
    alpha_robustness(p, [8, 16, 24, 32], max(200, args.trials // 4), rng,
                     csv_path=_p("table3_alpha.csv"))
    perstep_scaling([64, 128, 255, 384, 512], 200, rng,
                    csv_path=_p("table4_perstep.csv"))


if __name__ == "__main__":
    main()
