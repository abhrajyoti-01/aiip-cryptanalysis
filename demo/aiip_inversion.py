"""
aiip_inversion.py -- backward square-root inversion of the AIIP map.

Demonstrates, on genuine outputs y = f^(n)(x*) of f(x) = x^2 + alpha over
F_p, that:

  (1) [Structural lemma] every step of the TRUE forward orbit has
      x_i - alpha = (x_{i-1})^2, a perfect square, so the backward
      square-root walk never dead-ends on the true chain; and

  (2) a valid preimage is recovered by a depth-first backward search that
      extends a node only when (value - alpha) is a quadratic residue
      (one Legendre test per candidate), pruning non-viable siblings.

This is an empirical illustration of the inversion analysis; it is a
smoke test for correctness, not a performance benchmark.

Run:  python aiip_inversion.py
"""

from __future__ import annotations

import argparse
import random
import time

from ff import P25519, f, f_iter, is_qr, preimages, sqrt_mod


def _pick_demo_prime() -> int:
    """A ~61-bit prime congruent to 5 mod 8 (exercises Atkin's sqrt path)."""
    cand = (1 << 61)
    cand += (5 - cand % 8) % 8  # make it 5 mod 8
    while True:
        if _is_probable_prime(cand):
            return cand
        cand += 8  # stay 5 mod 8


def _is_probable_prime(n: int, rounds: int = 40) -> bool:
    if n < 2:
        return False
    for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % sp == 0:
            return n == sp
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    rng = random.Random(0xA11B)
    for _ in range(rounds):
        a = rng.randrange(2, n - 1)
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def structural_lemma_holds(x0: int, alpha: int, p: int, n: int) -> bool:
    """Check that x_i - alpha is a QR (a perfect square) for every step i >= 1."""
    x = x0
    for _ in range(n):
        nxt = f(x, alpha, p)
        if not is_qr((nxt - alpha) % p, p):
            return False
        x = nxt
    return True


def invert(y: int, alpha: int, p: int, n: int):
    """
    Find some x with f^(n)(x) = y by a backward DFS over the preimage tree.

    Returns (x, nodes_visited) on success, (None, nodes_visited) otherwise.
    `nodes_visited` counts preimage-set expansions (each costs O(1) Legendre
    tests + one square root), i.e. the size of the explored backward tree.
    """
    nodes = 0
    # Stack holds (value, depth_remaining).
    stack = [(y, n)]
    while stack:
        w, d = stack.pop()
        if d == 0:
            return w, nodes
        nodes += 1
        for pre in preimages(w, alpha, p):
            stack.append((pre, d - 1))
    return None, nodes


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, default=_pick_demo_prime())
    ap.add_argument("--n", type=int, default=20, help="iteration depth")
    ap.add_argument("--trials", type=int, default=20)
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()

    p, n = args.p, args.n
    rng = random.Random(args.seed)
    assert p % 8 == 5, "demo prime should be 5 mod 8"

    print(f"AIIP map f(x) = x^2 + alpha over F_p")
    print(f"  p = {p}  (~{p.bit_length()} bits, p = {p % 8} mod 8)")
    print(f"  depth n = {n}, trials = {args.trials}\n")

    ok_recover = 0
    ok_lemma = 0
    node_counts = []
    for _ in range(args.trials):
        alpha = rng.randrange(1, p)
        x_star = rng.randrange(0, p)
        y = f_iter(x_star, alpha, p, n)

        ok_lemma += int(structural_lemma_holds(x_star, alpha, p, n))

        x_rec, nodes = invert(y, alpha, p, n)
        node_counts.append(nodes)
        if x_rec is not None and f_iter(x_rec, alpha, p, n) == y:
            ok_recover += 1

    print(f"[structural lemma] true-chain discriminant is a QR at every step: "
          f"{ok_lemma}/{args.trials}")
    print(f"[inversion] valid preimage recovered (f^(n)(x)=y): "
          f"{ok_recover}/{args.trials}")
    print(f"[backward tree] nodes explored to find a preimage: "
          f"min={min(node_counts)} median={sorted(node_counts)[len(node_counts)//2]} "
          f"max={max(node_counts)} (depth n={n}, worst case <= 2^n={2**n})")

    # One genuine square-root step over the real Curve25519 prime, to show the
    # per-step cost is a single modular square root (polylog), not exponential.
    a = pow(rng.randrange(2, P25519), 2, P25519)  # a perfect square -> always a QR
    t0 = time.perf_counter()
    r = sqrt_mod(a, P25519)
    dt = (time.perf_counter() - t0) * 1e3
    assert r is not None and r * r % P25519 == a
    print(f"\n[per-step] one modular sqrt over F_(2^255-19): {dt:.3f} ms "
          f"(p = {P25519 % 8} mod 8 fast path)")


if __name__ == "__main__":
    main()
