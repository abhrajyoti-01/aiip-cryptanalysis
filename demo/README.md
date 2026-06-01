# AIIP cryptanalysis -- demonstration code

Small, pure-Python (stdlib only) illustrations accompanying the paper
*Cryptanalysis of the Affine Iterated Inversion Problem*. They exercise the
inversion of the map `f(x) = x^2 + alpha` over a finite field that underlies
the AIIP assumption ([ePrint 2025/1590](https://eprint.iacr.org/2025/1590))
and its CEE ([2025/1615](https://eprint.iacr.org/2025/1615)) and AOW
([2025/1662](https://eprint.iacr.org/2025/1662)) primitives.

These are **smoke tests for correctness, not performance benchmarks.**

## Files

- `ff.py` -- finite-field helpers: Legendre symbol, modular square root
  (Tonelli--Shanks, with the `p = 5 mod 8` fast path used by the Curve25519
  prime `2^255 - 19`), and the quadratic map.
- `aiip_inversion.py` -- on genuine outputs `y = f^(n)(x*)`, checks the
  **structural lemma** (every true-chain step has `x_i - alpha = (x_{i-1})^2`,
  a perfect square, so the backward square-root walk never dead-ends) and
  recovers a valid preimage by a Legendre-pruned backward depth-first search.
  Also times one modular square root over `F_(2^255-19)`.
- `aiip_branching.py` -- measures the size of the backward preimage tree and
  the number of depth-`n` preimages, illustrating the critical
  (mean-offspring ~ 1) Galton--Watson branching behaviour: polynomial on
  average with a heavy tail, far below the `2^n` worst case.

## Run

```
python aiip_inversion.py            # defaults: ~62-bit prime, n=20, 20 trials
python aiip_branching.py            # defaults: ~62-bit prime, n=18, 400 trials
python aiip_inversion.py --n 30 --trials 50
```

No third-party dependencies; Python 3.8+.

## What this does and does not show

- **Unconditional:** the structural lemma (perfect-square discriminant on
  genuine outputs) and one-step inversion by a single modular square root.
  A valid preimage is always recovered for a genuine output.
- **Heuristic only:** that the *full* backward search is expected-polynomial.
  This rests on a random-mapping independence assumption for the Legendre
  tests across the structured `x^2 + alpha` tree -- the same heuristic the
  AIIP author invokes (their Lemma 5.1). The observed tree sizes are
  consistent with critical-branching (Yaglom) asymptotics, not a proof.

The code does **not** attack any deployed system; it inverts the toy/medium
field instances of the analysed primitive.
