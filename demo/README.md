# AIIP cryptanalysis -- demonstration code

Small, pure-Python (stdlib only, Python 3.8+) illustrations accompanying the paper
*Cryptanalysis of the Affine Iterated Inversion Problem*. They exercise the inversion
of the map `f(x) = x^2 + alpha` over a finite field underlying the AIIP assumption
([ePrint 2025/1590](https://eprint.iacr.org/2025/1590)) and its CEE
([2025/1615](https://eprint.iacr.org/2025/1615)) and AOW
([2025/1662](https://eprint.iacr.org/2025/1662)) primitives.

These are **smoke tests for correctness, not performance benchmarks.** All
experiments sample `alpha` as a quadratic **non-residue**, the regime of the AIIP
hardness conjecture.

## Files

- `ff.py` -- finite-field helpers: Legendre symbol, modular square root
  (Tonelli--Shanks, with the `p = 5 mod 8` fast path used by the Curve25519 prime
  `2^255 - 19`), and the quadratic map.
- `aiip_inversion.py` -- on genuine outputs `y = f^(n)(x*)`, checks the **structural
  lemma** (every true-chain step has `x_i - alpha = (x_{i-1})^2`, a perfect square, so
  the backward square-root walk never dead-ends) and recovers a valid preimage by a
  Legendre-pruned backward depth-first search. Also times one square root over
  `F_(2^255-19)`.
- `aiip_branching.py` -- backward preimage-tree statistics, illustrating the critical
  (mean-offspring ~ 1) Galton--Watson branching and the size-biased planted-spine
  picture.
- `aiip_eval.py` -- (A) depth scaling with non-residue `alpha`; (A') robustness across
  fixed non-residues; (B) per-step square-root timing versus field size.

## Run

```bash
python aiip_inversion.py            # ~62-bit prime, n=20, 20 trials
python aiip_branching.py            # ~62-bit prime, n=18, 400 trials
python aiip_eval.py                 # 80-bit prime, n=4..32, 1000 trials/depth
python aiip_eval.py --trials 200    # faster
```

No third-party dependencies.

## What this does and does not show

- **Unconditional:** the structural lemma (perfect-square discriminant on genuine
  outputs); one-step inversion by a single modular square root; recovery of a valid
  preimage for every genuine output.
- **Heuristic only:** that the *full* backward search has expected cost
  `O~(n^2 * poly(log q))`. The challenge `y = f^(n)(x*)` is size-biased; the
  planted-spine model (critical side-branches truncated at depth `n`) gives an
  `O(n^2)` **expected**-node bound, and the observed **median** cost grows about
  linearly in `n`. (Polynomial in `n` and `log q`; for primitives with a
  superpolynomial delay parameter this is not automatically a PPT-in-lambda break.)
  This rests on a
  random-mapping independence assumption for the residue tests over the structured
  `x^2 + alpha` tree -- the same heuristic the AIIP proposal invokes (its Lemma 5.1).
  It is not a proof.

The code inverts only toy/medium field instances of the analysed map and attacks no
deployed system.
