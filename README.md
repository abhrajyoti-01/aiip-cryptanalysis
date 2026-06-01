# aiip-cryptanalysis

Cryptanalysis of the **Affine Iterated Inversion Problem (AIIP)** and the CASH
framework primitives **CEE** and **AOW** of Minka Mi Nguidjoi.

> **TL;DR.** AIIP proposes that inverting an iterated low-degree polynomial map
> `f^(n)(x) = y` over a finite field (canonically `f(x) = x² + α`) is post-quantum
> hard. It is not. The map's inverse is computed one step at a time by modular
> square roots; the two hardness reductions offered for AIIP point the *wrong
> direction* (they upper-bound its difficulty), and the derived primitives CEE and
> AOW collapse — AOW additionally fails the standard verifiable-delay-function
> definition independently of AIIP.

## Target papers

| Primitive | ePrint | Claim |
|---|---|---|
| AIIP (hardness assumption) | [2025/1590](https://eprint.iacr.org/2025/1590) | inverting `f^(n)(x)=y` is post-quantum hard |
| CEE (confidentiality) | [2025/1615](https://eprint.iacr.org/2025/1615) | one-way function from iterated poly maps |
| AOW (temporal verification / VDF) | [2025/1662](https://eprint.iacr.org/2025/1662) | inversion hardness + "temporal binding" |

## Results (layered by the confidence they warrant)

1. **Unconditional, logic only.** AIIP's reductions establish *upper* bounds on its
   difficulty: the hyperelliptic-curve theorem shows `AIIP ≤ HCDLP` (and is, by the
   proposal's own admission, not a polynomial-time reduction); the MQ reduction
   shows `AIIP ≤ₘ MQ`, which is automatic since MQ is NP-complete and AIIP ∈ NP.
   So **no lower-bound hardness evidence is supplied**, and "at least as hard as MQ"
   reverses the reduction.
2. **Unconditional, for logarithmic depth.** For a genuine output the per-step
   discriminant `y − α` is always a perfect square, so a preimage is recovered by a
   backward square-root walk in deterministic polynomial time when `n = O(log λ)`.
3. **Heuristic, all depths.** Under the random-mapping heuristic the proposal
   *itself* invokes, the backward search is expected-polynomial (critical
   branching, Θ(n)); heavy-tailed, so labeled heuristic.
4. **The induced MQ system is block-triangular, not semi-regular**, so it is solved
   by back-substitution — contradicting the proposal's own "looks random" claim.
5. **Corollaries.** CEE one-wayness *is* AIIP inversion; AOW temporal binding breaks
   under inversion, and AOW fails the VDF definition (no parallel-depth lower bound;
   verification merely recomputes the function) independently of AIIP.
6. **Positive criterion.** An iterated map over a finite field can be one-way only
   if a *single* step is hard to invert; iteration depth and composite degree
   contribute nothing.

A full write-up accompanies this code and is available separately.

## Demo (`demo/`)

Pure-Python illustrations (standard library only, Python 3.8+); smoke tests, not
benchmarks.

```bash
cd demo
python aiip_inversion.py      # structural lemma + backward inversion of a genuine output
python aiip_branching.py      # critical-branching tree statistics
python aiip_eval.py           # depth scaling + per-step cost (Tables/Figure in the paper)
```

Representative output (`aiip_eval.py`, 80-bit prime, 1000 trials/depth): median
backward-tree size grows **linearly** in `n` (slope ≈ 3.6) while `2ⁿ` explodes;
one modular square root over the Curve25519 prime `2²⁵⁵−19` takes ≈ 0.2 ms.

## Files

```
demo/    ff.py, aiip_inversion.py, aiip_branching.py, aiip_eval.py, README.md
```

## Disclaimer

This analyses publicly available ePrint preprints on their mathematical merits, as
ordinary scientific scrutiny; no claim is made about how they were produced. The
code inverts only toy/medium field instances of the analysed map and attacks no
deployed system.
