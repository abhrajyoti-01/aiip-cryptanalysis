# aiip-cryptanalysis

Cryptanalysis of the **Affine Iterated Inversion Problem (AIIP)** and the CASH
framework primitives **CEE** and **AOW** of Minka Mi Nguidjoi.

> **TL;DR.** AIIP proposes that inverting an iterated low-degree polynomial map
> `f^(n)(x) = y` over a finite field (canonically `f(x) = x² + α`) is post-quantum
> hard. The evidence offered does not support it: the two hardness reductions point
> the *wrong direction* (they upper-bound AIIP's difficulty), and the map's inverse
> is computed one step at a time by modular square roots — giving efficient inversion
> at logarithmic depth unconditionally, and (under the proposal's own random-mapping
> heuristic) at larger depths. CEE and AOW inherit the weakness, and AOW separately
> fails the efficient-verification requirement of a verifiable delay function.

## Target papers

| Primitive | ePrint | Claim |
|---|---|---|
| AIIP (hardness assumption) | [2025/1590](https://eprint.iacr.org/2025/1590) | inverting `f^(n)(x)=y` is post-quantum hard |
| CEE (confidentiality) | [2025/1615](https://eprint.iacr.org/2025/1615) | one-way function from iterated poly maps |
| AOW (temporal verification / VDF) | [2025/1662](https://eprint.iacr.org/2025/1662) | inversion hardness + "temporal binding" |

## Results (layered by the confidence they warrant)

1. **Unconditional (logic only).** AIIP's reductions establish *upper* bounds on its
   difficulty: the hyperelliptic-curve connection embeds AIIP into HCDLP (with
   exponential overhead, and by the proposal's own admission not a polynomial-time
   reduction); the MQ reduction `AIIP ≤ₘ MQ` is automatic since MQ is NP-complete and
   AIIP ∈ NP. So **no lower-bound hardness evidence is supplied**, and "at least as
   hard as MQ" reverses the reduction.
2. **Unconditional, for logarithmic depth.** For a genuine output the per-step
   discriminant `y − α` is always a perfect square, so a preimage is recovered by a
   backward square-root walk in **randomized** polynomial time when `n = O(log λ)`
   (deterministic for special prime families such as `p ≡ 5 mod 8`, incl. the
   Curve25519 prime).
3. **Heuristic, larger depths.** Under the random-mapping heuristic the proposal
   *itself* invokes, the backward search has expected cost `Õ(n²·poly(log q))`. The
   challenge `y = f^(n)(x*)` is size-biased, modelled by a **planted spine** with
   critical side-branches truncated at depth `n`, giving an `O(n²)` expected-node
   bound; experiments show approximately **linear median** cost. Heavy-tailed —
   labeled heuristic. This bound is polynomial in the iteration count `n` and the
   field size `log q`; for derived primitives that permit a *superpolynomial* delay
   parameter it is **not automatically a PPT-in-λ break** — the consequence depends
   on the exact runtime model.
4. **The induced MQ system is block-triangular, not semi-regular**, so it is solved
   by back-substitution — contradicting the proposal's own "looks random" claim.
5. **Corollaries.** Inverting CEE *is* the AIIP problem. For AOW: inversion hardness
   fails (unconditional at log depth; heuristic beyond); the stated temporal-forgery
   game is trivially winnable as written; AOW fails the efficient-verification
   requirement of a VDF (verification recomputes `f^(n)`); and its sequentiality is
   **unsupported, not disproved**.
6. **Positive design criterion.** Efficient one-step inversion precludes one-wayness
   of the iterate at logarithmic depth (unconditional), and — for the quadratic case
   under the heuristic — beyond. Iteration depth and composite degree do not supply
   one-wayness; it must come from the single step being hard to invert.

A full write-up accompanies this code and is available separately.

## Demo (`demo/`)

Pure-Python illustrations (standard library only, Python 3.8+); smoke tests, not
benchmarks. Experiments sample `α` as a quadratic non-residue (the conjecture's
regime).

```bash
cd demo
python aiip_inversion.py      # structural lemma + backward inversion of a genuine output
python aiip_branching.py      # critical-branching / planted-spine tree statistics
python aiip_eval.py           # depth scaling (non-residue + fixed α) + per-step cost
```

Representative output (`aiip_eval.py`, 80-bit prime, non-residue `α`, 1000
trials/depth): the **median** backward-tree size grows about **linearly** in `n`
(slope ≈ 3.7) — far below the `2ⁿ` worst case and consistent with the `O(n²)`
expected-node bound; one modular square root over the Curve25519 prime `2²⁵⁵−19`
takes ≈ 0.2 ms.

## Files

```
demo/    ff.py, aiip_inversion.py, aiip_branching.py, aiip_eval.py, README.md
LICENSE  MIT
```

## Disclaimer

This analyses publicly available ePrint preprints on their mathematical merits, as
ordinary scientific scrutiny; no claim is made about how they were produced. The
code inverts only toy/medium field instances of the analysed map and attacks no
deployed system.
