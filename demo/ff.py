"""
Finite-field helpers for the AIIP cryptanalysis demo.

Pure-stdlib F_p arithmetic: Legendre symbol, modular square root
(Tonelli-Shanks, plus the p = 5 mod 8 fast path used by Curve25519's
prime), and the quadratic map f(x) = x^2 + alpha.

These routines are deliberately simple and self-contained so the demo
is auditable; they are not constant-time and are not meant for
production use.
"""

from __future__ import annotations

# The Curve25519 prime, used only to time a single square-root step.
P25519 = 2**255 - 19


def legendre(a: int, p: int) -> int:
    """Return 1 if a is a non-zero QR mod p, p-1 if a non-residue, 0 if a == 0."""
    a %= p
    if a == 0:
        return 0
    return pow(a, (p - 1) // 2, p)


def is_qr(a: int, p: int) -> bool:
    """True iff a is a quadratic residue mod p (including 0)."""
    return legendre(a, p) != p - 1


def sqrt_mod(a: int, p: int):
    """
    A square root of a mod p (odd prime), or None if a is a non-residue.

    Uses the closed forms for p = 3 mod 4 and p = 5 mod 8 (the Curve25519
    case), and general Tonelli-Shanks otherwise. Returns the smaller of the
    two roots for determinism; the other root is p - r.
    """
    a %= p
    if a == 0:
        return 0
    if legendre(a, p) == p - 1:
        return None

    if p % 4 == 3:
        r = pow(a, (p + 1) // 4, p)
        return min(r, p - r)

    if p % 8 == 5:
        # Atkin's algorithm.
        a2 = (a * 2) % p
        v = pow(a2, (p - 5) // 8, p)
        i = (a2 * v % p) * v % p          # i^2 = -1 (a 2*a*v^2)
        r = (a * v % p) * ((i - 1) % p) % p
        return min(r, p - r)

    # General Tonelli-Shanks.
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        t2, i = t, 0
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b % p * b % p, r * b % p
    return min(r, p - r)


def f(x: int, alpha: int, p: int) -> int:
    """The AIIP / AOW / CEE quadratic map f(x) = x^2 + alpha over F_p."""
    return (x * x + alpha) % p


def f_iter(x: int, alpha: int, p: int, n: int) -> int:
    """n-fold composition f^(n)(x)."""
    for _ in range(n):
        x = f(x, alpha, p)
    return x


def preimages(w: int, alpha: int, p: int):
    """
    The set f^{-1}(w) = { x : x^2 + alpha = w }.

    Solve x^2 = w - alpha. By the structural lemma, for any GENUINE output
    w = f(x') the value w - alpha = (x')^2 is a perfect square, so a root
    always exists; for an arbitrary w it exists iff (w - alpha) is a QR.
    Returns 0, 1, or 2 preimages.
    """
    d = (w - alpha) % p
    r = sqrt_mod(d, p)
    if r is None:
        return []
    if r == 0:
        return [0]
    return sorted({r, (p - r) % p})
