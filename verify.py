#!/usr/bin/env python3
"""Exact verifier for a C_1b (Erdos #36, minimum overlap) upper-bound witness. Python 3.8+ standard library only.

Witness format (JSON): {"N": pieces, "D": denominator, "H": [N integers]}.
h is the step function on [0, 2] whose piece i (width 2/N) has height H[i]/D. Requirements checked here:
0 <= H[i] <= D for every i, and sum(H) = N*D/2 (so the integral of h is exactly 1).
g = 1 - h on [0, 2] and 0 elsewhere. The bound is

    C_1b <= max_s  integral h(x) g(x + s) dx.

C(s) is piecewise linear in s with breakpoints at multiples of 2/N, so the maximum is attained at s = 2j/N for an
integer j in -(N-1)..(N-1), where

    C(2j/N) = (2 / (N D^2)) * sum_i H[i] * (D - H[i+j])      (terms with i+j outside 0..N-1 are 0).

All sums are computed exactly in integers. Two independent methods compute every one of the 2N-1 sums:
  1. Kronecker substitution in base 10, multiplied with the decimal module (libmpdec number-theoretic transform),
     with Inexact/Rounded trapped so any loss of exactness raises an error;
  2. Kronecker substitution in base 2, multiplied with Python's built-in integers.
They must agree. A few shifts, including the maximising one, are also recomputed by the direct definition.

Usage: python3 verify.py witness_c1b_n54784_d128.json
"""

import decimal
import hashlib
import json
import sys
from fractions import Fraction

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def correlations_decimal(H, D):
    """c[t] = sum_i H[i] * (D - H[i + t - (N-1)]) for t = 0..2N-2, via a base-10 Kronecker product."""
    N = len(H)
    a = H[::-1]
    b = [D - x for x in H]
    w = len(str(N * D * D)) + 1  # every coefficient fits in w digits, so slots never carry into each other
    ctx = decimal.Context(prec=decimal.MAX_PREC, Emax=decimal.MAX_EMAX, Emin=decimal.MIN_EMIN,
                          traps=[decimal.Inexact, decimal.Rounded, decimal.InvalidOperation])
    pa = decimal.Decimal("".join("%0*d" % (w, x) for x in reversed(a)))
    pb = decimal.Decimal("".join("%0*d" % (w, x) for x in reversed(b)))
    digits = format(ctx.multiply(pa, pb), "f").rjust(w * (2 * N - 1), "0")
    if len(digits) != w * (2 * N - 1):
        raise ArithmeticError("decimal Kronecker product overflowed its slots")
    # most significant slot first in the string, so reverse to get t = 0..2N-2
    return [int(digits[i:i + w]) for i in range(0, len(digits), w)][::-1]


def correlations_binary(H, D):
    """The same sums via a base-2 Kronecker product with Python integers (independent arithmetic path)."""
    N = len(H)
    a = H[::-1]
    b = [D - x for x in H]
    w = (N * D * D).bit_length() + 1
    pa = 0
    for x in reversed(a):
        pa = (pa << w) | x
    pb = 0
    for x in reversed(b):
        pb = (pb << w) | x
    p = pa * pb
    mask = (1 << w) - 1
    out = []
    for _ in range(2 * N - 1):
        out.append(p & mask)
        p >>= w
    if p:
        raise ArithmeticError("binary Kronecker product overflowed its slots")
    return out


def direct(H, D, j):
    N = len(H)
    return sum(H[i] * (D - H[i + j]) for i in range(max(0, -j), min(N, N - j)))


def main(path):
    raw = open(path, "rb").read()
    w = json.loads(raw)
    N, D, H = int(w["N"]), int(w["D"]), [int(x) for x in w["H"]]
    print("file        :", path)
    print("sha256      :", hashlib.sha256(raw).hexdigest())
    print("N, D        : %d, %d (2^%s)" % (N, D, (D.bit_length() - 1) if D & (D - 1) == 0 else "?"))
    if len(H) != N:
        sys.exit("FAIL: len(H) != N")
    if any(x < 0 or x > D for x in H):
        sys.exit("FAIL: some height is outside [0, 1]")
    if 2 * sum(H) != N * D:
        sys.exit("FAIL: integral of h is not exactly 1 (need sum(H) = N*D/2)")
    print("constraints : 0 <= H[i] <= D for all i; sum(H) = N*D/2 exactly")

    c1 = correlations_decimal(H, D)
    c2 = correlations_binary(H, D)
    if c1 != c2:
        sys.exit("FAIL: the two exact methods disagree")
    best = max(c1)
    arg = [t - (N - 1) for t, v in enumerate(c1) if v == best]
    for j in arg[:3] + [0, 1, -1, N // 3]:
        if direct(H, D, j) != c1[j + N - 1]:
            sys.exit("FAIL: direct recomputation disagrees at j = %d" % j)
    print("methods     : decimal-NTT and binary Kronecker agree on all %d shifts; direct spot checks agree" % (2 * N - 1))

    bound = Fraction(2 * best, N * D * D)
    q, r = divmod(bound.numerator * 10**20, bound.denominator)
    ceil20 = q + (1 if r else 0)
    print("maximising j: %s   (shift s = 2j/N)" % ", ".join(str(j) for j in arg))
    print("max sum     : %d" % best)
    print("bound       : %d/%d" % (bound.numerator, bound.denominator))
    print("bound (20dp, rounded up): 0.%020d" % ceil20)
    print("bound (60dp, truncated) : %s" % decimal.Context(prec=62).divide(
        decimal.Decimal(bound.numerator), decimal.Decimal(bound.denominator)))
    print("OK")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "witness_c1b_n54784_d128.json")
