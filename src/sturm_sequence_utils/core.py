"""Core implementation of Sturm sequences over the rationals.

All arithmetic is done with :class:`fractions.Fraction` so that no rounding
errors can corrupt the sign changes that Sturm's theorem relies on.  A
floating-point implementation would be faster but would need a tolerance,
and a tolerance would make the count of real roots depend on the chosen
epsilon.  Exact rational arithmetic removes that class of bug entirely.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Iterable, List, Sequence, Tuple


class Polynomial:
    """A univariate polynomial with rational coefficients.

    Coefficients are stored in a list ``coeffs`` where ``coeffs[i]`` is the
    coefficient of ``x**i``.  The zero polynomial is represented by an empty
    list.  The leading coefficient of a non-zero polynomial is never zero.
    """

    __slots__ = ("_coeffs",)

    def __init__(self, coeffs: Iterable[Fraction | int]) -> None:
        cleaned: List[Fraction] = []
        for c in coeffs:
            cleaned.append(Fraction(c))
        # Strip high-order zeros so that equality and degree are well-defined.
        while cleaned and cleaned[-1] == 0:
            cleaned.pop()
        self._coeffs = cleaned

    # ------------------------------------------------------------------
    # Basic accessors
    # ------------------------------------------------------------------
    @property
    def coeffs(self) -> Tuple[Fraction, ...]:
        """Return the coefficients as an immutable tuple (constant first)."""
        return tuple(self._coeffs)

    def degree(self) -> int:
        """Degree of the polynomial; the zero polynomial has degree -1."""
        return len(self._coeffs) - 1

    def is_zero(self) -> bool:
        return not self._coeffs

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Polynomial):
            return NotImplemented
        return self._coeffs == other._coeffs

    def __hash__(self) -> int:
        return hash(tuple(self._coeffs))

    def __repr__(self) -> str:
        return f"Polynomial({self._coeffs!r})"

    # ------------------------------------------------------------------
    # Arithmetic needed by the Euclidean algorithm
    # ------------------------------------------------------------------
    def __neg__(self) -> "Polynomial":
        return Polynomial([-c for c in self._coeffs])

    def __add__(self, other: "Polynomial") -> "Polynomial":
        if not isinstance(other, Polynomial):
            return NotImplemented
        n = max(len(self._coeffs), len(other._coeffs))
        result = [Fraction(0)] * n
        for i, c in enumerate(self._coeffs):
            result[i] += c
        for i, c in enumerate(other._coeffs):
            result[i] += c
        return Polynomial(result)

    def __sub__(self, other: "Polynomial") -> "Polynomial":
        if not isinstance(other, Polynomial):
            return NotImplemented
        return self + (-other)

    def __mul__(self, other: "Polynomial") -> "Polynomial":
        if not isinstance(other, Polynomial):
            return NotImplemented
        if self.is_zero() or other.is_zero():
            return Polynomial([])
        result = [Fraction(0)] * (len(self._coeffs) + len(other._coeffs) - 1)
        for i, a in enumerate(self._coeffs):
            if a == 0:
                continue
            for j, b in enumerate(other._coeffs):
                result[i + j] += a * b
        return Polynomial(result)

    def divmod(self, other: "Polynomial") -> Tuple["Polynomial", "Polynomial"]:
        """Polynomial long division: returns ``(quotient, remainder)``."""
        if other.is_zero():
            raise ZeroDivisionError("polynomial division by zero")
        if self.degree() < other.degree():
            return Polynomial([]), self
        remainder = list(self._coeffs)
        q_len = len(remainder) - len(other._coeffs) + 1
        quotient = [Fraction(0)] * q_len
        lead = other._coeffs[-1]
        while len(remainder) >= len(other._coeffs):
            shift = len(remainder) - len(other._coeffs)
            factor = remainder[-1] / lead
            quotient[shift] = factor
            for i, c in enumerate(other._coeffs):
                remainder[shift + i] -= factor * c
            # The leading term should now be exactly zero; strip it.
            while remainder and remainder[-1] == 0:
                remainder.pop()
        return Polynomial(quotient), Polynomial(remainder)

    def derivative(self) -> "Polynomial":
        if len(self._coeffs) <= 1:
            return Polynomial([])
        return Polynomial([c * i for i, c in enumerate(self._coeffs)][1:])

    def eval(self, x: Fraction | int) -> Fraction:
        """Evaluate the polynomial at *x* using Horner's method."""
        x = Fraction(x)
        acc = Fraction(0)
        for c in reversed(self._coeffs):
            acc = acc * x + c
        return acc

    def sign_at(self, x: Fraction | int) -> int:
        """Return -1, 0, or 1 according to the sign of ``self(x)``."""
        v = self.eval(x)
        return (v > 0) - (v < 0)


def _normalise(seq: Sequence[Polynomial]) -> List[Polynomial]:
    """Remove trailing zero polynomials from a Sturm sequence.

    The Euclidean algorithm can end with a zero remainder.  Sturm's theorem
    only counts sign changes over the non-zero elements, so we drop them once
    here rather than guarding every sign lookup.
    """
    out: List[Polynomial] = []
    for p in seq:
        if not p.is_zero():
            out.append(p)
    return out


def sturm_sequence(poly: Polynomial) -> List[Polynomial]:
    """Return the Sturm sequence of *poly*.

    The sequence is ``[p, p', -rem(p, p'), -rem(p', -rem(...)), ...]`` where
    ``rem`` is the polynomial remainder.  The sign of each non-zero remainder
    is flipped so that the sequence alternates in the way the theorem needs.
    """
    if poly.is_zero():
        return []
    seq: List[Polynomial] = [poly, poly.derivative()]
    # A constant polynomial has derivative zero; stop immediately.
    if seq[1].is_zero():
        return _normalise(seq)
    while True:
        _, r = seq[-2].divmod(seq[-1])
        if r.is_zero():
            break
        seq.append(-r)
    return _normalise(seq)


def _sign_changes(seq: Sequence[Polynomial], x: Fraction | int) -> int:
    """Count sign changes in the values of *seq* at *x*.

    Zero values are skipped, which is the standard convention for Sturm's
    theorem and is what makes the count at a root of one polynomial in the
    sequence still correct.
    """
    changes = 0
    last = 0
    for p in seq:
        s = p.sign_at(x)
        if s == 0:
            continue
        if last != 0 and s != last:
            changes += 1
        last = s
    return changes


def count_real_roots(poly: Polynomial) -> int:
    """Count distinct real roots of *poly*.

    Sturm's theorem gives the number of distinct real roots in ``(a, b]`` as
    ``V(a) - V(b)``.  Taking the limit ``a -> -inf`` and ``b -> +inf`` gives
    the total number of distinct real roots.  Repeated roots are counted once,
    which matches the theorem's definition of a root.
    """
    if poly.is_zero():
        raise ValueError("the zero polynomial has infinitely many roots")
    seq = sturm_sequence(poly)
    if not seq:
        return 0
    # At -infinity the sign of a polynomial is the sign of its leading term
    # times (-1)**degree; at +infinity it is just the leading term's sign.
    def sign_at_inf(p: Polynomial, positive: bool) -> int:
        if p.is_zero():
            return 0
        lead = p.coeffs[-1]
        if positive:
            return (lead > 0) - (lead < 0)
        return ((-lead) > 0) - ((-lead) < 0) if p.degree() % 2 else ((lead > 0) - (lead < 0))

    def changes_at_inf(positive: bool) -> int:
        changes = 0
        last = 0
        for p in seq:
            s = sign_at_inf(p, positive)
            if s == 0:
                continue
            if last != 0 and s != last:
                changes += 1
            last = s
        return changes

    return changes_at_inf(False) - changes_at_inf(True)


def isolate_real_roots(poly: Polynomial) -> List[Tuple[Fraction, Fraction]]:
    """Return disjoint intervals, each containing exactly one real root.

    The intervals are half-open ``(a, b]`` and are returned in increasing order
    of their left endpoint.  The algorithm is the standard bisection based on
    Sturm's theorem: start with a wide interval, count roots inside, and split
    until every subinterval contains at most one root.

    The initial interval is chosen from the Cauchy bound, which guarantees that
    all real roots lie inside ``[-B, B]``.  Bisection is exact because the
    arithmetic is rational.
    """
    if poly.is_zero():
        raise ValueError("the zero polynomial has infinitely many roots")
    if poly.degree() <= 0:
        return []
    seq = sturm_sequence(poly)
    if not seq:
        return []

    def roots_in(a: Fraction, b: Fraction) -> int:
        return _sign_changes(seq, a) - _sign_changes(seq, b)

    # Cauchy bound: all real roots satisfy |x| <= 1 + max|a_i/a_n|.
    lead = abs(poly.coeffs[-1])
    bound = Fraction(1)
    for c in poly.coeffs[:-1]:
        bound = max(bound, Fraction(1) + abs(c) / lead)
    # Use a power-of-two bound so that repeated halving stays exact forever.
    b = Fraction(1)
    while b < bound:
        b *= 2
    a = -b

    intervals: List[Tuple[Fraction, Fraction]] = []
    stack: List[Tuple[Fraction, Fraction]] = [(a, b)]
    while stack:
        lo, hi = stack.pop()
        n = roots_in(lo, hi)
        if n == 0:
            continue
        if n == 1:
            intervals.append((lo, hi))
            continue
        mid = (lo + hi) / 2
        stack.append((mid, hi))
        stack.append((lo, mid))
    intervals.sort(key=lambda pair: pair[0])
    return intervals
