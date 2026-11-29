# sturm_sequence_utils

Counts and isolates real roots of a polynomial with rational coefficients using Sturm's theorem.

```python
from fractions import Fraction
from sturm_sequence_utils import Polynomial, count_real_roots, isolate_real_roots

# x^2 - 1, coefficients listed constant-first.
p = Polynomial([-1, 0, 1])

count_real_roots(p)          # 2
isolate_real_roots(p)        # [(-2, -1], (1, 2]] as (Fraction, Fraction) pairs
p.eval(Fraction(1))          # Fraction(0)
```

## Why this exists

The usual way to find real roots is to evaluate a polynomial numerically and watch for sign changes. That works until two roots sit closer together than the step size, or a double root touches zero without crossing it. Sturm's theorem avoids the guesswork: it counts distinct real roots exactly by walking a Euclidean-algorithm sequence and counting sign changes. The trade-off is speed. Coefficients are kept as `fractions.Fraction`, so every division is exact and no tolerance has to be chosen; the cost is that arithmetic on large polynomials is slower than floating point. For the root counts and isolating intervals this library produces, exactness is worth more than throughput.

## API

The package exports four names.

- `Polynomial(coeffs)` — a polynomial with rational coefficients, listed constant-first. `coeffs` may be `int` or `Fraction` values. Trailing zeros are stripped, so `Polynomial([1, 2, 0])` equals `Polynomial([1, 2])`. The zero polynomial is `Polynomial([])` and has degree `-1`.
- `sturm_sequence(poly)` — returns the list `[p, p', -rem(p, p'), ...]` built by the Euclidean algorithm, with each non-zero remainder negated. Returns an empty list for the zero polynomial.
- `count_real_roots(poly)` — returns the number of distinct real roots. A repeated root is counted once. Raises `ValueError` for the zero polynomial, which has infinitely many roots.
- `isolate_real_roots(poly)` — returns a sorted list of disjoint half-open intervals `(a, b]`, each containing exactly one real root. The zero polynomial raises `ValueError`; a non-zero constant polynomial returns an empty list.

## The awkward edge

Sturm's theorem counts distinct roots, not roots-with-multiplicity. `(x - 1)^2` has one distinct real root, and `count_real_roots` returns `1`, not `2`. If you need multiplicities, compute the square-free part of the polynomial first. The intervals returned by `isolate_real_roots` are half-open `(a, b]`, so a root that lands exactly on a subdivision point belongs to the interval on its right, never to both. The bisection uses a power-of-two initial bound so that repeated halving stays exact in rational arithmetic.
