"""Utilities for counting and isolating real roots of rational polynomials.

This package implements Sturm's theorem over the rationals.  The public
surface is deliberately small: :class:`Polynomial`, :func:`sturm_sequence`,
:func:`count_real_roots`, and :func:`isolate_real_roots`.
"""

from .core import (
    Polynomial,
    sturm_sequence,
    count_real_roots,
    isolate_real_roots,
)

__all__ = [
    "Polynomial",
    "sturm_sequence",
    "count_real_roots",
    "isolate_real_roots",
]
