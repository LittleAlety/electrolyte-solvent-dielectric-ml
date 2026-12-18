"""Shared numerical comparison policies for reproducible verifiers."""

from __future__ import annotations

import math

MODEL_TOLERANCES: dict[str, tuple[float, float]] = {
    "gpr": (1e-5, 1e-5),
    "morgan_gpr": (1e-5, 1e-8),
    "descriptor_gpr": (1e-5, 1e-5),
    # Exact-tree split ties can move by more than machine epsilon across
    # operating systems even with the same xgboost version and seed.
    "xgboost": (1e-3, 1e-3),
    "strict": (0.0, 1e-12),
}


def numerical_values_close(
    actual: float,
    expected: float,
    *,
    model_family: str,
) -> bool:
    """Compare values using an explicit model-aware platform tolerance."""

    try:
        rtol, atol = MODEL_TOLERANCES[model_family]
    except KeyError as error:
        raise ValueError(f"unknown numerical model family: {model_family}") from error
    return math.isclose(
        float(actual),
        float(expected),
        rel_tol=rtol,
        abs_tol=atol,
    )


def parse_float(value: object) -> float | None:
    """Return a float, or None when the value cannot be parsed."""
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def parse_finite_float(value: object) -> float | None:
    """Return a finite float, treating NaN and infinities as missing."""
    number = parse_float(value)
    return number if number is not None and math.isfinite(number) else None
