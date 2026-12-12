"""Combine tolerance, retrace and multi-angle high-precision error estimates."""
import math


def multi_angle_floor(tolerance_pair, tracer_retrace, mpmath_errors):
    values=[float(tolerance_pair),float(tracer_retrace),*[float(x) for x in mpmath_errors]]
    if len(values)<7:
        raise ValueError('at least five mpmath angles are required')
    if any(not math.isfinite(x) or x<0 for x in values):
        raise ValueError('floor components must be finite and nonnegative')
    floor=max(values)
    if floor==0:
        raise ValueError('zero differences do not establish a zero floor')
    return floor
