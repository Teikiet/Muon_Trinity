"""Combine independent numerical uncertainty estimates for the order gate."""
import math


def reference_floor(tolerance_difference, tracer_difference, mpmath_error):
    values=(float(tolerance_difference),float(tracer_difference),float(mpmath_error))
    if any(not math.isfinite(x) or x<0 for x in values):
        raise ValueError('floor inputs must be finite and nonnegative')
    result=max(values)
    if result==0:
        raise ValueError('zero tolerance differences cannot establish a zero floor')
    return result
