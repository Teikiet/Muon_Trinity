"""Floor-aware per-cell convergence classification for M4b-2d."""
import math


def classify_order(previous_error, current_error, floor):
    if floor < 0 or previous_error < 0 or current_error < 0:
        raise ValueError('errors and floor must be nonnegative')
    if previous_error <= 5*floor or current_error <= 5*floor:
        return 'at floor', None
    order = math.log2(previous_error/current_error)
    return ('pass' if order >= 3.0 else 'fail'), order
