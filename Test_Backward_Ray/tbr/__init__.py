"""tbr - Test Backward Ray: a standalone Cherenkov ray-tracing test bench.

No part of this package links against CORSIKA 8.  Every quantity that is meant
to match the C++ is a transcription of it, with the source anchor recorded in
the docstring of the module that implements it.

Modules
-------
atmosphere : atmprof file -> n(h) chain, refractive-index table, extinction (tau)
model      : the two atmosphere models, primary (corrected spline, analytic
             dN/dh) and production (the C++ as built) - see Result.md M2b
geometry   : Earth-centred frame, telescope basis, azimuth bookkeeping
exact_tracer      (M2)
backward_table    (M4)
compare           (M4)
"""

from . import atmosphere, geometry  # noqa: F401

__all__ = ["atmosphere", "geometry", "model"]
