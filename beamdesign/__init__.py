"""beamdesign: power-beaming reflector antenna design -> HFSS inputs.

    from beamdesign import Spec, design, write
    d = design(Spec(power_w=200, freq_hz=5.79e9, distances_m=[5, 15, 25], antenna="offset"))
    write(d, "out/")

Antennas: cassegrain, cassegrain_vertex, cassegrain_shaped, ring_focus, offset, offset_gregorian, offset_cassegrain,
offset_fanbeam, gregorian (regular, on-axis).
Method: T. A. Milligan, Modern Antenna Design, 2nd ed. (horns Sec. 7-2 and 7-9,
reflectors Sec. 8-1..8-20, ground reflection Sec. 1-18), GO ray tracing and Fresnel near-field integration.
"""
import os as _os

# The near-field and aperture matrix products are small complex matmuls; multi-threaded BLAS makes them ~100x slower
# (and oversubscribes the worker pools). Must be set before numpy is imported; an explicit user setting wins.
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    _os.environ.setdefault(_k, "1")

from .spec import Spec, ANTENNAS
from .designer import design, evaluate_existing, finalise
from .writer import write, build_sheet

__version__ = "0.2.0"
__all__ = ["Spec", "ANTENNAS", "design", "evaluate_existing", "finalise", "write", "build_sheet"]
