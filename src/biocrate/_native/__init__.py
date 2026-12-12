"""Optional compiled kernels."""

try:
    from . import _C
except ImportError:
    _C = None

HAS_C = _C is not None
