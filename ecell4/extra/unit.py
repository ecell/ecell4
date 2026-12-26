from logging import getLogger
_log = getLogger(__name__)

try:
    import pint
except ImportError:
    HAS_PINT = False
    STRICT = False
    # An empty tuple never matches an isinstance check.
    _Quantity = ()
    __all__ = []
    # _log.warn("No module named 'pint' required by '{}'".format(__name__))
else:
    HAS_PINT = True
    STRICT = True
    from ._unit import *
    from ._unit import _Unit
    __all__ = ['getUnitRegistry', 'get_application_registry', '_Quantity', '_Unit', 'wrap_quantity', 'check_model', 'DimensionalityMismatchError']

# def use_strict(strict=True):
#     global STRICT
#     STRICT = strict
