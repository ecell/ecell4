from functools import wraps
import logging
from collections.abc import Callable
from typing import ParamSpec, TypeVar

_P = ParamSpec("_P")
_T = TypeVar("_T")


def log_call(func: Callable[_P, _T]) -> Callable[_P, _T]:
    bits = []
    for attr in ['__module__', '__name__']:
        if hasattr(func, attr):
            bits.append(getattr(func, attr))
    func_id = '.'.join(bits)
    @wraps(func)
    def wrapped(*args: _P.args, **kwargs: _P.kwargs) -> _T:
        logging.debug("%s, args=%s, kwargs=%s" % (func_id, args, kwargs))
        ret = func(*args, **kwargs)
        logging.debug("%s, retval=%s" % (func_id, repr(ret)))
        return ret
    return wrapped
