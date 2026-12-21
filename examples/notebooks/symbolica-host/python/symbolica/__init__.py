import sys as _sys

from symbolica.core import *

from . import data

data.configure()

if "marimo" in _sys.modules:
    from . import _marimo_mathml

    _marimo_mathml.install()
