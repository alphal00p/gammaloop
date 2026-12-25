"""High-energy-physics tools for Symbolica: models, Feynman diagrams, amplitudes and kinematics.

The package re-exports the main entry points; every other class lives in a domain
submodule: ``model``, ``ufo``, ``diagram``, ``amplitude``, ``kinematics``,
``observables``, ``energy``, ``integrals`` and ``tensor``.

Typical pipeline: ``Model -> Process -> FeynmanDiagramSet -> FeynmanDiagram / Amplitude``.
Each ``Process`` method is named after what it returns: ``generate_diagrams()`` gives
Feynman diagrams with numerators, ``amplitude()`` their sum and ``cross_section()``
forward-scattering graphs. ``amplitude_request()`` and ``cross_section_request()`` give
reusable requests to refine, count or generate in stages.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> model = hep.Model.qcd(quarks=["d"], massless=["d"])
>>> process = model.process(["d", "d~"], ["g", "g"])
>>> diagrams = process.generate_diagrams(loops=0, name_prefix="D")
>>> amplitude = process.amplitude(loops=0)
>>> loop = process.amplitude_request(loops=1).one_pi().snails()
"""

import sys as _sys
from types import ModuleType as _ModuleType

# The star import binds the domain submodules (``diagram`` and friends) and the headline
# entry points listed in the native module's ``__all__``.
from symbolica.community.feynkit_native import *
from symbolica.community.feynkit_native import initialize_module

# Publish the submodules under their qualified names, so that
# ``from symbolica.community.hepkit.diagram import TopologyRules`` resolves them. Only the
# installed package does this; a standalone registration never creates ``symbolica.*`` aliases.
for _submodule in [
    value for value in globals().values() if isinstance(value, _ModuleType)
]:
    if _submodule.__name__.startswith(__name__ + "."):
        _sys.modules[_submodule.__name__] = _submodule

initialize_module()
del initialize_module, _submodule, _sys, _ModuleType
