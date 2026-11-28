"""MAGSHIELD simulation engine.

Scientific core of the MAGSHIELD platform: relativistic charged-particle
dynamics in static electromagnetic fields, magnetic field models, numerical
integration and shielding metrics. Pure computation; no plotting here.

Submodules are imported explicitly (``from simulation import physics``) to keep
import order simple and avoid circular dependencies.
"""

__version__ = "0.9.0"
