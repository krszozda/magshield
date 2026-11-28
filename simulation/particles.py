"""Particle definitions.

A `Particle` is an immutable-ish record of a particle's identity (mass,
charge, id) and its *initial* state (position, momentum).  The simulation
engine never mutates it; trajectories are returned as separate objects.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import count

import numpy as np

from simulation import constants as const
from simulation import physics

_ID_COUNTER = count()


def _vec3(x, name: str) -> np.ndarray:
    arr = np.asarray(x, dtype=float).reshape(-1)
    if arr.shape != (3,):
        raise ValueError(f"{name} must have exactly 3 components, got shape {arr.shape}")
    return arr


@dataclass(frozen=True)
class Particle:
    """A charged particle with its initial state (SI units).

    Attributes
    ----------
    mass : float
        Rest mass [kg].
    charge : float
        Electric charge [C] (sign matters).
    position : ndarray(3,)
        Initial position [m].
    momentum : ndarray(3,)
        Initial relativistic momentum p = gamma m v [kg m/s].
    particle_id : str
        Identifier used in results and plots.
    species : str
        Human-readable species name ("proton", ...).
    """

    mass: float
    charge: float
    position: np.ndarray
    momentum: np.ndarray
    particle_id: str = field(default_factory=lambda: f"p{next(_ID_COUNTER):04d}")
    species: str = "generic"

    def __post_init__(self) -> None:
        if self.mass <= 0:
            raise ValueError("mass must be positive")
        object.__setattr__(self, "position", _vec3(self.position, "position"))
        object.__setattr__(self, "momentum", _vec3(self.momentum, "momentum"))
        self.position.setflags(write=False)
        self.momentum.setflags(write=False)

    # ----- derived quantities ---------------------------------------------
    @property
    def momentum_magnitude(self) -> float:
        return float(np.linalg.norm(self.momentum))

    @property
    def gamma(self) -> float:
        return float(physics.gamma_from_momentum(self.momentum, self.mass))

    @property
    def velocity(self) -> np.ndarray:
        return physics.velocity_from_momentum(self.momentum, self.mass)

    @property
    def speed(self) -> float:
        return float(np.linalg.norm(self.velocity))

    @property
    def beta(self) -> float:
        return self.speed / const.SPEED_OF_LIGHT

    @property
    def kinetic_energy(self) -> float:
        """Kinetic energy [J]."""
        return float(physics.kinetic_energy_from_momentum(self.momentum, self.mass))

    @property
    def kinetic_energy_mev(self) -> float:
        return self.kinetic_energy * const.JOULE_TO_MEV

    @property
    def rigidity(self) -> float:
        """Magnetic rigidity p/|q| [T m]."""
        return float(physics.magnetic_rigidity(self.momentum_magnitude, self.charge))

    # ----- constructors ----------------------------------------------------
    @classmethod
    def from_kinetic_energy(
        cls,
        mass: float,
        charge: float,
        kinetic_energy: float,
        direction,
        position=(0.0, 0.0, 0.0),
        particle_id: str | None = None,
        species: str = "generic",
    ) -> "Particle":
        """Build a particle from kinetic energy [J] and a direction vector."""
        d = _vec3(direction, "direction")
        norm = np.linalg.norm(d)
        if norm == 0:
            raise ValueError("direction must be non-zero")
        p_mag = physics.momentum_magnitude_from_kinetic_energy(kinetic_energy, mass)
        kwargs = {} if particle_id is None else {"particle_id": particle_id}
        return cls(mass=mass, charge=charge, position=np.asarray(position, float),
                   momentum=p_mag * d / norm, species=species, **kwargs)

    def with_state(self, position, momentum, particle_id: str | None = None) -> "Particle":
        """Copy with a different initial state (same species)."""
        return Particle(mass=self.mass, charge=self.charge, position=position, momentum=momentum,
                        particle_id=particle_id or self.particle_id, species=self.species)


def proton(kinetic_energy_mev: float, direction=(1.0, 0.0, 0.0), position=(0.0, 0.0, 0.0),
           particle_id: str | None = None) -> Particle:
    """Convenience factory: a proton with the given kinetic energy in MeV."""
    return Particle.from_kinetic_energy(
        mass=const.PROTON_MASS,
        charge=const.ELEMENTARY_CHARGE,
        kinetic_energy=kinetic_energy_mev * const.MEV_TO_JOULE,
        direction=direction,
        position=position,
        particle_id=particle_id,
        species="proton",
    )
