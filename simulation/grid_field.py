r"""Precomputed field on a regular grid with trilinear interpolation.

Multi-coil assemblies cost O(total segments) per evaluation; for ensemble
runs the field is sampled once on a Cartesian grid and interpolated.

* Inside the grid: trilinear interpolation of each component (vectorised,
  pure NumPy).  Error is O(h^2 |d^2 B|): fine where B varies on scales >> h,
  poor within ~2 h of a conductor.  Because the conductor is an absorber,
  trajectories end there anyway; the small bias affects only particles
  grazing the coil pack.  The accuracy is checked in the tests and the
  transmission computed with the grid is compared with the exact field in
  the validation report.
* Outside the grid: the exact underlying field is used (far from the coils it
  is weak, so steps are large and evaluations few).
* Obstacle distance and dipole moment are delegated to the underlying field,
  so events stay exact.

Linearity: B scales with the currents, so a grid built at one current is
re-used for any current by scaling (`scaled`).
"""

from __future__ import annotations

import numpy as np

from simulation.magnetic_field import MagneticField, _as_points


class GridField(MagneticField):
    def __init__(self, field: MagneticField, half_extent: float, n: int = 81, chunk: int = 4096, scale: float = 1.0):
        self.base = field
        self.half_extent = float(half_extent)
        self.n = int(n)
        self.scale = float(scale)
        self.axis = np.linspace(-self.half_extent, self.half_extent, self.n)
        self.h = self.axis[1] - self.axis[0]
        X, Y, Z = np.meshgrid(self.axis, self.axis, self.axis, indexing="ij")
        pts = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])
        vals = np.empty_like(pts)
        for i in range(0, len(pts), chunk):
            vals[i:i + chunk] = field.B(pts[i:i + chunk])
        self.values = vals.reshape(self.n, self.n, self.n, 3)

    @classmethod
    def _from_values(cls, other: "GridField", scale: float) -> "GridField":
        obj = cls.__new__(cls)
        obj.base, obj.half_extent, obj.n, obj.axis, obj.h = other.base, other.half_extent, other.n, other.axis, other.h
        obj.values, obj.scale = other.values, scale
        return obj

    def scaled(self, factor: float) -> "GridField":
        """Same grid, currents multiplied by `factor` (B is linear in the currents)."""
        return GridField._from_values(self, self.scale * factor)

    def B(self, points) -> np.ndarray:  # noqa: N802
        pts, single = _as_points(points)
        out = np.empty_like(pts)
        inside = np.all(np.abs(pts) < self.half_extent - 1e-12, axis=1)
        if inside.any():
            p = pts[inside]
            f = (p + self.half_extent) / self.h
            i0 = np.floor(f).astype(int)
            i0 = np.clip(i0, 0, self.n - 2)
            t = f - i0
            acc = np.zeros((len(p), 3))
            for dx in (0, 1):
                wx = t[:, 0] if dx else 1 - t[:, 0]
                for dy in (0, 1):
                    wy = t[:, 1] if dy else 1 - t[:, 1]
                    for dz in (0, 1):
                        wz = t[:, 2] if dz else 1 - t[:, 2]
                        acc += (wx * wy * wz)[:, None] * self.values[i0[:, 0] + dx, i0[:, 1] + dy, i0[:, 2] + dz]
            out[inside] = acc
        if (~inside).any():
            out[~inside] = self.base.B(pts[~inside])
        out *= self.scale
        return out[0] if single else out

    def obstacle_distance(self, points) -> np.ndarray:
        return self.base.obstacle_distance(points)

    @property
    def fields(self):
        """Expose the underlying loops (scaled) so inductance/dipole helpers work."""
        from simulation.magnetic_field import CircularCurrentLoop
        from simulation.inductance import loops_of

        return [CircularCurrentLoop(l.radius, l.current * self.scale, l.center, l.normal, l.n_segments, l.wire_radius)
                for l in loops_of(self.base)]

    def __repr__(self) -> str:
        return f"GridField({self.base!r}, +-{self.half_extent} m, {self.n}^3, scale={self.scale})"
