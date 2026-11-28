# Brief for design-exploration agents

You are exploring coil topologies for MAGSHIELD, a validated test-particle simulator of active
magnetic shielding. Read this file fully before running anything.

## Setup
- Repository: the directory containing this `docs/` folder. Python: `.venv/bin/python` (run from the repo root).
- Do **not** modify anything under `simulation/`, `visualization/`, `tests/`, `main.py`, `optimize.py`.
  Put your scripts and outputs in `results/agents/<your-name>/` (create it).
- Physics background: `docs/physics.md` sections 7.1–7.3 (Liouville transmission, dose proxy, stored energy),
  `docs/limitations.md`. Key facts established so far:
  * A static field cannot thin the flux from allowed directions; it can only forbid directions (Störmer cones).
  * A 2 m loop / Helmholtz / 8-coil toroid around a 1 m sphere at 100 MJ reduces the dose proxy by 4–17 %,
    but with a transparent conductor the reduction is < 1 %: almost all of it is coil interception.
  * Loops whose radius is comparable to the protected sphere leak at low rigidity (near-field, non-adiabatic
    scattering around the conductor); an ideal point dipole of the same moment confines far better.
  * GCR dose is dominated by rigidities 1–10 T m (0.3–3 GV). Anything that only acts below 0.5 T m is irrelevant.
  * Experiment 12 (docs/physics.md 7.7): the ring-of-8-coils family leaves 45 % of the sky open and needs 10–200×
    the stored energy of an enclosing toroidal field (`SphericalToroidField`, meridional coils, polar openings) for
    the same equivalent cutoff. Designs that enclose the habitat with field (many meridional coils, Halbach-like
    arrays) are the ones worth exploring; `simulation/crossover.py` gives the energy-per-metre and crossover-radius
    bookkeeping once a universal curve exists.
  * Experiment 13 (docs/physics.md 7.8): no static field in a shell of thickness L around the habitat can store less
    than 2π(BL)² r_in r_out/(μ₀L) for a bending power BL on every ray, and the dose-equivalent cutoff of a spherical
    shell is only 0.5–0.7 of its bending power. The Ampère toroid is within ~2× of the attainable optimum; new
    topologies cannot buy an order of magnitude, only MJ/t can. Check any proposal against `bounds.radial_energy_floor_j`.
  * Experiment 14: trapped protons are not a small-scale niche either. Behind a 1 g/cm² hull the dose is carried by
    40–60 MeV protons (~1 T m), the toroid needs ~2 T m, aluminium needs 0.7–5 g/cm²; crossover 8–275 m depending
    on MJ/t. Do not propose satellite magnets for the belts without new physics in `simulation/belts.py`.

## The one function you must use to score designs
```python
from simulation.evaluate_design import evaluate_design
from simulation.magnetic_field import CircularCurrentLoop, SuperposedField, helmholtz_pair, solenoid, toroidal_ring, capped_toroid
field = SuperposedField([CircularCurrentLoop(radius, current, center, normal, n_segments=120, wire_radius=0.1), ...])
res = evaluate_design(field, label="family/variant", energy_mj=100.0)   # ~30-90 s per design
```
- Currents are rescaled to the fixed stored energy; only the *shape* and current *ratios* of your design matter.
- `res["feasible"]` requires: every conductor ≥ 0.05 m from the 1 m sphere, conductors not overlapping,
  peak conductor field ≤ 20 T. Conductor (coil-pack) radius is 0.1 m; keep `wire_radius=0.1`.
- Figures of merit (dose proxy, lower transmission = better):
  * `res["magnetic_only_reduction"]` — transparent conductor: the pure deflection effect. **This is the objective.**
  * `res["absorbing_reduction"]` — includes coil interception. Experiment 11 showed interception is NOT free
    shielding: a stopped GeV proton sends ~0.4 neutrons back into the habitat, worth about half the dose it would
    have delivered, and above ~6 T m more than that (`docs/physics.md` 7.6). Never optimise for this number.
  * `res["spe_bfo_magnetic_only_reduction"]` — October 1989 solar event, dose at blood-forming-organ depth
    (5 g/cm² of tissue), deflection only. Use this for SPE-shelter ideas; `spe_magnetic_only_reduction`
    (August 1972, skin) flatters any coil below ~1.3 T m because tissue already stops those protons
    (docs/physics.md 7.5). Check `res["habitat_field_max_t"]` ≤ 2 T for a crewed volume.
  * `res["absorb"]["transmission"]` / `res["transparent"]["transmission"]` — curves vs. `res["rigidities_tm"]`.
  * GCR weighting can use `gcr.dose_weighted_transmission(R, T, model="bon2020", species="all")` (Z = 1-28,
    BON2020 shapes); the default 8-species model gives the same weighted transmission within 0.002.
- Statistical noise: 300 samples per rigidity → about ±0.03 on a transmission value, ±0.02 on the weighted figure.
  Differences smaller than that are noise. Keep `seed=0` so designs are compared with common random numbers.
- Budget: at most ~25 evaluations (≈ 30 min of compute). Think before you run. You may use `n_samples=150`
  for coarse screening and 300 for the final candidates. Use `use_grid=False` only for ≤ 3 loops.

## Deliverables (write both files, then report their paths)
1. `results/agents/<your-name>/designs.json`: a list of every `evaluate_design` result you obtained
   (append the parameters you used under a `"params"` key).
2. `results/agents/<your-name>/report.md`: your family, the hypothesis behind it, what you tried, a table
   (variant | feasible | peak T | magnetic-only reduction | absorbing reduction), the best design with its
   loop list (radius, centre, normal, current ratio), what you learned, and a self-critique (what could be an
   artefact of the sampling, the grid, or the 20 T / 100 MJ constraints). State plainly if nothing beat the
   reference (capped toroid: ring 2.5 m, coil 1.0 m, caps 1.5 m at ±2.0 m, equal currents:
   magnetic-only reduction = 0.002, absorbing = 0.131, peak 5.9 T, evaluated with exactly this function).
Do not claim improvements inside the noise band. Do not invent numbers: every number must come from a run.
