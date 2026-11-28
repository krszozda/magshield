# far_field_dipoles — dipole-like fields with the source far from the protected sphere

Scripts: `run_design.py` (one design -> `runs/<name>.json`), `batch.py` + `batch1.txt`, `batch2.txt`,
`batch3_final.txt` (the exact loop lists that were run). All 24 results are in `designs.json`
(each with a `params` key). Every design was scored with `evaluate_design(field, energy_mj=100.0, seed=0)`;
`use_grid=False` (exact Biot-Savart) for all runs since every design has <= 3 loops; `n_segments=120`,
`wire_radius=0.1`. Screening at `n_samples=150`, five finalists re-run at 300.

## Hypothesis

The brief's finding was that a point dipole of a given moment confines far better than a loop of radius
comparable to the 1 m sphere (near-field, non-adiabatic scattering around the conductor). At fixed
100 MJ the self-inductance of a loop grows only as R ln R, so the current drops slowly (~R^-0.5) and the
dipole moment m = pi R^2 I grows as ~R^1.5. A far source should therefore give (i) a larger moment and
(ii) a smoother, more dipole-like field at the sphere, with less conductor-scattering leak. The
Stormer forbidden zone at the equator (r < 0.414 C_st, C_st = sqrt(mu0 m / 4 pi R_rig)) would reach the
sphere radius at 1 T m once m >~ 6e7 A m^2, i.e. R >~ 2 m. Variants tested the trade-off (big loop =
big moment but weak, quasi-uniform near field) and the alternative of putting the sphere outside the
coil in a genuine dipole lobe.

## What was tried (24 evaluations)

(a) single coaxial loops R = 1.2, 1.5, 2.0, 3.0, 4.0, 6.0 m; (b) Helmholtz pairs R = 2, 3, 4 m and a
non-Helmholtz pair R = 1.5 m at z = +-2.0 m; (c) nested coplanar loops 1.3/1.8/2.5 m with currents
equal, proportional to 1/R^2 (equal moment per loop), proportional to R, and 1.2/1.8/2.6 m with a heavy
inner loop; (d) anti-Helmholtz R = 3 m as a control; (e) sphere outside the coil: axial offset (loop
R = 1.5 m at z = 2.5 m, loop R = 1.0 m at z = 1.6 m) and equatorial offset (R = 1.5 m at x = 2.7 m,
R = 1.0 m at x = 2.2 m, sphere gap exactly 0.10 m).

## Results

T_tr = transparent-conductor transmission at 1.0 T m and 2.15 T m (the start of the dose-dominant band).
Reference (capped toroid, same function): magnetic-only 0.002, absorbing 0.131, peak 5.9 T.

| variant | n | loops | feasible | peak T | gap m | magnetic-only reduction | absorbing reduction | T_tr(1 Tm) | T_tr(2.15 Tm) |
|---|---|---|---|---|---|---|---|---|---|
| loop_R1.2 | 150 | 1 | True | 16.5 | 0.10 | 0.007 | 0.110 | 0.93 | 0.98 |
| loop_R1.5 | 150 | 1 | True | 13.8 | 0.40 | 0.008 | 0.077 | 0.87 | 0.99 |
| loop_R2.0 | 150 | 1 | True | 11.1 | 0.90 | 0.008 | 0.062 | 0.91 | 0.99 |
| loop_R3.0 | 150 | 1 | True | 8.2 | 1.90 | 0.002 | 0.027 | 0.95 | 1.00 |
| loop_R4.0 | 150 | 1 | True | 6.8 | 2.90 | 0.002 | 0.018 | 0.98 | 0.99 |
| loop_R6.0 | 150 | 1 | True | 5.2 | 4.90 | 0.000 | 0.000 | 1.00 | 1.00 |
| helmholtz_R2.0 | 150 | 2 | True | 7.6 | 1.14 | 0.010 | 0.072 | 0.80 | 0.99 |
| helmholtz_R3.0 | 150 | 2 | True | 5.6 | 2.25 | 0.004 | 0.058 | 0.91 | 1.00 |
| helmholtz_R4.0 | 150 | 2 | True | 4.6 | 3.37 | 0.001 | 0.036 | 0.98 | 1.00 |
| antihelmholtz_R3.0 | 150 | 2 | True | 6.1 | 2.25 | 0.002 | 0.058 | 0.97 | 0.99 |
| pair_R1.5_z2.0 | 150 | 2 | True | 9.7 | 1.40 | 0.002 | 0.028 | 0.95 | 1.00 |
| nested_equal | 150 | 3 | True | 7.5 | 0.20 | 0.005 | 0.162 | 0.91 | 0.99 |
| nested_invR2 | 150 | 3 | True | 11.3 | 0.20 | 0.007 | 0.157 | 0.90 | 0.99 |
| nested_propR | 150 | 3 | True | 5.9 | 0.20 | 0.003 | 0.163 | 0.94 | 1.00 |
| nested_inner_heavy | 150 | 3 | True | 13.9 | 0.10 | 0.006 | 0.178 | 0.93 | 0.98 |
| offaxis_R1.5_z2.5 | 150 | 1 | True | 13.8 | 1.82 | 0.001 | 0.017 | 0.97 | 1.00 |
| offaxis_R1.0_z1.6 | 150 | 1 | True | 19.2 | 0.79 | 0.006 | 0.027 | 0.93 | 0.98 |
| equatorial_R1.5_x2.7 | 150 | 1 | True | 13.8 | 0.10 | 0.000 | 0.042 | 0.99 | 1.00 |
| equatorial_R1.0_x2.2 | 150 | 1 | True | 19.2 | 0.10 | 0.001 | 0.035 | 0.99 | 1.00 |
| **helmholtz_R2.0_n300** | 300 | 2 | True | 7.6 | 1.14 | **0.009** | 0.068 | 0.80 (CI 0.75-0.84) | 1.00 |
| loop_R2.0_n300 | 300 | 1 | True | 11.1 | 0.90 | 0.005 | 0.030 | 0.93 | 0.99 |
| loop_R1.5_n300 | 300 | 1 | True | 13.8 | 0.40 | 0.008 | 0.042 | 0.91 | 0.98 |
| nested_invR2_n300 | 300 | 3 | True | 11.3 | 0.20 | 0.008 | 0.107 | 0.91 | 0.98 |
| loop_R3.0_n300 | 300 | 1 | True | 8.2 | 1.90 | 0.002 | 0.021 | 0.98 | 0.99 |

All 24 designs are feasible (gap >= 0.10 m, no overlap, peak 4.6-19.2 T).

**Nothing beat the reference.** The whole family lies at magnetic-only reduction 0.000-0.010, i.e.
within the +-0.02 noise band of the reference's 0.002. The best number, Helmholtz R = 2.0 m at 300
samples (0.009), is not a demonstrable improvement. Absorbing reductions of 0.00-0.18 are coil
interception, scale with how much conductor sits close to the sphere (nested loops at 0.1-0.2 m gap
are highest, 0.16-0.18) and must not be read as shielding.

## Best design (by the objective, with the caveat above)

`helmholtz_R2.0` — magnetic-only 0.009 (n = 300), absorbing 0.068, peak 7.6 T, gap 1.14 m,
scaled current 3.27 MA per loop, total moment 8.2e7 A m^2.

| radius m | centre m | normal | current ratio |
|---|---|---|---|
| 2.0 | (0, 0, -1.0) | (0, 0, 1) | 1.0 |
| 2.0 | (0, 0, +1.0) | (0, 0, 1) | 1.0 |

It is the only design with a per-rigidity effect outside the per-point noise in the band that matters
at all: T_tr(1 T m) = 0.80 (Wilson 95 % CI 0.75-0.84) against 0.91-0.98 for the single loops. That is
real but worthless for the dose proxy, because at 2.15 T m and above every design, including this one,
transmits 0.98-1.00, and that is where the GCR dose sits.

## What was learned

1. **The moment argument is right and irrelevant.** From the scaled currents (derived arithmetic, not
   a run): m grows from 3.1e7 A m^2 (R = 1.2 m) to 2.8e8 A m^2 (R = 6 m), C_st(1 T m) from 1.8 m to
   5.3 m, and 0.414 C_st crosses the sphere radius at R ~= 2 m. Yet the measured effect goes the other
   way: the 6 m loop does literally nothing (T_tr = 1.00 at >= 1 T m, 0.000 overall) and the 3-4 m
   loops nearly nothing. The Stormer forbidden zone exists only for a field that is dipolar all the
   way in; inside a large loop the field at the sphere is quasi-uniform and only ~mu0 I / 2R
   (0.26 T for R = 6 m), so a 1 T m particle (Larmor radius ~4 m) simply drifts through the aperture
   along the field. The far-field dipole approximation becomes valid exactly where the field becomes
   too weak to matter.
2. **Sphere outside the coil is a dead end at 100 MJ.** With the sphere at 2.2-2.7 m from the loop
   centre (gap 0.10 m, the tightest allowed), the dipole-equatorial forbidden radius at 1 T m is only
   0.7-0.85 m: the sphere sits far outside it, and the runs confirm 0.000-0.001. Axial offsets put
   the sphere in the polar (open) region and also give 0.001-0.006.
3. **Everything the family does happens below ~1 T m.** At 0.1 T m transmissions are 0.4-0.8, at
   0.46 T m 0.6-0.98, at 1 T m 0.80-1.00, at >= 2.15 T m 0.98-1.00 for every variant. This is the
   brief's statement about "forbidding directions, not thinning flux" seen from the other side: the
   stored energy fixes the field scale, and 100 MJ spread over a few metres is a ~1 T m-class field.
4. **Compact beats far, weakly.** Among the single loops the trend is monotone: smaller R (stronger
   near field, more leak) still gives more reduction (0.007-0.008 at R = 1.2-2.0 m) than the smooth,
   weak far field (0.000-0.002 at R = 3-6 m). The conductor-scattering leak of a compact loop is a
   smaller loss than the field lost by moving the source away. Nested loops (0.003-0.008) and the
   Helmholtz R = 2 m pair (0.009) sit at the same level; the current ratio in the nested set made no
   measurable difference (equal, 1/R^2, R, inner-heavy all within noise of each other).
5. Anti-Helmholtz (0.002) is indistinguishable from Helmholtz R = 3 m (0.004): the quadrupole null
   at the centre neither helps nor hurts in a regime where nothing acts above 1 T m.

## Self-critique

- **Sampling.** The headline numbers are inside the noise band; the only claim made beyond noise is
  T_tr(1 T m) = 0.80 for Helmholtz R = 2 m (CI 0.75-0.84 vs 0.96-0.99 for loop_R3.0 at n = 300),
  which uses common random numbers (seed 0) and so is a paired comparison, but it is one rigidity
  point out of seven and carries ~2 % of the dose weight. The 150-sample screening values move by up
  to 0.004 when re-run at 300 (loop_R2.0: 0.008 -> 0.005), consistent with the quoted noise.
- **Grid.** None: all runs used `use_grid=False`, so there is no interpolation artefact. The flip
  side is that only <= 3-loop designs were tried; a 4-6 loop smooth "distributed dipole" was not
  tested because it would have needed the grid and a 7 m half-extent at grid_n = 61 (0.23 m cells)
  around a 0.1 m conductor.
- **Escape radius / step count.** `evaluate_design` fixes `max_steps=20000` and the escape radius
  from the field's 2 % contour; for the 6 m loop the escape sphere is large and low-rigidity
  trajectories are long. No design showed trapped/time-limit counts above 4 of 150 (and those only
  at 0.1 T m), so this does not affect the dose figure.
- **20 T / 100 MJ constraints.** The 20 T limit bit only the R = 1.0 m loops (19.2 T) and never
  excluded a candidate; the family is energy-limited, not field-limited. Everything here scales with
  sqrt(E): the moment of a 2 m loop at 100 MJ is 6e7 A m^2, and lifting the dose-relevant 1-10 T m
  band would need an order of magnitude more moment, i.e. ~100x the energy, not a different coil shape.
- **Conductor model.** The absorbing numbers assume a 0.1 m coil pack that stops protons with no
  secondaries; they are reported but not used to rank anything.
