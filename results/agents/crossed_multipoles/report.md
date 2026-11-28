# crossed_multipoles — non-axisymmetric loop sets with no field-aligned channel

Agent: `crossed_multipoles`. Scoring: `simulation.evaluate_design.evaluate_design` at 100 MJ, `seed=0`,
all loops `CircularCurrentLoop(..., n_segments=120, wire_radius=0.1)`. 25 evaluations
(20 coarse at `n_samples=150`, 5 final at `n_samples=300`). Raw results: `designs.json` (one entry per run,
parameters and the loop list under `"params"`). Scripts: `designs_lib.py` (geometry), `precheck.py`
(fast feasibility/peak-field check without particles), `run_eval.py`, `summarise.py`.

## Hypothesis

Every axisymmetric design (loop, Helmholtz, toroid, capped toroid) leaves a straight channel along its
axis where B is parallel to the particle velocity, so the lowest-rigidity particles stream in. The idea
was to break axisymmetry so that *no* straight line into the sphere is everywhere field-aligned:

- (a) two orthogonal Helmholtz pairs of **unequal radius and current ratio** (two equal orthogonal
  dipoles merely superpose to one tilted dipole in the far field, so the designs must differ in the
  near field: unequal radii, opposed senses, |ratio| != 1);
- (b) six loops on the faces of a cube — Polywell/octupole (all moments outward), three Helmholtz
  pairs with alternating or equal senses, unequal pairs, dipole + two transverse quadrupoles;
- (c) four loops on a tetrahedron (normals to the centre), all-in and 2-in/2-out;
- (d) an 8-coil toroidal ring (2.5 m / 1.0 m) plus a Helmholtz pair *across* the torus axis (x) to
  plug the polar cusps with a transverse field.

All designs were pre-checked for clearance (>= 0.05 m), conductor separation and peak field before any
particle run; two toroid+pair variants with a 6-coil ring were discarded at that stage (separation
0.08–0.17 m, conductors would touch). Every design that was run is feasible; peaks are 4.5–7.1 T, far
below 20 T, i.e. the energy constraint, not the field limit, is what binds.

## Results

Reference (brief, and reproduced here at 300 samples): capped toroid, magnetic-only **0.002**,
absorbing 0.131, peak 5.9 T. Noise: about ±0.03 on a T value, ±0.02 on the weighted reductions.

| variant | n | feasible | peak T | magnetic-only reduction | absorbing reduction |
|---|---|---|---|---|---|
| a_ortho_rz1.8_rx2.6_k-0.5 | 300 | yes | 7.1 | +0.008 | +0.142 |
| a_ortho_rz2.2_rx3.0_k+0.5 | 300 | yes | 6.2 | +0.007 | +0.122 |
| a_ortho_rz2.2_rx3.0_k-0.5 | 300 | yes | 6.2 | +0.006 | +0.128 |
| a_ortho_rz1.6_rx2.4_k-1.0 | 300 | yes | 6.0 | +0.006 | +0.164 |
| ref_capped_toroid | 300 | yes | 5.9 | +0.002 | +0.131 |
| a_ortho_rz2.2_rx3.0_k-0.5 | 150 | yes | 6.2 | +0.007 | +0.122 |
| a_ortho_rz2.2_rx3.0_k+0.5 | 150 | yes | 6.2 | +0.006 | +0.101 |
| a_ortho_rz1.6_rx2.4_k-1.0 | 150 | yes | 6.0 | +0.005 | +0.184 |
| a_ortho_rz2.0_rx3.0_k-1.0 | 150 | yes | 5.0 | +0.005 | +0.133 |
| a_ortho_rz2.2_rx3.0_k-1.0 | 150 | yes | 4.8 | +0.003 | +0.112 |
| d_toroid8_xpair_r3.0_k2.0 | 150 | yes | 5.3 | +0.003 | +0.136 |
| a_ortho_rz2.2_rx3.0_k+1.0 | 150 | yes | 4.8 | +0.003 | +0.100 |
| a_ortho_rz2.2_rx3.0_k-2.0 | 150 | yes | 5.3 | +0.003 | +0.113 |
| a_ortho_rz2.2_rx3.4_k-1.0 | 150 | yes | 4.5 | +0.003 | +0.108 |
| b_cube_pairs_z1_x-0.5_y-0.5 | 150 | yes | 6.6 | +0.002 | +0.079 |
| b_cube_pairs_alt_r2.0_h2.4 | 150 | yes | 4.9 | +0.002 | +0.082 |
| c_tetra_2in2out_r1.8_s2.6 | 150 | yes | 6.0 | +0.002 | +0.087 |
| d_toroid8_xpair_r3.0_k0.5 | 150 | yes | 6.5 | +0.002 | +0.133 |
| ref_capped_toroid | 150 | yes | 5.9 | +0.001 | +0.139 |
| b_cube_pairs_same_r2.0_h2.4 | 150 | yes | 4.9 | +0.001 | +0.084 |
| d_toroid8_xpair_r3.0_k1.0 | 150 | yes | 5.4 | +0.001 | +0.133 |
| b_cube_zpair_xy_quad | 150 | yes | 5.4 | +0.001 | +0.088 |
| b_cube_polywell_r1.5_h1.8 | 150 | yes | 6.9 | +0.001 | +0.151 |
| c_tetra_all_in_r1.8_s2.6 | 150 | yes | 6.1 | +0.000 | +0.081 |
| b_cube_polywell_r2.0_h2.4 | 150 | yes | 5.3 | +0.000 | +0.074 |

Naming: `rz`/`rx` = radius of the z- and x-pair, `k` = current in the x-pair relative to the z-pair
(negative = opposed sense); cube `r`/`h` = loop radius / half-side; tetra `r`/`s` = loop radius / shell radius.

Transparent-conductor transmission at R = [0.10, 0.22, 0.46, 1.0, 2.15, 4.64, 10] T m (300 samples):

| design | T_transparent(R) |
|---|---|
| a_ortho_rz1.8_rx2.6_k-0.5 | 0.49, 0.52, 0.59, 0.81, 1.00, 1.00, 1.00 |
| a_ortho_rz2.2_rx3.0_k+0.5 | 0.51, 0.56, 0.63, 0.84, 1.00, 1.00, 1.00 |
| a_ortho_rz2.2_rx3.0_k-0.5 | 0.49, 0.55, 0.66, 0.87, 1.00, 1.00, 1.00 |
| a_ortho_rz1.6_rx2.4_k-1.0 | 0.38, 0.43, 0.57, 0.86, 1.00, 1.00, 1.00 |
| ref_capped_toroid | 0.30, 0.42, 0.68, 0.96, 1.00, 1.00, 1.00 |

## Verdict: nothing beats the reference

**No design in this family beats the reference outside the noise band.** The best magnetic-only
reduction is 0.008 (`a_ortho_rz1.8_rx2.6_k-0.5`, 300 samples) against 0.002 for the reference evaluated
with the same function and seed; the difference (0.006) is a third of the ±0.02 noise band. The whole
family spans 0.000–0.008, i.e. it is statistically flat. The absorbing reductions (0.07–0.18) are, as in
the earlier axisymmetric studies, almost entirely coil interception, and the brief says not to optimise for them.

The only *real* (outside-CI) effect found is at R = 1.0 T m: the crossed pairs with |k| = 0.5 give
T_transparent = 0.81–0.87 (95 % CI of the best: 0.76–0.85) where the reference gives 0.96 (CI 0.93–0.97).
So the crossed near field does forbid some directions at 1 T m that a toroid leaves open. It is worth
0.006 in the dose-weighted figure because the dose weight at 1 T m is small and at >= 2.15 T m every
design is fully transparent (T = 1.00, CI 0.99–1.00), which is where the dose lives.

## Best design (by the point estimate, within noise of the reference)

`a_ortho_rz1.8_rx2.6_k-0.5` — z-Helmholtz pair 1.8 m plus an opposed, half-current x-Helmholtz pair 2.6 m.
Peak 7.1 T, sphere gap 0.91 m, min conductor separation 0.90 m. Currents at 100 MJ: ±2.96 MA (z pair), ∓1.48 MA (x pair).

| radius [m] | centre [m] | normal | current ratio |
|---|---|---|---|
| 1.8 | (0, 0, −0.9) | (0, 0, 1) | +1.0 |
| 1.8 | (0, 0, +0.9) | (0, 0, 1) | +1.0 |
| 2.6 | (−1.3, 0, 0) | (1, 0, 0) | −0.5 |
| 2.6 | (+1.3, 0, 0) | (1, 0, 0) | −0.5 |

```python
SuperposedField([
    CircularCurrentLoop(1.8,  1.0, (0, 0, -0.9), (0, 0, 1), n_segments=120, wire_radius=0.1),
    CircularCurrentLoop(1.8,  1.0, (0, 0,  0.9), (0, 0, 1), n_segments=120, wire_radius=0.1),
    CircularCurrentLoop(2.6, -0.5, (-1.3, 0, 0), (1, 0, 0), n_segments=120, wire_radius=0.1),
    CircularCurrentLoop(2.6, -0.5, ( 1.3, 0, 0), (1, 0, 0), n_segments=120, wire_radius=0.1),
])
```

## What was learned

1. **Breaking axisymmetry does not buy dose reduction at 100 MJ.** Removing the field-aligned channel
   helps only at R <= 1 T m, where the toroid-type designs already leak; at the dose-dominant
   rigidities (2–10 T m) the particles do not care about the field topology because the field is simply
   too weak: 100 MJ in loops >= 1.6 m from the centre gives peaks of 5–7 T on the conductor and far
   less at the sphere, and T = 1.00 for every design at >= 2.15 T m.
2. **Higher multipoles are worse, not better.** The Polywell/octupole cube (0.000), the all-inward
   tetrahedron (0.000) and the dipole + transverse quadrupole cube (0.001) are the weakest of all, and
   their T(1 T m) is 0.97–1.00. Cancelling the dipole moment concentrates the field at the coils and
   removes it from the sphere; the same energy spent on a dipole-like pair does more. The family's
   internal ordering is: dipole-like crossed pairs > three crossed pairs > zero-moment multipoles.
3. **Within the crossed pairs, |k| = 0.5 beats |k| = 1 and |k| = 2 at 1 T m** (0.81–0.87 vs 0.86–0.94)
   and the sign of k barely matters. With |k| = 1 the two pairs partly behave as a single tilted dipole
   (the far-field degeneracy noted in the brief), while an unequal pair keeps a genuinely non-axisymmetric
   near field. Smaller loops (1.8/2.6 vs 2.2/3.0) help at low rigidity — same trend as the earlier
   coil-radius scan — but cost peak field (7.1 vs 6.2 T) and move nothing at >= 2 T m.
4. **Toroid + transverse pair (d) is a wash**: 0.001–0.003, same as the capped toroid. The pair plugs the
   polar cusp at 0.1–0.5 T m only in the absorbing curve (interception), not the transparent one.
5. Absorbing reductions scale with how much conductor sits in the line of sight (compact pairs
   0.16–0.18, far cubes 0.07–0.09), confirming that this figure is interception, not deflection.

## Self-critique

- **Sampling.** 300 samples per rigidity give ±0.03 on T and ±0.02 on the weighted figures; every
  difference reported between designs' dose-weighted reductions is below that. The one claim I make
  outside the CI (T(1 T m) 0.81 vs 0.96) rests on a single rigidity point with common random numbers;
  it should be re-checked with a different seed and more samples before being relied on. Coarse runs at
  150 samples (±0.04 on T) were used only to rank; the 300-sample re-runs moved the figures by <= 0.03
  on the absorbing side and <= 0.001 on the magnetic-only side, so the ranking is robust but the ordering
  among the top four is meaningless.
- **Grid.** `use_grid=True` with `grid_n=61` over a half-extent of max|r| + 1 m (3.4–4.5 m here) gives a
  cell of 0.11–0.15 m. The non-axisymmetric near field between crossed loops has structure on that
  scale, so some fine-scale deflection near the conductors is smoothed; this can bias T at low rigidity
  either way, but cannot create or hide a dose-level effect at 2–10 T m, where Larmor radii are metres.
- **Constraints.** The 20 T limit never bound (peaks 4.5–7.1 T); the design space is energy-limited.
  Pushing the loops to the 0.05 m clearance would raise the field at the sphere but the earlier studies
  show it increases near-field leakage; I did not go below a 0.69 m gap. The family therefore cannot
  exploit the field limit, which is a property of 100 MJ, not of the topology.
- **Coverage.** The brief's idea list was covered (a–d), but with one or two points per sub-family for
  (b)–(d) because the coarse screen showed them all at zero. Octahedral sets on a sphere coincide with the
  cube (vertices of the octahedron are the cube's face centres), so they were not run separately; cube
  vertices (8 loops) and asymmetric/non-coaxial single pairs were not tried.
- **Not modelled.** Secondaries from coil interception, the trapped-particle population, and the mass of
  the structure; the virial mass bound depends only on energy and is identical for every design here.
