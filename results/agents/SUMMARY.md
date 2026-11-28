# Design-exploration agents, wave 2 (25 Nov 2026): consolidated verdict

Four agents explored different topology families with the shared scoring function
`simulation.evaluate_design.evaluate_design` (100 MJ fixed, 1 m protected sphere, conductor radius
0.1 m, peak ≤ 20 T, seed 0, 150/300 samples per rigidity). Objective: dose-proxy reduction with a
TRANSPARENT conductor ("magnetic-only"); the absorbing figure (coil interception) reported alongside.
Reference: capped toroid, magnetic-only 0.002, absorbing 0.131, peak 5.9 T.

| agent | family | evaluations | best magnetic-only | best absorbing | verdict |
|---|---|---|---|---|---|
| free_search | random 3-6 loops, radii 0.6-1.5 m, shell 2-3.5 m | 25 | 0.004 | 0.091 | nothing beats the reference; whole distribution 0.000-0.004 |
| far_field_dipoles | loops/Helmholtz 1.2-6 m, nested, anti-Helmholtz, off-axis | 24 | 0.009 (Helmholtz 2 m) | 0.178 (nested, interception) | nothing beats the reference; 6 m loop does nothing |
| crossed_multipoles | crossed Helmholtz pairs, cube/tetra multipoles, toroid+pair | 25 | 0.008 (z-pair 1.8 m + opposed half-current x-pair 2.6 m) | 0.164 | nothing beats the reference; crossed pairs forbid more at 1 T m (T 0.81 vs 0.96) but it is worth ~0.006 dose-weighted |
| cusp_closers | stacked/tilted toroids, reversed caps, polar mirror pairs | 22 | 0.004 (ring + 0.8 m polar pairs at 6× current) | 0.20 (pumpkins, 16-20 interceptors) | nothing beats the reference; polar mirror coils narrow the cusp only below 0.5 T m (T at 0.1 T m 0.30 → 0.07-0.15), gone by 1 T m |

## What the agents agree on
1. With a transparent conductor every design transmits T = 1.00 (CI ≥ 0.97) at all rigidities ≥ 2.15 T m,
   and that is where the GCR dose lives. 100 MJ spread over a few metres is a ~1 T m-class field; the dose band
   is 1-10 T m. Lifting it needs ~10× the bending power, i.e. ~100× the energy, not a different shape.
2. Everything a shape can do happens below ~1 T m (T = 0.4-0.8 at 0.1 T m): relevant for solar particle
   events, irrelevant for GCR.
3. Absorbing reductions (0.01-0.18) track how much conductor sits in the line of sight: interception, not deflection.
4. Zero-moment multipoles (Polywell-like cube, all-inward tetrahedron) are the worst: cancelling the dipole moment
   concentrates the field at the coils and removes it from the sphere.
5. The 20 T limit never binds (peaks 4.5-19 T): the design space is energy-limited, not field-limited.
6. Magnetic-mirror polar coils (cusp_closers) are the one mechanism that measurably changes the low-rigidity map
   (5-8 sigma at 0.1 T m), but energy moved to the poles weakens the toroidal wall at 0.46 T m; gains and losses
   cancel, and neither rigidity carries GCR dose weight. For solar particle events (R < 1 T m) this trade-off is
   the relevant one and has not been optimised yet.

Per-agent reports and every scored design: `results/agents/<name>/report.md`, `designs.json`.
