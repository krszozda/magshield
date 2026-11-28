# free_search — unbiased random search over 3–6 loop designs

Agent: `free_search`. Files in this folder: `driver.py` (the sampler + scorer), `designs.json`
(all 25 `evaluate_design` results, each with its `params`), `stage1.log`, `stage2.log`,
`rejects_stage*.json` (counts of geometries rejected before scoring).

## Family and hypothesis

Every other family starts from a named topology (loop, Helmholtz, toroid, capped toroid). This
family deliberately does not: it samples generic arrangements of 3–6 circular loops with
no symmetry imposed, to answer two questions:

1. Is there, somewhere in the space of "a few big loops around the sphere", a design with a
   non-trivial *pure-deflection* (transparent-conductor) reduction that the symmetric families miss?
2. How rare are good designs, i.e. what does the distribution of `magnetic_only_reduction` look like
   for feasible random designs? If the symmetric designs sit at the top of that distribution, the
   negative result of the other families is structural rather than an accident of topology choice.

Parametrisation (per loop): centre on a shell of radius U(2.0, 3.5) m in a uniform random direction;
normal either radial (pointing at the origin), tangential, or uniformly random (one mode per
design); radius U(0.6, 1.5) m; current ratio drawn from {−1, −0.5, +0.5, +1}. The scoring function
rescales the current level to 100 MJ, so only shape and ratios matter.
Loops: `CircularCurrentLoop(radius, ratio, center, normal, n_segments=120, wire_radius=0.1)` in a
`SuperposedField`. RNG seed 20261125 (stage 1) and 20261126 (stage 2 perturbations); simulator seed 0.

Infeasible geometries were rejected **before** scoring: every segment point of every loop
≥ 1.0 + 0.1 + 0.05 m from the origin, `inductance.min_conductor_separation ≥ 0.25 m`, and (cheap,
no trajectories) peak conductor field ≤ 20 T after rescaling to 100 MJ. Only feasible designs
cost compute.

## What was run (25 scored designs, all feasible)

- **Stage 1**: 37 random designs drawn, 13 rejected (loop crosses the keep-out sphere), 6 rejected
  (conductors closer than 0.25 m), 0 rejected for peak field (all pre-screened peaks 8.9–15.3 T),
  leaving 18 feasible designs scored at `n_samples=150` (≈ 8–15 s each with the grid field).
  Mix by chance: 10 radial, 3 tangential, 5 random-normal designs; 7×3 loops, 2×4, 7×5, 2×6.
- **Stage 2**: the two best (`rand21`, `rand36`, both 0.003 at 150 samples) re-scored at
  `n_samples=300`, plus 3 local perturbations of `rand21` and 2 of `rand36` at 300 samples
  (centres jittered σ = 0.15 m, normals σ = 0.15, radii ×exp(N(0, 0.08)), ratios kept). All 5
  perturbations were feasible on the first draw.

## Results

Reference (brief): capped toroid, magnetic-only 0.002, absorbing 0.131, peak 5.9 T.

| variant | loops | normals | n_samples | feasible | peak T | magnetic-only reduction | absorbing reduction |
|---|---|---|---|---|---|---|---|
| rand02 | 5 | radial | 150 | True | 11.5 | 0.002 | 0.060 |
| rand04 | 5 | radial | 150 | True | 10.1 | 0.001 | 0.032 |
| rand06 | 5 | radial | 150 | True | 12.4 | 0.001 | 0.084 |
| rand10 | 3 | random | 150 | True | 10.9 | 0.001 | 0.011 |
| rand13 | 5 | random | 150 | True | 14.5 | 0.001 | 0.044 |
| rand17 | 6 | radial | 150 | True | 12.0 | 0.001 | 0.079 |
| rand18 | 4 | tangential | 150 | True | 11.2 | 0.000 | 0.043 |
| rand19 | 5 | random | 150 | True | 10.7 | 0.000 | 0.036 |
| rand20 | 3 | random | 150 | True | 14.4 | 0.000 | 0.014 |
| rand21 | 3 | radial | 150 | True | 11.4 | 0.003 | 0.044 |
| rand22 | 4 | tangential | 150 | True | 12.9 | 0.000 | 0.029 |
| rand23 | 3 | radial | 150 | True | 15.3 | 0.002 | 0.040 |
| rand25 | 5 | radial | 150 | True | 10.0 | 0.001 | 0.062 |
| rand28 | 5 | radial | 150 | True | 13.0 | 0.000 | 0.047 |
| rand32 | 6 | radial | 150 | True | 8.9 | 0.001 | 0.072 |
| rand33 | 5 | radial | 150 | True | 10.0 | 0.001 | 0.038 |
| rand34 | 3 | tangential | 150 | True | 15.0 | 0.000 | 0.023 |
| rand36 | 3 | random | 150 | True | 12.3 | 0.003 | 0.060 |
| rand21_re300 | 3 | radial | 300 | True | 11.4 | 0.002 | 0.068 |
| rand36_re300 | 3 | random | 300 | True | 12.3 | 0.001 | 0.038 |
| rand21_p0 | 3 | radial | 300 | True | 11.5 | 0.004 | 0.091 |
| rand21_p1 | 3 | radial | 300 | True | 11.7 | 0.002 | 0.046 |
| rand21_p2 | 3 | radial | 300 | True | 11.1 | 0.003 | 0.076 |
| rand36_p0 | 3 | random | 300 | True | 12.4 | 0.001 | 0.049 |
| rand36_p1 | 3 | random | 300 | True | 12.7 | 0.001 | 0.042 |

### Distribution of the objective (how rare are good designs?)

| set | n | magnetic-only reduction min / median / max | absorbing reduction min / median / max |
|---|---|---|---|
| stage 1 random, 150 samples | 18 | 0.0000 / 0.0007 / 0.0027 | 0.011 / 0.043 / 0.084 |
| stage 2 (re-scores + perturbations), 300 samples | 7 | 0.0007 / 0.0018 / 0.0043 | 0.038 / 0.049 / 0.091 |
| all | 25 | 0.0000 / 0.0009 / 0.0043 | 0.011 / 0.044 / 0.091 |

The whole distribution of the objective lives inside [0.000, 0.004], i.e. inside a fifth of the
±0.02 noise band. There is no tail of "good" random designs to find: the transparent-conductor
transmission is **1.00 at every rigidity ≥ 2.15 T m for every one of the 25 designs** (95 % CI lower
bounds 0.97–0.99), and the dose proxy is dominated by 1–10 T m. The only transparent-conductor
effect sits at 0.1–1 T m (T = 0.2–0.9), which the dose weighting makes irrelevant.

### Nominal best design: `rand21_p0` (magnetic-only 0.004, absorbing 0.091, peak 11.5 T)

Three loops, all with normals pointing roughly at the origin ("radial"), currents all of one sign
with ratios 0.5 : 1 : 1 (the overall sign is immaterial), centres at 2.1–2.3 m from the origin.
Scaled currents at 100 MJ: −2.37 MA, −4.75 MA, −4.75 MA (ampere-turns).

| # | radius [m] | centre [m] | normal | current ratio |
|---|---|---|---|---|
| 1 | 1.500 | (1.039, −0.550, 1.801) | (0.620, −0.385, 0.684) | −0.5 |
| 2 | 1.222 | (−1.146, 1.216, −0.289) | (−0.764, 0.621, −0.176) | −1.0 |
| 3 | 1.062 | (−0.552, −0.726, −1.638) | (−0.248, −0.386, −0.888) | −1.0 |

Transparent T(R) at R = 0.1, 0.215, 0.464, 1.0, 2.15, 4.64, 10 T m:
0.50, 0.63, 0.80, 0.94, 0.99, 1.00, 1.00. Absorbing: 0.50, 0.63, 0.80, 0.94, 0.95, 0.90, 0.90.

**This is not an improvement.** 0.004 vs the reference 0.002 is 0.002 apart with ±0.02 noise; its
parent `rand21` scored 0.003 at 150 samples and 0.002 at 300 samples; its siblings 0.002 and 0.003.
Every one of the 25 values is statistically indistinguishable from the reference and from zero.
Its absorbing reduction (0.091) is also *below* the reference's 0.131, and for the same reason the
brief warns about: that number is coil interception (three 1–1.5 m coil packs of 0.1 m radius
close to the sphere), not deflection — the transparent curve is flat 1.00 exactly where the
absorbing curve dips to 0.90.

## Plainly: nothing beat the reference

No design in this family exceeds the capped-toroid reference's magnetic-only reduction of 0.002
by more than noise. The best observed value (0.004) is within 0.002 of it; the median random
design is at 0.001. Unbiased search over this parametrisation did not find any topology with a
pure-deflection effect that the symmetric families missed.

## What was learned

1. **The null result is structural, not topological.** With the 100 MJ / 20 T / 1.15 m keep-out
   constraints, 25 random arrangements of 3–6 loops — radial, tangential, random normals, mixed
   current signs, 3 to 6 loops — all give T_transparent = 1.00 above ~2 T m. The symmetric designs
   (loop, Helmholtz, toroid, capped toroid, all ≤ 0.01) are therefore not unlucky picks; they sit
   where essentially the entire feasible space sits.
2. **The absorbing figure is the only one that varies**, from 0.011 to 0.091, and it tracks how much
   conductor sits in the line of sight (more loops, bigger loops, closer to the sphere → bigger),
   not any magnetic property. It is a coil-interception artefact and must not be optimised.
3. **Noise at 150 samples is larger than the brief's ±0.02 for the absorbing figure**: `rand21`
   moved 0.044 → 0.068 and `rand36` 0.060 → 0.038 between 150 and 300 samples. The magnetic-only
   figure is so close to zero that its noise is one-sided and small (0.000–0.004), which is why its
   spread looks tight: it is pinned at the T = 1 ceiling, not well-measured.
4. **Feasibility is cheap to pre-screen** (0.8 s for 37 draws): ~half of random draws cross the
   keep-out sphere or overlap, so pre-screening is worth it; peak field was never the binding
   constraint at these sizes (8.9–15.3 T).
5. The deflection that does exist (T = 0.2–0.9 at 0.1–0.5 T m) is in the rigidity range the brief
   calls irrelevant; the loops of 0.6–1.5 m at 2–3.5 m are near-field objects for 1–10 T m
   particles and do not form closed Störmer-type forbidden cones around the sphere.

## Self-critique

- **Sample size.** 25 designs is a thin sample of a ~20–40-dimensional space. The claim "no good
  random design exists" is really "the top of the random distribution is ≤ 0.004 in 25 draws";
  a rare island is not excluded by this test, but nothing in the data (no outlier, no trend with
  n_loops, normal mode or ratio pattern) hints at one. The perturbation stage was performed as
  planned but is uninformative when the parent is at the noise floor: it "improved" 0.002 → 0.004
  by drifting within noise.
- **Pinned at the ceiling.** With T_transparent ≈ 1.00 at R ≥ 2 T m for every design, the objective
  is measured at its floor; differences of 0.001–0.003 reflect the few forbidden samples at 1 T m
  (e.g. 0.94 vs 0.96 with CI ±0.03), not physics. The 150-sample screening cannot rank designs in
  this regime, and 300 would not either.
- **Grid field.** All designs were run with `use_grid=True` (61³ grid, half-extent = max loop point
  + 1 m, i.e. ~5–6 m, spacing ~0.17–0.2 m). Loops of 0.6 m radius with a 0.1 m conductor are
  barely resolved near the wire, which could smooth the near-field scattering that the brief says
  causes low-rigidity leakage — but that affects the 0.1–0.5 T m points, not the ≥ 2 T m points
  that fix the dose proxy, so the conclusion is insensitive to it.
- **Parametrisation bias.** Centres on a 2.0–3.5 m shell with radii ≤ 1.5 m mean the loops are
  small compared with the distance to the sphere; large (> 2 m) loops hugging the sphere (the
  symmetric families) were not sampled here on purpose, so this family and the others are
  complementary, not overlapping. The current-ratio set {±0.5, ±1} excludes highly asymmetric
  ratios.
- **Constraints.** 100 MJ with 20 T peak and 0.1 m conductor allows ~2.4–4.7 MA per loop here;
  the resulting fields at 2–3 m are far below what is needed for a Störmer cutoff at 1–10 T m
  around a 1 m sphere. Relaxing the energy budget would raise every number but would not change
  the ranking among these designs within noise.
- **No secondaries, no mass.** As in the brief: the absorbing figures are not dose benefits, and
  peak field / virial mass were not part of the objective.
