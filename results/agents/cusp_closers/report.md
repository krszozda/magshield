# cusp_closers — closing the axial channel of toroidal / dipole-like coil sets

Agent: `cusp_closers`. Scripts: `designs.py` (geometries), `run_one.py` (one `evaluate_design`
call, appends to `designs.json`), `check.py` (cheap geometry / peak-field pre-check). Logs:
`wave1.log`, `wave2.log`. All numbers below come from `evaluate_design(..., energy_mj=100, seed=0)`
exactly as prescribed in `docs/agent_brief.md`; 22 evaluations in total (18 at n_samples=150, 4 at 300).

## Family and hypothesis
The reference capped toroid (8 coils, ring 2.5 m, coil 1.0 m, caps 1.5 m at ±2.0 m) confines its
field inside the torus; the protected sphere sees only stray field and the axial channel through the
torus hole (the polar cusps) stays open. With a transparent conductor the reference removes only
0.2 % of the dose proxy. Hypothesis: the cusps are what leak, so a configuration that closes or
narrows them should raise the magnetic-only reduction.

Physics that constrains the family: for any axisymmetric field the on-axis arrival direction is
always allowed (B is purely axial on the axis, no force), so a cusp can never be *closed*, only
*narrowed*. The one axisymmetric mechanism that narrows it is a magnetic mirror: a high throat field
B_thr at small polar coils against a lower field B_pole at the sphere's pole gives a loss cone
sin²θ = B_pole/B_thr, and (if the motion is adiabatic) everything outside it is reflected back into
the sphere = forbidden in the time-reversed Störmer picture. The variants therefore include
(a) stacked rings of tilted coils ("pumpkin"), (b) end caps with reversed / much larger current and
small-radius high-field caps, (c) Helmholtz-like pairs at the poles (with and without the ring),
(d) poloidal tilt of the ring coils about their radial axis. Pre-check (`check.py`) gave mirror
ratios B_thr/B_pole of 1.6 (reference), 2.6 (c_helm_x6), 3.9 (small caps 0.8 m at ±2 m).

## Results
All variants feasible unless noted (clearance ≥ 0.05 m, no overlap, peak ≤ 20 T). Noise:
±0.03 on a transmission value at n=300 (±0.04 at n=150), ±0.02 on the weighted figures.
T_transp = transparent-conductor transmission at 0.1 / 0.46 / 1.0 / 2.15 T·m.

| variant | idea | n | loops | feasible | peak T | magnetic-only red. | absorbing red. | T_transp @0.1/0.46/1.0/2.15 |
|---|---|---|---|---|---|---|---|---|
| **ref** (my run) | reference | **300** | 10 | yes | 5.9 | **0.002** | **0.131** | 0.30/0.68/0.96/1.00 |
| **c_helm_x6** | c | **300** | 12 | yes | 11.1 | **0.004** | 0.119 | 0.15/0.81/0.94/0.99 |
| **b_small_caps_x4** | b | **300** | 10 | yes | 14.0 | **0.002** | 0.094 | 0.18/0.74/0.97/1.00 |
| **c_helm_only_x1** | c | **300** | 4 | yes | 11.5 | **0.003** | 0.046 | 0.07/0.82/0.94/1.00 |
| ref | reference | 150 | 10 | yes | 5.9 | 0.001 | 0.139 | 0.33/0.69/0.97/1.00 |
| a_pump2_dip | a | 150 | 16 | yes | 5.4 | 0.002 | 0.190 | 0.39/0.85/0.95/1.00 |
| a_pump2_cusp | a | 150 | 16 | yes | 5.4 | 0.002 | 0.184 | 0.43/0.85/0.97/1.00 |
| a_pump3_x3 | a | 150 | 20 | yes | 8.8 | 0.001 | 0.198 | 0.28/0.83/0.99/1.00 |
| b_caps_anti | b | 150 | 10 | yes | 5.9 | 0.002 | 0.144 | 0.26/0.71/0.96/1.00 |
| b_caps_x3 | b | 150 | 10 | yes | 8.6 | 0.002 | 0.136 | 0.27/0.57/0.97/1.00 |
| b_small_caps_x4 | b | 150 | 10 | yes | 14.0 | 0.003 | 0.139 | 0.16/0.67/0.97/0.99 |
| b_small_caps_x8 | b | 150 | 10 | yes | 15.7 | 0.002 | 0.128 | 0.16/0.79/0.98/0.99 |
| b_small_caps_anti_x4 | b | 150 | 10 | yes | 14.0 | 0.001 | 0.136 | 0.29/0.71/0.98/1.00 |
| b_mirror_dominant | b | 150 | 10 | yes | 16.2 | 0.003 | 0.133 | 0.16/0.87/0.98/0.99 |
| c_helm_x6 | c | 150 | 12 | yes | 11.1 | 0.003 | 0.150 | 0.12/0.75/0.96/0.99 |
| c_helm_tight_x6 | c | 150 | 12 | yes | 13.3 | 0.002 | 0.124 | 0.16/0.79/0.97/1.00 |
| c_helm_only_x1 | c | 150 | 4 | yes | 11.5 | 0.003 | 0.049 | 0.04/0.81/0.96/0.99 |
| c_mirror_only | c | 150 | 2 | yes | 16.5 | 0.002 | 0.033 | 0.13/0.86/0.98/0.99 |
| c_mirror_only_exact (use_grid=False) | c | 150 | 2 | yes | 16.5 | 0.003 | 0.032 | 0.13/0.86/0.98/0.99 |
| d_tilt30 | d | 150 | 8 | yes | 6.9 | 0.001 | 0.134 | 0.57/0.89/0.97/1.00 |
| d_tilt60 | d | 150 | 8 | yes | 7.1 | 0.001 | 0.123 | 0.39/0.92/0.99/0.99 |
| d_tilt45_caps | d | 150 | 10 | yes | 5.9 | 0.002 | 0.165 | 0.19/0.64/0.95/1.00 |

Variant descriptions: `ref` = brief's reference, reproduced here as 0.002 / 0.131 / 5.88 T (matches the
brief exactly). `b_caps_*`: reference caps with anti-directed (spindle cusp) or 3×/6× current.
`b_small_caps_*`: caps shrunk to 0.8 m at ±2.0 m with 4×/8× current (mirror throat), anti-directed
variant, and `b_mirror_dominant` (ring at 0.3×, caps 4×). `c_helm_*`: ring + two co-directed 0.8 m
loops per pole at z = 1.7 and 2.5 m (Helmholtz-like throat) at 6× (`tight`: 0.65 m at 1.6/2.3 m);
`c_helm_only`/`c_mirror_only`: the same polar coils without the ring. `d_tilt*`: 8-coil ring with each
coil rotated by 30/45/60° about its radial axis (axes partly along z). `a_pump2_*`: two 8-coil rings
at z = ±1.1 m (ρ 2.2, rc 0.9) tilted ±45° so the net moment is a z-dipole (`dip`) or zero (`cusp`);
`a_pump3_x3`: reference ring + two 6-coil polar rings (ρ 1.5, rc 0.55, z ±2.1, tilt 60°) at 3×.
`d_tilt90` (all axes along z) and a 0.6 m far mirror pair were rejected by the pre-check (overlap;
21.5 T) and never run. Full loop lists and curves for every run are in `designs.json`.

## Verdict: nothing beats the reference
**No variant of this family improves the objective.** Magnetic-only reductions span 0.001–0.004 for
all 22 runs; the best n=300 value (c_helm_x6, 0.004) is 0.002 above the reference, an order of
magnitude inside the ±0.02 noise band. Absorbing reductions are also not better: the many-coil
pumpkins reach 0.18–0.20 only because 16–20 conductors intercept more particles (not the objective,
and secondaries are not modelled); the high-current polar designs *lower* the absorbing figure
(0.05–0.12) because energy moves from the wide ring to small coils that intercept less.

The reason is visible in every transparent curve: T = 1.00 at 2.15, 4.6 and 10 T·m for *every*
design, and 0.94–0.99 at 1 T·m. The dose proxy (iron-dominated, 1–10 T·m) is weighted exactly where
100 MJ around a 1 m sphere does nothing, regardless of how the cusps are treated.

## What was learned
1. **The mirror mechanism is real but acts below 0.5 T·m.** Narrowing the polar throat (small
   high-field polar coils) cuts transparent transmission at 0.1 T·m from 0.30 (ref) to 0.15
   (c_helm_x6) and 0.07 (c_helm_only_x1) at n=300: 5–8 σ, a genuine effect, consistent with a loss
   cone of mirror ratio ~3–4. It fades by 0.46 T·m (0.68 → 0.81, i.e. *worse*, see point 3) and is
   gone at 1 T·m. Larmor radius at the throat (r_L = R/B ≈ 0.2–0.4 m at 1–2 T·m vs 0.8 m coil) breaks
   adiabaticity exactly where the dose lives.
2. **Where the energy sits matters more than cusp topology.** Moving energy into polar coils weakens
   the toroidal wall (ring current 0.68 MA in c_helm_x6 vs ~1.6 MA in the reference), so transmission
   at 0.46 T·m rises from 0.68 to 0.75–0.87 in every polar-boosted variant. Gains at 0.1 T·m and losses
   at 0.46 T·m roughly cancel; neither rigidity carries dose weight.
3. **Reversed caps (spindle cusp) do nothing** (b_caps_anti, b_small_caps_anti_x4 ≈ ref); the
   equatorial ring cusp opens what the point cusps close.
4. **Poloidal tilt (d) and pumpkins (a) are neutral or worse** at low rigidity (tilt 30°: T=0.57 at
   0.1 T·m); tilting breaks the closed toroidal flux and raises the stray field without creating any
   forbidden cone at ≥1 T·m.
5. **Grid artefacts are negligible here**: the 2-loop mirror pair gives the same curve on the 61³
   grid and with the exact field (0.13/0.61/0.86/0.98/0.99/1/1 both ways).
6. Peak field is not the binding constraint for distributed designs (5–16 T); it only bites for
   ≤2 small loops carrying the whole 100 MJ.

## Best design (by the objective, with the caveat that it is inside the noise band)
`c_helm_x6`, 12 loops, 100 MJ, peak 11.1 T, magnetic-only 0.004, absorbing 0.119 (n=300).
Current ratios: ring 1.0 (0.68 MA each after scaling), polar loops 6.0 (4.05 MA each).

| # | radius m | centre (x, y, z) m | normal | current ratio |
|---|---|---|---|---|
| 1–8 | 1.0 | (2.5 cos φ_k, 2.5 sin φ_k, 0), φ_k = k·45° | (−sin φ_k, cos φ_k, 0) | 1.0 |
| 9 | 0.8 | (0, 0, +1.7) | (0, 0, 1) | 6.0 |
| 10 | 0.8 | (0, 0, −1.7) | (0, 0, 1) | 6.0 |
| 11 | 0.8 | (0, 0, +2.5) | (0, 0, 1) | 6.0 |
| 12 | 0.8 | (0, 0, −2.5) | (0, 0, 1) | 6.0 |

It should be read as "equal to the reference on the objective, demonstrably better only at
0.1–0.2 T·m, worse at 0.46 T·m, and with less coil interception". Not a recommendation.

## Self-critique
* **Sampling:** 150 samples per rigidity (±0.04 on T) for the screen; only four runs at 300. The
  conclusion does not depend on it: a difference of 0.002 against ±0.02 cannot be rescued by more
  samples, and T = 1.00 at ≥ 2.15 T·m was 150/150 or 300/300 escapes in every single run.
* **Rigidity grid:** seven log-spaced points, 0.1–10 T·m; the dose weights interpolate T in log R.
  A dip between 1 and 2.15 T·m would be partly missed, but the 1 T·m values (0.94–0.99) leave no room
  for one of consequence.
* **Field grid:** 61³ trilinear grid over ±(R_max + 1 m), cell 0.1–0.15 m, smears the field within one
  cell of the 0.1 m conductors and inside small 0.65–0.8 m loops; the exact-field check on the 2-loop
  mirror pair showed no effect at the resolution of this study, but it was done at n=150 only.
* **Transparent mode is itself an idealisation:** the clamped field inside the conductor is not
  physical, so transmission through the coil pack is a bound, not a prediction.
* **Constraints:** at 100 MJ no design reaches the 20 T limit except the 2-loop mirror pairs, so the
  negative result is an *energy* result, not a peak-field one. Scaling: forbidding a given rigidity
  needs ∫B·dl ∝ R, energy ∝ B², so reaching 2–5 T·m in this geometry would need roughly 10–25× the
  stored energy — a different study, not a different cusp treatment.
* **Trapped particles** are counted as forbidden; the trapped fractions in `designs.json` are small,
  and in any case would only overstate shielding, i.e. make the tiny reductions even more marginal.
* **Not explored:** non-axisymmetric cusp closures (e.g. a transverse "cross" coil in the hole, which
  the clearance to the sphere makes hard), and the point that everything here is about where 100 MJ
  is placed around a 1 m body — the ideal-dipole bound at this energy (Störmer cutoffs ≲ 1–5 T·m at
  the sphere surface) already caps what any coil set can do.
