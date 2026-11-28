# MAGSHIELD

Engineering simulation platform for studying **active magnetic shielding of spacecraft against
charged particles**: relativistic charged-particle trajectories in prescribed magnetic fields,
coil field models, shielding metrics, and a validation suite against closed-form physics.

Status: **v0.9.0.** This is a research code, not a shield design. It does not show that a
functional spacecraft shield exists, and it says nothing about gamma rays, X-rays, neutrons or
other neutral radiation, which magnetic fields cannot deflect. See
[docs/limitations.md](docs/limitations.md).

## Installation

```bash
python3.11 -m venv .venv            # 3.11 or newer
source .venv/bin/activate
pip install -r requirements.txt
```

Dependencies: NumPy, SciPy, Matplotlib, pytest.

## Run

```bash
pytest -q                           # validation suite (182 tests, ~1 min)
python main.py                      # all experiments, ~9 min, writes results/
python optimize.py                  # capped-toroid optimisation (GCR dose), ~12 min, results/optimization.json + figure 13
python optimize.py --objective spe_bfo   # same family optimised on the Oct 1989 BFO dose, deflection only, |B| in habitat <= 2 T
python main.py --quick              # coarser scans
python main.py --skip-coil          # skip experiment 3
python main.py --skip-3d            # skip experiments 4 and 5
python main.py --skip-design        # skip experiments 7-10 (the slow ones)
```

`main.py` writes to `results/`:

| File | Content |
|---|---|
| `01_trajectories_xy.png` | 10 MeV proton, B = 0 / 0.01 / 0.1 / 0.5 T, XY trajectories (experiment 1) |
| `02_coil_field_lines.png` | Biot-Savart field lines and \|B\| of the Helmholtz pair |
| `03_coil_particle_distribution.png` | planar fan of protons in the Helmholtz mid-plane, hits and closest approach (experiment 3) |
| `04_larmor_analytical_vs_simulated.png` | r_L analytical vs. simulated; convergence with tolerance (experiments 1, 2) |
| `05_metrics_summary.png` | metrics table and shielding efficiency vs. coil current |
| `06_energy_sweep_isotropic.png` | isotropic 3D flux: hit fraction vs. energy with 95 % CI, hit-latitude map (experiment 4) |
| `07_trajectories_3d.png` | 3D trajectories of a subset of the 10 MeV isotropic run |
| `08_geometry_comparison.png` | single loop vs. Helmholtz pair vs. solenoid at equal ampere-turns (experiment 5) |
| `09_stormer_validation.png` | time-reversal solver vs. Störmer's closed form: cutoff vs. latitude, arrival-direction map (experiment 6) |
| `10_transmission_curves.png` | transmission vs. rigidity for four topologies at equal stored energy, GCR spectrum (experiment 7) |
| `11_pareto_energy.png` | GCR proton flux reduction vs. stored energy, peak conductor field, virial mass (experiment 8) |
| `12_coil_radius_scan.png` | coil radius vs. protected radius: near-field leakage against the ideal dipole (experiment 9) |
| `13_optimization.png` | capped-toroid optimisation at 100 MJ: objective history, reference vs. optimised curves with interception bracket (`optimize.py`) |
| `14_spe_shelter.png` | experiment 10: SPE (Oct 1989) BFO-dose reduction vs. shelter mass for 1–4 m habitats: polyethylene and aluminium shells vs. three coil topologies (deflection only, 10 MJ–10 GJ by the scaling law) |
| `15_spe_spectra.png` | Band-function fluence spectra of the 1956–2005 events with the tissue/CH₂ stopping energies; skin vs. BFO-depth reduction vs. stored energy |
| `16_optimization_spe.png` | capped-toroid optimisation on the Oct 1989 BFO dose, deflection only, habitat field ≤ 2 T (`optimize.py --objective spe_bfo`) |
| `17_material_response.png` | experiment 11: absolute dose equivalent vs. polyethylene/aluminium depth (Aug 1972 King, Oct 1989 Band), primaries only, with inelastic removal, with the secondary-neutron upper bound; BRYNTRN slab results as diamonds |
| `18_coil_pack_credit.png` | experiment 11: fraction of the habitat flux the coil pack intercepts, neutrons returned per intercepted proton, and the interception credit left after secondaries, per topology |
| `19_crossover.png` | experiment 12: mass vs. habitat radius for a fixed GCR dose reduction (shells ~ r², coil systems ~ r by the exact scaling law), the peak-field floor of each coil design, and the crossover radius vs. target |
| `20_energy_efficiency.png` | experiment 12: stored energy per metre of habitat radius vs. equivalent sharp cutoff and vs. GCR dose reduction for the simulated rings and the spherical toroids, MAARSS as a literature point; cutoff-to-bending-power ratio |
| `21_energy_floor.png` | experiment 13: stored energy per metre vs. equivalent cutoff for the Cauchy–Schwarz floor, the three spherical profiles, the rings and MAARSS; the softness of the cutoff (shell profiles vs. the exact slab); mass vs. radius at 25 % with the floor, the attainable field, the engineered toroid, the shells and three habitat scenarios |
| `22_trapped_protons.png` | experiment 14: AP-8 trapped-proton spectra of five orbits and the dose weight behind a 1 g/cm² hull; dose reduction against added mass at 1 m for aluminium and for the toroids; mass vs. satellite radius for 50 % and 90 % with the small-scale crossover |
| `summary.json` | all numbers, machine-readable (11 MB, regenerated by `main.py`, not committed) |
| `validation_report.md` | the numerical validation results of this run |

## Structure

```
simulation/        physics engine (no plotting)
  constants.py     CODATA 2018 constants, SI
  physics.py       relativistic kinematics, Lorentz force, Larmor radius
  particles.py     Particle dataclass, proton() factory
  magnetic_field.py UniformField, CircularCurrentLoop (Biot-Savart + exact elliptic reference),
                   SuperposedField, DipoleField, helmholtz_pair(), solenoid(), toroidal_ring(),
                   capped_toroid(); conductor as obstacle; SphericalToroidField (idealised enclosing toroid; ampere / graded / uniform profiles)
  integrator.py    LorentzSimulator (solve_ivp DOP853, events), BorisSimulator (vectorised,
                   volume-preserving), protected regions, Trajectory
  metrics.py       deflection angle, Larmor fit, energy drift, min distance, shielding summary, Wilson CI
  experiments.py   reproducible experiment definitions (1–9), isotropic launch sampler
  stormer.py       allowed-direction solver by time reversal (Liouville transmission), direction maps
  gcr.py           GCR spectra (force-field; 8-species abundance model and BON2020 LIS shapes for Z = 1-28), SPE spectra
                   (King 1972 + Band fits of 1956-2005 events), Bethe LET, ICRP 60 Q(L), skin and BFO-depth dose proxies
                   (relative and absolute, Q per sub-layer), weightings
  passive.py       material shelter: Bethe stopping power, CSDA range (vs NIST PSTAR), slab transmission, shell mass
  nuclear.py       inelastic removal: Letaw 1983 p-nucleus and PDG pp cross sections (vs 25 EXFOR points), survival along the path
  secondaries.py   secondary-neutron source terms: Tesch/Kurosawa thick-target yields, slab identity, ICRP 74 H*(10), shell and coil-pack geometry
  benchmarks.py    published transport-code results (BRYNTRN slab 1988, OLTARIS 2018, BRYNTRN+CAM 2004; GCR dose-depth curves; trapped-proton spectra) transcribed for comparison
  material_response.py experiment 11: dose vs depth with/without nuclear physics, benchmark ratios, interception credit of the coil pack
  crossover.py     experiment 12: crossover radius coil-vs-shell by the exact scaling law, spherical-toroid family, GCR response brackets
  bounds.py        experiment 13: Cauchy-Schwarz energy floor, spherical field profiles, ideal-slab transmission, floor crossover, scenarios
  belts.py         experiment 14: trapped protons (AP-8 orbit spectra), aluminium shell vs spherical toroids, small-scale crossover
  evaluate_design.py one-call scoring of any coil design (energy-scaled, feasibility, GCR + SPE, absorbing/transparent)
  inductance.py    inductance matrix, stored energy, peak conductor field, virial mass bound
  grid_field.py    trilinear grid field for multi-coil assemblies
visualization/plots.py   Matplotlib figures
tests/             pytest validation suite
docs/              physics.md (equations, methods), limitations.md, roadmap.md
main.py            runs experiments 1-14, writes results/
optimize.py        topology optimisation (capped toroid) at fixed stored energy and peak field
```

## Physics in one paragraph

Transmission of an isotropic flux is computed by time reversal: antiprotons are launched
outward from the protected sphere and, by Liouville's theorem, the fraction that reaches
infinity is the fraction of the external flux that gets in. Validated against Störmer's
closed form. State (**r**, **p**) in SI; `dr/dt = p/(γm)`, `dp/dt = q(E + v × B)`, with
`γ = sqrt(1 + p²/(mc)²)`. Two integrators: DOP853 at rtol = 1e-10 with a vector absolute
tolerance that treats metres and kg·m/s separately (reference), and a relativistic Boris pusher
vectorised over particles (ensembles; |p| exact, r_L exact in uniform B, phase error (ω dt)²/12).
The coil field is the Biot-Savart integral evaluated with an exponentially convergent midpoint
rule and validated against the exact elliptic-integral solution; the conductor is an absorber.
Full equations and justification: [docs/physics.md](docs/physics.md).

## Validation results (from `results/validation_report.md`, this machine)

| Check | Result |
|---|---|
| 10 MeV proton: pc, γ, β | 137.35 MeV, 1.010658, 0.14484 (matches closed form to 1e-14) |
| r_L simulated vs. p/(qB), B = 0.01 / 0.1 / 0.5 T (DOP853) | relative error 1.4e-12 / 9.1e-12 / 4.9e-11 |
| Energy and \|p\| drift in pure B (DOP853) | ≤ 9e-11 over 10 m of arc |
| B = 0 | straight line, deflection 0° |
| Tolerance 1e-4 → 1e-12 | Larmor error 6e-6 → 1.3e-13, monotonic |
| Boris: r_L and \|p\| in uniform B, 16–256 steps/period | exact to 1e-12 / 1e-13; no drift over 500 periods |
| Boris phase error per period | matches 2π − N·2 arctan(π/N) to 1e-9 r_L |
| Boris vs. DOP853, 20 m / 70° trajectory in Helmholtz field | < 1 mm |
| Coil vs. elliptic exact solution | < 1e-8 for d > 0.1 R (N = 360) |
| Helmholtz centre field, solenoid on-axis field | closed forms to 1e-10 / 5e-3 (60 turns) |
| Isotropic sampler, field off | hit fraction 0.0645 (CI 0.0545–0.0761) vs. analytical 0.0625 |
| Time-reversal solver vs. Störmer cone (Earth-like dipole) | 0 of 648 directions allowed inside the cone; vertical cutoff at the equator 14.69 vs 14.77 GV; mid-latitude excess is the penumbra |
| Pure dipole transmission vs. Störmer-cone upper bound | 0.070 vs 0.075 (R = 0.1 T m), 0.220 vs 0.262 (1 T m) |
| Mutual inductance vs. coaxial closed form | 1e-9 |
| Grid field vs. exact Biot-Savart, transmission | 0.825 vs 0.825, 100 % of samples agree |

## First results (parametric, not a design)

**Experiment 3** (Helmholtz pair R = 2 m, mid-plane fan of 41 protons at 10 MeV): the nearly
uniform central field *shifts* the band of impact parameters that hit the 0.5 m sphere instead
of removing it; hit counts stay 7–8 of 41 at every current from 1e5 to 1e6 A-turns per coil.

**Experiment 4** (single loop, 5e6 A-turns, 1.57 T at the centre, 1 m protected sphere, 2000
isotropic protons per energy): hits fall from 129 (field off) to 101 at 10 MeV and are
unchanged within statistics above 300 MeV. Even at 10 MeV the reduction is modest because, by
Liouville's theorem, a static field only removes *forbidden* directions, and the directions
along the coil axis stay allowed. The hit-latitude histogram shows no exclusion band at this
field strength: the forbidden cones are small at every latitude, not just near the poles.

**Experiment 5** (100 MeV, equal ampere-turns): the single loop, Helmholtz pair and 8-turn
solenoid give 120 / 125 / 100 hits of 2000 (field off 129) while absorbing 47 / 154 / 346
protons in their conductors. Lower hit counts come with much larger coil interception.

**Experiments 7–8** (time-reversal transmission, four topologies at equal stored energy, 1 m
protected sphere, 2 m coils, GCR protons at φ = 0.55 GV): the GCR-weighted flux reduction is
4 % (single loop), 6 % (Helmholtz), 12 % (8-coil toroid) and 17 % (toroid with end caps) at
100 MJ, and it barely moves between 10 MJ and 1000 MJ. The toroids owe most of their reduction
to coil interception, not deflection. 1000 MJ already means 19–35 T on the conductor and a
virial mass bound of 2–10 t, for a few percent of proton flux.

**Dose proxy and interception bracket** (v0.4.0): weighting H, He, C, O and Fe by LET × Q(L)
changes the picture very little, because heavy ions have 2× the rigidity of protons at the same
energy per nucleon and are even harder to exclude: at 100 MJ the dose-proxy transmission is 0.96
(loop), 0.94 (Helmholtz), 0.88 (toroid), 0.83 (capped toroid), within 0.01 of the proton-flux
numbers and insensitive to halving or doubling the heavy-ion abundances. With a *transparent*
conductor the same designs transmit 0.995–0.999: nearly all of the toroids' "reduction" is coil
interception, whose secondaries are not modelled.

**Optimisation** (`optimize.py`, capped toroid, 100 MJ, peak field ≤ 20 T, 40 evaluations): the
best design found (ring 2.34 m, coils 1.19 m, caps at ±2.07 m with 0.24× the coil current) lowers
the dose-proxy transmission from 0.868 (hand-designed reference) to 0.771 at 6.1 T peak field. It
does so by moving larger coils as close to the sphere as the constraint allows, i.e. by
intercepting more: with a transparent conductor the optimised design transmits 0.994. Within
this topology family and energy, the magnetic deflection itself removes under 1 % of the dose
proxy; everything else is the coil acting as a passive absorber.

**Solar particle events: the shelter, costed** (v0.6.0, experiment 10, figures 14–15). The v0.4/0.5
claim that coils are "an SPE tool" rested on a skin-dose proxy. With the large events represented by
their Band-function fits (Raukunen et al. 2018; Aug 1972, Oct 1989, Oct 2003) and the dose taken at
blood-forming-organ depth (5 g/cm² of tissue, the organ that sets SPE limits), a sharp 1 T m cutoff
(47 MeV) removes 97 % of the skin proxy and **0 %** of the BFO proxy, because the tissue already
stops protons below 81 MeV. At 100 MJ around a 1 m habitat the deflection-only BFO reduction for
Oct 1989 is 5 % (loop), 7 % (Helmholtz), 0.3 % (toroid), 1 % (capped toroid) against 17–37 % at the
skin; the optimiser on the BFO objective with a 2 T habitat-field constraint reaches 9 %
(`optimize.py --objective spe_bfo`, figure 16). Scaling the coils to 1–4 m habitats with the exact
similarity law T(R; s, E) = U(R √(sE₁/E)) (verified sample by sample) and costing them at 17.5 MJ/t,
the best built-magnet figure: 50 % BFO reduction needs 1.1 GJ and 62 t at 1 m (2 T in the habitat),
4.3 GJ and 250 t at 4 m; no topology reaches 90 % below 10 GJ. A closed polyethylene shell does the
same job for 0.4 t at 1 m and 6 t at 4 m (3 g/cm²), and 90 % for 2.6 t and 36 t (20 g/cm²); 2 g/cm²
already gives 39–53 % depending on the event. Passive wins by one to two orders of magnitude in mass
at every habitat size, with no nuclear physics on either side and the slab at normal incidence (both
conservative for the shell). The one coil that climbs above 60 % is the capped toroid at 10 GJ,
571 t and 6 T in the habitat.

**Material response** (v0.7.0, experiment 11, figures 17–18). The like-with-like comparison above is
now confronted with nuclear physics on both sides, each piece sourced and bounded rather than
transported. Inelastic removal (Letaw 1983 cross sections, tested on 25 EXFOR points; mean free path
~110 g/cm² in CH₂ and Al) helps the shell by 5–20 % at shelter thicknesses; a secondary-neutron
source term (Tesch thick-target yields, ICRP 74 H*(10), no attenuation: an upper bound) hurts it by
a similar amount. Net: the polyethylene mass for 25 % or 50 % BFO reduction moves by less than 5 %,
the 90 % mass by −12 % / +17 %, and aluminium acquires a neutron floor. Against the only published
slab-geometry transport results (BRYNTRN, Townsend et al. 1988, Aug 1972) the primary-only absorbed
dose is 0.72 of the published value at 1 g/cm² — before any nuclear effect can act, so the input
spectrum — and 0.27 at 20 g/cm²: the secondary protons the model does not transport. Against the
OLTARIS and BRYNTRN+CAM phantom calculations the depth dependence up to 20 g/cm² is bracketed by the
model pair. The coil pack, finally, is not free shielding: a stopped 1 GeV proton in copper yields
~7 neutrons, of which the habitat intercepts ~6 %, worth 45–65 % of the dose the proton would have
delivered; above ~2 GeV (6 T m) the neutrons give back more than was removed. GCR-weighted, the
17 % "reduction" of the absorbing capped toroid (of which deflection is < 1 %) shrinks to 14–15 %, the
12 % of the plain toroid to 10 %.
GCR spectra for all elements Z = 1–28 now use Badhwar–O'Neill 2020 LIS shapes normalised to AMS-02
with effective force-field potentials fitted to ACE/CRIS, AMS-02 and BESS; the weighted transmission
of a sharp cutoff changes by < 0.002 against the old 8-species model.

**The crossover** (v0.8.0, experiment 12, figures 19–20). The similarity law makes the general
question analytic: a fixed dose reduction fixes the current scale k, after which any magnet mass
proportional to the stored energy grows linearly with the habitat radius while a shell grows as r²,
so the two cross at s* = M_coil(1 m)/M_shell(1 m). Two things had to be fixed first. The ring
topologies of experiments 7–11 leave 45 % of the sky without field and need 10–200× the energy of
an enclosing toroidal field for the same equivalent cutoff (at 4 T m: 18 GJ per metre of habitat
radius for the capped ring, 0.9 GJ/m for an idealised spherical toroid, 0.8 GJ/m for the MAARSS
six-solenoid array), so "nothing at 100 MJ" and "1 GJ for 50 % of the SPE dose" were statements
about that family: the spherical toroid gives 50 % of the Oct 1989 BFO dose at 1 m for 120 MJ, and
the GCR response of its field-only proxy lands 10–18 points above the SR2S Geant4 field-on/off
results for a real toroid. And the passive GCR response cannot come from the primary-only model;
it is read from published transport-code depth curves, whose floors are deep for a point dose
(aluminium 53 % at 40 g/cm², polyethylene 75 %) and shallow for an effective dose (32 % / 45 %).
Result, with point dose on both sides and the SR2S-anchored response: a spherical toroid becomes
lighter than a polyethylene shell for 25 % GCR reduction beyond ~160 m of habitat radius at the best
built-magnet specific energy (17.5 MJ/t) and beyond ~17 m at three times the virial bound; for 50 %,
~600 m and ~60 m; and it needs a habitat of at least 7–23 m to keep the peak field under 5 T.
Reductions above the passive floors belong to magnets alone, at 3–13 GJ per metre of radius. For the
SPE shelter the crossover is ~20 m. Magnetic shielding is a large-habitat technology; whether a
mission ever needs a reduction a shell cannot give is the question this code cannot answer.

**The floor** (v0.9.0, experiment 13, figure 21). Comparing designs with each other leaves open
whether a better topology exists. It does not, by much: any static field in a shell of thickness L
around the habitat that bends with BL on every ray stores at least 2π(BL)² r_in r_out/(μ₀L)
(Cauchy–Schwarz; attained by a 1/r² profile of uniform magnitude), and a tangential field on a
closed surface must vanish somewhere, so polar openings are topology. The Ampère toroid of
experiment 12 stores 1.9× that floor for its bending power. The larger loss is elsewhere: the
dose-equivalent cutoff of any spherical shell is only 0.5–0.7 of its bending power, where an
infinite slab with isotropic flux gives 1.1–1.6, because a convex habitat is hit by the radial rays
the field has the least leverage on. The attainable field therefore sits 3–4× above the floor and
within 1.4–1.9× of the toroid. Even the ideal field is heavier than a polyethylene shell below
~15 m of habitat radius at built-magnet specific energies (1.6 m at three times the virial bound).
No topology buys an order of magnitude; the crossover scale is set by the convex-target softness
and by MJ/t.

**The belts** (v0.9.0, experiment 14, figure 22). The one place where the rigidity to exclude is
ten times lower and the competing shell is thin: trapped protons. Five AP-8 orbit spectra (inner-belt
heart at L = 1.5, ISS, a 1976 400 km/57° study with its own dose–depth table, GTO, Molniya) are run
through the same machinery with a 1 g/cm² hull on both sides. The niche does not exist. Behind the
hull the dose is carried by 40–60 MeV protons (about 1 T m) in every orbit, the shell cutoff is soft,
so the toroid needs ~2 T m and 55–86 MJ per metre of radius for 50 %, while 0.7–5 g/cm² of aluminium
does the same; the magnet is lighter only beyond 60–275 m at the only space-qualified specific
energy (AMS-02, 2.2 MJ/t) and 8–35 m at 17.5 MJ/t. The aluminium side reproduces the 1976 dose–depth
table to 0.65–0.77 with a flat ratio between 1 and 30 g/cm². A toroid exerts no torque in the
geomagnetic field, but it remains a habitat-scale device even in the belts.

**Experiment 9** (coil radius scan): at low rigidity a 2 m loop transmits 60 % of the flux
where an ideal dipole of the same moment transmits 7 %, confirmed trajectory by trajectory
with DOP853. In the near field of a loop the lines through the sphere wrap around the
conductor where the gyro-radius is comparable to the curvature radius, the motion stops being
adiabatic and particles scatter out. For GCR-weighted numbers the effect is small because the
GCR flux sits above the cutoff of any of these coils.

## Where this stands against the literature (`docs/literature/`)

Three research agents compiled the published record and two engineering/physics input sets; four
design-exploration agents scored 96 coil arrangements with the same `evaluate_design` function
(`results/agents/SUMMARY.md`). The picture is consistent:

- **Scale.** Published concepts use 4–25 T·m of bending power, 0.4–16 GJ of stored energy and 40–1600 t.
  100 MJ spread over metre-scale coils is a ~1 T·m-class field; the GCR dose lives at 1–10 T·m. No shape
  at 100 MJ deflects more than 1 % of the dose proxy; the four agents found none either.
- **Secondaries decide low bending power.** SR2S and MAARSS report that below ~10 T·m the coil and
  structure *add* proton dose and the field's share of the total reduction is 5–25 %; our
  absorbing-vs-transparent bracket shows the same thing from the other side.
- **Our dose proxy against transport codes.** Sharp rigidity cutoffs from the MAARSS tables reproduce
  their HZETRN reductions (48 vs 34 % at a 0.9 GeV proton cutoff, 82 vs 80 % at 3.5 GeV, 93 vs 92 % at
  7.8 GeV), and the species shares of free-space dose equivalent match NASA/TP-2003 within the species
  we model. The proxy is a fair comparator above ~2 GeV cutoff.
- **Mass.** No published study quotes the virial bound; built magnets weigh 3–8× it, 1–17 MJ/t
  complete. Multi-metre coils are hoop-stress limited to ~1–5 T on the conductor, whatever the HTS
  current density. The code now reports empirical masses and flags peak fields above 5 T.
- **Solar particle events.** The literature's one claimed win for metre-scale coils (ARSSEM: a 7 t
  shelter beats 15 g/cm² of passive material; Musenich: 8 T·m "could completely eliminate the SPE
  risk") does not survive our costed comparison at blood-forming-organ depth: for the Oct 1989 event
  a polyethylene shell is one to two orders of magnitude lighter than any deflection-only coil at
  every habitat radius from 1 to 4 m (experiment 10). ARSSEM's figure rests on HZETRN/Geant transport
  with secondaries and a specific organ model, which we do not have; the rigidity-vs-range argument
  behind our result (a 1 T·m coil cuts exactly the protons 5 g/cm² of tissue cuts) is, however, model
  independent. Nobody claims the field alone solves GCR.

## Scientific scope
Mathematical model and numerical simulation only. No experimental validation, no engineering
feasibility assessment, no invented data: every number in `results/` is produced by `main.py`.

## License

MIT, see [LICENSE](LICENSE). The literature notes in `docs/literature/*.md` are part of this repository;
the plain-text extracts of third-party papers they were written from (`docs/literature/sources_txt/`) are
kept out of the repository for copyright reasons, so every number in the notes carries its citation.
