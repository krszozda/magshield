# Known limitations (v0.1.0)

## What the model does not contain
* **Neutral radiation.** Gamma rays, X-rays, neutrons and any neutral particle are not deflected by
  magnetic fields. The platform says nothing about them and no shielding claim covers them.
* **Spectrum.** Only mono-energetic protons are simulated (10 MeV by default). Galactic cosmic rays
  extend to many GeV; the rigidity of a 1 GeV proton (5.7 T·m) is 12× that of the 10 MeV test
  particle, so the same coil deflects it 12× less. Heavy ions (He, C, O, Fe) and electrons are not run.
* **Matter.** No spacecraft structure, coil mass, cryostat, or secondary particle production. In a
  real design the coil structure itself is a radiation source via nuclear interactions.
* **Fields.** Static, externally prescribed, single thin loop (plus uniform). No plasma, no induced
  currents, no time dependence, no electric fields (supported by the interface, zero in all runs).
* **Dynamics.** No radiation reaction, no collisions, no inter-particle forces.

## Numerical limitations
* DOP853 is not symplectic: energy drifts at the tolerance level (~1e-10 per few periods). The
  Boris pusher conserves |p| exactly and is used for ensembles; its phase error is (ω dt)²/12 per
  step and events are located on straight chords (error ~chord²/(8 r_L)).
* Statistics: the isotropic experiments use 2000 particles per run. A baseline of ~125 hits gives a
  95 % interval of roughly ±18 %; differences smaller than that are noise, not physics.
* The 5e6 A-turn single loop of experiments 4–5 has 10 T at the conductor surface (0.1 m radius),
  beyond NbTi/Nb₃Sn and at the edge of HTS practice. It is a parametric choice to make the
  rigidity dependence visible, not a buildable coil.
* The Biot-Savart midpoint rule loses accuracy within ~0.05 R of the wire for N = 360 (see
  `docs/physics.md`); increase `n_segments` when trajectories approach the conductor.
* The finite-wire regularisation is a numerical safeguard, not the correct field inside a conductor.
* Event detection relies on a step cap of half the protected-region size; a very small region
  makes the integration proportionally slower.

## Limitations of the efficiency metric
* `efficiency = 1 − hits/total` depends entirely on the launch set. Widening the fan of impact
  parameters raises it without any physics; always read it together with `baseline_hits` and the
  incremental efficiency.
* Experiment 3 showed **zero or small incremental efficiency at low current while the set of hit
  particles changes**: at 1e5 A-turns protons with b = +1.0 and +1.25 m, which miss with the field
  off, are bent into the protected sphere (9 hits either way); at 3e5 A-turns b = -1.125 m is
  redirected into it. Deflection is not shielding; focusing is a real failure mode of magnetic
  configurations, and the metric can hide it when counts happen to balance.
* The launch set is a 2D fan in the coil plane with 41 impact parameters. The sampling step
  (0.125 m) limits the resolution of hit/miss boundaries; the counts are coarse.
* Dose is ignored: every hit counts equally regardless of energy or species.
* "Deflected" means "left the simulation boundary without touching the protected sphere". It does
  not mean the particle missed a real spacecraft of realistic size. Particles entering the coil
  pack are counted separately (`coil_hits`); in the isotropic runs they are a few percent.
* Liouville's theorem (see `docs/physics.md`): a static field cannot reduce the intensity from
  allowed directions. For a single loop the polar directions stay allowed at every rigidity, so the
  hit count at the protected sphere falls only by the forbidden solid-angle fraction. Experiment 4
  shows this: even at 10 MeV (rigidity 0.46 T·m) in a 1.57 T centre field, the reduction is modest
  (129 → 101 of 2000) and spread over all latitudes; no exclusion band is visible in the hit-latitude
  histogram, i.e. the forbidden cones are small everywhere. Closing the cusps needs a different topology
  (multiple coils, toroidal arrangements), which is the next milestone.

## Limitations of the topology study (experiments 7-8, optimisation)
* **Dose proxy, not dose.** The dose-equivalent weighting uses five species with approximate
  abundances, Bethe LET in water without shell/density/effective-charge corrections, ICRP 60 Q(L),
  and no fragmentation, no material, no secondaries. Sensitivity to the heavy-ion abundances is
  reported (×0.5 / ×2); treat the numbers as a comparison tool between configurations.
* **Conductor interception bracket.** Protons entering the coil pack are removed by default; the
  transparent-conductor run gives the opposite bound. Reality (secondaries, fragments, neutrons from
  the coil structure) lies in between and may even add dose; configurations whose reduction comes
  mostly from interception should be read with the bracket, not the lower bound.
* **SPE weighting** uses one historical fit (King 1974, August 1972), isotropic incidence, protons only;
  event-to-event spectra vary by an order of magnitude in hardness, and the early anisotropic phase is
  not represented.
* **Habitat field** is reported, not enforced, except in `evaluate_design` (flag at 2 T). Long-duration
  exposure limits for crews in strong static fields are not established.
* **Optimiser.** Four design variables, one topology family, fixed coil count, ~40 evaluations with
  300 samples per rigidity: it finds a better point in the family, not a global optimum, and
  improvements smaller than the Monte-Carlo noise (~±0.03 on the objective) are not meaningful.
* **Trapped particles** (step budget exhausted) are counted as forbidden. If a trajectory would
  eventually escape, this *overstates* shielding; the trapped fraction is reported for every point
  and is small in the runs shown.
* **Virial mass** is a lower bound for an idealised tension structure; real coil systems weigh several
  times more (conductor, cryostat, quench protection, compression members).
* **Penumbra and sampling**: 600 samples per rigidity give a 95 % interval of roughly ±4 % on the
  transmission; differences smaller than that between geometries are noise.
* Geometries are hand-picked (loop, Helmholtz, 8-coil toroid, toroid with end caps), not optimised,
  and the toroid coils sit within 0.4 m of the protected sphere.

## What the design-exploration agents established (25 Nov 2026)
Four independent searches (random 3–6 loops, far-field dipoles, crossed multipoles, cusp-closing toroids; 96
scored designs, `results/agents/SUMMARY.md`) found no coil arrangement at 100 MJ around a 1 m sphere whose
deflection alone reduces the GCR dose proxy by more than 1 %; with a transparent conductor every design transmits
100 % above 2 T m. This is an energy statement, not a topology statement: reaching the 1–10 T m band where the
dose lives needs ~10× the bending power, i.e. ~100× the stored energy, at which point the engineering literature
puts the magnet at 100–300 t.

## Engineering feasibility
Nothing in this repository is an engineering design. Currents are quoted as ampere-turns for
filamentary loops; the mass figures are the virial bound and empirical MJ-per-tonne scalings of built
magnets, not a structural design; quench protection, cryogenics, power and thermal budgets are outside
the model. No experimental data has been compared against the code; the dose proxy has been compared
with published transport results (NASA/TP-2003, MAARSS) and agrees in trend and magnitude.

## Limitations of the SPE shelter study (experiment 10)
- **Protons only.** The alpha and heavy-ion component of SPEs (a few per cent of the fluence, more of
  the dose behind thin shields) is ignored on both sides.
- **No nuclear physics.** Neither branch removes primaries by inelastic collisions (mean free path
  ~80 g/cm² in CH₂: a 10–20 % effect at 15 g/cm²) or adds secondary neutrons and fragments. For the
  material shell this is a few-tens-of-per-cent effect at 20–40 g/cm²; for coils it is the
  "structure adds dose" effect the literature reports below ~10 T m. The comparison is like with like,
  not absolute.
- **Slab at normal incidence.** Oblique paths through a shell are longer, so the passive branch is
  under-estimated; the conclusion "polyethylene wins" is therefore conservative.
- **Dose proxies, not organ doses.** The skin proxy is the deposit in the first 1 mm of water; the
  BFO proxy is the deposit in 5–6 g/cm² of water, each times Q of the mean LET in the layer. Neither is a phantom calculation. The ranking of the
  two branches is robust to the proxy (the magnet never reaches 50 % at BFO depth), the absolute
  percentages are not.
- **Band fits are event-integrated and isotropic.** Real events are anisotropic early on and their
  fits are valid above 10 MeV only. The ESP (shock) components are included for 1989 and 2003.
- **Magnet masses are specific-energy scalings** (17.5 MJ/t best built design, virial floor) with no
  cryostat, power or support; shell masses have no structure. Both favour the magnet.
- **Scaling law is exact for the field, approximate for the conductor**: the conductor radius scales
  with the habitat (0.1 m at 1 m, 0.4 m at 4 m), which is a geometric convenience, not a coil design.

## Limitations of the material-response study (experiment 11, v0.7.0)
- **Still no transport.** Nuclear removal and the neutron source term are bounded, sourced pieces;
  there is no straggling, no angular scattering, no secondary-proton or fragment transport, no neutron
  attenuation or moderation. The BRYNTRN comparison shows the consequence: the primary-only dose is
  2.7× too low at 20 g/cm² of water (after the level is normalised at 1 g/cm²) and the neutron term
  overshoots by 2–17× beyond 30 g/cm². The model is quantitative for shelter thicknesses (≤ 20 g/cm²)
  and qualitative beyond.
- **Yields carry a factor of two.** NCRP 144 assigns that scatter to the Tesch curves themselves, the
  curves were digitised from a figure (±15 %), the CH₂ and water composites are derived, and the
  heavy-ion bracket (Kurosawa vs. A × proton yield) spans 3–7×. Everything downstream of a yield
  inherits this.
- **The coil pack is treated as stopping-length.** Thick-target yields assume the hadronic cascade is
  contained; a 0.1–0.4 m conductor of Cu/steel is 1–3 interaction lengths for GeV protons, so the real
  yield is somewhat lower, the forward cascade neutrons are not isotropic, and the habitat wall is
  not in the way. None of this changes the sign of the finding (credit → 0 by a few T m).
- **Q(L) per sub-layer, not per track.** Ten sub-layers of 0.1 g/cm² (BFO) follow the Bragg rise
  coarsely; target fragments, which carry most of the Q > 1 part of a proton-event dose equivalent in
  phantom calculations (H/D 1.4 vs. our 1.08), are absent.
- **Benchmarks are not all like with like.** The 1988 slab tables use an Aug 1972 spectrum that is
  not reproduced in the report and ICRP 26 quality factors; the 2004/2018 phantom tables are
  organ-averaged (levels 1.6–1.9× below a 5-cm point) and quoted in cGy-Eq (RBE 1.5). Only the depth
  dependence of the phantom series and the absorbed dose of the slab series are compared.
- **BON2020 with force-field modulation is a hybrid.** The LIS shapes were fitted with a Fokker–Planck
  transport; with a single effective force-field potential protons come out 20–35 % low and iron
  10–50 % high at 0.1–1 GeV/n. The effective potentials are our fits, not BON values. For dose
  weighting of transmission curves this is irrelevant (< 0.002 on the weighted transmission); for
  absolute GCR dose rates it is not, and none are claimed.

## Limitations of the crossover study (experiment 12, v0.8.0)
- **The spherical toroid is a field, not a magnet.** No conductors (no interception, no structure
  secondaries — SR2S found the proton dose *above* free space below 8 T m because of its 17 t support
  cylinder), step edges smoothed over 5 % of the shell, the $1/(r\sin\theta)$ singularity cut by the
  polar openings rather than by a real coil layout, no fringe field in the openings. It is the
  $N 	o \infty$ limit of a meridional-coil toroid, i.e. the most favourable energy-to-cutoff ratio a
  toroidal shield can have; engineered toroids (ARSSEM, SR2S) sit above it by factors of 1–3 in energy.
- **Magnet mass is energy times a constant.** 4–17.5 MJ/t are specific energies of built conductor +
  structure (no cryostat, quench dump, radiator or power), the virial bound ×3–8 is a floor; MAARSS's
  own 36–50 t for 2.46 GJ implies 50–70 MJ/t, which no built magnet reaches. The crossover radius
  scales directly with this constant, so it is quoted for two classes and should be read as a range.
- **The anchored responses borrow geometries.** The MAARSS cutoff table is HZETRN behind a sharp cutoff
  with no leakage (2–20× too optimistic above ~10 T m); SR2S's field-on/off ratios are for a 96–137 t
  continuous toroid around a cylinder with barrel-only acceptance, protons + helium only; Hesse-Withbroe's
  curve is relative to the bare vessel and includes both the passive effect of the shield mass and the
  unshielded end caps of a solenoid array (its 63 % saturation is an end-cap floor, not a field limit).
  None of them is our spherical geometry; they are applied through the equivalent cutoff or the equatorial
  bending power. The toroid's field-only proxy is 10–18 points above SR2S, which is the size of the
  material-and-secondaries correction the proxy lacks.
- **Passive curves are composites.** Point and organ doses from different codes, phantoms and spectra
  are normalised to their own unshielded value; the aluminium minimum and the polyethylene floor
  depend on the quantity (dose equivalent vs. effective dose) and on the transport physics
  (HZETRN2005 vs. 2010+ with pions/EM). The floors are the single most important passive input and
  carry perhaps ±10 percentage points.
- **Quantities are mixed in the sensitivity row.** The headline crossover uses point dose equivalent on both
  sides (Slaba 2013 sphere curves; MAARSS's point-like dose behind its hull). The effective-dose passive
  curves (floors 32 % Al, 45 % PE) are the mission-relevant ones, but no effective-dose response of a
  field exists in this code or in a usable published table; the field's share of an organ dose is smaller
  than of a point dose, so that row is optimistic for the coil side.
- **Nothing structural on either side.** A 50 m habitat is not costed; a 50 m shell of 20 g/cm² is
  6 000 t of material that would also be structure, and a 50 m toroid at 1–3 T has its own
  Lorentz-force structure that the virial bound only lower-bounds.
- **Dose targets are relative.** Reductions are relative to the unshielded (or thin-hull) dose of the
  same series; whether 25 % or 40 % is "enough" is a mission question not answered here.

## Limitations of the energy-floor study (experiment 13, v0.9.0)

- **The floor bounds bending power on radial rays, not dose.** It is converted to a dose target
  through the ideal sharp cutoff of experiment 12; a real field needs 1.4–2.4× the bending power
  for the same dose-equivalent cutoff (the softness of 7.8), so the "floor crossover" is a best case
  by that squared factor, and the "attainable spherical field" row is a Störmer estimate for one
  field class (uniform magnitude, 5° openings), not a second theorem.
- **The uniform-magnitude field is an idealisation twice over.** It needs current with radial
  components distributed through the shell (not a single poloidal winding) and it is still a
  tangential field, so it cannot be closed at the poles; the hairy-ball statement says openings
  exist, not how small they can be made at what cost in conductor.
- **$|B| \ge B_\perp$ makes the floor slightly loose.** Only the component perpendicular to the
  velocity bends; a field with the right direction on every ray could do the same with marginally
  less energy. The bound is on the magnitude integral because the direction of incidence is
  isotropic.
- **Slab vs. shell is a statement about convex targets of this size.** The exact slab transmission
  assumes an infinite plane; the shell results are for a 1 r shell around a sphere. Thin shells
  around long cylinders (MAARSS) sit in between; the 0.66 of MAARSS is consistent with that.
- **Scenarios are illustrations.** The transit vehicle, cycler and station rows take the radii as
  given, count neither structure for rotation nor cryostats, radiators and power, and do not price
  regolith or water that a station near a source could use. The dual-use credit is a parameter, not
  an estimate of what fraction of a magnet is usable structure.
- **Masses are still energy × constant.** As in experiment 12: 4–17.5 MJ/t for built magnets,
  the virial bound ×3–8 for the structure; the floor crossover inherits the full uncertainty of that
  constant.

## Limitations of the trapped-proton study (experiment 14, v0.9.0)

- **Orbit-average spectra from models.** AP8/AP9 orbit averages carry factor-2 uncertainties and
  hide the orbital modulation (the South Atlantic Anomaly passes of LEO, the equatorial peak of the
  inner belt); a shield sized on the average is not sized on the peak. The literature pass records
  which model, epoch and percentile each table is.
- **Isotropic incidence on both sides.** The trapped flux is pancake-distributed about 90° pitch
  angle and, at low altitude, east–west asymmetric. For a spacecraft with fixed attitude the field
  orientation relative to the flux matters and could go either way; this is not modelled.
- **Dose proxy in water, behind a water-equivalent hull.** Electronics are sized on absorbed dose
  in silicon behind aluminium, crews on tissue dose; the proxy is a tissue-like point dose. The
  comparison is between the two shielding options under the same proxy, not an absolute dose
  prediction.
- **No secondaries on the aluminium side, field only on the magnet side.** Below 400 MeV in a few
  g/cm² of aluminium the secondary correction is of order 10–20 %; the magnet has no conductors,
  cryostat, leads, power or radiator, and the AMS-02 class 2.2 MJ/t is a complete-system figure
  for a 5 MJ magnet, not for the tens of MJ asked here.
- **Electrons are left out.** They are the dominant dose in the outer belt for thin shields; the
  aluminium that the proton comparison asks for already removes them, and a field of tenths of a
  tesla-metre deflects them completely, so the comparison would not change, but the absolute dose
  behind a thin hull would.

