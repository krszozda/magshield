# Roadmap

## Done in v0.2.0
* Relativistic Boris pusher, vectorised over particles, per-particle adaptive step, event bisection.
* Coil conductor modelled as an absorber (`coil_hit`); Helmholtz pair and solenoid assemblies.
* Isotropic 3D launch with analytical baseline check, Wilson confidence intervals.
* Experiment 4 (energy sweep 10–1000 MeV, single loop) and 5 (loop / Helmholtz / solenoid at
  equal ampere-turns), hit-latitude map showing the polar cusps.

## Done in v0.3.0
* Time-reversal allowed-direction solver, validated against Störmer's closed form (strict lower
  bound reproduced, penumbra identified).
* GCR proton spectrum (force-field) and flux-weighted transmission.
* Inductance matrix, stored energy, peak conductor field, virial mass bound; topologies compared at
  equal stored energy; trilinear grid field for multi-coil assemblies.
* Toroidal ring and capped toroid topologies; experiments 6-8 with Pareto plot (flux reduction vs.
  stored energy).

## Done in v0.4.0
* Species spectra (H, He, C, O, Fe), Bethe LET, ICRP 60 Q(L), dose-proxy weighted transmission with
  abundance sensitivity; T(R) shared across species by rigidity.
* Transparent-conductor mode giving an interception bracket at the reference energy.
* `optimize.py`: capped-toroid optimisation at fixed stored energy and bounded peak field.

## Done in v0.5.0 (agent waves, 25 Nov 2026)
* AMS-02 abundances (He … Fe), TP-2003 species-share check, MAARSS cutoff cross-check, SPE weighting,
  habitat-field metric, empirical magnet-mass scalings; literature folder with three sourced reports.
* Four design-exploration agents: no 100 MJ arrangement beats the reference by deflection (SUMMARY.md).

## Done in v0.6.0 (the SPE shelter, costed)
* Band-function spectra of the 1956–2005 large events (Raukunen et al. 2018 parameters), the BFO-depth
  dose proxy (5 g/cm² of tissue + 1 g/cm² layer deposit) next to the skin proxy.
* `simulation/passive.py`: Bethe stopping power and CSDA range validated against NIST PSTAR, slab
  transmission with Bragg rise, spherical-shell mass, equal-reduction mass lookup.
* Exact scaling law of static coil systems (T(R; s, E) = U(R √(sE₁/E))) with a numerical check,
  used to cost magnets for 1–4 m habitats at 10 MJ–10 GJ without new trajectory runs.
* Experiment 10, figures 14–15, report tables: polyethylene vs. aluminium vs. four coil topologies.
* Finding: the 15–32 % SPE reductions of v0.5 were skin-proxy effects; at BFO depth a 100 MJ coil
  around a 1 m habitat gives 5–7 % (9 % optimised), 50 % costs ~1 GJ and 60 t, and no topology
  reaches 90 % below 10 GJ, while 2 g/cm² of polyethylene (0.26 t at 1 m, 4 t at 4 m) gives 39 % and
  10 g/cm² gives 81 %.

## Done in v0.7.0 (material response)
* `simulation/nuclear.py`: Letaw (1983) proton–nucleus and PDG pp inelastic cross sections, tested
  against 25 EXFOR points; survival along the slowing-down path; interaction profile.
* `simulation/secondaries.py`: thick-target neutron yields (Tesch via NCRP 144, Kurosawa for ions),
  the slab identity, ICRP 74 H*(10) coefficients, shell and coil-pack source geometry.
* Absolute dose equivalent with Q(L) per sub-layer; `simulation/benchmarks.py` with the BRYNTRN slab
  tables and the OLTARIS / BRYNTRN+CAM phantom series; `simulation/material_response.py` (experiment
  11), figures 17–18, report section.
* BON2020 LIS shapes for Z = 1–28 with AMS-02 normalisation and effective force-field potentials
  per epoch, validated on ACE/CRIS, AMS-02, PAMELA, BESS; `dose_weighted_transmission(model="bon2020", species="all")`.
* Findings: nuclear physics moves the 25–50 % polyethylene costs by < 5 %, the 90 % cost by −12 %/+17 %;
  the primary-only model matches BRYNTRN to 1 g/cm² and loses 2.7× by 20 g/cm² (secondary protons);
  the coil pack returns 0.4–2 neutrons per intercepted GeV proton into the habitat, so interception
  stops being free shielding above ~3 T m and is a net source above ~6 T m.

## Done in v0.8.0 (the crossover)
* `simulation/crossover.py` (experiment 12): exact-scaling crossover radius s* = M_coil(1 m)/M_shell(1 m)
  per dose target, peak-field floor s_min, two coil families (simulated rings; idealised spherical
  toroid `SphericalToroidField` with exact energy and Störmer transmission), three GCR response
  estimates (field-only proxy, with conductors and neutrons, MAARSS-anchored), passive GCR response
  from published transport-code depth curves (`benchmarks.GCR_DEPTH_CURVES`), SPE crossover, figures 19–20.
* Finding: the ring topologies of experiments 7–11 need 10–200× the energy of an enclosing toroidal
  field for the same equivalent cutoff (they leave 45 % of the sky open), so the earlier "nothing at
  100 MJ" and "1 GJ for 50 % SPE" verdicts were topology statements. With the enclosing field and the
  SR2S Geant4 field-only response, a magnet system becomes lighter than a polyethylene shell for the
  same point-dose GCR reduction at habitat radii of ~160 m (25 %) to ~600 m (50 %) with built-magnet
  specific energies (17.5 MJ/t), or 17–63 m at three times the virial bound; only magnets reach
  reductions above the passive floors (point dose: Al 53 %, PE 75 %; effective dose: 32 % / 45 %). For
  the Oct 1989 SPE at 1 m the toroid needs 120 MJ for 50 % of the BFO dose (9× less than the capped
  ring), still 18× the mass of 3 g/cm² of polyethylene; crossover at ~20 m.

## Done in v0.9.0 (the floor and the niches)
* `simulation/bounds.py` (experiment 13): the Cauchy–Schwarz energy floor of any static shield
  (E ≥ c·2π(BL)² r_in r_out/(μ₀L), attained by a 1/r² profile of uniform magnitude), the hairy-ball
  statement on polar openings, three Störmer-simulated spherical profiles (`SphericalToroidField`
  `profile=` ampere / graded / uniform), the exact transmission of an infinite uniform slab for
  isotropic flux, efficiency tables for every design and MAARSS, the floor crossover with a dual-use
  credit, three habitat scenarios, figure 21.
* Finding: the Ampère toroid stores 1.9× the floor for its bending power (grading the radial profile
  buys 4 %, removing the 1/sin θ buys 1.5×), but the dose-equivalent cutoff of any spherical shell is
  only 0.5–0.7 of its bending power (an infinite slab gives 1.1–1.6: convex targets are harder), so
  the attainable field sits 3–4× above the floor and within 1.4–1.9× of the toroid of experiment 12.
  Even the ideal field is heavier than a polyethylene shell below ~15 m of habitat radius at built
  specific energies (1.6 m at 3× the virial bound): there is no large topological gain left, the
  crossover scale is set by the cutoff softness of a convex target and by MJ/t.
* `simulation/belts.py` (experiment 14): trapped protons for five orbits (AP-8 spectra transcribed in
  `benchmarks.TRAPPED_PROTON_SPECTRA` from ECSS/Sawyer–Vette, Lauenstein & Barth 2005, Watts & Wright
  1976, Huston 2013; docs/literature/trapped_protons.md), dose equivalent behind a 1 g/cm² hull,
  aluminium shell vs the spherical toroids, absolute check of the aluminium side against the 1976
  dose–depth table (0.65–0.77 of it between 1 and 30 g/cm², flat), figure 22.
* Finding: the small-scale niche does not exist. Behind a thin hull the dose is carried by 40–60 MeV
  protons (1 T m) in every orbit, so the toroid needs ~2 T m (55–86 MJ per metre of radius) for 50 %,
  while 0.7–5 g/cm² of aluminium does the same: the magnet is lighter only beyond 60–275 m at the
  AMS-02 specific energy (2.2 MJ/t) and 8–35 m at 17.5 MJ/t. A toroid has no torque in the
  geomagnetic field, but it is still a habitat-scale device.

## Next engineering milestone (proposed): secondary protons and a real transport check
1. **Secondary protons / knock-on nucleons** in the passive branch: a one-generation straight-ahead
   cascade (production spectrum from thick-target data or a Geant4 run) would close most of the
   20–30 g/cm² gap against BRYNTRN.
2. **One Geant4 or PHITS run** of the reference geometry (shell + coil pack) for Oct 1989 and a GCR
   solar minimum, to calibrate the neutron source term and the pack yield instead of bounding them.
3. **Neutron attenuation and moderation** in the shell (hydrogenous materials moderate; the 20 g/cm²
   aluminium minimum of HZETRN should appear).
4. **A real meridional-coil toroid** (finite N racetrack or D-shaped coils with conductors) to measure how
   far an engineered toroid sits above the spherical-toroid field in energy, and to give the crossover
   its interception and structure-secondary terms; then Pareto fronts in dose reduction vs. mass at
   3–10 m habitat scale with the corrected interception credit.

## Later
* Vectorised DOP853 (batch of particles) or a C/Numba kernel for the Biot-Savart sum.
* Jupyter notebooks reproducing each figure.
* Comparison with published active-shielding studies for the same geometry.
