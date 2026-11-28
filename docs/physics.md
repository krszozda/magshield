# MAGSHIELD: physical model and numerical methods

This document separates four things that are easy to conflate:

| Layer | What it is | Where in the code |
|---|---|---|
| **Mathematical model** | Relativistic point charge in a static, externally prescribed field. No radiation reaction, no self-fields, no collisions, no material interaction. | `simulation/physics.py`, `simulation/magnetic_field.py` |
| **Numerical simulation** | Adaptive Runge-Kutta integration of that model with controlled error. | `simulation/integrator.py` |
| **Numerical validation** | Comparison of the simulation against closed-form solutions of the *same* model. | `tests/`, `results/validation_report.md` |
| **Experimental validation / engineering feasibility** | Not part of this repository. Nothing here has been compared with measurements, and no spacecraft shield is designed or claimed. | – |

## 1. Units and constants

SI units internally. Energies entered in MeV are converted with 1 eV = 1.602 176 634e-19 J (exact). Constants are CODATA 2018 (`simulation/constants.py`).

## 2. Relativistic kinematics

For rest mass *m*, momentum **p**, Lorentz factor γ:

```
γ      = sqrt(1 + |p|² / (m c)²)
v      = p / (γ m)
E_tot  = γ m c² = sqrt((p c)² + (m c²)²)
T      = E_tot − m c²                       (kinetic energy)
|p|    = sqrt(T² + 2 T m c²) / c            (inverse)
```

`kinetic_energy_from_momentum` uses the algebraically identical form
`T = (pc)² / (sqrt((pc)² + (mc²)²) + mc²)` to avoid catastrophic cancellation at low momentum.

Reference values for the 10 MeV proton (computed, see `validation_report.md`):
pc = 137.35 MeV, γ = 1.01066, β = 0.14484, rigidity p/e = 0.4582 T·m.

## 3. Equation of motion

Lorentz force in momentum form (no implicit solve for γ, |v| < c guaranteed):

```
dr/dt = p / (γ(p) m)
dp/dt = q (E(r) + v × B(r))
```

In a pure magnetic field the force is perpendicular to **v**, so |**p**|, γ and T are exact
invariants. Their numerical drift is therefore a direct error indicator and is reported for every run.

## 4. Analytical references used for validation

Uniform **B** = B ẑ, momentum component perpendicular to **B** is p⊥:

```
Larmor radius            r_L = p⊥ / (|q| B)             (exact relativistically)
Cyclotron frequency      ω_c = |q| B / (γ m)
Period                   T_c = 2π / ω_c
Gyro-centre              r_c = r_0 + (p × B̂)/(q B)   → for q>0, v ∥ +x, B ∥ +z: (0, −r_L)
```

Deflection after arc length *s*: θ = s / r_L (mod 2π).

## 5. Magnetic field models

### 5.1 Uniform field
`B(r) = B₀`. Exact, used for all analytical checks.

### 5.2 Circular current loop (Biot-Savart)

For a thin loop of radius *R*, current *I*, parametrised by azimuth φ:

```
B(r) = (μ₀ I / 4π) ∮ dl' × (r − r') / |r − r'|³
r'(φ) = R (cos φ, sin φ, 0),   dl' = R (−sin φ, cos φ, 0) dφ
```

The integral is evaluated with the composite midpoint rule on *N* equal segments. For a
2π-periodic analytic integrand the midpoint/trapezoidal rule converges exponentially,
roughly as exp(−N d/R) where *d* is the distance to the wire. Measured for N = 360:
2e-14 relative error at d = 0.1 R, 3e-7 at 0.05 R, 6e-3 at 0.02 R; N = 1440 gives 6e-12 at 0.02 R.
Rule of thumb: N ≳ 25 R / d_min.

**Singularity.** The thin-wire field diverges as 1/d. We regularise with a finite conductor
radius *a*: |r − r'|³ → (|r − r'|² + a²)^{3/2}. For d ≫ a the correction is O(a²/d²); inside the
conductor the field is finite but *not* the exact internal field of a wire. Trajectories passing
inside the conductor are physically meaningless (the particle would hit the coil), so this
region is only a numerical safeguard.

**Validation references** (implemented in `CircularCurrentLoop`):
* on-axis: `B_z(z) = μ₀ I R² / (2 (R² + z²)^{3/2})`;
* exact off-axis solution with complete elliptic integrals K(k²), E(k²) (Smythe 1950):
  ```
  k²    = 4 R ρ / ((R+ρ)² + z²)
  B_z   = μ₀ I / (2π sqrt((R+ρ)²+z²)) · [ K + (R² − ρ² − z²)/((R−ρ)²+z²) · E ]
  B_ρ   = μ₀ I z / (2π ρ sqrt((R+ρ)²+z²)) · [ −K + (R² + ρ² + z²)/((R−ρ)²+z²) · E ]
  ```
* far field: magnetic dipole with m = I π R² n̂.

A loop with arbitrary centre and axis is handled by a rigid transformation; superposition of
several sources is provided by `SuperposedField` (Maxwell's equations are linear in the sources).

### 5.3 Coil assemblies

* **Helmholtz pair** (`helmholtz_pair`): two loops of radius R at z = ±R/2, each carrying I.
  Centre field (4/5)^{3/2} μ₀ I / R, with ∂²B_z/∂z² = 0 at the centre (measured flatness < 2e-4 at
  0.1 R). In the mid-plane z = 0 the field is purely axial by symmetry.
* **Solenoid** (`solenoid`): n_turns discrete loops spread uniformly over length L. On axis it
  converges to the continuous-sheet formula
  `B_z = (μ₀ n I / 2) [ (z+L/2)/√((z+L/2)²+R²) − (z−L/2)/√((z−L/2)²+R²) ]`
  (measured < 5e-3 with 60 turns over 3 m) and to μ₀ n I for a long solenoid.

## 6. Numerical integration

`scipy.integrate.solve_ivp`, method **DOP853** (Dormand-Prince 8(5,3), explicit, adaptive).

Why: the system is smooth and non-stiff; an 8th-order method reaches 1e-10 relative accuracy with
few force evaluations, and each Biot-Savart evaluation costs O(N). Dense output gives smooth plots
and accurate closest-approach distances; event location gives exact hit/exit points.

Trade-off: DOP853 is not symplectic. Energy is conserved to the tolerance, not exactly
(measured drift 1e-10 at rtol = 1e-10 over ~2 gyro-periods). For integrations over ≫10⁴ periods a
Boris pusher would be the better choice; that is listed in the roadmap.

**Tolerances.** Positions (~1 m) and momenta (~1e-19 kg·m/s) differ by ~20 orders of magnitude, so
`atol` is a vector: `[atol_r]*3 + [atol_p_rel · |p₀|]*3`, defaults 1e-9 m and 1e-10, with
rtol = 1e-10. `experiments.convergence_study` tightens rtol from 1e-4 to 1e-12 and shows the Larmor
error and energy drift decreasing monotonically to ~1e-13.

**Event detection caveat.** `solve_ivp` evaluates event functions only at step end-points. A
straight 10 MeV proton track in zero field is integrated in 3 steps and would jump over a 0.5 m
sphere without a sign change. The simulator therefore caps the step so that a particle cannot
travel more than half the smallest event feature (protected region, coil conductor) per step.

### 6.1 Boris pusher (`BorisSimulator`)

For ensembles and long integrations the platform provides a relativistic Boris pusher,
vectorised over particles (one species per call). One step of length dt (drift-kick-drift,
synchronised **r** and **p**):

```
r½  = r + v(p) dt/2
p⁻  = p + q E(r½) dt/2
t   = q B(r½) dt / (2 γ(p⁻) m),      s = 2t / (1 + |t|²)
p'  = p⁻ + p⁻ × t
p⁺  = p⁻ + p' × s                     (exact rotation of p⁻ about B)
p'  = p⁺ + q E(r½) dt/2
r'  = r½ + v(p') dt/2
```

Properties (verified in `tests/test_boris.py`):
* in a pure magnetic field |**p**| is conserved to round-off at every step, for any dt
  (measured drift 1e-15 over 2000 gyro-periods, no secular growth);
* the rotation angle per step is 2 arctan(ω dt/2) instead of ω dt, i.e. the gyro-frequency is
  under-estimated by a relative (ω dt)²/12 (measured);
* because the displacement per step is (v_old + v_new) dt/2 = |v| dt cos(θ/2), the polygonal
  orbit has radius |v| dt cos(θ/2) / (2 sin(θ/2)) = |v|/ω = r_L *exactly* in a uniform field
  (measured 1e-15; the classical staggered leapfrog form has r_L √(1 + (ω dt/2)²) instead);
* in non-uniform fields the error is second order in dt; against DOP853 (rtol 1e-11) a 20 m,
  70° trajectory in a Helmholtz field agrees to < 1 mm at 64 steps per period.

Time step per particle: dt = min(T_c(|B_local|)/steps_per_period, step cap, dt_max), where the
step cap limits the path per step to half of max(smallest feature size, distance to the nearest
feature), so no feature can be skipped and particles far from everything take large steps.
Events (hit, coil hit, escape) are located by bisection on the straight chord of the step; the
closest approach to the protected region is refined by golden-section search on the chord. The
chord deviates from the true arc by ~chord²/(8 r_L) ≈ 1e-3 r_L at 64 steps per period.

Cost: 41 planar protons in the Helmholtz field take 0.05 s with Boris versus ~4 s with DOP853
(the DOP853 cost is dominated by the conductor step cap). DOP853 remains the reference
integrator for the validation suite.

### 6.2 Coil conductor as absorber

A coil pack has a finite cross-section (`wire_radius`, 5–10 cm in the experiments). Outside it
the thin-wire Biot-Savart field is exact (Ampère); inside, the kernel is clamped and the value is
not physical. Both simulators therefore stop a particle at the conductor surface with status
`coil_hit`. A single loop's own equatorial plane is blocked by its ring, which is why the planar
fan experiment uses the mid-plane of a Helmholtz pair (purely axial field, no conductor).

## 7. Isotropic launch and statistics

For a homogeneous isotropic flux, particles are launched from a sphere of radius R_launch with
positions uniform on the sphere and directions cosine-weighted about the inward normal
(cos θ = √ξ₁, φ = 2π ξ₂). A concentric sphere of radius r_p then intercepts exactly the fraction
(r_p / R_launch)² of the particles in the absence of a field; this is verified by the tests and
reported for every run as the Monte-Carlo baseline next to the analytical value. Hit counts are
reported with 95 % Wilson confidence intervals; differences inside the intervals are not
significant.

Liouville's theorem constrains what any static magnetic field can do to such a flux: the
phase-space density is conserved along trajectories, so the directional intensity at the
protected sphere from any direction that connects to infinity equals the external intensity.
A field can only *forbid* directions (Störmer cones); it cannot thin the allowed ones. A single
loop or Helmholtz pair leaves the directions along its axis allowed at every rigidity (field
lines enter the centre through the openings), which bounds the achievable reduction. The
hit-latitude histogram of experiment 4 is the diagnostic for this: an exclusion band at low
latitude would indicate forbidden cones; at the field strength used none is visible yet.

### 7.1 Allowed-direction solver by time reversal (`simulation/stormer.py`)

Reversing the velocity does not retrace a charged-particle path (q **v** × **B** flips sign); the
reversed path is followed by a particle of *opposite charge*. The solver therefore launches
antiprotons outward from the protected surface, with points uniform on the sphere and directions
cosine-weighted (the flux measure). Outcomes: reaching the escape radius (where |B| r < 2 % of the
rigidity) means the forward proton arriving from that direction is **allowed**; re-entering the
body, entering a conductor, or exceeding the step budget (trapped) means **forbidden**. By
Liouville the transmission of the omnidirectional flux is the allowed fraction. One trajectory per
sample, no wasted particles, and the statistical error is that of the sample count only.

Validation (`tests/test_stormer.py`, experiment 6): for an ideal dipole with an absorbing sphere
(Earth-like, M = 8e22 A m², r = 6371 km) the simulated vertical cutoff lies at or just above
Störmer's closed form at every latitude, and the full arrival-direction map at the equator never
allows a direction inside the Störmer cone. The remaining disagreement is the **penumbra**:
directions the cone allows but whose trajectories intersect the body. The east-west asymmetry has
the sign expected for this dipole's orientation (the mirror image of the Earth's).

### 7.2 GCR weighting (`simulation/gcr.py`)

Galactic proton spectrum from the force-field approximation (Gleeson & Axford 1968) with the
Burger et al. (2000) local interstellar spectrum as parametrised by Usoskin et al. (2005), modulation
potential φ = 0.55 GV by default. The reported figure is the **flux-weighted transmission**: the
fraction of the proton flux between 10 MeV and 100 GeV that reaches the protected sphere, with
T(R) interpolated in log rigidity between the computed points. Protons only; no dose weighting.

### 7.2a Heavier nuclei and the dose-equivalent proxy

The trajectory of a particle in a static magnetic field depends only on position and rigidity
(d**p̂**/ds = (q/p) **p̂** × **B**), so the transmission curve T(R) computed with protons applies to
every ion at the same rigidity. At equal kinetic energy per nucleon an ion's rigidity is (A/Z) times
the proton's: 2.0 for He, 2.15 for Fe. Heavy ions are therefore *harder* to exclude than protons.

Species spectra use the proton LIS shape per nucleon scaled by an abundance ratio, with modulation
energy Φ = (Z/A) φ per nucleon. The abundance ratios (He 0.11, C and O 2.5e-3, Fe 3e-4 relative to
H by number near 1 GeV/n) are **approximate inputs**, consistent with the commonly quoted
"~88 % H, ~11 % He, ~1 % heavier", and every dose figure is reported with all Z ≥ 2 abundances
halved and doubled. Replace them with a proper model (Badhwar–O'Neill 2020, CREME) before any
absolute statement.

Abundance update (25 Nov 2026): the ratios now come from the AMS-02 rigidity spectra converted to equal energy
per nucleon at 1 GeV/n (He 0.11, C 3.2e-3, O 3.0e-3, Ne 4.8e-4, Mg 5.8e-4, Si 4.3e-4, Fe 2.2e-4 relative to H,
±10 %; see `docs/literature/gcr_weighting_inputs.md`). Two checks against published numbers are built in and
printed in every validation report: (i) the free-space dose-equivalent shares by charge group against
NASA/TP-2003-210792 (our proxy: H 5 %, He 5 %, Z=3–10 27 %, Z=11–20 29 %, Fe 34 % vs 8 / 3 / 19 / 35 / 22 %;
the missing N, S, Ca, Ni carry ~15 % there); (ii) sharp rigidity cutoffs taken from the MAARSS tables against
their HZETRN dose-equivalent reduction (0.9 GeV proton cutoff: proxy 48 % vs MAARSS 34 %; 3.5 GeV: 82 vs 80 %;
7.8 GeV: 93 vs 92 %). The proxy is therefore a fair comparator above ~2 GeV cutoff and somewhat pessimistic
below it, where MAARSS's 5.1 g/cm² hull already removes the low-energy particles the proxy still counts.

Dose per particle is proportional to the LET, computed from the Bethe formula in water
(K Z²/β² [ln(2mₑc²β²γ²/I) − β²], I = 75 eV; 10 MeV proton 4.60 keV/µm vs NIST 4.57, 1 GeV/n Fe
149 keV/µm). The ICRP 60 quality factor Q(L) = 1 (L < 10), 0.32L − 2.2 (10–100), 300/√L (> 100
keV/µm) converts to dose equivalent. The **dose proxy** is the LET × Q weighted, species-summed
transmission: a free-space, thin-target quantity with no fragmentation, no shielding material and
no secondaries, meant to compare configurations, never to state an absolute dose. Iron dominates
it (LET ∝ Z², Q ≈ 20), which is why the proxy is reduced even less than the proton flux.

### 7.2a′ Solar particle events

Solar energetic protons are soft (tens to a few hundred MeV, rigidity 0.5-2 T m), close to where metre-scale
coils have their cutoff, so the SPE case is the one where deflection does measurable work - at the skin.
Section 7.5 shows that the part a 1 T m coil removes is the part 5 g/cm² of tissue removes anyway. The weighting uses
King's (1974) exponential fit of the August 1972 event, N(>E) = 7.9e9 exp((30 − E)/26.5) cm⁻², 10 MeV to
1 GeV, isotropic, protons only, LET × Q(L) weighted; an exponential-in-rigidity form with adjustable R₀ is
provided for other events. Caveats: the 1972 spectrum is harder than the fit above ~200 MeV, real events
are anisotropic early on, and the alpha component is ignored.

The Band-function spectra of the 1956–2005 events and the BFO-depth proxy are in section 7.5.

### 7.2a″ Field inside the habitat

Every design reports the maximum, mean and centre |B| inside the protected sphere. ICNIRP (2009) static
field ceilings are 2 T for occupational exposure (8 T controlled) and 0.4 T for the general public; a
dipole-like coil around the habitat puts the crew in tesla-level fields for months, a toroid leaves the
centre nearly field-free. This is a design constraint, not a radiation metric.

### 7.2b Coil interception bracket

Particles entering the coil pack are stopped in the default model. Because the secondaries they
would produce are not modelled, each reference-energy design point is also run with a
*transparent* conductor (particles pass through; the clamped field inside the conductor is not
physical). The two give a lower and an upper bound on the transmission; configurations whose
reduction comes mostly from interception show a wide bracket.

### 7.3 Stored energy, peak field and the virial bound (`simulation/inductance.py`)

E = ½ Iᵀ L I with the self-inductance μ₀R[ln(8R/a) − 7/4] of each loop (uniform current density)
and Neumann-formula mutual inductances on the same segment discretisation as the field; validated
against the elliptic-integral closed form for coaxial loops to 1e-9. The peak field on the conductor
surface is evaluated with a fine Biot-Savart discretisation (N ≥ 25 R/a). The virial theorem gives a
lower bound on the structural mass, M ≥ (ρ/σ) E (tension-only; Moon 1982), quoted for σ/ρ = 1e5 J/kg
(steel) and 5e5 J/kg (carbon composite). Built magnets weigh 3–8× the virial bound: complete LTS systems reach
1–7 MJ/t, the CMS cold mass and the SPARC TFMC ≈ 11 MJ/t, the SPARC TF design 17.5 MJ/t, and the only
space-qualified superconducting magnet (AMS-02) 2.2 MJ/t; multi-metre coils are hoop-stress limited to ~1–5 T on
the conductor whatever the HTS current density (`docs/literature/engineering_limits.md`). The code reports both
the virial floor and empirical magnet masses at 4 / 11 / 17.5 MJ/t, and flags peak fields above 5 T.
Topologies are compared at **equal stored energy**: since
B is linear in the currents and E quadratic, a geometry evaluated once is rescaled by √(E/E₀).

### 7.4 Grid field (`simulation/grid_field.py`)

For multi-coil assemblies the field is sampled once on an 81³ Cartesian grid (±5 m) and
interpolated trilinearly inside; outside the grid the exact field is used, and obstacle distances
stay exact. The transmission with the grid is compared with the exact field for one case in every
run (`validation_report.md`).

### 7.5 The SPE shelter study (`simulation/passive.py`, experiment 10)

**Event spectra.** Besides the King (1974) exponential, the large events are represented by the
Tylka–Dietrich Band function in rigidity (parameters from Raukunen et al. 2018, Table 2; see
`docs/literature/spe_and_passive_inputs.md`):

$$J(>R)=J_0R^{-\gamma_1}e^{-R/R_0}\ (R\le R_1),\qquad J(>R)=J_0R^{-\gamma_2}R_1^{\gamma_2-\gamma_1}e^{\gamma_1-\gamma_2}\ (R>R_1),\qquad R_1=(\gamma_2-\gamma_1)R_0,$$

with $R$ in GV and $J$ in protons cm$^{-2}$; the function and its first derivative are continuous at
$R_1$. The differential fluence in energy is $dN/dE=-\,dJ/dR\cdot dR/dE$ with
$dR/dE=(E+E_0)/(1000\sqrt{E(E+2E_0)})$ GV/MeV. The sum of the GLE and ESP (shock) components is
used for the 1989 and 2003 episodes. Checks: GLE 24 reproduces King's $N(>30\,\mathrm{MeV})=7.9\times10^9$
to 0.7 %; the October 1989 sum gives $N(>30)=4.2\times10^9$ and $N(>100)=4.5\times10^8$ cm$^{-2}$.

**Two dose proxies.** Both weight a proton by the energy it deposits in a layer of water times $Q$
of its mean LET in that layer. The skin proxy uses the first 0.1 g/cm² (1 mm) at the habitat
boundary; the BFO-depth proxy first slows the proton through 5 g/cm² of water (the blood-forming
organs set the SPE limits) and uses the next 1 g/cm²; protons that stop before the layer weigh zero.
For fast protons the deposit is LET × layer, so both proxies scale like the thin-target GCR proxy;
the layer deposit, rather than the point LET, keeps the weight bounded and continuous for protons
that stop inside or just beyond the layer (the point LET diverges there and produced spurious
spikes in the slab curves). Consequence that drives the whole study: a sharp magnetic
cutoff at 1 T m (47 MeV) removes ~97 % of the skin proxy of these soft events and **0 %** of the
BFO proxy, because 5 g/cm² of tissue already stops protons below 81 MeV. Magnets in the 1 T m class
shelter the skin, not the marrow.

**Passive slab.** Bethe electronic stopping power without shell, density or Barkas corrections,
$S=K\,(Z/A)\,\beta^{-2}[\ln(2m_ec^2\beta^2\gamma^2/I)-\beta^2]$, CSDA range by integrating $1/S$ from
0.2 MeV; checked against NIST PSTAR for polyethylene, water and aluminium (stopping power within
1.6 %, range within 2.6 %, 10–1000 MeV; sub-1 % for CH₂ above 20 MeV). A slab of areal density
$t$ at normal incidence maps $E_\mathrm{in}\to E_\mathrm{out}$ through $R(E_\mathrm{out})=R(E_\mathrm{in})-t$
(stopped if negative); the dose proxy behind the slab uses $E_\mathrm{out}$, so a slowed proton
counts more than it did outside (Bragg rise), which is why the dose proxy falls more slowly than the
fluence. The shell mass is that of a closed spherical shell of thickness $t/\rho$ around the habitat.
No nuclear interactions, no secondaries, no oblique paths (a real shell attenuates more).

**Scaling law.** For a static field, if every length of a coil system (including the protected and
conductor radii) is multiplied by $s$ and every current by $k$, Biot–Savart gives
$\mathbf B(\mathbf x)=(k/s)\,\mathbf B_1(\mathbf x/s)$ and the trajectory equation
$d\hat{\mathbf p}/d\ell=(1/R)\,\hat{\mathbf p}\times\mathbf B$ becomes, in the reference coordinates,
$d\hat{\mathbf p}/d\ell_1=(k/R)\,\hat{\mathbf p}\times\mathbf B_1$: a particle of rigidity $R$ follows
the similar trajectory of a reference particle of rigidity $R/k$. The stored energy is
$E=\tfrac1{2\mu_0}\!\int\!B^2dV=k^2 s\,E_1$. Hence each geometry has one universal transmission curve
$U(\rho)$, $\rho=R/k$, and

$$T(R;\,s,E)=U\!\left(R\sqrt{sE_1/E}\right),\qquad B_\mathrm{peak},B_\mathrm{habitat}\propto\sqrt{E/(s^3E_1)}.$$

A habitat $s$ times larger at the same stored energy therefore sees the field of a $1$ m habitat at
energy $E/s$; the magnet mass at fixed $E$ is scale-free, while a material shell grows as $s^2$.
The law is checked numerically every run (`scaling_check`: energy ratio, peak-field ratio and
sample-by-sample transmission agreement between the reference and a ×2 system) and in
`tests/test_spe_shelter.py`.

### 7.6 Material response: nuclear removal, secondary neutrons, benchmarks (`simulation/nuclear.py`, `secondaries.py`, `benchmarks.py`, experiment 11)

Experiment 10 compared the two branches *like with like*: Bethe slowing down only, no nuclear
physics on either side. v0.7.0 adds the three pieces every published study says decide the
answer, each as a bounded, sourced term rather than a transport code.

**Absolute dose.** The depth proxies become absolute: the dose equivalent in the water layer
behind the tissue depth is $H = \int J(E)\,\sum_i \Delta E_i(E)\,Q(L_i)\,dE \cdot 1.602\times10^{-10}\,\mathrm{Gy\,g\,MeV^{-1}} / \ell$,
with the layer split into 10 sub-layers so that $Q(L)$ follows the rising LET of a stopping proton
($H/D \approx 1.08$ at BFO depth for a proton event; BRYNTRN with its proton column gives 1.00,
phantom calculations with target fragments 1.4). For a detector at the centre of a spherical shell
every ray crosses the same areal density, so this equals the normal-incidence slab result of
1-D transport codes.

**Inelastic removal.** Protons are removed along their own slowing-down path with
$P(t) = \exp[-\int_0^t \Sigma(E(x))\,dx]$, $\Sigma = \sum_i n_i\sigma_i$ per g/cm². $\sigma_{pA}$ is the
Letaw–Silberberg–Tsao (1983) parametrisation, $45A^{0.7}[1+0.016\sin(5.3-2.63\ln A)]\,[1-0.62e^{-E/200}\sin(10.9E^{-0.28})]$ mb,
checked in `tests/test_nuclear_data.py` against 25 EXFOR table values (p + C, O, Al, Fe, Cu,
40 MeV–3.7 GeV) within 10 % above 100 MeV and 25 % below; $\sigma_{pp}$ is PDG total minus
elastic, zero below the pion threshold. Interaction lengths at 10 GeV come out within 15 % of the
PDG table (CH₂ 78.5, Al 107, Cu 137 g/cm²). The mean free path of a 200 MeV proton is ~110 g/cm²
in both CH₂ and Al, so removal is a 5–20 % effect for shelter thicknesses — and it *helps* the shell.

**Secondary neutrons, a source term.** Neutrons produced in a slab are counted with published
thick-target yields $Y(E)$ (Tesch 1985 as digitised from NCRP 144, C / Al / Cu–Fe / Pb; $\propto E^2$
below 500 MeV, $\propto E^{0.85}$ above 1 GeV; anchors Wallace & Sondhaus 1962, Lott 1998, Carpenter's
formula) through the exact identity $Y_{\rm slab}(E_0,t) = Y(E_0) - P(t)\,Y(E(t))$, so no
per-collision multiplicity is assumed. Composites: CH₂ = 0.75 × carbon (carbon mass fraction ×
range ratio), water ≈ carbon. For a closed shell with isotropic emission the neutron fluence at the
centre equals the neutrons produced per cm² of shell (every element contributes $S\,dA/4\pi r^2$ and
the area is $4\pi r^2$). Dose: $H^*(10)/\Phi$ of ICRP 74 at 2 MeV (evaporation, 413 pSv cm²) and
20 MeV (cascade, ~500 pSv cm²) bracket the coefficient. No attenuation, no moderation, no
secondary protons: the term is an **upper bound** that is meaningful at shelter thicknesses
(≤ 20 g/cm²) and over-predicts far behind thick slabs.

**Benchmarks** (`simulation/benchmarks.py`, transcribed from `docs/literature/transport_benchmarks.md`).
Against the only published slab/5-cm results (BRYNTRN, Townsend et al. 1988, Aug 1972), the
primary-only absorbed dose is 0.72 of the published value at 1 g/cm² of water or Al — an offset
present before any nuclear physics can act, i.e. the input spectrum (the TM's is not reproduced) —
and falls to 0.27 at 20 g/cm² and 0.17 at 30 g/cm²: the growing deficit is the secondary *protons*
that BRYNTRN transports and this model does not. Against the phantom calculations (OLTARIS,
Townsend et al. 2018, same Band parameters as ours for Oct 1989; BRYNTRN+CAM, Wilson et al. 2004)
the organ-averaged BFO level is 1.6–1.9× below the 5-cm proxy (body self-shielding, a constant
geometry factor), while the *depth dependence* relative to 5 g/cm² is bracketed by the
[primary + removal, + neutrons] pair at every published thickness ≤ 20 g/cm² (`tests/test_material_response.py`).

**The coil pack as a thick target.** The absorbing-conductor runs of experiments 7–10 count every
proton stopped in the pack as removed. Experiment 11 asks what comes back. The time-reversed
trajectories give the hit point of each intercepted sample; a stopped proton of energy $E$ yields
$Y_{\rm Cu}(E)$ neutrons (Tesch), emitted isotropically, of which the fraction
$\tfrac12[1-\sqrt{1-(r_p/d)^2}]$ enters the habitat. Because both the removed protons and the returned
neutrons enter a convex body, their fluences inside it are in the same ratio as their numbers, so
$$\frac{H_{\rm neutrons}}{H_{\rm removed}} = Y(E)\,\bar v\,\frac{h_n}{h_p(E)},\qquad
\text{credit} = 1 - \frac{H_{\rm neutrons}}{H_{\rm removed}},$$
with $h_p = L\,Q(L)\times1.602\times10^{-10}$ (the GCR proxy weight in pSv cm²) and $h_n = H^*(10)/\Phi$.
For GCR ions the yield is bracketed by Kurosawa's formula (> 5 MeV, forward hemisphere,
100–800 MeV/n, continued above with the proton energy law) and $A\times Y_p(E/n)$. The GCR
dose-proxy weighting then compares three transmission curves per topology: absorbing (the
experiment 7–8 convention), transparent (deflection only), and absorbing + secondaries,
$T_{\rm eff}(R) = T_{\rm abs}(R) + f_c(R)\,H_{\rm neutrons}/H_{\rm removed}$.

**GCR spectra, Z = 1–28.** The Badhwar–O'Neill 2020 LIS shapes $\beta^\delta(T+m)^{-\gamma}$ (NASA/TP-2019-220419
Table B1, T and m in GeV) are used for all 28 elements, each normalised to AMS-02 at 10 GeV/n
(H, He, C, O, Fe anchors; the others by the printed $j_0$ times the anchor factor interpolated in Z).
The printed equation does not give the stated units (a species-dependent factor ~10⁴ is missing),
so only the shapes are taken. Modulation is the force-field closed form with *effective* potentials
fitted by us to the measured low-energy fluxes: 0.45 GV (2009–10 minimum), 0.55 (1997–98 ≈ 1977),
1.10 (2001–03 maximum), 0.65 (AMS-02 2011–18). Validation (`gcr.bon_validation_table`): C, O, Si at
0.12–0.46 GeV/n within 10 % at all three ACE/CRIS epochs, Mg −28 %, Fe +10–50 %, He/C/O at 1 GeV/n
within 10 %, protons at 1 GeV 20–35 % low (the BON shapes were fitted with a Fokker–Planck transport;
a single force-field potential cannot serve H and Fe at once). The 2009/1997 ratio for C–Fe at
0.2 GeV/n is 1.3 (Mewaldt et al. 2010: 1.20–1.26). The dose-weighted transmission of a sharp 1 T m
cutoff changes by < 0.002 between the old 8-species abundance model and BON2020 with 28 elements —
the topology conclusions never depended on the spectrum.

### 7.7 The crossover: coil systems scale as $r$, shells as $r^2$ (`simulation/crossover.py`, experiment 12)

Experiments 10–11 priced both branches at 1–4 m. The similarity law of 7.5 makes the general
question analytic. Scale a coil system geometrically by $s$ (all lengths, including the protected
radius) and its currents by $k$: the transmission curve is $U(R/k)$, independent of $s$, the stored
energy is $E = k^2 s E_1$ and every field is $k/s$ times the reference. A dose-reduction target
therefore fixes $k$, after which any mass model proportional to $E$ (built-magnet specific energies
4–17.5 MJ/t, or multiples of the virial bound) grows **linearly** with the habitat radius, while a
closed shell of fixed areal density grows as $4\pi s^2 t$. The two cross at
$$s^* = M_{\rm coil}(1\,{\rm m}) / M_{\rm shell}(1\,{\rm m})\quad[\mathrm{m}],$$
and the coil design has a floor of its own from the peak conductor field,
$B_{\rm peak} = (k/s) B_1 \le B_{\max} \Rightarrow s \ge s_{\min} = k B_1 / B_{\max}$ (5 T here, the
hoop-stress-limited figure of docs/literature/engineering_limits.md). Passive GCR shielding has a
floor no mass can beat (the aluminium dose minimum near 20–45 g/cm², the polyethylene flattening:
docs/literature/gcr_dose_depth.md), whereas a cutoff keeps rising with $k$.

**Two coil families.** (i) The simulated ring topologies of experiments 7–11 (equatorial ring of 8
coils, with and without caps, Helmholtz pair, single loop), with their absorbing and transparent
universal curves and the returned-neutron term of 7.6. (ii) An idealised *spherical toroid*
(`SphericalToroidField`): the azimuthal field of infinitely many meridional coils in a shell
$r_{\rm in} < r < r_{\rm out}$ around the habitat, $B_\phi = \mu_0 NI / (2\pi r \sin\theta)$, zero in
two polar openings of half-angle $\theta_{\min}$ (the "end caps" of every toroidal shield, as a
parameter). Its integrals are exact — stored energy $E = \mu_0 (NI)^2 L\,\ln\cot(\theta_{\min}/2)/(2\pi)$
(checked against a grid integral to 0.1 %), equatorial bending power $\mu_0 NI \ln(r_{\rm out}/r_{\rm in})/(2\pi)$,
peak field at $(r_{\rm in}, \theta_{\min})$ — and its transmission is computed with the Störmer
solver of 7.1 (field only, no conductors). With 8 T m of equatorial bending power in an 8 m shell
around a 3 m sphere it stores 2.6 GJ; the MAARSS six-solenoid array of the same bending power and
dimensions stores 2.46 GJ (test), so the idealisation sits where the engineered designs sit.

**Why the families differ by 10–200×.** The ring of 8 coils covers only the latitudes $|\lambda| < 34°$
as seen from the centre (55 % of the sky); the caps add a dipole-like patch. The dose-weighted
proxy is dominated by GeV rigidities, for which the open directions are simply open, so the
*equivalent sharp cutoff* of the design (the step rigidity whose dose-weighted transmission equals
the design's) climbs slowly with $k$ and the energy for a given equivalent cutoff is 10–200× that of
the enclosing field: at an equivalent cutoff of 4 T m the capped ring needs 18 GJ per metre of habitat
radius, the plain ring 290 GJ/m, the spherical toroid with a shell one radius thick 0.9 GJ/m
(MAARSS: 0.8 GJ/m at 5.3 T m). This reclassifies the experiment-7/8/10 verdicts: "no topology at
100 MJ deflects more than 1 % of the GCR dose" and "50 % of the Oct 1989 BFO dose costs 1 GJ at 1 m"
are properties of the ring family, not of magnetic shielding. The spherical toroid gives 50 % of that
SPE dose for 120 MJ at 1 m (equatorial bending power ~2 T m), nine times less.

**GCR response estimates.** Each design at each $k$ carries: the field-only dose proxy (transparent
conductors); the proxy with absorbing conductors and returned neutrons (ring family); and *anchored*
estimates read from transport-code results (`benchmarks.ACTIVE_ANCHORS`, sources in
docs/literature/active_shield_response.md). The anchors are of two kinds. The MAARSS Table A.3 series
is HZETRN behind a *sharp cutoff* (uniform $B \times L$ slab, no leakage): it is applied at the design's
equivalent sharp cutoff — the step rigidity whose dose-weighted transmission equals the design's — and
is the headline for the ring family, which has no clean bending power. It is a cutoff-only response,
2–20× more optimistic than full geometries above ~10 T m. The SR2S Geant4 results (continuous-coil
toroid, field on / off in the same geometry and material: 22 % at 8 T m, 47 % at 23, 71 % at 100) and
the Hesse-Withbroe 2025 HZETRN2020 solenoid results (vs. the bare vessel: 22 % at 5 T m, 42 % at 10,
61 % at 22, saturating at 63 % because the end caps leak) are indexed by *bending power* and are
applied to the spherical toroids through their equatorial bending power; SR2S is the headline there.
The toroid's own field-only proxy sits 10–18 points above the SR2S field-only curve (35 % vs. 22 % at
8 T m, 65 % vs. 47 % at 23 T m): the expected cost of material, secondaries and the barrel-only
acceptance that the proxy does not have. For the spherical toroid the equivalent cutoff is 0.5–0.8 of
the equatorial bending power once the cutoff exceeds the shell's own scale, against MAARSS's 0.66
(0.915 GeV at 8 T m): oblique entry and the openings cost a third to a half of the nominal bending power.

**Passive GCR response** is not computed with the primary-only model of 7.5–7.6, which has no
fragmentation and under-predicts beyond 20 g/cm² (7.6): it is read from published transport-code
depth curves for aluminium and polyethylene (`benchmarks.GCR_DEPTH_CURVES`, sources and digitisation
notes in docs/literature/gcr_dose_depth.md), normalised to the unshielded value of the same series.
The SPE crossover reuses the experiment-10 equal-reduction table at 1 m and adds the spherical
toroid through its scaled universal curve and the Oct 1989 BFO weighting of 7.2a′.

### 7.8 The energy floor of a static magnetic shield (`simulation/bounds.py`, experiment 13)

Experiment 12 compares designs with each other; this section compares them with a bound that no
design can beat. Confine the field to a spherical shell $r_{\rm in} < r < r_{\rm out} = r_{\rm in} + L$
around the habitat and require a line-of-sight bending power $\int |B|\,dr \ge BL$ along every
radial ray (the shortest path through the shell, hence the binding one; $|B| \ge B_\perp$, so the
requirement is weaker than the deflection actually needs). Cauchy–Schwarz with the volume weight $r^2$,

$$\Big(\int_{r_{\rm in}}^{r_{\rm out}} B\,dr\Big)^2 \le \int B^2 r^2\,dr \int \frac{dr}{r^2}
   = \int B^2 r^2\,dr \;\frac{L}{r_{\rm in} r_{\rm out}},$$

integrated over the covered solid angle $4\pi c$ ($c$ = covered fraction), gives

$$E = \frac{1}{2\mu_0}\int B^2\,dV \;\ge\; c\,\frac{2\pi\,(BL)^2\, r_{\rm in} r_{\rm out}}{\mu_0 L}
   \qquad\text{(the floor)},$$

with equality iff $|B| = BL\, r_{\rm in} r_{\rm out}/(L r^2)$ on every covered ray: a $1/r^2$ radial
profile of the same magnitude in every direction. For $L \to \infty$ the floor tends to
$2\pi (BL)^2 r_{\rm in}/\mu_0$; for $L = r_{\rm in}$ it is twice that. Three consequences:

* The floor is linear in $r_{\rm in}$ at fixed $L/r_{\rm in}$ and quadratic in $BL$, so the
  crossover of 7.7 (magnet $\propto r$, shell $\propto r^2$) exists for the ideal field as well; its
  peak field is $BL\,(1 + r_{\rm in}/L)/r_{\rm in}$, hence $s_{\min} = BL(1 + r_{\rm in}/L)/B_{\max}$.
* A tangential field on a closed surface must vanish somewhere (hairy-ball theorem), so $c < 1$ for
  every static shield: polar openings are topology, not a construction flaw. For the Ampère-law
  toroid of 7.7 the price of closing the poles to $\theta_{\min}$ is exactly
  $E/E_{\rm floor} = \ln\cot(\theta_{\min}/2)/\cos\theta_{\min}$ times the radial factor
  $x^2/((1+x)\ln^2(1+x))$ with $x = L/r_{\rm in}$ (1.92 at $20^\circ$, $x = 1$).
* `SphericalToroidField` has three profiles: `ampere` ($1/(r\sin\theta)$, a single poloidal
  winding), `graded` ($1/(r^2\sin\theta)$, nested windings with decreasing ampere-turns) and
  `uniform` ($1/r^2$, the same magnitude on every covered ray; it needs current with radial
  components in the shell). Closed-form $E/E_{\rm floor}$: 1.92, 1.85, 1.00 at $20^\circ$ and
  $x = 1$; the grid integral and the sharp-edge forms agree (tests).

**Cutoff per bending power.** The floor bounds bending power, not dose. The Störmer transmission of
the three profiles (7.4, field only) converts it: the dose-equivalent sharp cutoff of 7.7 is only
$R_{\rm eq}/BL \approx 0.5$–$0.7$ of the equatorial bending power for every spherical profile, even
for the uniform field with the poles closed to $5^\circ$. For an infinite uniform slab with
isotropic flux the same ratio is $1.1$–$1.6$ (exact: a ray with momentum at angle $\psi$ to $B$ and
projected angle $\beta$ to the normal reaches the depth $(R/B)\sin\psi\,(1-\sin\beta)$, so it crosses
iff $(R/BL)\sin\psi(1-\sin\beta) > 1$; `bounds.uniform_slab_transmission`). The difference is the
convex target: rays that would have missed the habitat do not count in the field-off flux, and the
rays that count are the radial ones, which the field has the least leverage on. Slab intuition, and
cutoff-only tables such as MAARSS A.3, therefore overstate what a shell around a habitat delivers
per tesla-metre by a factor of two to three in rigidity.

**Efficiency and the floor crossover.** Two efficiencies are tabulated per design:
$\eta_{BL} = E_{\rm floor}(BL, c)/E$ isolates the field distribution (Ampère toroid 0.52, graded
0.54, uniform 1.00, MAARSS cylinder 0.54 with its own envelope), and
$\eta_{R} = E_{\rm floor}(R_{\rm eq})/E$ is the end-to-end figure at a fixed dose-equivalent cutoff
(spherical toroid 0.13–0.5 between 6 and 1 T m, uniform field 0.2–0.6, rings $10^{-3}$–$10^{-1}$).
The "floor crossover" takes the sharp cutoff $R_{\rm eq}$ that a dose target needs (7.7), the floor
energy at that bending power with $L = r_{\rm in}$, the magnet-mass classes of 7.7, and the same
shells: it is the best case for any static field. Next to it stands the attainable spherical field
(the simulated uniform profile at the bending power that gives $R_{\rm eq}$), which sits 3–4× above
the floor because of the cutoff softness, and within a factor 1.4–1.9 of the Ampère toroid of 7.7
in the same field-only estimate. A dual-use credit $c_m$ (fraction of the magnet mass counted as
structure or energy storage the habitat carries anyway) scales $s^*$ by $(1 - c_m)$; a propellant
penalty multiplies both sides and leaves $s^*$ unchanged.

### 7.9 Trapped protons: the small-scale case (`simulation/belts.py`, experiment 14)

Experiments 10–13 make magnets a large-habitat technology because the GCR dose sits at 1–10 GV.
The radiation belts are the one environment where the rigidity to exclude is an order of magnitude
lower and the competing shell is thin, so the same scaling law ($E = k^2 s E_1$, magnet $\propto r$,
shell $\propto r^2$) is re-run with a trapped-proton spectrum. Inputs are orbit-averaged AP8/AP9
omnidirectional spectra transcribed in `benchmarks.TRAPPED_PROTON_SPECTRA`
(docs/literature/trapped_protons.md); an integral table $J(>E)$ is converted to $dJ/dE$ by
differentiating a shape-preserving (PCHIP) log–log interpolant. The dose proxy on both sides is the
proton dose equivalent of 7.2a′ (layer deposit × Q(L), water) behind a water-equivalent hull layer
$t_h$ (1 g/cm² by default): $w(E) = J(E)\,H(E; t_h)$. Passive: an aluminium shell of areal density
$t$ added to the hull, with the straight-ahead slowing-down and inelastic removal of 7.5–7.6 and no
secondaries. Active: the Störmer universal curves of the spherical fields of 7.7–7.8 (field only),
$T(R(E)/k)$, with $R(E)$ the proton rigidity. The crossover radius, the masses on a grid of radii
and the peak field follow exactly as in 7.7, with the AMS-02 class (2.2 MJ/t, the only
space-qualified superconducting magnet) added to the mass classes.

Two features make the answer less favourable than the rigidities suggest. The dose behind a thin
hull is carried by the 30–100 MeV protons that just get through it (0.8–1.5 T m), not by the
10 MeV bulk of the spectrum, which the hull already stops; and the cutoff of a spherical shell is
soft (7.8: $R_{\rm eq}/BL \approx 0.5$–$0.7$), so the bending power needed is about twice the
rigidity to be excluded. The aluminium that removes the same protons is a few g/cm². Trapped protons
are pitch-angle peaked about 90° to the geomagnetic field; both sides assume isotropic incidence,
which is the average over a tumbling or orbiting spacecraft. A toroidal field has no external
dipole moment, so the torque objection to dipole shields on small spacecraft does not arise.
Electrons (MeV, rigidity of a few MV) are stopped by millimetres of aluminium and deflected by
anything; they are not part of the comparison.

## 8. Shielding geometry and metrics

Protected region: `SphericalRegion` or `CylindricalRegion` with a signed-distance function.
*Hit*: the trajectory reaches signed distance 0 (terminal event). *Coil hit*: the trajectory
enters the coil conductor (absorbed; secondaries not modelled). *Deflected/escaped*: the
trajectory leaves the spherical simulation boundary without a hit. *Unresolved*: time limit
(typically a particle trapped on closed field lines) or solver failure; reported separately,
never counted as deflected.

```
efficiency             = 1 − hits / total_particles
incremental efficiency = 1 − hits / hits_field_off      (same launch set, I = 0)
```

See `docs/limitations.md` for why the first number alone is nearly meaningless.

## 9. Topology optimisation (`optimize.py`)

Capped toroid around the protected sphere with four continuous design variables (ring radius,
coil radius, end-cap distance, end-cap/toroidal current ratio) at fixed stored energy and a peak
conductor field bound. Constraints (coils clear of the sphere, conductors not overlapping by their
actual minimum separation, peak field) enter as quadratic penalties. The objective is the
dose-proxy transmission with absorbing conductors. Latin-hypercube screening is followed by
Nelder–Mead; the Monte-Carlo objective uses common random numbers (fixed seed) so it is a
deterministic function of the design. Output: `results/optimization.json`, figure 13.
