"""Physical constants (SI units, CODATA 2018 / SI 2019 exact values).

Every quantity inside the simulation is expressed in SI base units:
metre, kilogram, second, ampere, and derived units (tesla, joule, ...).
Energies in electron-volts are converted to joules at the boundary of the
model (user input / plot labels) with the factors below.
"""

# --- Exact SI defining constants (2019 redefinition) -------------------------
SPEED_OF_LIGHT = 299_792_458.0          # c   [m/s]   exact
ELEMENTARY_CHARGE = 1.602_176_634e-19   # e   [C]     exact

# --- Measured constants (CODATA 2018) ----------------------------------------
PROTON_MASS = 1.672_621_923_69e-27      # m_p [kg]    u_r = 3.1e-10
ELECTRON_MASS = 9.109_383_7015e-31      # m_e [kg]
VACUUM_PERMEABILITY = 1.256_637_062_12e-6   # mu_0 [N/A^2] (no longer exact in SI 2019)
VACUUM_PERMITTIVITY = 8.854_187_8128e-12    # eps_0 [F/m]

# --- Energy conversions -------------------------------------------------------
EV_TO_JOULE = ELEMENTARY_CHARGE         # 1 eV = e * 1 V  (exact)
MEV_TO_JOULE = 1.0e6 * EV_TO_JOULE
JOULE_TO_MEV = 1.0 / MEV_TO_JOULE

# --- Derived reference values -------------------------------------------------
PROTON_REST_ENERGY = PROTON_MASS * SPEED_OF_LIGHT**2        # [J]  ~ 938.272 MeV
PROTON_REST_ENERGY_MEV = PROTON_REST_ENERGY * JOULE_TO_MEV  # [MeV]
