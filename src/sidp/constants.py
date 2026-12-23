"""Physical constants (SI) and the defect-type table."""
from __future__ import annotations

Q_E = 1.602176634e-19        #: elementary charge [C]
EPS0 = 8.8541878128e-12      #: vacuum permittivity [F/m]
K_B_EV = 8.617333262e-5      #: Boltzmann constant [eV/K]

#: Defect (bond) categories on the grid. Index = integer code stored in the grid.
#: "inert" is a site that never activates (e.g. In-In or a vacancy-free cell).
BOND_TYPES = ("Te-Te", "In-Te", "inert")
TE_TE, IN_TE, INERT = 0, 1, 2
