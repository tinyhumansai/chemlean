"""How much energy holds four small molecules together, computed in four ways.

First with an orbital for each electron and nothing else, and then with three rules for how
electrons dodge each other, which need only the density of the electrons (density functional
theory). Nothing about the molecules goes in but where their nuclei are. All five columns are
without the trembling of the nuclei.
"""

from chemlean import *

functionals = use("density_functionals")
correlation = use("electron_correlation")
orbitals = use("molecular_orbitals")

# Perdew, Burke, and Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996), table I, in kcal/mol. They
# also give what these rules find with many more orbitals: 267, 243 for nitrogen.
KILOCALORIE = exact("4.184")
hydrogen = orbitals.in_pairs(H, H, exact("1.401"), rich=True)
molecules = {
    "H2": (hydrogen, (H, H), 109),
    "H2O": (correlation.rich_water, (O, H, H), 232),
    "N2": (correlation.rich_nitrogen, (N, N), 229),
    "O2": (functionals.rich_oxygen, (O, O), 121),
}
atoms = {H: correlation.hydrogen_atom, N: None, O: None}
rules = [functionals.local, functionals.sloped, functionals.mixed]
