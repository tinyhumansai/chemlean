"""Common molecules, as variables that are ready to use.

Two molecules are equal only if their atoms are joined in the same order, so each one has a
single spelling here. It is the usual formula, such as `C3H8`, unless another common molecule
has the same atoms. Then it follows the bonds: ethanol is `CH3CH2OH`.
"""

from chemlean.atoms import Br, C, Cl, F, H, I, N, O, P, S
from chemlean.chemistry import Species, Structure

__all__ = [
    "acetic_acid",
    "acetone",
    "acetylene",
    "ammonia",
    "aspirin",
    "benzene",
    "bromine",
    "butane",
    "caffeine",
    "carbon_dioxide",
    "carbon_monoxide",
    "carbonic_acid",
    "chlorine",
    "ethane",
    "ethanol",
    "ethylene",
    "fluorine",
    "formaldehyde",
    "glucose",
    "hydrogen",
    "hydrogen_chloride",
    "hydrogen_fluoride",
    "hydrogen_peroxide",
    "hydrogen_sulfide",
    "iodine",
    "isobutane",
    "methane",
    "methanol",
    "nitric_acid",
    "nitric_oxide",
    "nitrogen",
    "nitrogen_dioxide",
    "nitrous_oxide",
    "oxygen",
    "ozone",
    "phosphoric_acid",
    "propane",
    "sucrose",
    "sulfur_dioxide",
    "sulfur_trioxide",
    "sulfuric_acid",
    "urea",
    "water",
]


def _molecule(atoms: Structure) -> Species:
    return as_neutral(atoms)


# Elements that come as molecules.
hydrogen = molecule(H * 2)
nitrogen = molecule(N * 2)
oxygen = molecule(O * 2)
ozone = molecule(O * 3)
fluorine = molecule(F * 2)
chlorine = molecule(Cl * 2)
bromine = molecule(Br * 2)
iodine = molecule(I * 2)

# Water, air, and other small molecules.
water = molecule(H * 2 + O)
hydrogen_peroxide = molecule(H * 2 + O * 2)
carbon_monoxide = molecule(C + O)
carbon_dioxide = molecule(C + O * 2)
ammonia = molecule(N + H * 3)
nitric_oxide = molecule(N + O)
nitrogen_dioxide = molecule(N + O * 2)
nitrous_oxide = molecule(N * 2 + O)
sulfur_dioxide = molecule(S + O * 2)
sulfur_trioxide = molecule(S + O * 3)
hydrogen_sulfide = molecule(H * 2 + S)

# Acids.
hydrogen_fluoride = molecule(H + F)
hydrogen_chloride = molecule(H + Cl)
nitric_acid = molecule(H + N + O * 3)
sulfuric_acid = molecule(H * 2 + S + O * 4)
phosphoric_acid = molecule(H * 3 + P + O * 4)
carbonic_acid = molecule(H * 2 + C + O * 3)
acetic_acid = molecule(C + H * 3 + C + O * 2 + H)

# Fuels and solvents.
methane = molecule(C + H * 4)
ethane = molecule(C * 2 + H * 6)
propane = molecule(C * 3 + H * 8)
butane = molecule(C + H * 3 + (C + H * 2) * 2 + C + H * 3)
isobutane = molecule((C + H * 3) * 3 + C + H)
ethylene = molecule(C * 2 + H * 4)
acetylene = molecule(C * 2 + H * 2)
benzene = molecule(C * 6 + H * 6)
methanol = molecule(C + H * 3 + O + H)
ethanol = molecule(C + H * 3 + C + H * 2 + O + H)
acetone = molecule(C + H * 3 + C + O + C + H * 3)
formaldehyde = molecule(C + H * 2 + O)

# Molecules of life and medicine.
glucose = molecule(C * 6 + H * 12 + O * 6)
sucrose = molecule(C * 12 + H * 22 + O * 11)
urea = molecule(C + O + (N + H * 2) * 2)
caffeine = molecule(C * 8 + H * 10 + N * 4 + O * 2)
aspirin = molecule(C * 9 + H * 8 + O * 4)
