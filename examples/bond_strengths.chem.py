"""How much energy holds four small molecules together, found in four ways.

First with an orbital for each electron and nothing else, and then with three rules for how
electrons dodge each other that need only their density (density functional theory). Nothing
about a molecule goes in but its nuclei, where they are, and how many electrons are unpaired.

The measured energies are without the trembling of the nuclei, as that is not computed either.
They are from table I of Perdew, Burke, and Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996).
"""

from chemlean import *

correlation, orbitals = use("electron_correlation"), use("molecular_orbitals")
functionals = use("density_functionals")

hydrogen = orbitals.in_pairs(H, H, exact("1.401"), rich=True)
molecules = [
    ("H2", hydrogen, (H, H), 109),
    ("H2O", correlation.rich_water, (O, H, H), 232),
    ("N2", correlation.rich_nitrogen, (N, N), 229),
    ("O2", functionals.rich_oxygen, (O, O), 121),
]
rules = [functionals.local, functionals.sloped, functionals.mixed]


def bonds(molecule_, parts):
    """The energy to take a molecule apart in kJ/mol: from orbitals alone, and by each rule."""
    alone = sum(functionals.rich_atoms[atom].energy for atom in parts) - molecule_.energy
    found = [
        sum(functionals.alone(atom, rule) for atom in parts)
        - functionals.Density(molecule_, rule).energy
        for rule in rules
    ]
    return [(energy * functionals.kilojoules).value / 1000 for energy in (alone, *found)]


# In kilojoules, with 4.184 to a kilocalorie.
table = {
    name: (bonds(molecule_, parts), known * exact("4.184"))
    for name, molecule_, parts, known in molecules
}


def typical_error(column):
    """The average size of the error, over all molecules."""
    return sum(abs(found[column] - known) for found, known in table.values()) / len(table)


@theorem
def each_step_comes_closer():
    """The gas alone overshoots, slopes put most of that right, and some exchange helps more."""
    errors = [typical_error(column) for column in range(4)]
    return errors == sorted(errors, reverse=True) and errors[0] > 5 * errors[3]


# Prints:
#
#     kJ/mol  orbitals  as a gas  + slopes  + exchange  measured
#     H2           342       474       439         435       456
#     H2O          604      1060       927         899       971
#     N2           451      1092       994         916       958
#     O2           123       740       610         521       506
#     error        343       118        50          37
#
@main
def compare_four_ways():
    """Print the energy to take each molecule apart, next to what is measured."""
    print("kJ/mol  orbitals  as a gas  + slopes  + exchange  measured")
    for name, (found, known) in table.items():
        alone, *others = map(round, found)
        print(f"{name:7}{alone:9}{others[0]:10}{others[1]:10}{others[2]:12}{round(known):10}")
    errors = [round(typical_error(column)) for column in range(4)]
    print(f"error  {errors[0]:9}{errors[1]:10}{errors[2]:10}{errors[3]:12}")
