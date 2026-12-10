# chemistry

Chemistry: matter and conservation, bonds and molecules (from simple rules down to the Schroedinger equation), then thermodynamic chemistry (equilibrium, acids, kinetics, electrochemistry). It builds on `foundations` (`calculus`, `columns`, `constants`, `matrices`, `tensors`, `variation`), `quantum` (`identical_particles`, `schrodinger`), `atoms` (`hydrogen`, `many_electrons`, `shells`), `bulk` (`electron_gas`, `statistical_mechanics`, `thermodynamics`), `nuclei` (`isotopes`), `motion` (`interacting_bodies`, `oscillations`), and `particles` (`interactions`, `particles`). `bulk` in turn uses `matter` from here.

| Program | What it claims |
| --- | --- |
| [`acids`](acids.chem.py) | Acids, bases, and water in dilute solution: ionization of water, weak acids, and buffers. |
| [`bond_angles`](bond_angles.chem.py) | Nuclei that settle into their own shape: water bent, ammonia a pyramid. Compared with the angles that counting electron pairs gives. |
| [`conjugation`](conjugation.chem.py) | Electrons shared along a chain or ring: Hueckel's rule, why benzene is stable, and the color of longer chains. |
| [`conservation`](conservation.chem.py) | What a reaction cannot change: atoms, charge, and mass. |
| [`coupled_clusters`](coupled_clusters.chem.py) | Electrons that dodge each other in larger molecules, such as benzene, and where that method fails. |
| [`covalent_bonds`](covalent_bonds.chem.py) | Why two hydrogen atoms bond, proved from the Schroedinger equation: bond length, vibration, and bond energy. |
| [`density_functionals`](density_functionals.chem.py) | Molecules from the density of their electrons (Hohenberg, Kohn, and Sham), with three rules for how electrons dodge each other, and where these fail. |
| [`dodging_pairs`](dodging_pairs.chem.py) | What electrons gain by dodging each other, one pair at a time: rough but quick, so that they can have many more orbitals. |
| [`electrochemistry`](electrochemistry.chem.py) | Chemistry driven by charge: electrolysis and the Nernst equation. |
| [`electron_correlation`](electron_correlation.chem.py) | How electrons in molecules dodge each other, and how that adds to the bond (nitrogen, oxygen). |
| [`equilibrium`](equilibrium.chem.py) | Where a reversible reaction settles: mass action, and equilibrium as the point where Gibbs energy stops falling. |
| [`gaussian_orbitals`](gaussian_orbitals.chem.py) | Orbitals spread over several nuclei, and the integrals a molecule needs, with bounds. |
| [`kinetics`](kinetics.chem.py) | How fast reactions go: rate laws and the Arrhenius equation. |
| [`matter`](matter.chem.py) | Moles, mass, and the number of particles; definite proportions. |
| [`molecular_grids`](molecular_grids.chem.py) | Points all over a molecule, so that sums can stand in for integrals that have no formula. |
| [`molecular_orbitals`](molecular_orbitals.chem.py) | Molecules from the Schroedinger equation: orbitals shared by several nuclei (hydrogen, water, nitrogen, oxygen, methane). |
| [`molecules`](molecules.chem.py) | Atoms joined by bonds: the octet rule, shape, and heat of reaction from bond strengths. |
| [`moving_nuclei`](moving_nuclei.chem.py) | Molecules that find their own bond length and vibration from electrons alone, compared with measurements. |
| [`reaction_heats`](reaction_heats.chem.py) | The heat of a reaction from nuclei and electrons, and how far off it is: 4 to 14 kJ/mol in five reactions. |

## How to check

```sh
uv run chemlean src/lib/chemistry
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
