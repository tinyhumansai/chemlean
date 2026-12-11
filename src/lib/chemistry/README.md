# chemistry

Chemistry: matter and conservation, bonds and molecules (from simple rules down to the Schroedinger equation), then thermodynamic chemistry (equilibrium, acids, solutions, kinetics, barriers, catalysts, electrochemistry), weak attractions, salts, metal complexes, and spectra. It builds on `foundations` (`calculus`, `columns`, `constants`, `matrices`, `simulation`, `tensors`, `variation`), `quantum` (`angular_momentum`, `identical_particles`, `magnetic_moments`, `schrodinger`), `atoms` (`hydrogen`, `many_electrons`, `periodic_trends`, `shells`), `bulk` (`diffusion`, `electron_gas`, `gases`, `phases`, `solids`, `statistical_mechanics`, `thermodynamics`), `fields` (`electrostatics`), `nuclei` (`isotopes`), `motion` (`interacting_bodies`, `oscillations`), and `particles` (`interactions`, `particles`). `bulk` in turn uses `conjugation` and `matter` from here.

| Program | What it claims |
| --- | --- |
| [`acids`](acids.chem.py) | Acids, bases, and water in dilute solution: ionization of water, weak acids, and buffers. |
| [`barriers`](barriers.chem.py) | Rates from the top of a barrier: Eyring's equation and its link to Arrhenius, the isotope effect from zero-point energy, steady state and the slowest step in a chain, and the Smoluchowski limit. |
| [`bond_angles`](bond_angles.chem.py) | Nuclei that settle into their own shape: water bent, ammonia a pyramid. Compared with the angles that counting electron pairs gives. |
| [`carbon_acids`](carbon_acids.chem.py) | Which way a proton goes between acids of one solvent, which hydrogen of a molecule leaves, and Hammett's relation from benzoic acids to phenols. |
| [`carbon_cations`](carbon_cations.chem.py) | Each carbon beside a positive carbon steadies it, which picks the end where H+ adds, orders substitution through a cation against the one-step road, and moves a hydride. |
| [`catalysts`](catalysts.chem.py) | A catalyst changes rates and never the balance or the equilibrium; Michaelis and Menten and Langmuir held against stepping and dice; carbonic anhydrase II against the meeting limit, and why yeast TIM is not shown to be perfect. |
| [`closing_rings`](closing_rings.chem.py) | Which rings of overlapping orbitals are steady (Huckel and Mobius) and so which ring closings and cycloadditions go in the dark or in light, and the heat, rates, and turn-over temperature of butadiene + ethylene -> cyclohexene. |
| [`cloud_attraction`](cloud_attraction.chem.py) | The weak attraction between molecules from the density of their electrons, and pairs that hold together only by it. |
| [`competing_products`](competing_products.chem.py) | Why one product wins: the ratio of products is exp(gap / RT) with the gap of barriers at first and the gap of energies at last, forms that swap fast give products by the tops of the barriers alone (Curtin and Hammett), shown on hydrogen bromide with 1,3-butadiene (adducts drawn by a mechanism) and on chlorine atoms with propane. |
| [`conjugation`](conjugation.chem.py) | Electrons shared along a chain or ring: Hueckel's rule, why benzene is stable, and the color of longer chains. |
| [`conservation`](conservation.chem.py) | What a reaction cannot change: atoms, charge, and mass. |
| [`coupled_clusters`](coupled_clusters.chem.py) | Electrons that dodge each other in larger molecules, such as benzene, and where that method fails. |
| [`covalent_bonds`](covalent_bonds.chem.py) | Why two hydrogen atoms bond, proved from the Schroedinger equation: bond length, vibration, and bond energy. |
| [`crystal_shapes`](crystal_shapes.chem.py) | The faces of a crystal are small whole-number planes of its X-ray cell and meet at the goniometer angles, only turns of 1/2, 1/3, 1/4, and 1/6 fit a lattice, and salts of like ions tend to share a form and mix near the average of their cells. |
| [`density_functionals`](density_functionals.chem.py) | Molecules from the density of their electrons (Hohenberg, Kohn, and Sham), with three rules for how electrons dodge each other, and where these fail. |
| [`dodging_pairs`](dodging_pairs.chem.py) | What electrons gain by dodging each other, one pair at a time: rough but quick, so that they can have many more orbitals. |
| [`electrochemistry`](electrochemistry.chem.py) | Chemistry driven by charge: electrolysis and the Nernst equation. |
| [`electron_correlation`](electron_correlation.chem.py) | How electrons in molecules dodge each other, and how that adds to the bond (nitrogen, oxygen). |
| [`equilibrium`](equilibrium.chem.py) | Where a reversible reaction settles: mass action, and equilibrium as the point where Gibbs energy stops falling. |
| [`flat_molecules`](flat_molecules.chem.py) | How the links or double bonds of a flat molecule limit how many levels lie above 1, between -1 and 1, or at zero, for all shapes at once. The proofs are by an AI, and nobody has checked them. |
| [`gaussian_orbitals`](gaussian_orbitals.chem.py) | Orbitals spread over several nuclei, and the integrals a molecule needs, with bounds. |
| [`glowing_molecules`](glowing_molecules.chem.py) | Glow comes from the lowest excited state when each step down is far quicker than the glow (Kasha), its yield then does not depend on the starting state (Vavilov), and a crossing to a triplet is at least 10 times quicker if the kind of orbital changes (El-Sayed), held against molecules followed event by event, measured yields of quinine sulfate and a naphthalenediimide dye, measured rates of pyrene and benzazulene, and published calculations on xanthone. |
| [`heat_of_compounds`](heat_of_compounds.chem.py) | A solid compound holds about the sum of the heats of its atoms (Kopp), to 10% for salts that are warm at room temperature, and not for light stiff atoms such as MgO, LiF and Al2O3, nor for sulfides counted by Kopp's table. |
| [`ionic_crystals`](ionic_crystals.chem.py) | A salt's energy by adding its ions: Madelung's sum, Born-Lande against the measured Born-Haber cycle (NaCl, KCl, NaF, AgCl), with its gap stated for each salt, and the radius-ratio rule with its exceptions. |
| [`kinetics`](kinetics.chem.py) | How fast reactions go: rate laws and the Arrhenius equation. |
| [`matter`](matter.chem.py) | Moles, mass, and the number of particles; definite proportions. |
| [`metal_complexes`](metal_complexes.chem.py) | How point-charge ligands split the d orbitals, and what that says about colour, spin, magnetism, 18-electron counts and hydration energies. |
| [`molecular_grids`](molecular_grids.chem.py) | Points all over a molecule, so that sums can stand in for integrals that have no formula. |
| [`molecular_orbitals`](molecular_orbitals.chem.py) | Molecules from the Schroedinger equation: orbitals shared by several nuclei (hydrogen, water, nitrogen, oxygen, methane). |
| [`molecular_spectra`](molecular_spectra.chem.py) | CO, HCl, and DCl turn and swing at the measured microwave lines and constants, with the selection rules, branches, Raman shifts, isotope scaling, Morse break, and chemical shift that follow. |
| [`molecule_vibrations`](molecule_vibrations.chem.py) | How whole molecules swing: the three ways of water, from electrons alone, and compared with nuclei that are followed in time. |
| [`molecules`](molecules.chem.py) | Atoms joined by bonds: the octet rule, shape, and heat of reaction from bond strengths. |
| [`moving_nuclei`](moving_nuclei.chem.py) | Molecules that find their own bond length and vibration from electrons alone, compared with measurements. |
| [`oxidation`](oxidation.chem.py) | Oxidation numbers worked out from drawn molecules, half-reactions that add up to whole ones, and standard potentials that say which metal dissolves in which acid and which species disproportionates. |
| [`radical_chains`](radical_chains.chem.py) | A chain of one-electron steps (light splits X2, X takes H, R takes X) has measured heats for F, Cl, Br, I that say why iodine fails and fluorine runs away, product shares from hydrogen counts times reactivities set on other alkanes, and a rate that goes with the root of the light, checked against following every concentration. |
| [`reaction_heats`](reaction_heats.chem.py) | The heat of a reaction from nuclei and electrons, and how far off it is: 4 to 14 kJ/mol in five reactions. |
| [`reaction_kinds`](reaction_kinds.chem.py) | Kinds of organic reactions as curly arrows, which find their own products; heavy oxygen and flipped hands tell one road from another. |
| [`solutions`](solutions.chem.py) | Solutes lower the chemical potential of water, which gives Raoult's law, boiling and freezing constants and osmotic pressure; gases follow Henry's law, sparingly soluble salts their solubility product, and dilute ions the Debye-Hueckel law. |
| [`weak_attractions`](weak_attractions.chem.py) | The weak pulls between molecules (dipole-dipole, Keesom, Debye, London) held against raw sums, with argon's pair, the Lennard-Jones shape, and a crude comparison that leaves water boiling 100 K later than its weak pulls suggest. |

## How to check

```sh
uv run chemlean src/lib/chemistry
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
