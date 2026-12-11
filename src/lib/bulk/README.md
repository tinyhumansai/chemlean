# bulk

Matter in bulk: gases, fluids, solids, phases, thermodynamics, statistical mechanics, flowing heat, the surfaces of liquids, diffusion, the electron gas, magnets, the conduction of electricity, bands, waves of atoms, plasma, and superconductivity, and two programs that follow gas shell by shell. It builds on `foundations` (`calculus`, `columns`, `constants`, `matrices`, `probability`, `simulation`), `quantum` (`angular_momentum`, `identical_particles`, `magnetic_moments`, `matter_waves`, `schrodinger`, `superposition`), `nuclei` (`isotopes`), `chemistry` (`conjugation`, `matter`), `motion` (`interacting_bodies`, `mechanics`, `oscillations`), `atoms` (`hydrogen`), `fields` (`electromagnetism`, `light`, `magnetism`), `cosmos` (`expansion`), and `particles` (`particles`). `chemistry`, `cosmos`, `fields`, and `quantum` in turn use `statistical_mechanics` or `thermodynamics` from here.

| Program | What it claims |
| --- | --- |
| [`bands`](bands.chem.py) | Bloch waves on a ring give a cosine band whose bottom acts as an effective mass, counting electrons tells metals from insulators, and thermal filling of silicon's bands gives its carriers, the step across a p-n junction and the current of a diode. |
| [`bent_metals`](bent_metals.chem.py) | Fitted curves of true stress against true strain (Hollomon, Ludwik, Swift, Voce), Considere's rule for the neck, the Zener-Hollomon parameter for hot flow, and Basquin's law for fatigue life, held against published fits and against raw points of two real steels that fixed the constants only in part. |
| [`blast_waves`](blast_waves.chem.py) | A great explosion in air from little matter (Taylor and Sedov): the flow is checked against the gas equations. |
| [`charged_crowds`](charged_crowds.chem.py) | Charges that feel only the smooth field of all (the Vlasov equation) carry their phase-space density along their paths, sheets of charge keep their number, momentum, and energy, and the linear Vlasov equation gives Bohm and Gross's waves and Landau's damping of 0.1533 at a wavenumber of half a Debye length. |
| [`colliding_molecules`](colliding_molecules.chem.py) | Molecules as hard balls in a box, followed from one collision to the next; energy is kept. |
| [`conduction`](conduction.chem.py) | Electrons pushed by a field and stopped by collisions give conductivity, the Hall coefficient (with the wrong sign for beryllium and zinc), the Lorenz number pi^2/3 (k/e)^2, and Hall steps of h/(n e^2). |
| [`crowd_correlations`](crowd_correlations.chem.py) | For polynomials of the places and speeds of one or two particles, the average changes at a rate from the whole followed crowd that equals a rate from reduced distributions of that many particles and one more, exactly; leaving out the next distribution is wrong, and dropping correlations is wrong by about 1/N in one family of crowds. |
| [`diffusion`](diffusion.chem.py) | Brownian motion (Einstein, 1905) and the diffusion equation. |
| [`electron_gas`](electron_gas.chem.py) | Electrons with the same density everywhere: their energy, against simulations, and why sodium is as dense as it is. |
| [`escaping_gas`](escaping_gas.chem.py) | Gas through a hole narrower than its mean free path leaves at n v A / 4 (Hertz and Knudsen), so rates go as 1/sqrt(mass) (Graham), each escaping molecule carries 2 k T, and the rule is not one for diffusion. |
| [`flowing_fluid`](flowing_fluid.chem.py) | A flat sheet of fluid followed cell by cell from Navier and Stokes alone: whirls that fade, flow between plates, and a box under a sliding lid. An estimate, as the cells have a size. |
| [`fluids`](fluids.chem.py) | Liquids and gases at rest and in steady flow: hydrostatics, buoyancy, continuity, and Bernoulli. |
| [`gas_out_of_balance`](gas_out_of_balance.chem.py) | Collisions keep number, momentum and energy, H never rises, the Maxwell distribution stays, a lopsided gas relaxes at the computed rate, free flight and collisions together obey df/dt + v df/dx = collisions on a row of places (a model with few velocities, Broadwell's kind), and tabulated argon has the Prandtl number 2/3 that the equation gives. |
| [`gases`](gases.chem.py) | Gas laws as approximations: ideal gas, Boyle, Charles, Dalton, and van der Waals. |
| [`heat_flow`](heat_flow.chem.py) | Heat conduction (Fourier), the heat equation, cooling, expansion, Kirchhoff's law, and the onset of convection at a Rayleigh number of 1708. |
| [`heat_to_voltage`](heat_to_voltage.chem.py) | A temperature difference across two metals gives a voltage (Seebeck) that matches NIST type K and T tables to 1% over spans up to 200 K, a loop of one metal gives none, Kelvin's relations tie Peltier and Thomson heat to it (a measured Thomson coefficient of platinum agrees with the slope of its absolute thermopower to 10%), Mott's free-electron formula is checked against a sum over the Fermi function, with the right sign for sodium and potassium and the wrong one for copper, silver, and gold, and the Ioffe efficiency is checked against a search over the load. |
| [`hovering_drops`](hovering_drops.chem.py) | A puddle of water on a plate far above its boiling point floats on its own steam, whose gap and lifetime follow from weight, flow in the gap and heat through it, held against raw sums and against measured gaps and lifetimes. |
| [`ideal_flow`](ideal_flow.chem.py) | With no friction a body in steady flow feels no drag (d'Alembert) and a lift of density x speed x circulation (Kutta and Joukowski), and whirls keep their strength and move with the fluid (Helmholtz, Kelvin), held against pressure summed over panels and whirls followed in time, and against the drag that wind tunnels measure. |
| [`leaning_shocks`](leaning_shocks.chem.py) | Normal and oblique shocks from conservation of mass, momentum, and energy, the largest turn of one shock, and Mach reflection in steady flow: regular reflection ends at the detachment angle, a Mach stem needs the von Neumann angle, and between them both are possible (Mach 4.96 angles of 39.3 and 30.9 degrees, and the dual domain starting at Mach 2.202 for 7/5 and 2.470 for 5/3, match Ben-Dor et al.). |
| [`lined_up_spins`](lined_up_spins.chem.py) | The Ising model: a chain never orders, a square sheet orders below Onsager's critical point with Yang's magnetization, and mean field gets both wrong. |
| [`magnetic_materials`](magnetic_materials.chem.py) | Curie's law, the Brillouin function, Curie-Weiss, and Langevin diamagnetism, checked against measured susceptibilities of oxygen, Mn and Gd salts, gadolinium, and helium. |
| [`moving_gas`](moving_gas.chem.py) | Gas pushing gas, followed shell by shell from Newton's laws alone, compared with the blast wave. |
| [`phases`](phases.chem.py) | Solids, liquids, and gases, and the heat to change between them: Clausius-Clapeyron and latent heat. |
| [`plasma`](plasma.chem.py) | Free charges shield each other, swing at the plasma frequency, turn back radio waves, and ionize by Saha's equation, and a fusion plasma ignites by Lawson's condition. |
| [`seeping_flow`](seeping_flow.chem.py) | Water through sand is proportional to the pressure gradient (Darcy) while the grain Reynolds number is below 1, and a bundle of pipes has the permeability that Kozeny's guess gives. |
| [`settling`](settling.chem.py) | Dissolved particles in a spinning cell obey the Lamm equation, which gives Svedberg's mass from s and D, a slope at rest, and a boundary that sinks as exp(s w^2 t), checked against cells that keep every particle. |
| [`solids`](solids.chem.py) | Crystals and how solids stretch, warm up, and diffract: Bragg, Hooke, and Dulong-Petit. |
| [`statistical_mechanics`](statistical_mechanics.chem.py) | Many particles in thermal equilibrium: the Boltzmann distribution and the Stefan-Boltzmann law. |
| [`superconductivity`](superconductivity.chem.py) | Metals that carry current without loss: the energy gap, flux quanta, and one ratio for all metals, to 5%, when the attraction is weak (lead and mercury are left out). |
| [`surfaces`](surfaces.chem.py) | A surface costs tension times area of energy, which sets the pressure in a drop, the climb in a thin tube, the break-up of a jet, and the vapour over a small drop. |
| [`thermodynamics`](thermodynamics.chem.py) | Energy, entropy, and direction: the first and second laws, spontaneity, and the Carnot limit. |
| [`uneven_flow`](uneven_flow.chem.py) | A small ball in slow, uneven flow feels the drag of the flow averaged over its surface (the speed at its centre plus a^2/6 of its curving) and a torque from half the curl, shown here from the Stokes flows around a moving and a turning ball, so a free ball in a pipe lags the water at its centre by 2/3 (a/R)^2. |
| [`viscous_flow`](viscous_flow.chem.py) | Flow with friction: the Navier-Stokes equations checked at points, and Stokes drag. |
| [`waves_of_atoms`](waves_of_atoms.chem.py) | Waves along atoms on springs give the speed of sound, a gap between two kinds of atoms, the Debye heat capacity of a solid (T^3 when cold, 3R when warm), and thermal expansion from lopsided bonds. |

## How to check

```sh
uv run chemlean src/lib/bulk
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
