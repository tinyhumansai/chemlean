# Shortcuts and ranges

- **Status:** Accepted. A test keeps every line here the same as the code.

The [map of the world](world.md) says what each program of the library claims. This page says how far
two kinds of claims can be trusted: formulas that were compared with the physics they replace, and laws
that refuse to be used where they do not hold.

## Shortcuts that were compared

A formula is worth having because it spares us the simulation. Each of these was compared with the
raw physics that it replaces, in which things interact one by one, and differed by at most the
share under "Within". The comparison runs again whenever the library is checked. A test keeps each
line the same as the one in the code.

| Reduction | Program | Raw physics it replaces | Within | Holds when |
| --- | --- | --- | --- | --- |
| `pressure_of_molecules` | `gases` | Let molecules fly, collide, and bounce off the walls, and add up what the walls are given. | 0.02 | The molecules fill less than 1/500 of the box. |
| `front_radius` | `moving_gas` | Cut the air into shells of 1 m, heat the innermost, and let them push each other. | 0.03 | The pressure behind the front is over 10 times the pressure `outside`, ahead of it. |
| `flow_between_plates` | `flowing_fluid` | Push still fluid between two plates, cell by cell, until its speed stops growing. | 0.01 | The flow stays smooth: a Reynolds number below 1000, from the mean speed and the gap. |
| `chance_of_quanta` | `statistical_mechanics` | Give 500 particles the same energy, let them trade it at random, and count who has what. | 0.03 | Always. |
| `halves_at_rest` | `kinetics` | Follow 1000 pairs of molecules that fall apart, while halves that meet join up again. | 0.02 | Always. |
| `bond_length` | `moving_nuclei` | Solve the electrons for one length after another, until the nuclei are not pushed. | 0.06 | The bond joins C, N, or O to another of them or to H, and is single, double, or triple. |
| `swing_time` | `moving_nuclei` | Pull two nuclei apart, let go, and move them as their electrons push, until they turn back. | 0.01 | The atoms are H, He, Li, C, N, or O, and the molecule is not O2, so its electrons pair up. |
| `field_of_shell` | `electrostatics` | Cut a charged shell into 1600 equal pieces, and add up the push of every one. | 0.001 | The place is further from the centre than twice the radius of the shell. |
| `two_body_period` | `orbits` | Let two bodies pull on each other, step by step, and time them from closest to furthest. | 0.0001 | The orbit closes (eccentricity below 1), and is over 1000 times larger than pull / c^2. |
| `vibration_period` | `oscillations` | Join two bodies by a spring, stretch it by a tenth, let go, and time a quarter swing. | 1e-05 | Always. |
| `pendulum_period` | `oscillations` | Let go of the bob and follow it along its arc, step by step, until it hangs straight down. | 1e-05 | The pendulum swings to each side, by less than half a turn. |
| `mass_of_trapped_energy` | `relativity` | Push a box with a pulse of light bouncing in it, and see how hard it resists. | 1e-06 | The box picks up less than a millionth of light speed while light crosses it. |
| `level_around_nucleus` | `schrodinger` | Find the energy at which a wave around a nucleus fades away instead of growing. | 0.002 | The numbers are whole, with protons from 1 up and n > l >= 0. |
| `tunnelling_chance` | `wells` | Follow the wave of a particle through the barrier, one thin slice at a time. | 0.0001 | The energy is above zero and below the barrier, which is far below the rest energy. |
| `moment_of_inertia` | `turning_bodies` | Cut the body into many equal pieces and add mass times distance squared for each. | 0.001 | Always. |
| `string_frequency` | `waves` | Hang `count` equal beads (24 unless said) on a thread, pull them into a wave, let go. | 0.01 | The mode is a whole number from 1 to 3, so each wave spans many of the 24 beads. |
| `sound_speed` | `waves` | Cut a 1 m tube of gas, closed at both ends, into 16 cells, and let it slosh once. | 0.005 | Always. |
| `steps_to_part` | `chaos` | Follow two paths of the map at r = 4 that start `start` apart until they are `limit` apart. | 0.1 | The start is below a thousandth of the limit, and the limit below a tenth. |
| `rod_middle` | `heat_flow` | Cut a rod into 21 cells that pass heat to their neighbours, and follow them in small steps. | 0.01 | The rod is watched for at most a quarter of L^2 / D, so that the hump has not faded far. |
| `glowing_lump` | `heat_flow` | A lump loses heat only by glowing, at e * sigma * A * (T^4 - T_s^4), and gains none back. | 0.05 | The lump is within a thirtieth of its surroundings' absolute temperature of them. |
| `drop_excess_pressure` | `surfaces` | Blow up a drop a little and down a little, and find the pressure that balances the energy. | 0.0001 | The radius is at least 1 nm, as for Laplace's law: below that a drop is a few molecules. |
| `jurin_height` | `surfaces` | Lift a liquid in a tube and find the height of least energy, by halving. | 0.01 | The tube is under a quarter of the capillary length wide, and the liquid wets it. |
| `ripple_area_change` | `surfaces` | Ripple a jet with the same volume and add up its area, piece by piece along its length. | 0.05 | The ripple is under a tenth of the radius high. |
| `drop_vapour_ratio` | `surfaces` | Take a thousandth of a drop's moles away and put as many back, and read off the vapour. | 0.0001 | The radius is at least 9 nm, as for Kelvin's law. |
| `field_on_loop_axis` | `currents` | Cut a loop into 48 pieces, and add the field of each on the axis, at a height above it. | 1e-06 | Always. |
| `field_near_long_wire` | `currents` | Cut a straight wire into pieces an eighth of the distance long, and add them up. | 0.01 | The wire is at least twenty times as long as the place is far from it. |
| `field_in_long_coil` | `currents` | Stack one loop of 8 pieces for every turn of a coil, and add the field at its middle. | 0.01 | The coil is at least twenty times as long as its radius, and its turns are at most half a radius apart. |
| `turning_of_loop_about_y` | `currents` | Push on each of 24 pieces of a loop in the xy plane, and add up each push's turning. | 1e-06 | Always. |
| `field_of_small_loop` | `currents` | Cut a loop into 48 pieces, and add the field of each on the axis, at a height above it. | 0.02 | The place is at least ten times the radius of the loop from it, on its axis. |
| `cyclotron_period` | `charges_in_fields` | Follow a charge across a magnetic field, and time one turn. | 1e-06 | The speed is below a tenth of the speed of light. |
| `drift_speed` | `charges_in_fields` | Start a charge in crossed fields, moving at `start` along x, and follow it one turn. | 1e-06 | Twice E / B, and the speed of the start, together are below a tenth of the speed of light. |
| `rising_current` | `coils` | Close the switch and follow the current in 400 steps. | 1e-05 | The time is at most 400 times L / R, so that each of the 400 steps is shorter than L / R. |
| `swinging_charge` | `coils` | Let a charged capacitor push current through a coil, and follow it in 1000 steps. | 5e-05 | The time is at most 8 radians of the swing, and the charge is at least half its start. |
| `current_peak` | `coils` | Switch on a source of peak `voltage` and follow the loop, at least 200 steps to a cycle. | 0.001 | The resistance is between half and twice sqrt(L / C), and the frequency between half and four times that of the swing. |
| `spin_moment` | `magnetic_materials` | Weigh each of the 2S + 1 levels of one spin by its Boltzmann chance and average m. | 0.001 | The field is not zero, where the formula divides by it. |
| `curie_weiss_susceptibility` | `magnetic_materials` | 200 spins of 1/2, each pulling on all others, counted state by state. | 0.03 | The temperature is at least 3/2 of the Curie temperature. |
| `chain_pair` | `lined_up_spins` | Go through all 16,384 states of a ring of 14 spins and average s0 times s_distance. | 0.005 | The spacing is at most 3, and tanh(K) to the 8th is under 1/250. |
| `sheet_energy` | `lined_up_spins` | Go through all 65,536 states of a 4 by 4 sheet that wraps around, and average the energy. | 0.002 | The sheet is well below its critical temperature: u is at most 1/3, so kT is under 1.82 J. |
| `sheet_order` | `lined_up_spins` | Let an 8 by 8 sheet that wraps around flip one random spin at a time, and average its order. | 0.005 | The sheet is well below its critical temperature: u is at most 1/3, so kT is under 1.82 J. |
| `dice_drift_speed` | `conduction` | Push electrons with a field, and throw a die every hundredth of `time` for a collision. | 0.02 | Always. |
| `binding_energy` | `inside_stars` | Add up the gravity energy of each shell of the stepped polytrope, with no formula. | 1e-07 | The index is below 5, so the polytrope has a surface and a mass. |
| `radius_for_central_pressure` | `inside_stars` | Step the relativistic balance outward from the centre until the pressure is gone. | 1e-06 | The central pressure is above zero and under a hundred times density times c^2. |
| `radiation_rate` | `first_minutes` | Add up the energy of every mode of light, electron pairs, and neutrinos. | 0.01 | Electron pairs are either all still there or all gone: above 1.5 MeV or below 51 keV. |
| `weak_rate` | `first_minutes` | Count every neutrino and positron a neutron can meet, with blocking and electron mass. | 0.09 | The temperature is at least 1 MeV, twice the electron's mass, so electrons are light. |
| `photon_density` | `oldest_light` | Add up the photons of every frequency, in 150 slices of equal width in the logarithm. | 0.001 | Always. |
| `doubling_time` | `galaxies` | Follow a ripple in gas that pushes with pressure and pulls with gravity. | 0.01 | The wave is at least 1.1 times the Jeans length. |
| `free_fall_time` | `galaxies` | Drop a shell from rest inside a uniform cloud and follow it to the centre. | 0.001 | Always. |
| `growth_factor` | `galaxies` | Step the growth equation for Planck's share of matter. | 0.01 | The start is after the size passed a hundredth, and dark energy is under 2% of matter. |
| `tidal_stretch` | `tides` | Pull the near and far side of a body with Newton's inverse square, and subtract. | 0.01 | The body is at least 20 times its own radius away from what pulls it. |
| `hill_distance` | `tides` | Find where the net pull on the line through both bodies vanishes, halving a gap 60 times. | 0.012 | The second body weighs under a ten-thousandth of the first. |
| `alternating_gap` | `bands` | The gap above the fourth level of a ring of four cells, from the table of hops. | 1e-06 | Both hops are positive and differ by more than 2%, so that the gap is wider than the search for the levels can tell (1 in 1e6 is lost for a difference of 0.1%). |
| `band_states` | `bands` | Add up e^(-E/kT) over the waves that fit a periodic box 50 nm wide, with two spins. | 1e-08 | The thermal wavelength, h / sqrt(2 pi m k T), is less than a third of the box. |
| `junction_step` | `bands` | Find the filling level on each side of a junction by bisection, and take the difference. | 1e-06 | Both sides hold more than 500 n_i dopants. |
| `standing_wave_frequency` | `waves_of_atoms` | Put `atoms` equal masses on a ring, shift them as a standing wave, and follow them. | 0.0002 | The ring has 3 atoms or more, and the wave number is from 1 to half the number of atoms. |
| `band_edge` | `waves_of_atoms` | Make a ring of eight alternating atoms swing as one pure wave, and follow it. | 0.0001 | The atoms differ, and the heavy one is at most 30 times the light one. |
| `crystal_heat_capacity` | `waves_of_atoms` | Add up the quanta of every standing wave of a cubic crystal of 8 atoms a side. | 0.065 | The temperature is at least half the Debye temperature of the crystal. |
| `lopsided_stretch` | `waves_of_atoms` | Two atoms joined by a bond that pushes back harder than it pulls, followed for a half swing. | 0.015 | The lopsided part of the pull at the release point is under a tenth of the spring's. |
| `plasma_period` | `plasma` | Six sheets of electrons among ions that stay still are pulled back, let go, and followed. | 0.0001 | Always. |
| `purity_after` | `mixed_states` | Follow the Lindblad master equation of a qubit in 80 steps, from an equal superposition. | 0.0001 | T2 is at most twice T1, so that dephasing has a rate that is not negative, and the time is at most 40 T2, so that each of the 80 steps is shorter than T2 / 2. |
| `coherence_after_kicks` | `mixed_states` | Throw a die for each of 20,000 copies of an equal superposition, `steps` times. | 0.03 | Each kick turns the phase by at most a quarter of a radian, and steps x kick^2 is at most 1. |
| `search_chance` | `quantum_gates` | Start with equal amplitudes, then flip the wanted item's sign and diffuse, `steps` times. | 1e-06 | Always. |
| `coded_failure` | `quantum_gates` | Flip each qubit with chance p in all eight ways, mend, and add up the failures. | 1e-06 | Always. |
| `error_rate` | `quantum_gates` | Send every bit and basis. Eve reads a share of the qubits in a random basis, and resends. | 1e-06 | The share of qubits that Eve reads is between 0 and 1. |
| `hard_ball_tan_shift` | `scattering` | Start at the surface of a hard ball, where the wave is zero, and step the radial equation. | 1e-05 | The ball is not too small for the steps: k a is at least a third of the orbital number. |
| `square_well_tan_shift` | `scattering` | Step the radial equation of an s-wave through a square well, and then out of it. | 1e-05 | The steps can follow the well: k a is below 3 and K a is below 6, with K^2 = k^2 + k0^2. |
| `golden_rate` | `scattering` | Follow one state linked to many by Schroedinger's equation, until it has mostly gone. | 0.03 | The width 2 pi link^2 / spacing is over half a spacing and under a thirtieth of the band. |
| `critical_temperature` | `cold_atoms` | Warm a trap until its excited levels hold all the atoms, and give that temperature. | 0.04 | There are at least ten thousand atoms, so that levels lie close enough for a smooth sum. |
| `larmor_power` | `radiating_charges` | Fly 1 km out and add up the flow of energy through 128 patches of equal solid angle. | 0.005 | The charge moves at under a fortieth of the speed of light. |
| `fall_time` | `radiating_charges` | Follow a classical hydrogen electron as it radiates, until it is a hundredth as far out. | 0.02 | The orbit is over 100 classical electron radii wide, so the electron moves under 0.1 c. |
| `short_dipole_resistance` | `radiating_charges` | Add up a wire whose current falls in a straight line from the feed point to each tip. | 0.01 | The antenna is at most a tenth of a wavelength long. |
| `dipole_dipole` | `weak_attractions` | Place the four charges in space and add up the Coulomb energy of the four pairs across. | 0.005 | The dipoles are at least 20 times further apart than the length of each one. |
| `keesom` | `weak_attractions` | Average the energy of two dipoles over all their directions, each weighted by its Boltzmann factor. Directions: 24 slices of equal area for each polar angle, and 24 turns. | 0.01 | The energy of two dipoles side by side is under a fifth of kT. |
| `debye_induction` | `weak_attractions` | Bend an atom by the field of a dipole, made of two charges 0.01 nm apart and found with `electrostatics`, with the dipole along each of the 3 axes in turn. The energy of the bent atom is -1/2 a E^2, where the polarizability a is a' over k. Average the 3 turns. | 0.001 | The atom is further than 0.25 nm from the dipole, 25 times the gap between its charges. |
| `london_of_oscillators` | `weak_attractions` | Two charges on springs, one in each atom, pull on each other as dipoles do. Find the normal modes exactly, 3 pairs, and take the drop of the zero-point energy, a half hbar w a mode. | 0.05 | The atoms are so far apart that 25 times the product of their polarizability volumes is less than r^6. |
| `freezing_drop` | `solutions` | Find where ice and a counted solution have the same chemical potential. | 0.03 | The solute is under 2% of the molecules. |
| `osmotic_pressure` | `solutions` | Push pure water until its chemical potential matches the counted solution's. | 0.012 | The solute is under 2% of the molecules: under 1.1 mol per litre of water. |
| `steady_state_product` | `barriers` | Follow a reactant, an intermediate that it makes and unmakes, and the product. | 0.03 | The intermediate goes 50 times as fast as it comes, and the time is 200 times its life. |
| `slowest_step_product` | `barriers` | Follow a reactant through one intermediate to the product, each step going one way. | 0.01 | One step is 50 times slower than the other, and the time is 100 times what that takes. |
| `turnover_rate` | `catalysts` | Follow enzyme, substrate, the two bound together, and product, in small steps in time. | 0.005 | The enzyme is under a thousandth of the substrate plus the Michaelis constant. |
| `share_covered` | `catalysts` | Let 200 sites catch and let go of gas molecules, one chance event at a time. | 0.03 | The first gas lands on at least half of the occasions on which any gas lands. |
| `strongest_line` | `molecular_spectra` | Give each J its Boltzmann weight with 2J + 1 states, up to J = 60, and find the peak. | 0.05 | The thermal energy is 10 to 2000 times the gap hcB, so many levels are filled and 61 hold the peak. |
| `coulomb_energy` | `ionic_crystals` | Build a crystal of rock salt as a cube of ions, and add up the push on its centre ion. | 0.0003 | Always. |
| `field_splitting` | `metal_complexes` | The gap between the e-type and t-type d orbitals, by adding up the push of each point charge. | 1e-06 | The d electron stays inside the ligands: its mean r^4 is below distance^4. |

The raw physics is a model too, and starts from the laws of a deeper program. Hard balls obey
Newton, and the wave in a well obeys Schrodinger. Most laws on the [map](world.md) have no raw physics behind
them yet, and are taken as given or checked against another formula. Nothing is simulated for
particles, nuclei, or the cosmos. Molecules find their lengths, but not yet their angles, and only
molecules of two atoms swing. The next ones to add are those whose raw physics is already in the
library.

## Ranges that are checked

"Holds when" on the [map](world.md) describes a whole program. These laws also compute their own range, and refuse
any case outside it. A test keeps each line the same as the one in the code, and checks that the
library tries every law here both inside its range and outside it.

| Law | Program | Holds when |
| --- | --- | --- |
| `quarks_come_in_three_colors` | `strong_force` | The energy is between 5 and 40 GeV, well below the Z boson, so that only photons matter. |
| `box_levels` | `wells` | The particle's energy is below a thousandth of its rest energy. |
| `liquid_drop` | `binding` | The nucleus has at least 40 protons and neutrons. |
| `one_particle_sets_the_spin` | `shell_model` | One of the two numbers is magic, and the other is one more or one less than magic. |
| `decay_goes_downhill` | `decay` | This way to decay was measured, and so were the masses before and after. |
| `geiger_nuttall` | `alpha_tunnelling` | The numbers of protons and neutrons are both even, and it nearly always emits alphas. |
| `fermi_rule` | `beta_spectrum` | The nucleus has at most 10 protons, so that its pull on the electron is gentle. |
| `weisskopf_estimate` | `gamma_decay` | The photon has over 10 keV; below that, electrons of the atom take the energy. |
| `fine_structure_rule` | `fine_structure` | The nucleus has at most 10 protons. |
| `harder_to_ionize_to_the_right` | `periodic_trends` | The two atoms are in the same row of the table. |
| `smaller_to_the_right` | `periodic_trends` | The two atoms are in the same row of the table. |
| `larger_and_looser_below` | `periodic_trends` | The two atoms have the same number of outer electrons, in different rows. |
| `weak_acid` | `acids` | The acid makes at least a hundred times more H+ than water does. |
| `buffer` | `acids` | Both forms are at least a hundred times more common than H+ and OH-. |
| `aromatic` | `conjugation` | The ring has an even number of atoms, so each electron can have a partner. |
| `one_ratio_for_all` | `superconductivity` | The attraction is weak: the gap is below 2 k T_c, which leaves out lead and mercury. |
| `clausius_clapeyron` | `phases` | The temperature is within 5% of the boiling point at one atmosphere. |
| `hooke` | `solids` | The solid stretches by less than a thousandth. |
| `dulong_petit` | `solids` | The solid is warmer than its Einstein temperature. |
| `stokes_drag` | `viscous_flow` | The fluid must flow far more smoothly than in a tap: a Reynolds number below 0.1. |
| `brownian_motion` | `diffusion` | The time is over a thousand times as long as a grain remembers its last push. |
| `blast_wave` | `blast_waves` | The pressure behind the front is over 10 times the pressure `outside`, ahead of it. |
| `currents_balance` | `circuits` | The circuit is at most a tenth as long as the waves its signals would make. |
| `voltages_balance` | `circuits` | The circuit is at most a tenth as long as the waves its signals would make. |
| `rayleigh` | `photon_scattering` | The particle is at most a tenth of a wavelength across. |
| `thin_lens` | `optics` | The opening is over 100 wavelengths wide, so light can be drawn as rays. |
| `momentum_is_conserved` | `mechanics` | Every speed is below a tenth of the speed of light. |
| `energy_of_motion` | `mechanics` | The speed is below a tenth of the speed of light. |
| `small_pendulum` | `oscillations` | The pendulum swings less than 0.1 radians, about 6 degrees, to each side. |
| `kepler_third` | `orbits` | Gravity is weak: the orbit is over 1000 times larger than pull / c^2. |
| `light_bends` | `curved_spacetime` | Light passes over 1000 times further out than pull / c^2. |
| `orbits_turn` | `curved_spacetime` | The closest point of the orbit is over 1000 times further out than pull / c^2. |
| `orbits_shrink` | `gravitational_waves` | The masses move slowly: one orbit takes over 10,000 times G M / c^3. |
| `friedmann` | `expansion` | Distances were over a hundredth of what they are today. |
| `hubble_law` | `expansion` | The galaxy moves away at less than a tenth of the speed of light. |
| `rolling_acceleration` | `turning_bodies` | The friction needed to keep the body from slipping is no more than the ground can give. |
| `top_precession` | `turning_bodies` | The top spins over 100 times faster than it precesses, and its sideways inertia is small. |
| `foucault_turn` | `turning_bodies` | The pendulum swings less than 0.1 radians, and its own turn is under 1% of the Earth's. |
| `clairaut` | `turning_bodies` | The outward acceleration at the equator is under a two-hundredth of gravity. |
| `doppler` | `waves` | The source is slower than sound, and the listener does not run away faster than sound. |
| `mach_cone` | `waves` | The source moves faster than sound. |
| `shallow_water` | `waves` | The water is shallower than a twentieth of a wavelength. |
| `deep_water` | `waves` | The water is deeper than half a wavelength. |
| `feigenbaum_scaling` | `chaos` | The last gap, between the second and third values, is below a two-hundredth. |
| `full_map_exponent` | `chaos` | r is 4, and k is between 0 and 2^length - 1. |
| `grows_exponentially` | `chaos` | The later gap is below a hundredth of a radian. |
| `fourier` | `heat_flow` | The slab is at least a micrometre thick: in a thinner film heat can fly across unhindered. |
| `newton_cooling` | `heat_flow` | The body is within a thirtieth of its surroundings' absolute temperature of them. |
| `linear_expansion` | `heat_flow` | The temperature changes by at most 30 K: a metal's coefficient then moves by under 5%. |
| `kirchhoff` | `heat_flow` | Both are for the same wavelength of light (and the same direction and polarization). |
| `convection_onset` | `heat_flow` | The layer is warmer below and at least ten times wider than deep, so sides hardly matter. |
| `laplace` | `surfaces` | The smaller radius of the surface is at least 1 nm. |
| `jurin` | `surfaces` | The radius of the tube is below a quarter of the capillary length. |
| `kelvin` | `surfaces` | The smallest radius of the surface is at least 9 nm. |
| `biot_savart` | `currents` | The piece is shorter than a tenth of the distance from it to the place. |
| `cyclotron_law` | `charges_in_fields` | The speed is below a tenth of the speed of light. |
| `drift_law` | `charges_in_fields` | The electric field is across the magnetic one, and E / B is below a tenth of light's. |
| `velocity_filter` | `charges_in_fields` | The speed is below a tenth of the speed of light. |
| `magnetic_mirror` | `charges_in_fields` | The circle that the charge turns in is under a twentieth of the length of the bottle. |
| `long_coil` | `coils` | The coil is at least ten times as long as it is wide. |
| `ideal_transformer` | `coils` | The current that magnetises the core is at most a tenth of the current into the primary. |
| `curie_law` | `magnetic_materials` | The magnetic energy g mu_B S B is below a tenth of k T. |
| `curie_weiss` | `magnetic_materials` | The sample is warmer than its Weiss temperature. |
| `langevin_diamagnetism` | `magnetic_materials` | The atom has no net angular momentum, so only the diamagnetic part is left. |
| `spontaneous_magnetization` | `lined_up_spins` | Yang's formula needs a temperature below the critical one: sinh(2J/kT) above 1. |
| `mean_field_magnetization` | `lined_up_spins` | Mean field has a magnetic solution only when zJ is above kT. |
| `drude` | `conduction` | The field changes less than once in a tenth of a turn per collision: 2 pi f time < 1/10. |
| `hall` | `conduction` | An electron turns by less than a tenth of a radian between collisions: e B time / mass. |
| `wiedemann_franz` | `conduction` | The thermal energy k T is under a tenth of the highest filled electron energy. |
| `quantum_hall` | `conduction` | The filling is a whole number, and the level spacing is over ten times k T. |
| `hydrostatic_balance` | `inside_stars` | The star is over 100 times larger than pull / c^2, so gravity is weak. |
| `eddington_limit` | `inside_stars` | The light is soft: a photon carries under a hundredth of the electron's rest energy. |
| `mass_luminosity` | `inside_stars` | The star has between 0.8 and 6 solar masses. |
| `balance_of_neutrons_and_protons` | `first_minutes` | The weak reactions are at least 20 times faster than the expansion. |
| `photons_hold_deuterium_back` | `first_minutes` | The temperature is under a tenth of the rest energy of a nucleon. |
| `neutrons_end_up_in_helium` | `first_minutes` | Fewer than one photon per baryon can split a deuteron. |
| `saha` | `oldest_light` | Helium is under a hundredth ionised, so hydrogen gives nearly all the electrons. |
| `acoustic_angle` | `oldest_light` | The angle is under a tenth of a radian, where an angle and its sine agree. |
| `tully_fisher` | `galaxies` | The flat speed is 50 km/s or more, or its bounds reach that far. |
| `einstein_ring` | `galaxies` | The ring is under a hundredth of a radian across from its centre. |
| `equilibrium_tide` | `tides` | The body is at least 20 times the radius of the sphere it pulls away. |
| `tight_binding` | `bands` | The wave number is within pi / a of zero, where each state is listed once. |
| `effective_mass` | `bands` | The wave number is less than a quarter of one over the spacing. |
| `counting` | `bands` | The cell holds an odd number of electrons, or the two hops differ. |
| `mass_action` | `bands` | Both carriers are fewer than a twentieth of the states of their band. |
| `junction_voltage` | `bands` | Both sides hold more than 500 n_i dopants, and fewer than a twentieth of the states. |
| `shockley` | `bands` | The forward voltage is below the built-in step, so a barrier is left. |
| `dispersion` | `waves_of_atoms` | The wave is longer than two spacings: the wavenumber is at most pi over the spacing. |
| `sound_speed` | `waves_of_atoms` | The wave is more than 60 spacings long: the wavenumber times the spacing is below 1/10. |
| `gap_between_branches` | `waves_of_atoms` | The two masses differ. |
| `cold_solid` | `waves_of_atoms` | The temperature is below a fortieth of the Debye temperature. |
| `debye` | `waves_of_atoms` | The temperature is at least a quarter of the Debye temperature. |
| `debye_shielding` | `plasma` | The shielding sphere holds at least ten electrons, and an electron in the potential has less energy than k T. |
| `saha_equation` | `plasma` | The Debye sphere of the freed electrons holds at least ten of them. |
| `frozen_in_field` | `plasma` | The field takes 100 times longer to seep through the matter than the matter to move. |
| `lawson_criterion` | `plasma` | Bremsstrahlung is under a fifth of the helium heat, and the temperature is at most 100 keV, where the table of reactivities ends. |
| `average_is_trace` | `mixed_states` | The matrix `rho` is a qubit state: Hermitian, trace 1, and no negative eigenvalue. |
| `entropy_is_bounded` | `mixed_states` | The matrix `rho` is a qubit state: Hermitian, trace 1, and no negative eigenvalue. |
| `no_cloning` | `quantum_gates` | The gate copies both basis states, 0 and 1, correctly. |
| `three_copies_mend` | `quantum_gates` | At most one of the three qubits is flipped. |
| `copies_help` | `quantum_gates` | A qubit flips with a chance below one half. |
| `low_energy_area` | `scattering` | The wave is slow: k times the scattering length and k times the reach are both below 1/10. |
| `born_shift` | `scattering` | The well is shallow: k0 a is below 1/2. |
| `rutherford` | `scattering` | The screen is wide, q L above 20, and Born holds: C / (hbar v) is below 1/10. |
| `trap_condensate_fraction` | `cold_atoms` | The temperature is at or below the critical one, and there are at least 10,000 atoms. |
| `quantized_whirls` | `cold_atoms` | The phase of the condensate turns a whole number of times around the loop. |
| `larmor` | `radiating_charges` | The charge moves at under a fortieth of the speed of light. |
| `raoult` | `solutions` | The solvent is more than nine tenths of the molecules, and at most all of them. |
| `henry` | `solutions` | The dissolved gas is under 0.1 mol/L, which is under 0.2% of the molecules. |
| `solubility_product` | `solutions` | The ionic strength is under 0.01 mol/L, where concentrations stand in for activities. |
| `common_ion_effect` | `solutions` | The ionic strength, with the added salt and its partner ion, is under 0.01 mol/L. |
| `debye_hueckel` | `solutions` | Charges multiply to at most 2, and that times the ionic strength is at most 0.006 mol/kg. |
| `oxidation_number_of` | `oxidation` | The species is drawn (or is one atom), and no bond in it is a close call. |
| `numbers_add_up_to_the_charge` | `oxidation` | There is one number for each atom of the species. |
| `electrons_lost_equal_electrons_gained` | `oxidation` | Every species in the reaction is drawn (or one atom), and no bond is a close call. |
| `half_reactions_add_up` | `oxidation` | The first half-reaction gives off electrons and the second takes them up. |
| `dissolves_in` | `oxidation` | Both couples are in the table. |
| `gibbs_energy_adds` | `oxidation` | The steps' half-reactions, added up, make the whole half-reaction, or several of it. |
| `disproportionates` | `oxidation` | The first half-reaction makes the species, and the second uses it up. |
| `eyring` | `barriers` | The barrier is over ten times the thermal energy, so few molecules are at the top. |
| `diffusion_limit` | `barriers` | At least one of the two is uncharged, so nothing pulls them together or pushes them apart. |
| `sustained_swing` | `catalysts` | A is above zero and B is at least 10% above 1 plus A squared, so a small push grows. |
| `born_lande` | `ionic_crystals` | Both elements are listed, and differ in electronegativity by more than 1.7: mostly ionic. |
| `spin_follows_the_gap` | `metal_complexes` | The ion is octahedral with 4 to 7 d electrons, the only counts that can fill either way. |
| `spin_only` | `metal_complexes` | The ion is octahedral and its t_2g set is empty, half full, or full. |
| `eighteen_electrons` | `metal_complexes` | Every ligand is a pi acid: carbon monoxide, cyclopentadienyl, or cyanide. |
