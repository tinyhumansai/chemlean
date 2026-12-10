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
| `spread_of_mean` | `errors` | Draw 4000 sets of readings, average each set, and see how far the averages scatter. | 0.05 | Always. |
| `spread_after` | `errors` | Draw 4000 readings, put each into the formula, and see how far the results scatter. | 0.05 | The slope changes by less than a tenth anywhere within one spread of the value. |
| `visibility_left` | `decoherence` | Let 4000 waves meet, each with a phase of its own, and compare bright with dark stripes. | 0.05 | The phase trembles by at most 1 radian, beyond which chance swamps what is left. |
| `spread_of_counts` | `noise` | Let events happen at random times, and count them in 2000 stretches of time. | 0.07 | Always. |
| `chance_of_quanta` | `statistical_mechanics` | Give 500 particles the same energy, let them trade it at random, and count who has what. | 0.03 | Always. |
| `halves_at_rest` | `kinetics` | Follow 1000 pairs of molecules that fall apart, while halves that meet join up again. | 0.02 | Always. |
| `bond_length` | `moving_nuclei` | Solve the electrons for one length after another, until the nuclei are not pushed. | 0.06 | The bond joins C, N, or O to another of them or to H, and is single, double, or triple. |
| `swing_time` | `moving_nuclei` | Pull two nuclei apart, let go, and move them as their electrons push, until they turn back. | 0.01 | The atoms are H, He, Li, C, N, or O, and the molecule is not O2, so its electrons pair up. |
| `bond_angle` | `bond_angles` | Put the nuclei down unevenly, and let their electrons push them until they rest. | 0.1 | C, N, or O has two or more bonds, a charge of 0 or 1, and no lone pair near a double bond. |
| `field_of_shell` | `electrostatics` | Cut a charged shell into 1600 equal pieces, and add up the push of every one. | 0.001 | The place is further from the centre than twice the radius of the shell. |
| `two_body_period` | `orbits` | Let two bodies pull on each other, step by step, and time them from closest to furthest. | 0.0001 | The eccentricity is at most 0.9, and the orbit is over 1000 times larger than pull / c^2. |
| `vibration_period` | `oscillations` | Join two bodies by a spring, stretch it by a tenth, let go, and time a quarter swing. | 1e-05 | Always. |
| `pendulum_period` | `oscillations` | Let go of the bob and follow it along its arc, step by step, until it hangs straight down. | 1e-05 | The pendulum swings to each side, by less than half a turn. |
| `mass_of_trapped_energy` | `relativity` | Push a box with a pulse of light bouncing in it, and see how hard it resists. | 1e-06 | The box picks up less than a millionth of light speed while light crosses it. |
| `level_around_nucleus` | `schrodinger` | Find the energy at which a wave around a nucleus fades away instead of growing. | 0.002 | The numbers are whole, with protons from 1 up and n > l >= 0. |
| `chance_to_stay` | `time_evolution` | Follow one level that is linked to each of 81 others, by Schroedinger's equation. | 0.03 | At most two lifetimes, below pi / spacing, and over 20 / width; the width is 20 rates. |
| `chance_to_jump` | `time_evolution` | Start in the lower level, sweep the energies past each other in small steps, and look. | 0.01 | The link is not zero, the energies sweep, and the chance to jump is over a thousandth. |
| `phase_of_a_round_trip` | `geometric_phase` | Lead a spin by a slowly turning field, once each way, and compare the two phases. | 0.005 | The field leans from upright by more than nothing and less than a sixth of a turn. |
| `phase_left` | `open_systems` | Link a qubit to spins that are each up and down at once, and look at the qubit alone. | 0.01 | Many links of about the same strength: each turns by at most 0.3, and together by 1. |
| `lowest_energy` | `spin_chains` | Start with every spin along the field, and take away what has more energy, step by step. | 1e-06 | The ring has from 3 to 7 spins, and the field is not below zero. |
| `chance_flipped` | `physical_qubits` | Follow the spin in a field that shakes along one line, 40 steps for each of its rounds. | 0.02 | The wave turns the spin over 40 times more slowly than the spin itself, by 1/5 to 4/5. |
| `circuit_gap` | `physical_qubits` | Let pairs of electrons hop on and off the island, and find the lowest two levels. | 0.005 | The energy of the junction is from 50 to 1000 times that of one charge on the island. |
| `chance_to_arrive` | `path_integrals` | Cut the time into 400 slices, and integrate over every place at each moment between them. | 0.0001 | The time is above zero and at most 3, before half a round (pi) is over. |
| `lowest_swing` | `path_integrals` | Add up every path with the weight exp(-energy * slice), until one slice is like the next. | 0.002 | The strength is from 1/4 to 2: slices of 1/10 are short, and 61 places close enough. |
| `level_by_area` | `wells` | Guess an energy, follow the wave out from the middle, and count where it crosses zero. | 0.02 | The level is from 2 to 8, and the well grows as the 2nd, 4th, or 6th power. |
| `errors_in_the_key` | `quantum_information` | Send each bit in each kind, let somebody read it in either kind and send on what they saw. | 0 | The share of the qubits that somebody reads on the way is from 0 to 1. |
| `chance_to_find` | `quantum_algorithms` | Run the circuit: ask, then reverse everything but the even sum, and measure all qubits. | 0 | There are 1 to 6 qubits, and at most 12 steps. |
| `chance_of_each` | `stabilizers` | Run the circuit on the full state, and take the chance of its most likely outcome. | 0 | There are at most 12 qubits, so that every amplitude can be written down. |
| `three_fail` | `error_correction` | Flip the three qubits in each of the eight ways, look after them, and add up the failures. | 0 | The chance that a qubit flips is from 0 to 1. |
| `tunnelling_chance` | `wells` | Follow the wave of a particle through the barrier, one thin slice at a time. | 0.0001 | The energy is above zero and below the barrier, which is far below the rest energy. |
| `shadow_edge` | `black_hole_paths` | Fire light past the hole, closer and closer, until one ray falls in. | 0.0001 | The turn is from 0 up to, but not including, 1, and the way is 1 or -1. |
| `last_orbit` | `black_hole_paths` | Put bodies on circles, nudge each inwards, and find the smallest circle that holds. | 0.005 | The turn is from 0 up to, but not including, 1, and the way is 1 or -1. |
| `binding_number` | `star_interiors` | Build the star shell by shell, and add up the pull on each from all that lies inside it. | 0.0001 | The index is from 0 up to, but not including, 5. |
| `heaviest_white_dwarf` | `compact_stars` | Build a star of cold electrons that move at 0.9998 of the speed of light in its middle. | 0.003 | Always. |
| `tidal_stretch` | `tides` | Cut a round body into small blocks, add up the pull on each half, and compare the two. | 0.01 | The other body is at least 10 times as far away as the radius of this one. |
| `balance_point` | `tides` | Put a third body on the line, and move it until it keeps its distance from both. | 0.03 | The lighter body has less than a thousandth of the mass of the other, and side is 1 or -1. |
| `wobble_speed` | `exoplanets` | Let a star and a planet circle each other, step by step, and watch how fast the star goes. | 0.001 | The eccentricity is at most 0.9, and the orbit is over 1000 times larger than pull / c^2. |
| `tunnelling_rate` | `star_fusion` | Let pairs of nuclei in a hot gas meet at every speed, and add up how often they fuse. | 0.005 | Most pairs fuse at 3.5 to 40 times kT, where the strength is within a tenth of that at rest. |
| `places` | `starlight` | Let an electron be any wave that fits in a box, and count how easily heat makes each. | 1e-06 | It is above zero, and so low that k T is under a hundredth of an electron's rest energy. |
| `way_nearby` | `distances` | Let light cross a universe that grows, step by step, and stretch what lies behind it. | 0.01 | The light is stretched by at most a tenth, and the share of matter is from 0 to 1. |
| `light_white_dwarf_radius` | `compact_stars` | Build cold stars of carbon, shell by shell, until one has this mass, and measure it. | 0.02 | The star weighs less than a tenth of the Sun, so its electrons are slow. |
| `moment_of_inertia` | `turning_bodies` | Cut the body into many equal pieces and add mass times distance squared for each. | 0.001 | Always. |
| `string_frequency` | `waves` | Hang `count` equal beads (24 unless said) on a thread, pull them into a wave, let go. | 0.01 | The mode is a whole number from 1 to 3, so each wave spans many of the 24 beads. |
| `sound_speed` | `waves` | Cut a 1 m tube of gas, closed at both ends, into 16 cells, and let it slosh once. | 0.005 | The heat ratio is above 1, and the molar mass and the temperature are above zero. |
| `steps_to_part` | `chaos` | Follow two paths of the map at r = 4 that start `start` apart until they are `limit` apart. | 0.1 | The start is from 2^-160 up, and below 2^-30 of the limit, and the limit is below a tenth. |
| `rod_middle` | `heat_flow` | Cut a rod into 21 cells that pass heat to their neighbours, and follow them in small steps. | 0.01 | The rod is watched for at most a quarter of L^2 / D, so that the hump has not faded far. |
| `glowing_lump` | `heat_flow` | A lump loses heat only by glowing, at e * sigma * A * (T^4 - T_s^4), and gains none back. | 0.05 | The lump is within a sixtieth of its surroundings' absolute temperature of them, and the time is at most 20 time constants. The capacity and area are above zero, the emissivity is above zero and at most 1, and the time is not negative. |
| `drop_excess_pressure` | `surfaces` | Blow up a drop a little and down a little, and find the pressure that balances the energy. | 1e-06 | The radius is at least 1 nm, as for Laplace's law, and the tension is above zero. |
| `jurin_height` | `surfaces` | Lift a liquid in a tube and find the height of least energy, by halving. | 0.01 | The tube is under two ninths of the capillary length wide, and the liquid wets it at an angle of at most 60 degrees. |
| `ripple_area_change` | `surfaces` | Ripple a jet with the same volume and add up its area, piece by piece along its length. | 0.05 | The ripple is at most a twentieth of the radius high, gentle, and not near the neutral one. |
| `drop_vapour_ratio` | `surfaces` | Take a thousandth of a drop's moles away and put as many back, and read off the vapour. | 0.0001 | The radius is at least 9 nm, as for Kelvin's law, and the rest are above zero. |
| `field_on_loop_axis` | `currents` | Cut a loop into 48 pieces, and add the field of each on the axis, at a height above it. | 1e-06 | The radius is above zero and the current is not zero. |
| `field_near_long_wire` | `currents` | Cut a straight wire into pieces an eighth of the distance long, and add them up. | 0.01 | The wire is at least twenty times as long as the place is far from it. |
| `field_in_long_coil` | `currents` | Stack one loop of 8 pieces for every turn of a coil, and add the field at its middle. | 0.01 | The coil is at least twenty times as long as its radius, and its turns are at most half a radius apart. |
| `turning_of_loop_about_y` | `currents` | Push on each of 24 pieces of a loop in the xy plane, and add up each push's turning. | 1e-06 | The radius is above zero, and neither the current nor the field along x is zero. |
| `field_of_small_loop` | `currents` | Cut a loop into 48 pieces, and add the field of each on the axis, at a height above it. | 0.02 | The place is at least ten times the radius of the loop from it, on its axis. |
| `cyclotron_period` | `charges_in_fields` | Follow a charge across a magnetic field, and time one turn. | 1e-06 | The speed is above zero and below a tenth of light's, and mass and field are above zero. |
| `drift_speed` | `charges_in_fields` | Start a charge in crossed fields, moving at `start` along x, and follow it one turn. | 1e-06 | Twice E / B, and the speed of the start, together are below a tenth of the speed of light. |
| `rising_current` | `coils` | Close the switch and follow the current in 400 steps. | 1e-05 | The time is from 0 to 400 times L / R, so each of the 400 steps is shorter than L / R. |
| `swinging_charge` | `coils` | Let a charged capacitor push current through a coil, and follow it in 2000 steps. | 5e-05 | The time is from 0 to 8 radians of the swing, and the charge is at least half its start. |
| `current_peak` | `coils` | Switch on a source of peak `voltage` and follow the loop, at least 400 steps to a cycle. | 0.001 | The resistance is between half and twice sqrt(L / C), and the frequency between half and four times that of the swing, all in their units and above zero. |
| `spin_moment` | `magnetic_materials` | Weigh each of the 2S + 1 levels of one spin by its Boltzmann chance and average m. | 0.001 | The magnetic energy g mu_B S B is at least 1e-5 of k T, so the level sum keeps its digits. |
| `curie_weiss_susceptibility` | `magnetic_materials` | 1600 spins of 1/2, each pulling on all others, counted state by state. | 0.01 | The temperature is at least 3/2 of the Curie temperature, and all are above zero. |
| `chain_pair` | `lined_up_spins` | Go through all 16,384 states of a ring of 14 spins and average s0 times s_distance. | 0.005 | The spacing is at most 3, and tanh(K) to the 8th is under 1/250. |
| `sheet_energy` | `lined_up_spins` | Go through all 65,536 states of a 4 by 4 sheet that wraps around, and average the energy. | 0.002 | The sheet is well below its critical temperature: u is in (0, 1/3], so kT is under 1.82 J. |
| `sheet_order` | `lined_up_spins` | Let an 8 by 8 sheet that wraps around flip one random spin at a time, and average its order. | 0.005 | The sheet is well below its critical temperature: u is in (0, 3/10], so kT < 1.66 J. |
| `dice_drift_speed` | `conduction` | Push electrons with a field, and throw a die a thousand times in `time` for a collision. | 0.01 | The mass and the time are above zero, and the field and the charge are not zero. |

The raw physics is a model too, and starts from the laws of a deeper program. Hard balls obey
Newton, and the wave in a well obeys Schrodinger. Most laws on the [map](world.md) have no raw physics behind
them yet, and are taken as given or checked against another formula. Nothing is simulated for
particles, nuclei, or the universe as a whole. Molecules find their lengths and angles, but
only molecules of two atoms swing. The next ones to add are those whose raw physics is
already in the library.

## Ranges that are checked

"Holds when" on the [map](world.md) describes a whole program. These laws also compute their own range, and refuse
any case outside it. A test keeps each line the same as the one in the code, and checks that the
library tries every law here both inside its range and outside it.

| Law | Program | Holds when |
| --- | --- | --- |
| `quarks_come_in_three_colors` | `strong_force` | The energy is between 5 and 40 GeV, well below the Z boson, so that only photons matter. |
| `flips_travel` | `spin_chains` | The ring has at least three spins, so each has two neighbours. |
| `copies_only_what_can_be_told_apart` | `quantum_information` | The circuit copies both states. |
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
| `dodging_is_found` | `coupled_clusters` | No two electrons leave their orbitals with an amount over 1/4, as in bonds at rest. |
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
| `johnson_nyquist` | `noise` | The highest frequency is so low that h f is below a fiftieth of k T. |
| `rayleigh` | `photon_scattering` | The particle is at most a tenth of a wavelength across. |
| `thin_lens` | `optics` | The opening is over 100 wavelengths wide, so light can be drawn as rays. |
| `momentum_is_conserved` | `mechanics` | Every speed is below a tenth of the speed of light. |
| `energy_of_motion` | `mechanics` | The speed is below a tenth of the speed of light. |
| `small_pendulum` | `oscillations` | The pendulum swings less than 0.1 radians, about 6 degrees, to each side. |
| `kepler_third` | `orbits` | Gravity is weak: the orbit is over 1000 times larger than pull / c^2. |
| `pressure_holds_the_weight` | `star_interiors` | Gravity is weak: the layer is over 1000 times further out than G M / c^2. |
| `a_planet_hides_its_share_of_the_star` | `exoplanets` | The planet is smaller than the star. |
| `light_bends` | `curved_spacetime` | Light passes over 1000 times further out than pull / c^2. |
| `orbits_turn` | `curved_spacetime` | The closest point of the orbit is over 1000 times further out than pull / c^2. |
| `orbits_shrink` | `gravitational_waves` | The masses move slowly: one orbit takes over 10,000 times G M / c^3. |
| `friedmann` | `expansion` | Distances were over a hundredth of what they are today. |
| `hubble_law` | `expansion` | The galaxy moves away at less than a tenth of the speed of light. |
| `rolling_acceleration` | `turning_bodies` | The friction needed to keep the body from slipping is no more than the ground can give. |
| `top_precession` | `turning_bodies` | The top spins over 100 times faster than it precesses, and its sideways inertia is small. |
| `foucault_turn` | `turning_bodies` | The pendulum swings less than 0.1 radians, and its own turn is under 1% of the Earth's. |
| `clairaut` | `turning_bodies` | The outward acceleration at the equator is above zero, under a two-hundredth of gravity. |
| `doppler` | `waves` | The source is slower than sound, and the listener does not run away faster than sound. |
| `mach_cone` | `waves` | The source moves faster than sound, which is above zero. |
| `shallow_water` | `waves` | The water is under a twentieth of a wavelength deep, and the waves are 25 cm or longer. |
| `deep_water` | `waves` | The water is deeper than half a wavelength, and the waves are 25 cm or longer. |
| `harmonic` | `waves` | The mode is a whole number from 1 up, and the lowest note is above zero. |
| `closed_pipe_harmonic` | `waves` | The mode is a whole number from 1 up, and the lowest note is above zero. |
| `feigenbaum_scaling` | `chaos` | The last gap, between the second and third values, is below a two-hundredth. |
| `full_map_exponent` | `chaos` | r is 4, and k is between 0 and 2^length - 1. |
| `grows_exponentially` | `chaos` | The first gap is above zero, the later one below a hundredth of a radian, and time is not negative. |
| `fourier` | `heat_flow` | The slab is at least a micrometre thick: in a thinner film heat can fly across unhindered. |
| `newton_cooling` | `heat_flow` | The body is within a sixtieth of its surroundings' absolute temperature of them, and the time constant is above zero and the time is not negative. |
| `linear_expansion` | `heat_flow` | The temperature changes by at most 30 K: a metal's coefficient then moves by under 5%. |
| `kirchhoff` | `heat_flow` | Both are for the same wavelength of light (and the same direction and polarization). |
| `convection_onset` | `heat_flow` | The layer is warmer below and at least ten times wider than deep, so sides hardly matter. |
| `laplace` | `surfaces` | The smaller radius of the surface is at least 1 nm, and the tension is above zero. |
| `jurin` | `surfaces` | The tube is under two ninths of the capillary length wide, and the liquid wets it at an angle of at most 60 degrees. |
| `kelvin` | `surfaces` | The smallest radius of the surface is at least 9 nm, and the rest are above zero. |
| `film_pull` | `surfaces` | The tension and the length are above zero. |
| `rayleigh_plateau` | `surfaces` | The radius and the wavelength are above zero. |
| `biot_savart` | `currents` | The piece is shorter than a tenth of the distance from it to the place. |
| `cyclotron_law` | `charges_in_fields` | The speed is above zero and below a tenth of light's, and mass and field are above zero. |
| `drift_law` | `charges_in_fields` | The electric field is across the magnetic one, and E / B is below a tenth of light's. |
| `velocity_filter` | `charges_in_fields` | The speed is below a tenth of the speed of light, and the magnetic field is not zero. |
| `magnetic_mirror` | `charges_in_fields` | The circle is under a twentieth of the bottle, and the pitch sine is 3/5 up to below 1. |
| `long_coil` | `coils` | The coil is at least ten times as long as it is wide. |
| `curie_law` | `magnetic_materials` | The magnetic energy g mu_B S B is below a tenth of k T. |
| `curie_weiss` | `magnetic_materials` | The Weiss temperature is above zero, and the sample is at 3/2 of it or warmer. |
| `langevin_diamagnetism` | `magnetic_materials` | The atom has no net angular momentum, so only the diamagnetic part is left. |
| `spontaneous_magnetization` | `lined_up_spins` | Yang's formula needs a temperature below the critical one: sinh(2J/kT) above 1. |
| `mean_field_magnetization` | `lined_up_spins` | Mean field has a magnetic solution only when zJ is above kT. |
| `drude` | `conduction` | The field changes less than once in a tenth of a turn per collision: 2 pi f time < 1/10. |
| `hall` | `conduction` | An electron turns by less than a tenth of a radian between collisions: e B time / mass. |
| `wiedemann_franz` | `conduction` | The temperature is within 1 K of 273 K, and k T < E_Fermi / 10. The 30% is the spread of the table that it is tested on, and predicts nothing for metals outside that table. |
| `quantum_hall` | `conduction` | The filling is a whole number, and the level spacing is over ten times k T. |
