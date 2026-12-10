"""Light that falls down a tower gains energy (Pound and Rebka, 1960).

Clocks deeper in gravity run slower. So light sent down a tower should arrive with a slightly
higher pitch than light made there. Over 22.5 m the change is 2.5 parts in 10^15. Iron nuclei give
off and take in gamma rays with a pitch that sharp, and by moving the source slowly Pound and Rebka,
and then Pound and Snider, could measure it (Phys. Rev. 140, B788, 1965).
"""

from chemlean import *

constants = use("constants")
curved = use("curved_spacetime")
light = use("light")
mechanics = use("mechanics")
relativity = use("relativity")
earth = use("orbits").earth

c = constants.speed_of_light
tower = quantity("22.5 m")
gamma_ray = quantity("14.4 keV")

ground, top = earth.radius, earth.radius + tower
# Light keeps the number of waves it was sent with. It is the clocks beside it that differ.
gain = curved.clock_rate(earth.pull, top) / curved.clock_rate(earth.pull, ground) - 1

# Up and down were compared, which doubles the effect. The result was 0.9990 times 4.905e-15, with
# an error of 0.0076 from counting and up to 0.010 from everything else: 0.0126 together.
both_ways = measured("0.9990(126)", "Pound and Snider 1965") * exact("4.905e-15")


@theorem
def the_measured_change_is_the_one_from_curved_spacetime():
    """To 4% at the edge of the error, which is taken as three times the standard one."""
    return agrees(both_ways, 2 * gain) and abs(both_ways / (2 * gain) - 1) < exact("0.04")


@theorem
def no_change_at_all_is_ruled_out():
    return not agrees(both_ways, 0) and both_ways > 70 * exact("0.0126") * exact("4.905e-15")


@theorem
def it_also_follows_from_energy_and_mass():
    """Light with energy E has the mass E / c^2, and falling gives that mass more energy.

    If light gained nothing, one could turn it into matter at the bottom, lift that, and get energy
    out of nowhere.
    """
    mass_ = gamma_ray / c**2
    weight = mass_ * earth.pull / ground**2
    return abs(mechanics.work(weight, tower) / (gamma_ray * gain) - 1) < exact("1e-5")


@theorem
def moving_the_source_at_under_a_micrometre_a_second_undoes_it():
    """This is how it was measured: the Doppler shift cancels what gravity adds."""
    speed = gain * c
    pitch = gamma_ray / constants.planck
    heard = relativity.doppler(pitch * (1 + gain), speed)
    return quantity("0.7 um/s") < speed < quantity("0.8 um/s") and (
        abs(heard / pitch - 1) < gain / 10**6
    )


print(f"change over the tower: {float(gain.value):.3e}")
print(f"measured, both ways:   {both_ways}")
print(f"computed, both ways:   {float(2 * gain.value):.3e}")
print(f"wavelength of the ray: {float((constants.planck * c / gamma_ray).value * 10**12):.1f} pm")
