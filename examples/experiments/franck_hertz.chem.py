"""Atoms take energy in lumps, even from electrons (Franck and Hertz, 1914).

Electrons fly through mercury vapour. Up to 4.9 volts they bounce off the atoms and lose nothing.
At 4.9 volts they suddenly lose everything, and the vapour starts to glow in one ultraviolet line.
Bohr had said a few months before that atoms have steps of energy, and here was one.
"""

from chemlean import *

constants = use("constants")
hydrogen = use("hydrogen")
light = use("light")
isotope = use("isotopes").isotope

e = constants.elementary_charge

# Both numbers are from their papers (Verh. Dtsch. Phys. Ges. 16, 457 and 512). They said that the
# voltage was good to 0.1 V, which is taken as the whole error and not as a standard one.
low, high = quantity("4.8 V"), quantity("5.0 V")
line = quantity("253.6 nm")

step = light.photon_energy(line)


def arrives_with(volts):
    """What an electron has left after falling through a voltage, if each hit takes one step."""
    energy = volts * e
    while energy >= step:
        energy = energy - step
    return energy


def gets_through(volts):
    """Whether it can still climb the half volt in front of the last plate."""
    return arrives_with(volts) > e * quantity("0.5 V")


@theorem
def the_lost_energy_is_the_energy_of_the_light():
    """Volts and wavelengths have nothing to do with each other, unless light comes in lumps."""
    return low * e < step < high * e


@theorem
def this_measures_the_planck_constant():
    """Energy times wavelength over the speed of light. They got within 2%, as here."""
    least, most = (volts * e * line / constants.speed_of_light for volts in (low, high))
    return least < constants.planck < most and most / least < exact("1.05")


@theorem
def the_current_drops_at_every_multiple():
    """Electrons with twice the energy lose it twice. The first three drops are 4.9 V apart."""
    volts = [quantity("0.1 V") * k for k in range(1, 160)]
    drops = [
        b for a, b in zip(volts, volts[1:], strict=False) if gets_through(a) and not gets_through(b)
    ]
    gaps = [b - a for a, b in zip(drops, drops[1:], strict=False)]
    return len(drops) == 3 and all(low <= gap <= high for gap in (drops[0], *gaps))


@theorem
def hydrogen_would_need_more_than_twice_as_much():
    """Its first step is 10.2 eV, from the energy levels that Bohr could compute."""
    atom = isotope(H, 1)
    first = light.photon_energy(hydrogen.wavelength(2, 1, atom))
    return quantity("10.1 eV") < first < quantity("10.3 eV") and first > 2 * step


print(f"one step: {step.show('eV')}")
for tenths in range(10, 160, 5):
    left = float((arrives_with(quantity("0.1 V") * tenths) / quantity("1 eV")))
    print(f"{tenths / 10:5} V  {'#' * round(left * 8)}")
