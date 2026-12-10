"""Light bounces off electrons like a ball (Compton, Phys. Rev. 21, 483, 1923).

A wave that shakes an electron should come off with the pitch it had. Compton's X-rays came off with
a longer wavelength, and the more so the further they were turned. If light comes in lumps that
have both energy and momentum, the electron takes some of each, and it all adds up.

The program first uses that to weigh the electron with nothing but Compton's light.
"""

from chemlean import *

constants = use("constants")
electron = use("particles").electron
light = use("light")
scattering = use("photon_scattering")

c = constants.speed_of_light

# Wavelengths before and after, in units of 0.1 nm, and the angle in degrees. The first row is for
# X-rays from molybdenum on graphite. The others are for gamma rays from radium, found from how well
# lead stops them, which is less direct.
runs = [
    tuple(exact(x) for x in row.split())
    for row in ("0.708 0.730 90", "0.022 0.030 45", "0.022 0.043 90", "0.022 0.068 135")
]


def electron_mass(before, after, angle):
    """The mass of something at rest that takes what the light loses.

    Its energy of motion and its momentum are both known, and (T + mc^2)^2 = (pc)^2 + (mc^2)^2
    leaves one mass.
    """
    unit = quantity("0.1 nm")
    in_, out = (light.photon_momentum(w * unit) for w in (before, after))
    energy = light.photon_energy(before * unit) - light.photon_energy(after * unit)
    along = in_ - out * cos(angle * pi / 180)
    aside = out * sin(angle * pi / 180)
    return ((along**2 + aside**2) * c**2 - energy**2) / (2 * energy * c**2)


weights = [electron_mass(*run) for run in runs]


@theorem
def every_angle_weighs_an_electron():
    """Each run is off by 10 to 16%, some above and some below. The mean of the four is off by 2%.

    The X-rays and the gamma rays differ 30 times in wavelength, and weigh the same thing.
    """
    ratios = [weight / electron.mass for weight in weights]
    return all(abs(ratio - 1) < exact("0.16") for ratio in ratios) and (
        abs(sum(ratios) / len(ratios) - 1) < exact("0.02")
    )


@theorem
def the_wavelength_grows_as_the_formula_says():
    """Compton printed no errors. Each wavelength afterwards is within 8% of the formula."""
    unit = quantity("0.1 nm")
    return all(
        abs((before * unit + scattering.longer_by(angle * pi / 180)) / (after * unit) - 1)
        < exact("0.08")
        for before, after, angle in runs
    )


@theorem
def a_plain_wave_would_not_change():
    """A third of the wavelength at least is new for the gamma rays, and far more at 135 degrees."""
    return all(after / before > exact("1.3") for before, after, _ in runs[1:])


@theorem
def the_formula_is_energy_and_momentum_and_nothing_else():
    """Turned around: light that follows the formula weighs the electron exactly, at any angle."""
    unit = quantity("0.1 nm")

    def weighed(before, angle):
        after = before + scattering.longer_by(exact(angle) * pi / 180) / unit
        return electron_mass(exact(before), after, exact(angle))

    return all(
        agrees(weighed(before, angle), electron.mass)
        and abs(weighed(before, angle) / electron.mass - 1) < exact("1e-6")
        for before, _, angle in runs
    )


@theorem
def an_atom_is_too_heavy_to_show_it():
    """Light that bounces off a whole carbon atom hardly changes, and that peak is seen as well."""
    carbon = quantity("12.011 g/mol") / constants.avogadro
    return scattering.longer_by(pi / 2) > 20_000 * scattering.longer_by(pi / 2, carbon)


for (before, after, angle), weight in zip(runs, weights, strict=True):
    grown = f"{float(before)} to {float(after)}"
    print(f"{int(angle):3} degrees: {grown:15} gives {float(weight.value):.2e} kg")
print(f"electron:                    {float(electron.mass.value):.2e} kg")
