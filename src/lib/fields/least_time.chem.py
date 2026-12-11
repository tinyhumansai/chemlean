"""Light takes a path whose time does not change for small shifts of the path (Fermat).

That is a path of least time, but not always: it may also be the most, as in a mirror that curves
more than the one that makes all paths equal. The rule gives reflection and Snell's law from a
search for the fastest path, mirrors and lenses from equal times, and a mirage from a ray that is
followed layer by layer and then found again by the search. Beneath it, light takes every path.
Each adds a wave, and only near a stationary path do the waves agree in phase.

Lengths are in metres. A path is a list of stops, each with its place `(x, y)`, and the index of
the material between a stop and the next.
"""

from chemlean import *

_calculus = use("calculus")
_optics = use("optics")
_c = use("constants").speed_of_light
_m, _one = quantity("1 m"), exact(1)

# Refractive index of water at 20 C, in 1 / 10000 steps, measured at the sodium D line and at the
# hydrogen C and F lines. From the table "Refractive indices of water at 20 C" of physics.ru,
# R.3.30. A table to 4 decimals is exact to 5e-5, so the bound 6e-5 holds.
_WATER = "physics.ru, table R.3.30 (water, 20 C)"
red_water = measured("1.33110(2)", _WATER)  # 656.3 nm, line C
yellow_water = measured("1.33300(2)", _WATER)  # 589.3 nm, line D
violet_water = measured("1.33710(2)", _WATER)  # 486.1 nm, line F


def light_time(stops, indices):
    """The time along straight pieces between stops, light moving c / n in each piece.

    `indices` has one entry less than `stops`. Stops may be series from `calculus`, whose
    derivatives are then those of the time.
    """
    if len(indices) + 1 != len(stops):
        raise ChemError("there is one material for each piece between two stops")
    total = 0
    for (xa, ya), (xb, yb), n in zip(stops, stops[1:], indices, strict=False):
        total = total + n * _calculus.root((xb - xa) ** 2 + (yb - ya) ** 2)
    return total / _c


def _small(wavelength, size, *_case):
    """The nearest the light comes to a surface or an edge is over 100 wavelengths."""
    return 0 < wavelength and size > 100 * wavelength


@law(when=_small)
def fermat(wavelength, size, time_of_path, places):
    """The time of a path that light takes does not change, to first order, when it is shifted.

    `time_of_path` takes the places that are free, such as where light meets a mirror, and gives
    the time. The first derivative by each of them must be zero. Approximate: it is where waves
    are small against `size`. For waves that are larger, light is not a path, and nothing says
    that it takes one.
    """
    time = time_of_path(*_calculus.variables(*places, order=1))
    return all(
        agrees(_calculus.derivative(time, k).value, quantity("0 s/m")) for k in range(len(places))
    )


def kind(time_of_path, place):
    """Whether a stationary path is `least`, `greatest`, or `flat`, from the second derivative."""
    (x,) = _calculus.variables(place, order=2)
    curve = _calculus.derivative(time_of_path(x), 0, 0).value
    zero = quantity("0 s/m^2")
    return "least" if curve > zero else "greatest" if curve < zero else "flat"


@law(when=_small)
def equal_times(wavelength, size, times):
    """Every path from a point to its image takes the same time, so light from it meets there.

    This holds for an ellipse mirror between its two foci, and for a lens, for each path that a
    ray can take. Approximate: it is where waves are small against `size`.
    """
    return all(agrees(t, times[0]) for t in times[1:])


def fastest_path(time_of_path, places, reach, sweeps=20):
    """Search for the places that give the least time, by trying places one at a time.

    Each free place is moved over 21 points around where it is, then 21 closer, again, so that
    each trial narrows it ten times. A window of `reach` shrinks with each sweep, as the answer
    settles. It finds a local least, near where it starts, with nothing from the laws of light in
    it. Gives the places and the size of the last step.
    """
    places, step = list(places), reach
    for s in range(sweeps):
        for i in range(len(places)):
            centre, half = places[i], reach * exact("0.7") ** s
            for _ in range(2):
                best = None
                for k in range(-10, 11):
                    trial = centre + half * k / 10
                    when = time_of_path(*places[:i], trial, *places[i + 1 :])
                    if best is None or when < best[0]:
                        best = (when, trial)
                centre, half = best[1], half / 10
            places[i], step = centre, half
    return places, step


def follow(indices, thicknesses, sine):
    """Follow a ray down through layers, then up again, giving where it crosses each boundary.

    Layers go from the top down, with their index and thickness. `sine` is that of the angle from
    the vertical in the top layer, so that `index * sine` is what Snell's law keeps, from layer to
    layer. A ray that meets a layer in which this would be 1 or more turns back at its top (total
    reflection). One that reaches the bottom layer, or never turns, is refused.
    """
    if not 0 < sine < 1 or len(indices) != len(thicknesses):
        raise ChemError("give a sine between 0 and 1, and one thickness for each index")
    keep = indices[0] * sine
    crossings, x = [exact(0)], exact(0)
    for k, (n, t) in enumerate(zip(indices, thicknesses, strict=True)):
        if keep >= n:
            if k == 0:
                raise ChemError("the ray cannot enter: lower the sine so that n * sine < n")
            down = crossings[1:]
            return [*crossings, *(2 * x - c for c in reversed(down[:-1])), 2 * x]
        x = x + t * keep / sqrt(n**2 - keep**2)
        crossings.append(x)
    raise ChemError("the ray reaches the bottom layer: add a layer with an index below n * sine")


def _after_layers(indices, thicknesses, sine):
    """Where the ray from `follow` ends up at the top again, and the stops that it makes."""
    xs = follow(indices, thicknesses, sine)
    return xs
