"""How a star like the Sun gets its power, and why it grows brighter as it ages.

Four things hold at every layer of a star. The gas takes up room. Pressure carries the weight above.
Fusion adds power. And heat moves outwards, either as light that fights its way through the gas, or,
where light is too slow, with gas that boils up and sinks. Here all four are solved together, for
every layer at once. Only the mass and what the star is made of go in, and how bright, hot, and large
it is comes out.

Then time passes. Each layer burns its hydrogen at the pace that its own heat sets. Four nuclei and
their electrons become one nucleus with two, so fewer particles are left to carry the weight. The
middle shrinks and heats up until they can, and burns faster. So the young Sun was fainter by 30%.

One number is taken from the Sun itself, as in all models of it: how hot the gas is that boils up to
its surface. It is set so that the Sun has its size today. Its power hardly depends on that.

Stars here burn hydrogen in their middle, and do not turn, lose gas, or have magnetic fields. The gas
has lost all of its electrons, and helium does not sink. Bounds do not say what the cut into layers
and steps leaves out. Twice as many layers move the power of the Sun by 2%.
"""

from chemlean import *
from chemlean.units import middle

_constants = use("constants")
_c, _gravity = _constants.speed_of_light, _constants.gravitational
_boltzmann, _dalton = _constants.boltzmann, _constants.dalton
_fusion = use("star_fusion")
_interiors = use("star_interiors")
_opacity = use("star_opacity")
_orbits = use("orbits")
_stars = use("stars")
_sun, _solar = _orbits.sun, _stars.solar_mass

# Found from how the Sun trembles, without a model of how bright it is.
_SERENELLI = "Serenelli and Basu, ApJ 719, 865 (2010), arXiv:1006.0244, eq. 11"
helium_at_birth = measured("0.278(6)", _SERENELLI)
metals = _opacity.metals
hydrogen_at_birth = middle(1 - helium_at_birth - metals)
sun_age = quantity("4.57e9 yr")
"""How old the Sun is, from the oldest grains in meteorites."""

# Each layer is four plain numbers: the logarithms of its distance in radii of the Sun, its pressure
# in units of 10^16 Pa, and its heat in millions of kelvin, and the power from inside it in suns.
# Masses are in suns, and times in billions of years.
_PUSH, _HOT, _AGE = quantity("1e16 Pa"), quantity("1e6 K"), quantity("1e9 yr")
_THIN = quantity("1 kg/m^3")
_light = 4 * _constants.stefan_boltzmann / _c
_ROOM = middle(_solar / (4 * pi * _sun.radius**3 * _THIN))
_WEIGHT = middle(_gravity * _solar**2 / (4 * pi * _sun.radius**4 * _PUSH))
_SHINE = middle(_light * _HOT**4 / 3 / _PUSH)
_GAS = middle(_PUSH * _dalton / (_boltzmann * _HOT) / _THIN)
_STUCK = middle(
    3
    * quantity("1 cm^2/g")
    * _sun.brightness
    * _PUSH
    / (16 * pi * _light * _c * _gravity * _solar * _HOT**4)
)
_LIFT = middle(_boltzmann * _HOT * _sun.radius / (_dalton * _gravity * _solar))
_POWER = _sun.brightness / _solar
_KEPT = [middle(x() / _POWER / _AGE) for x in (_fusion.kept_by_protons, _fusion.kept_by_carbon)]
_TEN = middle(log(exact(10)))

# Where light alone carries the heat through the skin of a star, ln T grows by 4/17 of ln P. That
# follows if the opacity goes as density / T^3.5, as it nearly does there (Kramers).
_CLEAR = exact("4/17")
# In gas that boils, T^2.5 / P stays the same. This is P / T^2.5 in the skin of the Sun, in the units
# above. It is the one number that was chosen, to give the Sun its size today.
boiling = exact("6.3e-5")


def _burning_table():
    """The logarithm of the power of both ways to burn, for 1 kg/m^3 of pure hydrogen.

    The help that electrons give is taken out, as it depends on the density. Between two rows, which
    are 4% apart in temperature, a straight line is good to one part in 1000.
    """
    rows = []
    for i in range(61):
        heat = middle(3 * exp(exact(i) / 25))
        gas = _THIN, heat * _HOT, exact(1)
        help_ = _help(1, heat, 1)
        protons = _fusion.power_of_protons(*gas) / _POWER
        carbon = _fusion.power_of_carbon(*gas, exact(1)) / _POWER
        rows.append((middle(log(protons) - help_), middle(log(carbon) - 7 * help_)))
    return rows


def _help(density, heat, hydrogen):
    """The logarithm of how much more often protons meet thanks to electrons (Salpeter)."""
    return _HELP * sqrt(density * (3 + hydrogen) / 4) / (heat * sqrt(heat))


_HELP = middle(log(_fusion.helped_by_electrons(_fusion.protons, _THIN, _HOT, exact(1))))
_BURNING = _burning_table()
_helpers = middle(_fusion.sun_middle.helpers)


def _burn(density, heat, hydrogen):
    """The power per mass of both ways to burn, and how each changes with ln density and ln heat."""
    if heat < 3 or hydrogen <= 0:
        return ((exact(0),) * 3,) * 2
    row = 25 * log(heat / 3)
    i = min(int(middle(row).value), 59)
    part = row - i
    help_ = _help(density, heat, hydrogen)
    found = []
    for way, amount, charges in (
        (0, density * hydrogen**2, 1),
        (1, density * hydrogen * _helpers, 7),
    ):
        low, high = _BURNING[i][way], _BURNING[i + 1][way]
        gained = charges * help_
        power = amount * exp(low + part * (high - low) + gained)
        found.append((power, 1 + gained / 2, 25 * (high - low) - 3 * gained / 2))
    return tuple(found)


def _layer(state, inside, hydrogen):
    """What one layer is like, and how its four numbers change with the mass inside it."""
    away, push, heat = (exp(x) for x in state[:3])
    power = state[3]
    light = _SHINE * heat**4 / push
    gas = 1 - light
    particle = 1 / (2 * hydrogen + exact("3/4") * (1 - hydrogen - metals) + metals / 2)
    density = push * gas * particle * _GAS / heat
    # How the logarithm of the density changes with those of pressure and heat.
    by_push, by_heat = 1 / gas, -1 - 4 * light / gas
    log_heat = state[2] / _TEN + 6
    # R in the opacity tables is in g/cm^3.
    log_ratio = log(density / 1000) / _TEN - 3 * (log_heat - 6)
    stops, with_heat, with_ratio = _opacity.read(log_heat, log_ratio, hydrogen)
    with_heat = with_heat - 3 * with_ratio
    protons, carbon = _burn(density, heat, hydrogen)

    room = _ROOM / (away**3 * density)
    weight = -_WEIGHT * inside / (away**4 * push)
    # How steeply the heat must fall for light to carry all the power, and how steeply it can fall
    # before the gas boils, with light holding up its share (Kippenhahn and Weigert, 1990).
    wanted = _STUCK * exp(stops * _TEN) * power * push / (inside * heat**4)
    more = (1 - gas) * (4 + gas) / gas**2
    most = (1 + more) / (exact("5/2") + 4 * more)
    boils = wanted > most
    fall = most if boils else wanted
    by_layer = (
        (-3 * room, -by_push * room, -by_heat * room, 0),
        (-4 * weight, -weight, 0, 0),
        (
            -4 * fall * weight,
            (-1 if boils else with_ratio * by_push) * fall * weight,
            (0 if boils else with_heat + with_ratio * by_heat - 4) * fall * weight,
            0 if boils else fall * weight / power,
        ),
        (
            0,
            sum(way[0] * way[1] for way in (protons, carbon)) * by_push,
            sum(way[0] * (way[1] * by_heat + way[2]) for way in (protons, carbon)),
            0,
        ),
    )
    return thing(
        "layer",
        change=(room, weight, fall * weight, protons[0] + carbon[0]),
        by=by_layer,
        density=density,
        by_density=(by_push, by_heat),
        particle=particle,
        wanted=wanted,
        boils=boils,
        with_heat=with_heat,
        with_ratio=with_ratio,
        burned=protons[0] / _KEPT[0] + carbon[0] / _KEPT[1],
    )


def _centre(state, inside, layer):
    """Two rules for the first layer: it fills a ball, and its power is what that ball makes."""
    power, by = layer.change[3], layer.by[3]
    push, heat = layer.by_density
    return [
        [1, push / 3, heat / 3, 0, -(state[0] - log(3 * _ROOM * inside / layer.density) / 3)],
        [0, -inside * by[1], -inside * by[2], 1, -(state[3] - inside * power)],
    ]


def _skin(state, star, layer):
    """Two rules for the last layer: it carries what lies above, and its heat fits the skin.

    That is the heat of the gas that boils up in the Sun, or else what light needs to get out.
    """
    above = star.suns - star.inside[-1]
    push = log(_WEIGHT * star.suns * above) - 4 * state[0]
    rules = [[4, 1, 0, 0, -(state[1] - push)]]
    if star.boiling is None:
        # `wanted` is for the heat there is. The skin needs the one that makes it 4/17.
        heat = state[2] + (log(layer.wanted * star.suns**0 / _CLEAR) + push - state[1]) / 4
        ratio, with_heat = layer.with_ratio, layer.with_heat
        by_push, by_heat = layer.by_density
        with_heat = with_heat + ratio * by_heat
        rules.append([1, -ratio * by_push / 4, 1 - with_heat / 4, -1 / state[3] / 4, heat - state[2]])
    else:
        heat = (push - log(star.boiling)) * exact("2/5")
        rules.append([exact("8/5"), 0, 1, 0, heat - state[2]])
    return rules


def _cleared(rows, count):
    """Work the first `count` unknowns out of some equations, with the largest factor first.

    Gives the rows that say what each of them is, and the rows that are left.
    """
    rows, done = [list(row) for row in rows], []
    for i in range(count):
        best = max(range(len(rows)), key=lambda k: abs(middle(rows[k][i] * exact(1))))
        pivot = rows.pop(best)
        for row in rows:
            if row[i] != 0:
                part = row[i] / pivot[i]
                for j in range(i + 1, len(row)):
                    row[j] -= part * pivot[j]
        done.append(pivot)
    return done, rows


def _better(star):
    """One step of Newton's way to the star whose layers all fit (Henyey, 1959).

    Two neighbours must differ by what the four rules say for the mean of both.
    """
    layers = star.layers()
    known, states = [], star.states
    rows = _centre(states[0], star.inside[0], layers[0])
    for i in range(len(states) - 1):
        half = (star.inside[i + 1] - star.inside[i]) / 2
        here, there = layers[i], layers[i + 1]
        block = [[*row[:4], 0, 0, 0, 0, row[4]] for row in rows]
        for k in range(4):
            off = states[i + 1][k] - states[i][k] - half * (here.change[k] + there.change[k])
            block.append(
                [-(k == j) - half * here.by[k][j] for j in range(4)]
                + [(k == j) - half * there.by[k][j] for j in range(4)]
                + [-off]
            )
        done, left = _cleared(block, 4)
        known.append(done)
        rows = [row[4:] for row in left]
    last, _ = _cleared(rows + _skin(states[-1], star, layers[-1]), 4)
    steps, after = [], []
    for done in [last, *reversed(known)]:
        found = [0] * 4
        for i in reversed(range(4)):
            rest = done[i][-1]
            for j in range(i + 1, 4):
                rest = rest - done[i][j] * found[j]
            for j, x in enumerate(after):
                rest = rest - done[i][4 + j] * x
            found[i] = middle(rest / done[i][i])
        steps.append(found)
        after = found
    return steps[::-1]


class _Star:
    """The layers of a star, as plain numbers."""

    def __init__(self, suns, boiling_, inside, hydrogen, states, age):
        self.suns, self.boiling, self.inside = suns, boiling_, inside
        self.hydrogen, self.states, self.age = hydrogen, states, age

    def layers(self):
        return [_layer(*x) for x in zip(self.states, self.inside, self.hydrogen, strict=True)]

    def settled(self):
        """The same star once all its layers fit, to a part in 100,000."""
        for _ in range(40):
            steps = _better(self)
            total = max(self.states[-1][3], exact("0.1"))
            size = max(
                max(abs(x) for step in steps for x in step[:3]),
                max(abs(step[3]) for step in steps) / total,
            )
            # Large steps overshoot, so they are cut to 0.3.
            part = min(exact(1), middle(exact("0.3") / size)) if size > 0 else exact(1)
            states = [
                tuple(middle(x + part * dx) for x, dx in zip(state, step, strict=True))
                for state, step in zip(self.states, steps, strict=True)
            ]
            self = _Star(
                self.suns, self.boiling, self.inside, self.hydrogen, states, self.age
            )
            if size < exact("1e-5"):
                return self
        raise ChemError("no star was found whose layers all hold each other up")
