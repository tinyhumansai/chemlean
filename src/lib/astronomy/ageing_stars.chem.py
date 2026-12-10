"""How a star like the Sun gets its power, and why it grows brighter as it ages.

Four things hold at every layer of a star. The gas takes up room. Pressure carries the weight above.
Fusion adds power. And heat moves outwards, either as light that fights its way through the gas, or,
where light is too slow, with gas that boils up and sinks. Here all four are solved together, for
every layer at once. Only the mass and what the star is made of go in. How bright, hot, and large it
is comes out.

Then time passes. Each layer burns its hydrogen at the pace that its own heat sets. Four nuclei and
their electrons become one nucleus with two, so fewer particles are left to carry the weight. The
middle shrinks and heats up until they can, and burns faster. So the young Sun was fainter by 30%.

One number is taken from the Sun itself, as in all models of it: how hot the gas is that boils up to
its surface. It is set so that the Sun has its size today. Its power hardly depends on that.

Stars here burn hydrogen in their middle, and do not turn, lose gas, or have magnetic fields. The
gas has lost all of its electrons, and helium does not sink. Bounds do not say what the cut into
layers and steps leaves out. Twice as many layers move the power of the Sun by 2%.
"""

from itertools import pairwise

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
# In gas that boils, T^2.5 / P stays the same. This is P / T^2.5 in the skin of the Sun, in the
# units above. It is the one number that was chosen, to give the Sun its size today.
boiling = exact("6.87e-5")


def _burning_table():
    """The logarithm of the power of both ways to burn, for 1 kg/m^3 of pure hydrogen.

    The help that electrons give is taken out, as it depends on the density. Between two rows, which
    are 4% apart in temperature, a straight line is good to one part in 1000.

    The rate of protons is known up to 27 million kelvin. Beyond that the last line goes on. Stars
    so hot get under a fiftieth of their power from protons, so an error there hardly counts.
    """
    rows = []
    for i in range(61):
        heat = middle(3 * exp(exact(i) / 25))
        gas = _THIN, heat * _HOT, exact(1)
        help_ = _help(1, heat, 1)
        carbon = _fusion.power_of_carbon(*gas, exact(1)) / _POWER
        if i <= 55:
            protons = middle(log(_fusion.power_of_protons(*gas) / _POWER) - help_)
        else:
            protons = 2 * rows[-1][0] - rows[-2][0]
        rows.append((protons, middle(log(carbon) - 7 * help_)))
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
        rules.append(
            [1, -ratio * by_push / 4, 1 - with_heat / 4, -1 / state[3] / 4, heat - state[2]]
        )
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
            if middle(row[i] * exact(1)) != 0:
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
                [-int(k == j) - half * here.by[k][j] for j in range(4)]
                + [int(k == j) - half * there.by[k][j] for j in range(4)]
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
            self = _Star(self.suns, self.boiling, self.inside, self.hydrogen, states, self.age)
            if size < exact("1e-5"):
                return self
        raise ChemError("no star was found whose layers all hold each other up")


def _masses(count):
    """The share of the mass inside each layer: thin layers in the middle, and in the skin."""
    third = count // 3
    rest = count - 2 * third

    def between(low, high, parts, i):
        return middle(exact(low) * exp(log(exact(high) / exact(low)) * i / parts))

    return (
        [between("0.0002", "0.12", third, i) for i in range(third)]
        + [exact("0.12") + exact("0.78") * i / third for i in range(third)]
        + [1 - between("0.1", "0.003", rest - 1, i) for i in range(rest)]
    )


def _first_guess(suns, shares):
    """A star of index 3 from `star_interiors`, with the size and power that such stars have."""
    shape = _interiors.ball(3)
    mass_, radius = suns * _solar, suns * _sun.radius
    known = [(exact(0), exact(0), exact(1))] + [
        (middle(packed * square * sqrt(square) / shape.mass), sqrt(square) / shape.radius, depth)
        for depth, square, packed in shape.layers
        if depth > exact("0.02")
    ]
    push = _interiors.central_pressure(3, mass_, radius) / _PUSH
    particle = _interiors.particle_mass(hydrogen_at_birth, 1 - hydrogen_at_birth - metals)
    heat = _interiors.central_temperature(3, mass_, radius, particle) / _HOT
    power = suns**3 * sqrt(suns)
    states = []
    for share in shares:
        k = next((k for k in range(1, len(known)) if known[k][0] >= share), len(known) - 1)
        (low, near, warm), (high, far, cool) = known[k - 1], known[k]
        part = min(exact(1), (share - low) / (high - low))
        # Close to the middle the mass grows as the cube of the distance.
        away = far * exp(log(share / high) / 3) if k == 1 else near + part * (far - near)
        depth = warm + part * (cool - warm)
        states.append(
            tuple(
                middle(x)
                for x in (
                    log(away * suns),
                    log(push) + 4 * log(depth),
                    log(heat * depth),
                    power * min(exact(1), share * 10 / 3),
                )
            )
        )
    return states


_new = {}


def new_star(suns, hydrogen=None, layers=60):
    """A star of this mass, in suns, that has just begun to burn. It is the same gas all through.

    From 0.9 to 1.2 suns its skin boils like that of the Sun, and from 1.5 to 6 suns light gets
    through it. In between it is neither, and the real ones depend on how fast gas can boil. Lighter
    ones boil deeper and cooler than the Sun, so its number does not fit them.
    """
    suns = exact(suns)
    hydrogen = hydrogen_at_birth if hydrogen is None else hydrogen
    if not (exact("0.9") <= suns <= exact("1.2") or exact("1.5") <= suns <= 6):
        raise ChemError(f"a star must have 0.9 to 1.2 suns, or 1.5 to 6, not {suns}")
    if not exact("0.6") <= hydrogen <= exact("0.75"):
        raise ChemError(f"a new star is 0.6 to 0.75 hydrogen, not {hydrogen}")
    if layers not in range(30, 241):
        raise ChemError(f"a star can be cut into 30 to 240 layers, not {layers}")
    key = suns, middle(hydrogen * exact(1)), layers
    if key not in _new:
        shares = _masses(layers)
        boils = suns < exact("1.3")
        start = suns if boils else exact("1.5")
        star = _Star(
            start,
            boiling if boils else None,
            [share * start for share in shares],
            [hydrogen] * layers,
            _first_guess(start, shares),
            exact(0),
        ).settled()
        # Heavier stars are grown from lighter ones, as a guess far off finds nothing.
        while star.suns < suns:
            star = _grown(star, min(suns, star.suns * exact("1.4")))
        _new[key] = star
    return _new[key]


def _grown(star, suns):
    """The same star with more mass. It starts from how such stars usually compare."""
    more = suns / star.suns
    step = middle(log(more))
    states = [
        tuple(
            middle(x)
            for x in (
                away + exact("0.7") * step,
                push - exact("0.8") * step,
                heat + exact("0.3") * step,
                power * exp(exact("3.8") * step),
            )
        )
        for away, push, heat, power in star.states
    ]
    inside = [x * more for x in star.inside]
    return _Star(suns, star.boiling, inside, star.hydrogen, states, star.age).settled()


def _stirred(hydrogen, layers, inside):
    """What is left of the hydrogen once gas that boils in the middle is mixed."""
    if not layers[0].boils:
        return hydrogen
    count = next((i for i, layer in enumerate(layers) if not layer.boils), len(layers))
    edges = [0, *((a + b) / 2 for a, b in pairwise(inside[:count])), inside[count - 1]]
    thick = [b - a for a, b in pairwise(edges)]
    mean = sum(t * x for t, x in zip(thick, hydrogen, strict=False)) / edges[-1]
    return [middle(mean)] * count + list(hydrogen[count:])


def older(star, time, steps=1):
    """The same star after it has burned for this long, in this many steps.

    Each step uses the mean of how fast each layer burns at its start and at its end. The star has
    to have hydrogen left in its middle. Heat from its slow shrinking is left out, as fusion gives
    far more in all that time.
    """
    if not time > 0 * time:
        raise ChemError(f"a star only gets older, so the time must be above zero, not {time}")
    if steps not in range(1, 101):
        raise ChemError(f"the time can be cut into 1 to 100 steps, not {steps}")
    part = middle(time / _AGE / steps)
    for _ in range(steps):
        before = star.layers()
        now, states = star, star.states
        pace = [layer.burned for layer in before]
        mixed = before
        for _ in range(2):
            left = [middle(x - part * p) for x, p in zip(star.hydrogen, pace, strict=True)]
            left = _stirred(left, mixed, star.inside)
            if not all(x > exact("0.02") for x in left):
                raise ChemError(
                    "the hydrogen in the middle of the star runs out, and it becomes a giant. "
                    "Follow it for less time, or in more steps."
                )
            now = _Star(
                star.suns, star.boiling, star.inside, left, states, star.age + part
            ).settled()
            states, mixed = now.states, now.layers()
            pace = [(a.burned + b.burned) / 2 for a, b in zip(before, mixed, strict=True)]
        star = now
    return star


def look(star):
    """What a star is like: its power, its size, the heat on its face, and how it is inside.

    `stirred_from` is how far out the boiling skin starts, as a share of the radius, or 1 if there
    is none. `stirred_core` is the share of the mass that boils in the middle.
    """
    layers = star.layers()
    away, _, heat, power = star.states[-1]
    # Above the last layer the heat falls evenly with height, if pulled on by all of the mass.
    falls = exact("5/2") if layers[-1].boils else 1 / _CLEAR
    radius = middle(
        1 / (1 / exp(away) - falls * _LIFT * exp(heat) / layers[-1].particle / star.suns)
    )
    glow = power * _sun.brightness / (4 * pi * (radius * _sun.radius) ** 2)
    for layer, state, inside, hydrogen in zip(
        layers, star.states, star.inside, star.hydrogen, strict=True
    ):
        gas = layer.density * _THIN, exp(state[2]) * _HOT
        if not _opacity.covers(*gas, hydrogen):
            raise ChemError(f"the opacity is not known where {inside} suns are inside")
    core = next((i for i, layer in enumerate(layers) if not layer.boils), len(layers) - 1)
    edge = exact(1)
    if layers[-1].boils:
        i = max(i for i, layer in enumerate(layers) if not layer.boils)
        # It boils from where light would need the heat to fall by 2/5 of the pressure.
        part = (exact("2/5") - layers[i].wanted) / (layers[i + 1].wanted - layers[i].wanted)
        low, high = star.states[i][0], star.states[i + 1][0]
        edge = middle(exp(low + part * (high - low)) / radius)
    return thing(
        "star",
        power=power,
        radius=radius,
        surface=middle(sqrt(sqrt(glow / _constants.stefan_boltzmann))),
        middle_heat=middle(exp(star.states[0][2])) * _HOT,
        middle_density=middle(layers[0].density) * _THIN,
        hydrogen_left=star.hydrogen[0],
        stirred_from=edge,
        stirred_core=star.inside[core - 1] / star.suns if core else exact(0),
        age=star.age * _AGE,
    )
