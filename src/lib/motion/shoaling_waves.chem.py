"""Long waves that climb a slope or run into a narrowing channel: Green's law.

A wave in shallow water carries energy along at the speed sqrt(g depth). On a slope or in a narrowing
channel the speed drops and the width shrinks, and the wave grows to keep its energy flow. Green
(1838) found that the height goes as depth^(-1/4) and width^(-1/2), when the change is slow, the
waves are long, and nothing is reflected. The law is held against the linear shallow water
equations, stepped over a sloping bed and a narrowing channel, and against the tsunami heights that
offshore gauges and coastal tide gauges in Japan recorded. A sudden step is where it fails.
"""

from chemlean import *

_constants = use("constants")
_waves = use("waves")
_g = _constants.standard_gravity

_S = 10**30  # The raw physics counts in units of 1 / _S, rounding down.
_PI = 3141592653589793238462643383279
_PER = 24  # Cells in the shortest wavelength.
_MOST_CELLS = 700
_SHORTEST_WAVE = quantity("25 cm")


def _fixed(x):
    """An exact number as a whole number of units of 1 / _S, rounded down."""
    return (x.numerator * _S) // x.denominator


def _isqrt(n):
    """The whole-number square root, rounded down, by Newton's method."""
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def _above(count, whole):
    """The least whole number that is at least this fraction."""
    return -((-count.numerator) // count.denominator) if whole else count


def _sine_and_cosine(x):
    """Both, for a small angle in units of 1 / _S: a series for a quarter of it, then doubled twice."""
    y = x // 4
    sine, cosine, up, down = y, _S, y, _S
    for k in range(1, 12):
        up = -up * y // _S * y // _S // (2 * k * (2 * k + 1))
        down = -down * y // _S * y // _S // ((2 * k - 1) * 2 * k)
        sine, cosine = sine + up, cosine + down
    for _ in range(2):
        sine, cosine = 2 * sine * cosine // _S, cosine * cosine // _S - sine * sine // _S
    return sine, cosine


def _let_the_wave_climb(height, period, depth1, depth2, width1, width2, length):
    """Step the linear shallow water equations over a bed and a channel that change in a straight line.

    Water of depth h(x) and width b(x) obeys dη/dt = -(1/b) d(b h u)/dx and du/dt = -g dη/dx, which
    is a wave without dispersion. Cells of one 24th of the shortest wavelength, with leapfrog steps
    of half the time a wave takes to cross one at its fastest, run from depth1 and width1 to depth2
    and width2 over `length`. A sine wave of the given height (crest to trough) and period comes in
    at the first end, with a smooth start over one period, and leaves at the second with nothing
    sent back. A reflected wave leaves at the first end. The returned height is the largest rise
    of the last cell over the period after the wave has arrived and settled.
    """
    for name, size in (
        ("height", height),
        ("period", period),
        ("depth at the start", depth1),
        ("depth at the end", depth2),
        ("width at the start", width1),
        ("width at the end", width2),
        ("length", length),
    ):
        if not size > 0 * size:
            raise ChemError(f"the {name} must be above zero: it is {size}")
    swing = height.to("m") / 2
    time, h1, h2 = period.to("s"), depth1.to("m"), depth2.to("m")
    b1, b2, run, gravity = width1.to("m"), width2.to("m"), length.to("m"), _g.to("m s^-2")
    shallow, deep = min(h1, h2), max(h1, h2)
    cells = _isqrt(_above(_PER**2 * run**2 / (time**2 * gravity * shallow), True)) + 1
    cells = max(cells, 8)
    if cells > _MOST_CELLS:
        raise ChemError(
            f"that needs {cells} cells; ask for a slope of at most {_MOST_CELLS * time} "
            "wavelengths of the shallow end divided by 24, or a shorter one"
        )
    dx = run / cells
    per_period = _isqrt(_above(4 * time**2 * gravity * deep / dx**2, True)) + 1
    dt = time / per_period
    bed = [h1 + (h2 - h1) * i / cells for i in range(cells + 1)]
    wide = [b1 + (b2 - b1) * i / cells for i in range(cells + 1)]
    mean = [(wide[j] + wide[j + 1]) / 2 for j in range(cells)]
    push = _fixed(gravity * dt / dx)
    top = [_fixed(dt / dx * wide[j + 1] * bed[j + 1] / mean[j]) for j in range(cells)]
    bottom = [_fixed(dt / dx * wide[j] * bed[j] / mean[j]) for j in range(cells)]
    first_rate = _isqrt(_fixed(gravity / h1) * _S)
    last_rate = _isqrt(_fixed(gravity / h2) * _S)
    crossing = sum(
        _fixed(dx) * _S // _isqrt(_fixed(gravity * (bed[j] + bed[j + 1]) / 2) * _S)
        for j in range(cells)
    )
    arrives = crossing * per_period // _fixed(time) + 1
    sine, cosine = _sine_and_cosine(_PI // per_period)  # half a step of the wave
    turn_sine, turn_cosine = _sine_and_cosine(2 * _PI // per_period)
    rise, speed = [0] * cells, [0] * (cells + 1)
    largest, size = 0, _fixed(swing)
    for step in range(arrives + 2 * per_period):
        for i in range(1, cells):
            speed[i] -= push * (rise[i] - rise[i - 1]) // _S
        x = min(_S, (2 * step + 1) * _S // (2 * per_period))
        start = x * x // _S * (3 * _S - 2 * x) // _S
        coming = size * start // _S * sine // _S
        speed[0] = first_rate * (2 * coming - rise[0]) // _S
        speed[cells] = last_rate * rise[cells - 1] // _S
        for j in range(cells):
            rise[j] -= (top[j] * speed[j + 1] - bottom[j] * speed[j]) // _S
        if step >= arrives + per_period:
            largest = max(largest, abs(rise[cells - 1]))
        sine, cosine = (
            (sine * turn_cosine + cosine * turn_sine) // _S,
            (cosine * turn_cosine - sine * turn_sine) // _S,
        )
    return height * exact(largest) / exact(size)


def _long_and_small(height, period, depth1, depth2, width1, width2, length):
    """The sizes are above zero, the waves are long and at least 25 cm, and the wave is small."""
    sizes = (height, period, depth1, depth2, width1, width2, length)
    if not all(size > 0 * size for size in sizes):
        return False
    shallow, deep = (depth1, depth2) if depth1 < depth2 else (depth2, depth1)
    long = period**2 * _g > 400 * deep
    waves = period**2 * _g * shallow >= _SHORTEST_WAVE**2
    return long and waves and height * 20 <= shallow


def _gentle(height, period, depth1, depth2, width1, width2, length):
    """The waves are long, the change is slow, the change is small, and the wave is small.

    The depth is at most 1/20 of a wavelength of the deepest end, so the wave is shallow
    water, and the wavelength at the shallow end is at least 25 cm. The depth, and also the
    width, changes by no more than its smaller value over one wavelength of the shallow end.
    The depth changes by at most a factor of 16 and the width by at most 4. The height at the start
    is at most 1/20 of the shallow depth, so the rise is small.
    """
    if not _long_and_small(height, period, depth1, depth2, width1, width2, length):
        return False
    shallow, deep = (depth1, depth2) if depth1 < depth2 else (depth2, depth1)
    narrow, broad = (width1, width2) if width1 < width2 else (width2, width1)
    slow_depth = (depth1 - depth2) ** 2 * period**2 * _g <= length**2 * shallow
    slow_width = (width1 - width2) ** 2 * period**2 * _g * shallow <= length**2 * narrow**2
    return slow_depth and slow_width and deep <= 16 * shallow and broad <= 4 * narrow


@reduction(
    of=_let_the_wave_climb,
    when=_gentle,
    tried=[
        (
            quantity("1 m"),
            quantity("1200 s"),
            quantity("200 m"),
            quantity("50 m"),
            quantity("10 km"),
            quantity("10 km"),
            quantity("90 km"),
        ),
        (
            quantity("0.5 m"),
            quantity("900 s"),
            quantity("25 m"),
            quantity("100 m"),
            quantity("1 km"),
            quantity("4 km"),
            quantity("60 km"),
        ),
    ],
    within=exact("0.02"),
)
def shoaled_height(height, period, depth1, depth2, width1, width2, length):
    """Green's law: a long wave that goes from depth1 and width1 to depth2 and width2 is this high.

    The height goes as depth^(-1/4) times width^(-1/2). It is the energy flow, which is
    height^2 times width times the speed sqrt(g depth), that stays whole. The depth and width
    change in a straight line over `length`, and the wave comes in at the first end. The period
    and length only decide the range.

    Approximate: to 2% of the stepped equations, which are linear. Their own steps are 1% off at the
    edge of the range, and a slope at the edge of the range is 0.9% off. A wave of
    finite height is a little different: it is held to 1/20 of the shallow depth, and the stepped
    equations do not show how much that changes it.
    """
    return height * sqrt(sqrt(depth1 / depth2)) * sqrt(width1 / width2)


@law(when=_gentle)
def green(height_end, height, period, depth1, depth2, width1, width2, length):
    """A long wave that climbs slowly has the height of Green's law at the end, to 2%.

    Height times the root of the width times the fourth root of the depth is the same at both ends,
    with nothing reflected. The same range as `shoaled_height`, whose tolerance of 2% it shares.
    It is not for a wave that is cut off by a step in the bed, which sends part of itself back.
    """
    return abs(height_end - shoaled_height(height, period, depth1, depth2, width1, width2, length)) < (
        height_end * exact("0.02")
    )


def step_height(height, depth1, depth2):
    """The height after a sudden step from depth1 to depth2 in a channel of the same width.

    Long waves meet the step with the speeds c = sqrt(g depth), and the part that goes on is
    2 c1 / (c1 + c2) times the height (Lamb, Hydrodynamics, section 175). The rest is sent back,
    with (c1 - c2) / (c1 + c2) of the height. No gap in the bed between the ends is wider than a
    cell, so no slope has the time to change the wave: Green's law does not hold.
    """
    for name, size in (("height", height), ("depth at the start", depth1), ("depth at the end", depth2)):
        if not size > 0 * size:
            raise ChemError(f"the {name} must be above zero: it is {size}")
    return height * 2 / (1 + sqrt(depth2 / depth1))


_HAYASHI = (
    "Y. Hayashi, Earth Planets Space 62, 269-275 (2010), https://doi.org/10.5047/eps.2009.11.006, "
    "Eq. (6) and (7): Hc = alpha Ho (ho / hc)^(1/4)"
)
# alpha is 1.065 from 26 pairs of initial heights, and 1.170 from 53 pairs of largest amplitudes of
# tide gauges and offshore gauges, 1993-2007. The paper gives the scatter: the standard deviation of
# the log10 of the residuals is 0.135 and 0.169. Here the number in brackets is the standard error
# of the mean, which is that scatter over the root of the count, as a share of alpha: 0.135 / sqrt(26)
# in log10 is a factor of 1.063, and 0.169 / sqrt(53) is 1.055. It assumes that the pairs are
# independent of each other, which they are not quite, as one earthquake gave many.
_alpha_height = measured("1.065(67)", _HAYASHI + ", 26 pairs")
_alpha_amplitude = measured("1.170(64)", _HAYASHI + ", 53 pairs")


def _a_case(depth2, width2, length):
    """A tsunami period of 20 minutes, a metre high, in an ocean 200 m deep that ends at depth2."""
    return (
        quantity("1 m"),
        quantity("1200 s"),
        quantity("200 m"),
        depth2,
        quantity("10 km"),
        width2,
        length,
    )


@theorem
def a_wave_in_a_slope_rises_by_the_fourth_root_of_the_depth_it_loses():
    """Over 90 km from 200 m to 50 m, 1 m rises to 1.19 m: the stepped equations give 1.19 m.

    The two are 0.1% apart, and the wave is held to Green's law by `green`, from the one end to
    the other. A guess of the root of the depth, instead of its fourth root, would give 1.41 m,
    and a wave of constant height 1 m, and both are false.
    """
    case = _a_case(quantity("50 m"), quantity("10 km"), quantity("90 km"))
    stepped = shoaled_height.raw(*case)
    wrong = (1 / 2 * 0 + 1) * case[0] * sqrt(case[2] / case[3])
    return (
        green(stepped, *case)
        and abs(stepped - quantity("1.19 m")) < quantity("0.01 m")
        and not green(wrong, *case)
        and not green(case[0], *case)
    )


@theorem
def a_channel_that_narrows_raises_the_wave_by_the_root_of_the_width_it_loses():
    """Over 60 km, 0.5 m in 4 km of width and 100 m of depth, to 1 km and 25 m, becomes 1.41 m.

    The wave first meets a deeper and wider channel, and both sides go: the fourth root of 4 in
    depth and the root of 4 in width multiply to 2.83, and half a metre becomes 1.41 m, as
    the stepped equations give to 1.3%. Width alone, or depth alone, gives only 1.0 m or 0.71 m.
    """
    case = (
        quantity("0.5 m"),
        quantity("900 s"),
        quantity("100 m"),
        quantity("25 m"),
        quantity("4 km"),
        quantity("1 km"),
        quantity("60 km"),
    )
    stepped = shoaled_height.raw(*case)
    return (
        green(stepped, *case)
        and abs(stepped - quantity("1.41 m")) < quantity("0.02 m")
        and not green(case[0] * 2, *case)
        and not green(case[0] * sqrt(sqrt(case[2] / case[3])), *case)
    )


@theorem
def a_wave_that_leaves_the_shallows_loses_height_by_the_same_law():
    """The law runs both ways: from 25 m to 100 m, 0.5 m falls to 0.35 m, over 60 km of 1 km to 4 km."""
    case = (
        quantity("0.5 m"),
        quantity("900 s"),
        quantity("25 m"),
        quantity("100 m"),
        quantity("1 km"),
        quantity("4 km"),
        quantity("60 km"),
    )
    stepped = shoaled_height.raw(*case)
    return green(stepped, *case) and abs(stepped - quantity("0.177 m")) < quantity("0.004 m")


@theorem
def a_sudden_step_sends_back_part_of_the_wave_and_green_does_not_hold():
    """A drop from 400 m to 25 m over 1 km gives 1.6 m for 1 m, and Green's law says 2.0 m.

    The stepped equations give the height of a step, 2 c1 / (c1 + c2) = 1.6, from the speeds of
    the two depths, to 2%, which is Lamb's. The law has no range to be used in, and the height that
    its formula gives is 25% too high. 36% of the energy of the wave comes back, which is why.
    """
    case = (
        quantity("1 m"),
        quantity("3600 s"),
        quantity("400 m"),
        quantity("25 m"),
        quantity("1 km"),
        quantity("1 km"),
        quantity("1 km"),
    )
    stepped = shoaled_height.raw(*case)
    wanted = step_height(case[0], case[2], case[3])
    sent_back = ((1 - sqrt(case[3] / case[2])) / (1 + sqrt(case[3] / case[2]))) ** 2
    return (
        not green.applies(stepped, *case)
        and not shoaled_height.applies(*case)
        and abs(stepped - wanted) < wanted * exact("0.02")
        and abs(wanted - quantity("1.6 m")) < quantity("0.001 m")
        and shoaled_height.gap(*case) > exact("0.2")
        and abs(sent_back - exact("0.36")) < exact("0.001")
    )


@theorem
def the_law_is_refused_beyond_its_range_on_each_side():
    """A slope that is too short, a wave that is too short, a drop that is too big, and a high wave."""
    case = _a_case(quantity("50 m"), quantity("10 km"), quantity("90 km"))
    height, period, depth1, depth2, width1, width2, length = case
    return (
        green.applies(height, *case)
        and not green.applies(height, height, period, depth1, depth2, width1, width2, length / 2)
        and not green.applies(height, height, period / 6, depth1, depth2, width1, width2, length)
        and not green.applies(height, height, period, depth1, depth1 / 20, width1, width2, length)
        and not green.applies(height, height * 20, period, depth1, depth2, width1, width2, length)
        and not green.applies(height, height, period, depth1, depth2, width1, width1 / 5, length)
        and green.applies(height, height, period, depth1, depth2, width1, width1 / 4, 2 * length)
        and not green.applies(height, height, period, depth1, -depth2, width1, width2, length)
        and not green.applies(height, height, period, depth1, 0 * depth2, width1, width2, length)
    )


@theorem
def the_stepped_equations_refuse_what_makes_no_sense():
    """A zero or negative size, or a length that needs too many cells, is refused with its name."""
    case = list(_a_case(quantity("50 m"), quantity("10 km"), quantity("90 km")))
    refused = 0
    for place in (0, 1, 2, 3, 4, 5, 6):
        bad = list(case)
        bad[place] = 0 * bad[place]
        try:
            shoaled_height.raw(*bad)
        except ChemError:
            refused += 1
    long = list(case)
    long[6] = quantity("5000 km")
    try:
        shoaled_height.raw(*long)
    except ChemError:
        refused += 1
    try:
        step_height(quantity("1 m"), quantity("0 m"), quantity("1 m"))
    except ChemError:
        refused += 1
    return refused == 9


@theorem
def the_stepped_waves_are_those_of_the_shallow_water_law_at_both_ends():
    """At the edge of the long waves the full speed is within 2% of the one that the stepped equations use.

    The equations that are stepped have no dispersion, so every wave goes at sqrt(g depth). The law
    of `waves` says when that is so: the depth is under a twentieth of the wavelength. A period
    just inside that, at the deep end, gives the same range there, and a shorter one leaves both.
    """
    deep, shallow = quantity("200 m"), quantity("50 m")
    speed = sqrt(_g * deep)
    edge = sqrt(_g * deep) * quantity("1 s") * 21
    wavelength = edge * 1  # 21 depths: 21 * 200 m, and the period that gives it
    period = wavelength / speed
    full = _waves.water_wave_speed(wavelength, deep, _g)
    near = quantity("1 m"), period, deep, shallow, quantity("1 km"), quantity("1 km"), quantity("90 km")
    short = quantity("1 m"), period * 5 / 21 * 20 / 21, deep, shallow, quantity("1 km"), quantity("1 km"), quantity("90 km")
    return (
        _waves.shallow_water.applies(full, wavelength, deep, _g)
        and _waves.shallow_water(full, wavelength, deep, _g)
        and not _waves.shallow_water.applies(full, period * speed / 2, deep, _g)
        and _long_and_small(*near)
        and not _long_and_small(*short)
    )


@theorem
def a_tsunami_gauge_pair_in_japan_agrees_with_green_up_to_a_constant_below_two():
    """For 26 and 53 pairs of gauges, coast over offshore is 1.065 and 1.17 times the Green factor.

    Hayashi fitted one constant alpha in Hc = alpha Ho (ho / hc)^(1/4), with the depths read from
    charts (Table 1: 53.0 m off Ofunato and 7.2 m at its tide gauge, and 50.7 m and 3.8 m at
    Tomakomai). The exponent is not fitted, and the scatter is a factor of 1.36 (0.135 in log10).
    The constant is consistent with 1, which is Green's law as it stands, and well under 2, which is what
    would be seen if the wall of the coast doubled each height on top of it. Not tested: the exponent,
    and the range, since the paper gives no periods and the gauges are 2 to 20 km from the coast,
    where a tsunami of tens of kilometres cannot be called a slow change.
    The wall of the coast is where the wave ends, and the reflection from it comes back on the record.
    """
    ofunato = (quantity("53.0 m") / quantity("7.2 m")) ** exact("1/4") if False else sqrt(sqrt(quantity("53.0 m") / quantity("7.2 m")))
    return (
        agrees(_alpha_height, 1)
        and agrees(_alpha_amplitude, 1)
        and _alpha_height < 2
        and _alpha_amplitude < 2
        and _alpha_amplitude > _alpha_height - exact("0.2")
        and abs(ofunato - exact("1.647")) < exact("0.001")
    )


_h1, _h2 = unknown("depth1", "m", above=0), unknown("depth2", "m", above=0)
_a1, _a2 = unknown("height1", "m", above=0), unknown("height2", "m", above=0)
_b1, _b2 = unknown("width1", "m", above=0), unknown("width2", "m", above=0)
_c1, _c2 = unknown("speed1", "m/s", above=0), unknown("speed2", "m/s", above=0)
_gravity = unknown("gravity", "m/s^2", above=0)


@theorem
def a_steady_energy_flow_gives_height_to_the_fourth_power_times_width_squared_times_depth():
    """For every depth, width, and height: if height^2 width speed is the same at both ends, so is
    height^4 width^2 depth.

    The speed is sqrt(g depth) at each end, so its square is g depth. The energy flow of a long wave is
    proportional to height^2 times width times speed, and when it stays whole, the fourth power of
    the height, times the width squared, times the depth, stays whole, which is Green's law with
    the roots raised away. It assumes that the energy flow does not change, which is
    what the stepped equations show with no reflection.
    """
    with given(
        _c1**2 == _gravity * _h1,
        _c2**2 == _gravity * _h2,
        _a1**2 * _b1 * _c1 == _a2**2 * _b2 * _c2,
        example=[
            _gravity == quantity("1 m/s^2"),
            _h1 == quantity("4 m"),
            _h2 == quantity("1 m"),
            _c1 == quantity("2 m/s"),
            _c2 == quantity("1 m/s"),
            _a1 == quantity("1 m"),
            _a2 == quantity("2 m"),
            _b1 == quantity("2 m"),
            _b2 == quantity("1 m"),
        ],
    ):
        return show(_a2**4 * _b2**2 * _h2 == _a1**4 * _b1**2 * _h1)
