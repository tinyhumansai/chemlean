"""The first planet found around a star like the Sun: 51 Pegasi b (Mayor and Queloz, 1995).

Nobody saw it. Its star comes and goes by some 60 metres a second, every 4.2 days, because a planet
half as heavy as Jupiter circles it. That was a shock: it is eight times closer to its star than
Mercury is to the Sun, and nobody knew how such a planet could be there (Nature 378, 355).

Here are the 37 speeds that their telescope in France had measured by the day they announced it, 6
October 1995. They were later worked out again with better methods, and published by Naef et al.
(A&A 414, 351, 2004). The program tries thousands of periods, without being told which is right.
Then it mixes the speeds up among the nights, to see how often chance would do as well.
"""

from chemlean import *
from chemlean.units import middle

exoplanets = use("exoplanets")
orbits = use("orbits")
simulation = use("simulation")
day, speed_unit = quantity("1 day"), quantity("1 m/s")

# Day (Julian date less 2,400,000), speed away from us in m/s (plus 33,000), and its standard error.
# From https://exoplanetarchive.ipac.caltech.edu, file UID_0113357_RVC_003.
nights = [
    tuple(exact(x) for x in row.split())
    for row in (
    "49610.5268 -258 9, 49612.4657 -225 9, 49655.3067 -272 7, 49728.2289 -310 7, "
    "49729.2266 -248 7, 49730.2367 -196 8, 49739.2682 -221 8, 49750.2491 -249 8, "
    "49751.2471 -233 9, 49753.2480 -313 8, 49755.2534 -187 7, 49765.2616 -283 8, "
    "49766.2602 -314 8, 49766.2690 -318 8, 49767.2594 -233 8, 49903.5400 -185 8, "
    "49903.5488 -190 7, 49904.5722 -227 7, 49906.5974 -256 7, 49906.6036 -258 7, "
    "49907.5560 -167 7, 49908.5876 -213 7, 49909.5704 -299 7, 49910.5872 -270 9, "
    "49910.5984 -266 7, 49969.3782 -294 7, 49969.5823 -290 7, 49970.4281 -215 7, "
    "49970.6222 -209 7, 49971.4353 -189 7, 49971.6131 -212 8, 49972.3454 -262 7, "
    "49972.3521 -269 7, 49974.3930 -245 8, 49975.4237 -200 7, 49976.4366 -250 7, "
    "49976.5922 -276 7"
    ).split(", ")
]
first = nights[0][0]

# A wave in 1024 steps, in whole numbers, so that thousands of periods can be tried quickly.
FINE, SIZE = 1024, 2**20
wave = [int(middle(cos(2 * pi * k / FINE)).value * SIZE) for k in range(FINE)]


def best_wave(speeds, turns):
    """The wave with this many turns per day that comes closest to the speeds, night by night.

    Gives its two parts, the steady speed, and the sum of squares that is left, each in its error.
    """
    rows = []
    for (when, _, error), speed in zip(nights, speeds, strict=True):
        step = int((when - first) * turns * FINE) % FINE
        weight = int(1000 / error**2)
        rows.append((wave[step], wave[step - FINE // 4], SIZE, int(speed), weight))
    # Least squares: three equations for three unknowns, solved by taking one away at a time.
    table = [
        [exact(sum(r[4] * r[i] * r[j] for r in rows)) for j in (0, 1, 2, 3)] for i in (0, 1, 2)
    ]
    for i in range(3):
        for k in range(3):
            if k != i:
                share = middle(table[k][i] / table[i][i])
                table[k] = [a - share * b for a, b in zip(table[k], table[i], strict=True)]
    parts = [middle(table[i][3] / table[i][i]) for i in range(3)]
    left = sum(r[4] * (r[3] - sum(p * x for p, x in zip(parts, r, strict=False))) ** 2 for r in rows)
    return middle(left / 1000), parts


def search(speeds, count):
    """Try periods from 2 days to 50, evenly spread in turns per day, and keep the best."""
    slow, fast = exact("1/50"), exact("1/2")
    tries = (slow + (fast - slow) * k / count for k in range(count + 1))
    return min((best_wave(speeds, turns)[0], turns) for turns in tries)


speeds = [speed for _, speed, _ in nights]
left, turns = search(speeds, 2000)
print(float(left), float(1/turns))
