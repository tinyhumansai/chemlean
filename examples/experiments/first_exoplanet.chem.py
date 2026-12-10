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

# One wave in 1024 steps, in whole numbers, so that thousands of periods can be tried quickly.
FINE, SIZE = 1024, 2**12
wave = [round(middle(cos(2 * pi * k / FINE)).value * SIZE) for k in range(FINE)]
weights = [round(10_000 / error**2) for _, _, error in nights]
speeds = [int(speed) for _, speed, _ in nights]
signal = "Rosenthal et al., ApJS 255, 8 (2021)"


def sums(speeds, turns):
    """Every sum of products that least squares needs, for a wave with this many turns per day."""
    steps = [int((when - first) * turns * FINE) % FINE for when, _, _ in nights]
    columns = [wave[k] for k in steps], [wave[k - FINE // 4] for k in steps], [1] * 37, speeds
    heavy = [[w * x for w, x in zip(weights, column, strict=True)] for column in columns]
    return [[sum(a * b for a, b in zip(h, c, strict=True)) for c in columns] for h in heavy]


def determinant(table):
    """Of a table of whole numbers, by its first row."""
    if len(table) == 1:
        return table[0][0]
    rest = [[row[:k] + row[k + 1 :] for row in table[1:]] for k in range(len(table))]
    return sum((-1) ** k * x * determinant(r) for k, (x, r) in enumerate(zip(table[0], rest)))


def misfit(speeds, turns):
    """What the best wave of this period leaves unexplained: a sum of squares, in errors.

    The best of all waves need not be known for that. It is a ratio of two determinants (Gram).
    """
    table = sums(speeds, turns)
    return exact(determinant(table)) / determinant([row[:3] for row in table[:3]]) / 10_000


def best_wave(speeds, turns):
    """How high the best wave is, and the speed and shift that belong to it (Cramer's rule)."""
    table = sums(speeds, turns)
    whole = determinant([row[:3] for row in table[:3]])
    right = [row[3] for row in table[:3]]
    parts = []
    for k in range(3):
        swapped = [row[:k] + [x] + row[k + 1 : 3] for row, x in zip(table[:3], right, strict=True)]
        parts.append(middle(exact(determinant(swapped)) / whole))
    return parts[0] * SIZE, parts[1] * SIZE, parts[2]


def search(speeds, count=2000):
    """Try periods from 2 days to 50, evenly spread in turns per day, and keep the best."""
    slow, fast = exact("1/50"), exact("1/2")
    return min(
        (misfit(speeds, turns), turns)
        for turns in (slow + (fast - slow) * k / count for k in range(count + 1))
    )


found, turns = search(speeds)
print(float(found), float(1/turns), [float(x) for x in best_wave(speeds,turns)])
import time;t=time.time()
dice=simulation.Dice(1)
for _ in range(4):
    pool=list(speeds); mixed=[pool.pop(dice.below(len(pool))) for _ in range(37)]
    a,b=search(mixed);print(float(a),float(1/b))
print(time.time()-t)
mean=sum(w*v for w,v in zip(weights,speeds))/exact(sum(weights)); print("flat",float(sum((v-mean)**2*w for w,v in zip(weights,speeds))/10000))
for d in range(-12,13):
    x=turns+exact(d)/40000; print(round(float(1/x),5),round(float(misfit(speeds,x)),2),end="; ")
