"""The charge of the electron, from one drop of oil (Millikan, Phys. Rev. 2, 109, 1913).

A drop falls in air, slowly. A voltage pulls it up again, and it takes a new speed whenever it
catches or loses a charge. These are the times that Millikan printed for his drop number 6, which he
watched for 45 minutes. The program finds the charge without being told what it should be.

It comes out 0.6% too small, as it did for Millikan, whose one poor number was how sticky air is.
With a better value for that and nothing else changed, the error is almost gone.
"""

from itertools import pairwise

from chemlean import *

constants = use("constants")
fluids = use("fluids")
viscous_flow = use("viscous_flow")

distance, plate_gap = quantity("10.21 mm"), quantity("16 mm")
voltage = quantity("5085.0 V")  # The mean of 5088.8 V at the start and 5081.2 V at the end.
field = voltage / plate_gap
oil = quantity("0.9199 g/cm^3")
air = quantity("1.19 kg m^-3")  # At 22.8 degrees and 75.6 cm of mercury.
gravity = quantity("9.803 m s^-2")  # In Chicago.
path_over_radius = exact("0.034")  # How far air molecules fly between hits, from his table.

millikan_viscosity = quantity("1.824e-5 Pa s")
# Hopper and Laby, Proc. R. Soc. A 178, 243 (1941). Also at 23 degrees.
better_viscosity = measured("1.83006(250)e-5 Pa s", "Hopper and Laby 1941")


def average(text):
    """The mean of a row of times in seconds."""
    times = [exact(x) for x in text.split()]
    return sum(times) / len(times) * quantity("1 s")


fall_time = average(
    "11.848 11.890 11.908 11.904 11.882 11.906 11.838 11.816 11.776 11.840 11.904 11.870 11.952 "
    "11.860 11.846 11.912 11.910 11.918 11.870 11.888 11.894 11.878 11.880"
)
# One entry for each charge that the drop had in turn.
rise_times = [
    average(row)
    for row in (
        "80.708; 22.366 22.390 22.368; 140.565; 79.600; 34.748 34.762 34.846; 29.286 29.236; "
        "137.308; 34.638; 22.104 22.268; 500.1; 19.704 19.668; 77.630 77.806; 42.302"
    ).split(";")
]

# Drag grows with speed. So the charge goes as the speed up plus the speed down, whatever the drop
# weighs and whatever air is like.
pulls = [distance / fall_time + distance / rise for rise in rise_times]
jumps = [abs(a - b) for a, b in pairwise(pulls)]
smallest = min(jumps)
counts = [round((pull / smallest).value) for pull in pulls]
unit = sum(pulls) / sum(counts)


@theorem
def charge_comes_in_whole_numbers():
    """From speeds alone. All 13 charges are within a tenth of a whole number of units.

    For numbers picked at random that has a chance of 0.2^13, or one in a billion.
    """
    misses = [abs(pull / unit - count_) for pull, count_ in zip(pulls, counts, strict=True)]
    return len(misses) == 13 and all(miss < exact("0.1") for miss in misses)


@theorem
def the_drop_carried_the_numbers_of_charges_that_millikan_counted():
    return counts == [18, 24, 17, 18, 21, 22, 17, 21, 24, 16, 25, 18, 20]


@theorem
def each_change_is_a_whole_number_too():
    """It caught or lost from 1 to 9 at once, and never a part of one."""
    steps = [jump / unit for jump in jumps]
    return all(abs(step - round(step.value)) < exact("0.1") for step in steps) and (
        {round(step.value) for step in steps} <= set(range(1, 10))
    )


def drop_radius(viscosity):
    """The size of the drop, from how fast it falls: its weight in air is equal to the drag."""
    slips = viscous_flow.slip(path_over_radius)
    speed = distance / fall_time
    return sqrt(9 * viscosity * speed / (2 * gravity * (oil - air) * slips))


def electron_charge(viscosity):
    """The charge of one unit. The field lifts it with the drag that its share of speed makes."""
    radius = drop_radius(viscosity)
    drag = viscous_flow.slow_drag(viscosity, radius, unit) / viscous_flow.slip(path_over_radius)
    return drag / field


first, better = electron_charge(millikan_viscosity), electron_charge(better_viscosity)


@theorem
def the_drop_hangs_in_balance():
    """The weight, less what the air carries, is the drag. The drop is 5.5 micrometres wide."""
    radius, slips = drop_radius(millikan_viscosity), viscous_flow.slip(path_over_radius)
    volume = 4 * pi / 3 * radius**3
    lift = oil * volume * gravity - (
        viscous_flow.slow_drag(millikan_viscosity, radius, distance / fall_time) / slips
    )
    return fluids.buoyancy(lift, air, volume, gravity) and (
        quantity("5.5 um") < 2 * radius < quantity("5.6 um")
    )


@theorem
def millikan_found_1_592e_19_coulombs():
    """He printed 4.774e-10 in older units, which is this number."""
    return abs(first - quantity("1.592e-19 C")) < quantity("0.002e-19 C")


@theorem
def his_error_was_the_viscosity_of_air():
    """It was 0.33% low, which makes the charge 0.5% low, as it counts to the power 3/2.

    The charge known today lies within the error that the better viscosity leaves. If that
    viscosity is taken as it stands, what is left is 0.14%.
    """
    true, as_it_stands = constants.elementary_charge, electron_charge(quantity("1.83006e-5 Pa s"))
    return (
        agrees(better, true)
        and exact("0.006") < 1 - first / true < exact("0.007")
        and abs(as_it_stands / true - 1) < exact("0.002")
    )


print(f"numbers of charges: {counts}")
print(f"with the viscosity of 1913: {float(first.value):.3e} C")
print(f"with a better one:          {float(better.value):.3e} C")
print(f"today:                      {float(constants.elementary_charge.value):.3e} C")
