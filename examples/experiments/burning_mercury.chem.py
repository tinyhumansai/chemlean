"""Air is not an element, and nothing is lost when things burn (Lavoisier, 1789).

Lavoisier kept mercury near its boiling point for twelve days, under a bell of air. Red flakes
formed, and a part of the air was gone. Then he heated the flakes harder, and got back mercury and
a gas in which a candle burns brightly. He called it oxygen, and so ended the theory that burning
things give something off (Elements of Chemistry, translated by Robert Kerr, part I, chapter 3).

His balance is tested here against weights of atoms that nobody knew for another century.
"""

from chemlean import *

conservation = use("conservation")
constants = use("constants")
gases = use("gases")
matter = use("matter")

# French measures, from the tables at the back of the same book.
grain = exact("0.8194") * quantity("64.79891 mg")
cubic_inch = exact("1.211278") * quantity("2.54 cm") ** 3

flakes, mercury_back = 45 * grain, exact("41.5") * grain
gas_least, gas_most = 7 * cubic_inch, 8 * cubic_inch
air_before, air_after = 50 * cubic_inch, (42 * cubic_inch, 43 * cubic_inch)
# "28 inches of the barometer and 10 degrees", which Kerr gives as 54.5 degrees Fahrenheit. A French
# inch of mercury is 1.065977 English ones.
pressure = (
    quantity("13595.1 kg m^-3")
    * constants.standard_gravity
    * (28 * exact("1.065977") * quantity("2.54 cm"))
)
temperature = quantity("285.65 K")

mercury = molecule(Hg)
red_flakes = molecule(Hg + O)

burn = balance(mercury + oxygen >> red_flakes)
undo = burn.reverse()


@theorem
def the_reaction_can_go_both_ways_and_loses_nothing():
    return burn == reaction(2 * mercury + oxygen >> 2 * red_flakes) and all(
        conservation.mass_is_conserved(r) for r in (burn, undo)
    )


@theorem
def the_flakes_give_back_their_mercury():
    """He got 41.5 grains out of 45, or 92.2%. The weights of the atoms say 92.6%."""
    share = mass(mercury) / mass(red_flakes)
    return abs(mercury_back / flakes - share) < exact("0.005")


@theorem
def the_missing_weight_is_the_gas():
    """What the flakes lost, as oxygen, fills 6.9 cubic inches. He collected 7 or 8.

    That is just outside, but he gives weights to half a grain, so each may be off by a quarter.
    The loss is then from 3 to 4 grains, or from 5.9 to 7.9 cubic inches.
    """

    def volume(grains):
        moles = grains * grain / (mass(oxygen) * quantity("1 g/mol"))
        return gases.ideal_gas_volume(pressure, moles, temperature)

    middle = volume(exact("3.5"))
    return abs(middle - exact("6.9") * cubic_inch) < cubic_inch / 10 and (
        volume(3) < gas_least < volume(4) < gas_most
    )


@theorem
def the_air_lost_what_the_flakes_gave_back():
    """It shrank by 7 to 8 cubic inches too."""
    lost = [air_before - after for after in air_after]
    return min(lost) == gas_least and max(lost) == gas_most


@theorem
def not_all_the_oxygen_was_used():
    """A sixth of the air was gone. A little over a fifth is oxygen, so some had been left."""
    return gas_most / air_before < exact("0.2095")


print(f"to make the flakes: {burn}")
print(f"to undo it:         {undo}")
weighed, from_atoms = (mercury_back / flakes).value, mass(mercury) / mass(red_flakes)
print(f"mercury in the flakes: {float(weighed):.1%} weighed, {float(from_atoms):.1%} from atoms")
