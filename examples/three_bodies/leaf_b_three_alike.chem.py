"""A motion of masses 3, 4, 5 that stays together for ever, and has no symmetry at all.

`leaf_b_without_symmetry.chem.py` shows two closed motions: motions that come back to their own
start, turned. One has no symmetry, but one of its bodies is 50 times as heavy as another. The
other has masses 3, 4, 5, but it is its own mirror image in time. This is a third, with both:
**masses of about one size, and no symmetry**. It is of the kind that the 195 open starts are.

Bodies 1 and 2 swing round each other on a long, thin path, 12 times in a round, from a gap of 1
down to about 1/10. Body 3 goes once round the two, between 2.6 and 4.3 away.

**What is proved.** There is a start x* in a named box, 2^-61 wide in each of four numbers, such
that the motion from x* is back at x*, turned, after one round. E < 0. For all t the three
distances are between 0.075 and 4.74. So STAY and NOHIT of `the_end_state` hold for x*.

**It has no symmetry.** The masses differ, so no two bodies can be swapped. The spin is not 0, so
the mirror image and the motion run backwards are other motions: they have the spin the other
way. The mirror image run backwards has the same spin. If it were this motion again, turned and
at another time, then at some moment the state would be its own mirror image run backwards (R x(t)
= x(t0 - t) for all t gives R x(t0 / 2) = x(t0 / 2)). In such a state the three are in one line,
and each velocity is across the line, so all three distances are at rest. On every box of the
round, the three are surely not in one line, or one distance is surely not at rest.

**What is not proved.** As in the first file: x* is known to 18 digits, not exactly, and nothing
is said of the starts next to it. **Leaf B stays open** for every exact start without a symmetry.
A float calculation says that this motion is not stable: a start next to it moves away, half as
far again each round. So its J is one curve, and nothing near it is known to stay.

**How.** The round is cut into 12 legs, one for each swing of the two. Each leg starts in a box of
its own, with 8 free numbers, and `closed` of the first file asks that each leg ends in the box of
the next, and the last at the start, turned: 92 equations in 92 free numbers, and one test of
Brouwer for all. The legs keep the bounds from growing: followed in one piece, the rest of a form
grows about 10^8 times in each swing, and the test would need a box of 10^-100.

A search in floats found the motion, among the near returns of motions drawn at random. Nothing
rests on it. This takes about four minutes.
"""

from fractions import Fraction

from chemlean import *

_first = use("leaf_b_without_symmetry")

LOPSIDED = _first.Start(
    "three alike, with no symmetry",
    (3, 4, 5),
    Fraction(0),
    Fraction(-1153, 1000),
    (
        -23790039994442081119433,
        31146543991953297565307,
        11382732203949874272627,
        2688405192056678323885,
    ),
    64207,
    16,
    12,
    Fraction(75, 1000),
    Fraction(474, 100),
    (
        (
            63839,
            (
                9887053137838744447878,
                53445736942165803033,
                65286754312177619205,
                -12054115328204851451867,
                -10881766358908294575668,
                37655810028241625925457,
                15012259725308434832622,
                -3105912355156711287303,
            ),
        ),
        (
            63542,
            (
                9822780270660686659740,
                259232396830358349287,
                323793839369249419230,
                -12284203302569450792321,
                4559493885710158598808,
                38096188236732904060976,
                16749687542272222132799,
                -10394581230563684909592,
            ),
        ),
        (
            63608,
            (
                9901421211866908786734,
                519089860762330644305,
                619180951896888918009,
                -11815268998392131396756,
                20154128587187946577137,
                30845687192336393360147,
                15127833486625693824723,
                -18874114661048302716072,
            ),
        ),
        (
            64776,
            (
                10240808969520450684181,
                427014191101017504462,
                438765060750219387295,
                -10532204075880340632535,
                31634517010654597052168,
                14331919368052082220092,
                6877864587952997647010,
                -26929573415458029207860,
            ),
        ),
        (
            66261,
            (
                10395476065188654658586,
                -502279860971303319395,
                -499960474042834165385,
                -10344954908455500146405,
                30781972038584470788595,
                -9202186044897546401584,
                -9683904456932648017736,
                -28006106750616954202172,
            ),
        ),
        (
            65379,
            (
                9746983427201666399039,
                -719011118060159427900,
                -903377880976209344994,
                -12248772582547207398829,
                13945162087856924410365,
                -25919979912632046089670,
                -21830605353230118330833,
                -16759674673458051333577,
            ),
        ),
        (
            63601,
            (
                9801439065119705553386,
                -126612565747351773938,
                -160015976914381376490,
                -12374102860800909884730,
                -7042597352946795331802,
                -27934880631728289891551,
                -20598856532387252538652,
                -2853221457173866745375,
            ),
        ),
        (
            64001,
            (
                10084415101235413337043,
                -124374463532814521303,
                -139259983472351176727,
                -11262500324359864431332,
                -23785126519924744352508,
                -19346725470604624423140,
                -13652264919366847410620,
                6006037991445153574613,
            ),
        ),
        (
            64746,
            (
                10194295812930260450682,
                -443538105055005303673,
                -461761483981516763496,
                -10614576208581755399554,
                -33158904121186688468886,
                -5360728725984435403569,
                -5791161492282555739133,
                9429572488190864340634,
            ),
        ),
        (
            64819,
            (
                10164049697872958137518,
                -756594270765767592886,
                -787700684588051579311,
                -10582029024608159880445,
                -34956835122627131888325,
                9823325482462789670107,
                1276341248788635403689,
                9033242711879902267554,
            ),
        ),
        (
            64560,
            (
                10065757074873214385456,
                -967882675196001589723,
                -1051396036143696331192,
                -10933527060783086659037,
                -30244807734592049338234,
                23395779685226224186724,
                7104030720514246436340,
                6148056105008123400078,
            ),
        ),
    ),
    22,
    62,
)


@theorem
def three_alike_with_no_symmetry_come_back_turned():
    """Masses 3, 4, 5. Some start in the box `LOPSIDED` is back at itself, turned, after a time of
    at most 773339 / 65536 + 1 / 4096. Steps 1 to 4 of `closed`, with 11 stops."""
    return (
        _first.a_cube_that_is_mapped_into_itself_has_a_fixed_point()
        and _first.a_motion_follows_its_start()
        and _first.one_over_the_distance_needs_no_root()
        and _first.energy_spin_and_push_stay()
        and _first.energy_and_spin_tell_the_third_body()
        and _first.a_turn_takes_a_motion_to_a_motion()
        and _first.seen_by_pairs()
        and _first.comes_back(_first.closed(LOPSIDED))
    )


@theorem
def three_alike_with_no_symmetry_stay_and_never_hit():
    """STAY and NOHIT for that start: E < 0, and for all t the three distances are between 0.075
    and 4.74 times the first gap."""
    got = _first.closed(LOPSIDED)
    return (
        three_alike_with_no_symmetry_come_back_turned()
        and got.energy_below_0
        and _first.stays_between(got, LOPSIDED)
    )


@theorem
def they_have_no_symmetry():
    """The masses differ, the spin is not 0, and no state of the round is its own mirror image run
    backwards: on every box the three are surely not in one line, or one of the three distances
    is surely not at rest. The top of this file says why that is enough."""
    got = _first.closed(LOPSIDED)
    return (
        three_alike_with_no_symmetry_come_back_turned()
        and len(set(LOPSIDED.masses)) == 3
        and got.spin != 0
        and got.no_mirror
    )


# Prints:
#
#     three alike, with no symmetry: masses 3, 4, 5
#       a start within 2.2e-19 of r = (1, 0), r' = (0.000, -1.153),
#         d = (-2.379003999444208, 3.114654399195330), d' = (1.138273220394987, 0.268840519205668)
#       comes back turned within 11.800461 (7632 steps); room used: 0.0587 of 1
#       distances for all t: 0.0759 to 4.7339
#       never in one line: not sure; never its own mirror image run backwards: yes
@main
def show_the_closed_motion():
    """The box of starts, the time of a round, and the distances for all t."""
    print("\n".join(_first.shown(LOPSIDED, _first.closed(LOPSIDED))))
