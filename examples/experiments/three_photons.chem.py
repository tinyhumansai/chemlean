"""Three photons that no plan can explain, from single answers and not from averages (GHZ, 2000).

A Bell test needs many pairs, and counts how often they agree. Greenberger, Horne, and Zeilinger
found that three particles make a sharper case. Ask each of three photons one of two questions, x or
y. Quantum mechanics says that the answers to xyy, yxy, and yyx surely multiply to -1. If each photon
carried its answers along, those to xxx would then have to multiply to -1 as well, since each y
answer is used twice. Quantum mechanics says that they surely give +1.

Pan, Bouwmeester, Daniell, Weinfurter, and Zeilinger asked real photons (Nature 403, 515, 2000).
Theirs were not perfect, so the case has to be made with fractions after all.
"""

from itertools import product

from chemlean import *

entanglement = use("entanglement")
errors = use("errors")
m = use("matrices")
mixed_states = use("mixed_states")

questions = ("xyy", "yxy", "yyx", "xxx")
expected = {"xyy": -1, "yxy": -1, "yyx": -1, "xxx": 1}

# The share of all triples that came out as quantum mechanics says, and that did not.
# One pair of numbers is given for the first three questions together.
source = "Pan and others, Nature 403, 515 (2000)"
right, wrong = measured("0.85(4)", source), measured("0.15(2)", source)
right_in_xxx = measured("0.87(4)", source)

letters = {"x": m.pauli[0], "y": m.pauli[1]}


def ask(question, rho):
    """The average of the product of three answers."""
    first, second, third = (letters[letter] for letter in question)
    return mixed_states.average(m.together(m.together(first, second), third), rho)


# All three shake along one line, or all along the other.
perfect = entanglement.density(entanglement.cat(3))
nothing = m.identity(8) / 8


def real_state(visibility):
    """A state that is the perfect one in so many cases, and pure noise in all others."""
    return perfect * visibility + nothing * (1 - visibility)


def plans():
    """Every way to settle the answers beforehand: one for x and one for y, for each photon."""
    for answers in product((1, -1), repeat=6):
        yield [{"x": answers[2 * k], "y": answers[2 * k + 1]} for k in range(3)]


def says(plan, question):
    """The product of the answers that a plan gives."""
    total = 1
    for photon, letter in zip(plan, question, strict=True):
        total *= photon[letter]
    return total


@theorem
def one_triple_would_be_enough():
    """The perfect state is sure of all four products, and none of the 64 plans has all four."""
    return {q: ask(q, perfect) for q in questions} == expected and not any(
        all(says(plan, q) == expected[q] for q in questions) for plan in plans()
    )


@theorem
def a_plan_pays_for_every_right_answer():
    """A plan that is right for xxx is wrong for one of the other three, or for all of them.

    So for any mixture of plans, the share that is right for xxx is at most the sum of the shares
    that are wrong for the others.
    """
    return all(
        (says(plan, "xxx") == 1) <= sum(says(plan, q) == 1 for q in questions[:3])
        for plan in plans()
    )


@theorem
def real_photons_had_no_plan():
    """Plans could be right for xxx in at most 45% of cases, and the photons were in 87%.

    That is over 7 spreads, if the three errors of 2% are independent. The paper takes the spread of
    the sum as 3%, and so says 8. Both assume that the photons which were found are a fair sample of
    all, as most were lost.
    """
    most = 3 * wrong.value
    spread = errors.together(exact("0.04"), exact("0.02"), exact("0.02"), exact("0.02"))
    return most == exact("0.45") and right_in_xxx.value - most > 7 * spread


@theorem
def the_first_three_predict_the_fourth():
    """The share that was right there says how pure the photons were, and that fits xxx as well.

    The paper gives 71% for the visibility. A share of 85% means 70%.
    """
    visibility = 2 * right.value - 1
    rho = real_state(visibility)
    share = (1 + ask("xxx", rho)) / 2
    return (
        visibility == exact("0.70")
        and all(ask(q, rho) == expected[q] * visibility for q in questions)
        and share == right.value
        and agrees(right_in_xxx, share)
        and agrees(right, right_in_xxx)
    )


@theorem
def half_of_the_noise_would_have_been_too_much():
    """The four averages add up to at most 2 for plans (Mermin), and to 4 times the visibility here.

    So below a visibility of one half the photons would have shown nothing.
    """

    def total(answer):
        return abs(answer("xyy") + answer("yxy") + answer("yyx") - answer("xxx"))

    best = max(total(lambda q, plan=plan: says(plan, q)) for plan in plans())
    return best == 2 and all(
        total(lambda q, v=v: ask(q, real_state(v))) == 4 * v for v in (1, 1 / 2, exact("0.71"))
    )


# Prints:
#
@main
def ask_three_photons():
    print("how often the three answers to xxx multiply to +1")
    for name, share in (
        ("any plan, at most", 3 * wrong.value),
        ("quantum, with their noise", right.value),
        ("measured", right_in_xxx.value),
        ("quantum, without noise", exact(1)),
    ):
        print(f"  {name:26}{float(share):4.2f}  {'#' * round(share * 40)}")
