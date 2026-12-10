"""Matter made only of protons and neutrons, as in the middle of a large nucleus, or a dead star.

Nucleons attract each other when they are close, and repel each other when they are closer still.
Nobody can work out that force for many of them from first principles with pen and paper. But the
middle of every large nucleus has the same density, so there the two balance, and experiments say how
much energy it takes to move away from that balance: by squeezing, or by having more neutrons than
protons. Five such numbers fix a pull that grows with the density, and a push that grows faster.

None of the five comes from stars, so `neutron_stars` can be held against what telescopes see.

Here `crowd` is the density next to that in the middle of a large nucleus. Around 1 the numbers rest
on measurements. Further up, the shape of the formula is a guess that has not been tested on Earth,
and the spread between soft and stiff matter shows how much hangs on it.
"""

from chemlean import *

_binding = use("binding")
_calculus = use("calculus")
_constants = use("constants")
_c, _hbar = _constants.speed_of_light, _constants.reduced_planck
_identical = use("identical_particles")
_particles = use("particles")
_simulation = use("simulation")
_middle = _simulation.middle
_neutron, _electron = _particles.neutron, _particles.electron
_MEV = quantity("1 MeV")
_rest = _neutron.mass * _c**2 / _MEV

_META = "Margueron, Hoffmann Casali, and Gulminelli, Phys. Rev. C 97, 025805 (2018)"
_SQUEEZED = "Garg and Colo, Prog. Part. Nucl. Phys. 101, 55 (2018)"
_LOPSIDED = "Danielewicz and Lee, Nucl. Phys. A 922, 1 (2014)"

# How many nucleons there are per volume in the middle of a large nucleus, from many models that were
# fitted to nuclei, and how much energy holds each of them.
usual_density = measured("0.155(5) fm^-3", _META)
usual_binding = measured("15.8(3) MeV", _META)
# How hard it is to squeeze, from nuclei that ring like a bell after a hit.
usual_stiffness = measured("240(20) MeV", _SQUEEZED)


def _power(base, exponent):
    return exp(exponent * log(base)) if base > 0 else exact(0)


def matter(neutron_cost, neutron_slope, stiffness=usual_stiffness):
    """Work out the pull and the push between nucleons from what nuclei show.

    `neutron_cost` is the energy for each nucleon when all protons are turned into neutrons, and
    `neutron_slope` is three times how fast that grows with the density. `stiffness` is nine times
    the curve of the energy at its lowest point. The middles of the measured numbers are used.
    """
    density, held = _middle(usual_density), _middle(usual_binding) / _MEV
    cost, slope, hard = (_middle(x) / _MEV for x in (neutron_cost, neutron_slope, stiffness))
    # In nuclei, spins come in pairs for protons and for neutrons, so each kind has half.
    half, whole = (
        3 * _middle(_identical.fermi_energy(density * share, _neutron.mass)) / _MEV / 5
        for share in (exact("1/2"), 1)
    )
    # With E = moving u^(2/3) - pull u + push u^grows: at u = 1 it is the lowest, and -held.
    grows = (hard / 9 + 2 * half / 9) / (held + half / 3)
    push = (held + half / 3) / (grows - 1)
    lone = cost - held
    lone_push = (slope / 3 - lone + whole / 3) / (grows - 1)
    return thing(
        "nuclear matter",
        density=density,
        grows=_middle(grows),
        moving=_middle(whole),
        pull=_middle(half + push + held),
        push=_middle(push),
        lone_pull=_middle(whole + lone_push - lone),
        lone_push=_middle(lone_push),
    )


# The two ends of what nuclei allow, and the middle. The two numbers go up and down together.
soft = matter(measured("30.2(1) MeV", _LOPSIDED), measured("35(1) MeV", _LOPSIDED))
usual = matter(measured("32.0(1) MeV", _LOPSIDED), measured("52(1) MeV", _LOPSIDED))
stiff = matter(measured("33.7(1) MeV", _LOPSIDED), measured("70(1) MeV", _LOPSIDED))


def energy(made, crowd, protons=0):
    """The energy of each nucleon in MeV, without that of its mass. `protons` is their share.

    Approximate: the nucleons are slow. At 6 times the usual density they reach half light speed.
    """
    mixed = 4 * protons * (1 - protons)
    moving = made.moving * (_power(protons, exact("5/3")) + _power(1 - protons, exact("5/3")))
    pull = mixed * made.pull + (1 - mixed) * made.lone_pull
    push = mixed * made.push + (1 - mixed) * made.lone_push
    return moving * _power(crowd, exact("2/3")) - pull * crowd + push * _power(crowd, made.grows)


def neutron_push(made, crowd):
    """How hard neutrons alone push back, in MeV for each neutron: the pressure over the density."""
    return (
        2 * made.moving * _power(crowd, exact("2/3")) / 3
        - made.lone_pull * crowd
        + made.grows * made.lone_push * _power(crowd, made.grows)
    )


def pressure(made, crowd):
    """The pressure of neutrons alone."""
    return neutron_push(made, crowd) * crowd * made.density * _MEV


def sound_speed_squared(made, crowd):
    """How fast sound runs through neutrons, squared, next to the speed of light."""
    stiff_ = (
        10 * made.moving * _power(crowd, exact("2/3")) / 9
        - 2 * made.lone_pull * crowd
        + made.grows * (made.grows + 1) * made.lone_push * _power(crowd, made.grows)
    )
    return stiff_ / (_rest + energy(made, crowd) + neutron_push(made, crowd))


def proton_share(made, crowd):
    """The share of protons once neutrons have decayed as far as they can, with their electrons.

    A neutron turns into a proton and an electron as long as that frees energy. The electrons fill
    up from the lowest state, until one more costs as much as it frees. Muons are left out.
    """
    crowd = _middle(crowd)
    edge = _hbar * _c * _middle(_calculus.root(1)) / _MEV

    def frees(share):
        step = exact("1/10000")
        gain = (energy(made, crowd, share - step) - energy(made, crowd, share + step)) / (2 * step)
        count = 3 * pi**2 * made.density * crowd * share * quantity("1 fm^3")
        electron = edge / quantity("1 fm") * _power(count, exact("1/3"))
        return _middle(gain - electron) > 0

    low, high = exact("1/5000"), exact("1/2") - exact("1/5000")
    if not frees(low):
        return exact(0)
    for _ in range(14):
        share = (low + high) / 2
        low, high = (share, high) if frees(share) else (low, share)
    return (low + high) / 2


@law
def sound_is_slower_than_light(made, crowd):
    """Nothing that is squeezed may answer faster than light.

    A push that grows faster than the density must break this somewhere, and there the formula
    has stopped describing anything. So this says how far it can be used at most.
    """
    return sound_speed_squared(made, crowd) < 1
