from chemlean import *
import time
_T0=time.time()
def _tick(name):
    print(name, round(time.time()-_T0,1), flush=True)

_gm = unknown("G M", "m^3 s^-2", above=0)
_far, _speed, _gain = unknown("R", "m"), unknown("v", "m/s"), unknown("a", "m/s^2")
_far0, _speed0 = unknown("R0", "m", above=0), unknown("v0", "m/s")
_kick = unknown("c", "m^4 s^-2", above=0)
_reach = unknown("A", "m", above=0)
_spin = unknown("H2", "m^4 s^-2", above=0)


def _energy(far, speed):
    return speed**2 / 2 - _gm / far


@theorem
def a_positive_factor_can_be_divided_out():
    y, u = unknown("y"), unknown("u", above=0)
    with given(y * u >= 0):
        not_below = show(y >= 0)
    with given(y * u <= 0):
        not_above = show(y <= 0)
    return not_below and not_above


@theorem
def far_out_the_pull_is_gravity_with_a_small_error():
    far, reach, gm, gain = unknown("R"), unknown("A", above=0), unknown("GM", above=0), unknown("a")
    with given(far >= 2 * reach):
        poly = gm * reach * (6 * far**2 - 15 * reach * far + 8 * reach**2)
        shown = show(poly >= 0, using=[gm * reach * (far - 2 * reach) >= 0, gm * reach**2 > 0])
        fact = gain * (far - reach) ** 2 + gm
        claim = gain * far**3 + gm * far + 8 * gm * reach
        with given(fact >= 0):
            shown = shown and show(far**3 > 0, using=[far > 0, far**2 > 0])
            shown = shown and show(far**3 * fact >= 0)
            shown = shown and show(claim * (far - reach) ** 2 >= 0, using=[poly >= 0, far**3 * fact >= 0])
        return shown and a_positive_factor_can_be_divided_out()
_tick("T1")
