from chemlean import *


def f(q):
    return float(getattr(q, "value", q))


@theorem
def y():
    m = use("first_minutes")
    for t in ("1 MeV", "0.5 MeV", "0.2 MeV", "0.1 MeV"):
        q = quantity(t)
        c = m.conditions(q, 3)
        print(t, f(m.neutron_share(q, 3)), f(c.into_protons), f(c.into_neutrons), f(c.decays * use("beta_spectrum").neutron_mean_life))
    for n in (2, 3, 4):
        print(n, f(m.helium_share(n, m.baryons_per_photon)))
    for t in ("0.075 MeV", "0.070 MeV"):
        print(t, 2 * f(m.neutron_share(quantity(t), 3)))
    for t, n in (("3 MeV", 3), ("0.3 MeV", 3), ("2.2 MeV", 2)):
        q = quantity(t)
        s = m.neutron_share(q, n)
        print("lag", t, f(s / (1 - s) / exp(-m.mass_difference / q)))
    for n in (2, 3, 4):
        print(m.freeze_out_temperature(n).show("MeV"))
    print(m.age_at(m.bottleneck_temperature(m.baryons_per_photon), 3))
    return True
