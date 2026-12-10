from chemlean import *
s = use("solutions")
print(s.activity_coefficient(quantity("0.001 mol/kg"),1,1), s.activity_coefficient(quantity("0.01 mol/kg"),1,1), s.activity_coefficient(quantity("0.003 mol/kg"),2,1))
print(s.boiling_point_of_solution(quantity("1 mol/kg")) - quantity("373.15 K"))
print(s.boiling_constant(water), s.freezing_constant(water), s.freezing_constant(benzene), s.boiling_constant(benzene))
print(s.freezing_drop.raw(water, quantity("1.160581 mol/kg")), s.freezing_drop.gap(water, quantity("1.160581 mol/kg")))
print(s.osmotic_pressure.raw(quantity("0.0991 mol/L"), quantity("273.15 K")).to("atm") if hasattr(s.osmotic_pressure.raw(quantity("0.0991 mol/L"), quantity("273.15 K")),'to') else 0)
print(s.solubility(exact("16/100000000000"),1,1).to("mol/L"))
