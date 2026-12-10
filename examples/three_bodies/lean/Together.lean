import Mathlib

/-!
Why three bodies that mirror each other, with little energy, stay together for ever.
`G` is the strength of gravity, `m` the mass of each of the equal two, `x` how far each is from the
axis, and `c` their spin.
-/

/-- The energy of turning, less the pull between the two, is never below a floor that the spin sets. -/
theorem turning_energy_has_a_floor (G m c x : ℝ) (hm : 0 < m) (hc : c ≠ 0) (hx : 0 < x) :
    -(G ^ 2 * m ^ 5 / (4 * c ^ 2)) ≤ c ^ 2 / (4 * m * x ^ 2) - G * m ^ 2 / (2 * x) := by
  have square : c ^ 2 / (4 * m * x ^ 2) - G * m ^ 2 / (2 * x) + G ^ 2 * m ^ 5 / (4 * c ^ 2)
      = (c ^ 2 - G * m ^ 3 * x) ^ 2 / (4 * m * x ^ 2 * c ^ 2) := by
    field_simp
    ring
  have positive : 0 ≤ (c ^ 2 - G * m ^ 3 * x) ^ 2 / (4 * m * x ^ 2 * c ^ 2) := by positivity
  linarith
