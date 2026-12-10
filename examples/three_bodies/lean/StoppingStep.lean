import Mathlib

/-!
Moving on by a step multiplies the error bound by at most `2 ^ 0.307`. This is the first proof of
`notes/3-what-it-costs.md`, with the polynomials that `_grow` uses in place of `cosh` and `sinh`.
-/

/-- The largest sum, over the two others, of `2 G (mᵢ + mⱼ) / r³`, with `r` at `239/256` of `d`.
`k i j` stands for `G (mᵢ + mⱼ)`. -/
noncomputable def stiffness (k d : Fin 3 → Fin 3 → ℝ) : ℝ :=
  Finset.univ.sup' Finset.univ_nonempty fun i =>
    ∑ j ∈ Finset.univ.erase i, 2 * (256 / 239) ^ 3 * k i j / d i j ^ 3

/-- What the program uses for `cosh x`, with `y = x²`. -/
noncomputable def even (y : ℝ) : ℝ := 1 + y / 2 + y ^ 2 / 23

/-- What the program uses for `sinh x / x`, with `y = x²`. -/
noncomputable def odd (y : ℝ) : ℝ := 1 + y / 6 + y ^ 2 / 117

lemma touch (u x : ℝ) (hu : 0 ≤ u) (hu1 : u ≤ 1) (hx : 0 ≤ x) (hx1 : x ≤ 1) :
    x * (64 / (60 + 3 * x)) ^ 3 ≤ 64 ^ 3 * (u * (60 + 3 * u) + (x - u) * (60 - 6 * u))
      / (60 + 3 * u) ^ 4 := by
  rw [div_pow, mul_div_assoc', div_le_div_iff₀ (by positivity) (by positivity)]
  have key : 0 ≤ 81 * (x - u) ^ 2
      * (24000 + 1200 * x + 20 * x ^ 2 - 80 * u * x - 2 * u * x ^ 2 - u ^ 2 * x) := by
    have a : u * x ≤ 1 := by nlinarith
    have b : u * x ^ 2 ≤ 1 := by nlinarith [mul_nonneg hu hx]
    have c : u ^ 2 * x ≤ 1 := by nlinarith [mul_nonneg hu hx]
    have : 0 ≤ 24000 + 1200 * x + 20 * x ^ 2 - 80 * u * x - 2 * u * x ^ 2 - u ^ 2 * x := by
      nlinarith [sq_nonneg x]
    positivity
  nlinarith [key]

lemma equal_parts_are_worst (p r : ℝ) (hp : 0 ≤ p) (hp1 : p ≤ 1) (hr : 0 ≤ r) (hr1 : r ≤ 1)
    (some : 0 < p + r) :
    (p * (64 / (60 + 3 * p)) ^ 3 + r * (64 / (60 + 3 * r)) ^ 3) / (p + r)
      ≤ (64 / (60 + 3 * ((p + r) / 2))) ^ 3 := by
  rw [div_le_iff₀ some]
  have a := touch ((p + r) / 2) p (by linarith) (by linarith) hp hp1
  have b := touch ((p + r) / 2) r (by linarith) (by linarith) hr hr1
  have e : 64 ^ 3 * ((p + r) / 2 * (60 + 3 * ((p + r) / 2))
        + (p - (p + r) / 2) * (60 - 6 * ((p + r) / 2))) / (60 + 3 * ((p + r) / 2)) ^ 4
      + 64 ^ 3 * ((p + r) / 2 * (60 + 3 * ((p + r) / 2))
        + (r - (p + r) / 2) * (60 - 6 * ((p + r) / 2))) / (60 + 3 * ((p + r) / 2)) ^ 4
      = (64 / (60 + 3 * ((p + r) / 2))) ^ 3 * (p + r) := by
    have : (60 + 3 * ((p + r) / 2)) ≠ 0 := by positivity
    field_simp
    ring
  linarith

lemma exponent_is_small (u x : ℝ) (hu : 0 ≤ u) (hu1 : u ≤ 1) (hx : 0 ≤ x)
    (hxu : x ^ 2 = 0.03556 * u) :
    x + x ^ 4 / 490 + 3 / 2 * ((4 - 3 * u) / (60 + 3 * u)) ≤ 0.307 * Real.log 2 := by
  have l := Real.log_two_gt_d9
  obtain ⟨w, hw⟩ : ∃ w, w = Real.sqrt u := ⟨_, rfl⟩
  have w0 : 0 ≤ w := hw ▸ Real.sqrt_nonneg u
  have w2 : w ^ 2 = u := hw ▸ Real.sq_sqrt hu
  have w1 : w ≤ 1 := by nlinarith
  have xw : x ≤ 0.18858 * w := by
    apply le_of_sq_le_sq _ (by positivity) |> fun h => h
    rw [hxu, mul_pow, w2]; nlinarith
  have x4 : x ^ 4 ≤ 0.0013 := by
    have : x ^ 4 = (0.03556 * u) ^ 2 := by rw [← hxu]; ring
    rw [this]; nlinarith
  have q : (4 - 3 * u) / (60 + 3 * u) ≤ 1 / 63 + 0.051 * (1 - u) := by
    rw [div_le_iff₀ (by positivity)]; nlinarith
  have : u = w * w := by rw [← w2]; ring
  nlinarith

/-- The bound of the note, for the bits lost in a step when a body uses shares `p` and `r`. The
first factor is a little more than `exp x`, as the program rounds `cosh` and `sinh` up. -/
lemma worst_shares (p r x : ℝ) (hp : 0 ≤ p) (hp1 : p ≤ 1) (hr : 0 ≤ r) (hr1 : r ≤ 1)
    (some : 0 < p + r) (hx : 0 ≤ x) (hxp : x ^ 2 = 0.01778 * (p + r)) :
    Real.exp (x + x ^ 4 / 490)
      * Real.sqrt ((p * (64 / (60 + 3 * p)) ^ 3 + r * (64 / (60 + 3 * r)) ^ 3) / (p + r))
      ≤ (2 : ℝ) ^ (0.307 : ℝ) := by
  have e := exponent_is_small ((p + r) / 2) x (by linarith) (by linarith) hx (by rw [hxp]; ring)
  obtain ⟨u, hu⟩ : ∃ u, u = (p + r) / 2 := ⟨_, rfl⟩
  rw [← hu] at e
  have u0 : 0 < u := by linarith
  have first := equal_parts_are_worst p r hp hp1 hr hr1 some
  rw [← hu] at first
  have g0 : 0 < 64 / (60 + 3 * u) := by positivity
  have g : (64 / (60 + 3 * u)) ^ 3 ≤ Real.exp (3 / 2 * ((4 - 3 * u) / (60 + 3 * u))) ^ 2 := by
    have : 64 / (60 + 3 * u) ≤ Real.exp ((4 - 3 * u) / (60 + 3 * u)) := by
      have := Real.add_one_le_exp ((4 - 3 * u) / (60 + 3 * u))
      have q : (4 - 3 * u) / (60 + 3 * u) + 1 = 64 / (60 + 3 * u) := by field_simp; ring
      linarith
    calc (64 / (60 + 3 * u)) ^ 3 ≤ Real.exp ((4 - 3 * u) / (60 + 3 * u)) ^ 3 := by gcongr
      _ = _ := by rw [← Real.exp_natCast_mul, ← Real.exp_natCast_mul]; congr 1; push_cast; ring
  have root := Real.sqrt_le_sqrt (first.trans g)
  rw [Real.sqrt_sq (Real.exp_pos _).le] at root
  calc _ ≤ Real.exp (x + x ^ 4 / 490) * Real.exp (3 / 2 * ((4 - 3 * u) / (60 + 3 * u))) := by gcongr
    _ ≤ Real.exp (0.307 * Real.log 2) := by rw [← Real.exp_add]; exact Real.exp_le_exp.2 e
    _ = _ := by rw [Real.rpow_def_of_pos (by norm_num)]; ring_nf

/-- The constant of `notes/3-what-it-costs.md`: the bits lost in a step, for all shares `p` and `r`
that the two pairs of a body can have. -/
theorem the_worst_shares_cost_a_third_of_a_bit (p r : ℝ) (hp : 0 ≤ p) (hp1 : p ≤ 1) (hr : 0 ≤ r)
    (hr1 : r ≤ 1) (some : 0 < p + r) :
    Real.exp (Real.sqrt (0.01778 * (p + r)))
      * Real.sqrt ((p * (1 - (1 - 3 * p / 4) / 16) ^ (-3 : ℤ)
          + r * (1 - (1 - 3 * r / 4) / 16) ^ (-3 : ℤ)) / (p + r))
      ≤ (2 : ℝ) ^ (0.307 : ℝ) := by
  have h := worst_shares p r (Real.sqrt (0.01778 * (p + r))) hp hp1 hr hr1 some (Real.sqrt_nonneg _)
    (Real.sq_sqrt (by positivity))
  have g : ∀ y : ℝ, 0 ≤ y → (1 - (1 - 3 * y / 4) / 16) ^ (-3 : ℤ) = (64 / (60 + 3 * y)) ^ 3 := by
    intro y hy
    have : 1 - (1 - 3 * y / 4) / 16 = (64 / (60 + 3 * y))⁻¹ := by field_simp; ring
    rw [this, zpow_neg, inv_zpow, inv_inv]; norm_cast
  rw [g p hp, g r hr]
  refine le_trans ?_ h
  gcongr
  have : 0 ≤ Real.sqrt (0.01778 * (p + r)) ^ 4 / 490 := by positivity
  linarith

lemma cosh_and_sinh (x : ℝ) (hx : 0 ≤ x) (hx1 : x ≤ 1) :
    even (x ^ 2) + x * odd (x ^ 2) ≤ Real.exp (x + x ^ 4 / 490) := by
  have a := Real.sum_le_exp_of_nonneg hx 6
  simp [Finset.sum_range_succ, Nat.factorial] at a
  have b := Real.add_one_le_exp (x ^ 4 / 490)
  have c : 1 ≤ Real.exp x := Real.one_le_exp hx
  have x4 : 0 ≤ x ^ 4 := by positivity
  have x5 : x ^ 5 ≤ x ^ 4 := by nlinarith
  have x5' : 0 ≤ x ^ 5 := by positivity
  rw [Real.exp_add]
  unfold even odd
  have : Real.exp x * (x ^ 4 / 490 + 1) ≤ Real.exp x * Real.exp (x ^ 4 / 490) := by gcongr
  have : x ^ 4 / 490 ≤ Real.exp x * (x ^ 4 / 490) := by nlinarith
  nlinarith

/-- `exp x / x` falls for small `x`. -/
lemma less_stiff_is_worse (x y : ℝ) (hx : 0 < x) (hxy : x ≤ y) (hy : y ≤ 0.19) :
    x * Real.exp (y + y ^ 4 / 490) ≤ y * Real.exp (x + x ^ 4 / 490) := by
  have y0 : 0 < y := by linarith
  have a : y + y ^ 4 / 490 - (x + x ^ 4 / 490) ≤ 1 - x / y := by
    have : 1 - x / y = (y - x) / y := by field_simp
    rw [this, le_div_iff₀ y0]
    have q : y ^ 4 - x ^ 4 ≤ (y - x) * 1 := by
      have : y ^ 4 - x ^ 4 = (y - x) * ((y + x) * (y ^ 2 + x ^ 2)) := by ring
      rw [this]
      have : (y + x) * (y ^ 2 + x ^ 2) ≤ 1 * 1 := by
        apply mul_le_mul <;> nlinarith
      nlinarith
    nlinarith
  have b : x / y ≤ Real.exp (x + x ^ 4 / 490 - (y + y ^ 4 / 490)) := by
    have := Real.add_one_le_exp (x + x ^ 4 / 490 - (y + y ^ 4 / 490))
    linarith
  rw [Real.exp_sub, div_le_div_iff₀ y0 (Real.exp_pos _)] at b
  linarith

/-- One pair in one step: how much of the stiffness it can make, and how much that can grow. -/
lemma one_pair (k d d' v a h : ℝ) (hk : 0 < k) (hd : 0 < d) (hv : 0 ≤ v) (hh : 0 < h)
    (pull : 4.32 * k / d ^ 2 ≤ a) (short : v * (4 * h) + a * (4 * h) ^ 2 / 2 ≤ d / 4)
    (moved : d - (v * h + a * h ^ 2 / 2) ≤ d') :
    ∃ p, 0 < p ∧ p ≤ 1 ∧ 2 * (256 / 239) ^ 3 * k / d ^ 3 * h ^ 2 = 0.01778 * p ∧
      2 * (256 / 239) ^ 3 * k / d' ^ 3 * h ^ 2 ≤ 0.01778 * (p * (64 / (60 + 3 * p)) ^ 3) := by
  refine ⟨2 * (256 / 239) ^ 3 * k / d ^ 3 * h ^ 2 / 0.01778, by positivity, ?_, by ring, ?_⟩
  all_goals
    obtain ⟨z, hz⟩ : ∃ z, z = k * h ^ 2 / d ^ 3 := ⟨_, rfl⟩
    have z0 : 0 < z := by rw [hz]; positivity
    have az : 4.32 * z * d ≤ a * h ^ 2 := by
      have : 4.32 * z * d = 4.32 * k / d ^ 2 * h ^ 2 := by rw [hz]; field_simp
      rw [this]; gcongr
    have share : a * h ^ 2 * 32 ≤ d := by nlinarith [mul_nonneg hv hh.le]
    have z1 : 138.24 * z ≤ 1 := by
      have : 138.24 * z * d ≤ 1 * d := by linarith
      exact le_of_mul_le_mul_right this hd
    have e : 2 * (256 / 239) ^ 3 * k / d ^ 3 * h ^ 2 = 2 * (256 / 239) ^ 3 * z := by
      rw [hz]; ring
    rw [e]
  · rw [div_le_one (by norm_num)]; nlinarith
  · obtain ⟨p, hp⟩ : ∃ p, p = 2 * (256 / 239) ^ 3 * z / 0.01778 := ⟨_, rfl⟩
    have p0 : 0 < p := by rw [hp]; positivity
    have pz : p ≤ 138.24 * z := by rw [hp, div_le_iff₀ (by norm_num)]; nlinarith
    have least : d * ((60 + 3 * p) / 64) ≤ d' := by
      have : p * d ≤ 138.24 * z * d := by gcongr
      nlinarith
    have pos : 0 < d * ((60 + 3 * p) / 64) := by positivity
    rw [← hp]
    calc 2 * (256 / 239) ^ 3 * k / d' ^ 3 * h ^ 2
        ≤ 2 * (256 / 239) ^ 3 * k / (d * ((60 + 3 * p) / 64)) ^ 3 * h ^ 2 := by gcongr
      _ = 2 * (256 / 239) ^ 3 * z * (64 / (60 + 3 * p)) ^ 3 := by rw [hz]; field_simp
      _ = 0.01778 * (p * (64 / (60 + 3 * p)) ^ 3) := by rw [hp]; ring

/-- The two pairs of one body. -/
lemma one_body (s t h : ℝ) (p r : ℝ) (p0 : 0 < p) (p1 : p ≤ 1) (r0 : 0 < r) (r1 : r ≤ 1)
    (hh : 0 < h) (hs : s * h ^ 2 = 0.01778 * (p + r))
    (ht : t * h ^ 2 ≤ 0.01778 * (p * (64 / (60 + 3 * p)) ^ 3 + r * (64 / (60 + 3 * r)) ^ 3)) :
    Real.sqrt (t / s) * Real.exp (Real.sqrt s * h + (Real.sqrt s * h) ^ 4 / 490)
      ≤ (2 : ℝ) ^ (0.307 : ℝ) := by
  have h2 : 0 < h ^ 2 := by positivity
  have s0 : 0 < s := by
    by_contra c
    have : 0 < s * h ^ 2 := by rw [hs]; positivity
    nlinarith
  have w := worst_shares p r (Real.sqrt s * h) p0.le p1 r0.le r1 (by linarith) (by positivity)
    (by rw [mul_pow, Real.sq_sqrt s0.le, hs])
  refine le_trans ?_ w
  rw [mul_comm]
  refine mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt ?_) (Real.exp_pos _).le
  rw [div_le_div_iff₀ s0 (by positivity)]
  have : t * h ^ 2 * (0.01778 * (p + r)) ≤ 0.01778 * (p * (64 / (60 + 3 * p)) ^ 3
      + r * (64 / (60 + 3 * r)) ^ 3) * (s * h ^ 2) := by
    rw [hs]; gcongr
  have : (t * (p + r)) * (0.01778 * h ^ 2) ≤ ((p * (64 / (60 + 3 * p)) ^ 3
      + r * (64 / (60 + 3 * r)) ^ 3) * s) * (0.01778 * h ^ 2) := by linarith
  exact le_of_mul_le_mul_right this (by positivity)

/-- Moving on by one step multiplies the error `√s U + V` by at most `2 ^ 0.307`. -/
theorem a_step_costs_a_third_of_a_bit (k d d' v a : Fin 3 → Fin 3 → ℝ) (h U V : ℝ)
    (hk : ∀ i j, i ≠ j → 0 < k i j) (hd : ∀ i j, i ≠ j → 0 < d i j)
    (hv : ∀ i j, i ≠ j → 0 ≤ v i j) (hh : 0 < h) (hU : 0 ≤ U) (hV : 0 ≤ V)
    (pull : ∀ i j, i ≠ j → 4.32 * k i j / d i j ^ 2 ≤ a i j)
    (short : ∀ i j, i ≠ j → v i j * (4 * h) + a i j * (4 * h) ^ 2 / 2 ≤ d i j / 4)
    (moved : ∀ i j, i ≠ j → d i j - (v i j * h + a i j * h ^ 2 / 2) ≤ d' i j) :
    Real.sqrt (stiffness k d')
        * (U * even (stiffness k d * h ^ 2) + V * (h * odd (stiffness k d * h ^ 2)))
      + (V * even (stiffness k d * h ^ 2)
        + U * (stiffness k d * (h * odd (stiffness k d * h ^ 2))))
      ≤ (2 : ℝ) ^ (0.307 : ℝ) * (Real.sqrt (stiffness k d) * U + V) := by
  obtain ⟨s, hs⟩ : ∃ s, s = stiffness k d := ⟨_, rfl⟩
  obtain ⟨t, ht⟩ : ∃ t, t = stiffness k d' := ⟨_, rfl⟩
  rw [← hs, ← ht]
  have bodies : ∀ i, ∃ S T, S ≤ s ∧ S * h ^ 2 ≤ 0.03556 ∧ 0 < S ∧ 0 ≤ T ∧
      T = ∑ j ∈ Finset.univ.erase i, 2 * (256 / 239) ^ 3 * k i j / d' i j ^ 3 ∧
      S = ∑ j ∈ Finset.univ.erase i, 2 * (256 / 239) ^ 3 * k i j / d i j ^ 3 ∧
      Real.sqrt (T / S) * Real.exp (Real.sqrt S * h + (Real.sqrt S * h) ^ 4 / 490)
        ≤ (2 : ℝ) ^ (0.307 : ℝ) := by
    intro i
    obtain ⟨j, l, hij, hil, hjl, he⟩ : ∃ j l, i ≠ j ∧ i ≠ l ∧ j ≠ l ∧
        Finset.univ.erase i = {j, l} := by
      fin_cases i
      · exact ⟨1, 2, by decide, by decide, by decide, by decide⟩
      · exact ⟨0, 2, by decide, by decide, by decide, by decide⟩
      · exact ⟨0, 1, by decide, by decide, by decide, by decide⟩
    obtain ⟨p, p0, p1, hp, hp'⟩ := one_pair _ _ _ _ _ h (hk i j hij) (hd i j hij) (hv i j hij) hh
      (pull i j hij) (short i j hij) (moved i j hij)
    obtain ⟨r, r0, r1, hr, hr'⟩ := one_pair _ _ _ _ _ h (hk i l hil) (hd i l hil) (hv i l hil) hh
      (pull i l hil) (short i l hil) (moved i l hil)
    have far : ∀ m, i ≠ m → 0 < d' i m := by
      intro m hm
      have := short i m hm
      have := moved i m hm
      have := hd i m hm
      have a0 : 0 < a i m := lt_of_lt_of_le
        (by have := hk i m hm; have := hd i m hm; positivity) (pull i m hm)
      have : 0 ≤ v i m * h := mul_nonneg (hv i m hm) hh.le
      have : 0 ≤ a i m * h ^ 2 := by positivity
      nlinarith
    have kj := hk i j hij
    have kl := hk i l hil
    have dj := hd i j hij
    have dl := hd i l hil
    have ej := far j hij
    have el := far l hil
    refine ⟨∑ j ∈ Finset.univ.erase i, 2 * (256 / 239) ^ 3 * k i j / d i j ^ 3,
      ∑ j ∈ Finset.univ.erase i, 2 * (256 / 239) ^ 3 * k i j / d' i j ^ 3, ?_, ?_, ?_, ?_, rfl, rfl,
      ?_⟩
    · rw [hs]
      exact Finset.le_sup' (fun i => ∑ j ∈ Finset.univ.erase i,
        2 * (256 / 239) ^ 3 * k i j / d i j ^ 3) (Finset.mem_univ i)
    all_goals rw [he, Finset.sum_pair hjl]
    · rw [add_mul, hp, hr]; linarith
    · positivity
    · positivity
    · rw [Finset.sum_pair hjl]
      refine one_body _ _ h p r p0 p1 r0 r1 hh (by rw [add_mul, hp, hr]; ring) ?_
      rw [add_mul]; linarith
  have s1 : s * h ^ 2 ≤ 0.03556 := by
    obtain ⟨i, -, hi⟩ := Finset.exists_mem_eq_sup' (Finset.univ_nonempty (α := Fin 3))
      fun i => ∑ j ∈ Finset.univ.erase i, 2 * (256 / 239) ^ 3 * k i j / d i j ^ 3
    obtain ⟨S, T, -, b, -, -, -, e, -⟩ := bodies i
    rw [hs, stiffness, hi, ← e]; exact b
  obtain ⟨i, -, hi⟩ := Finset.exists_mem_eq_sup' (Finset.univ_nonempty (α := Fin 3))
    fun i => ∑ j ∈ Finset.univ.erase i, 2 * (256 / 239) ^ 3 * k i j / d' i j ^ 3
  obtain ⟨S, T, Ss, -, S0, T0, eT, -, cost⟩ := bodies i
  have tT : t = T := by rw [ht, stiffness, hi, eT]
  have s0 : 0 < s := by linarith
  obtain ⟨x, hx⟩ : ∃ x, x = Real.sqrt s * h := ⟨_, rfl⟩
  obtain ⟨y, hy⟩ : ∃ y, y = Real.sqrt S * h := ⟨_, rfl⟩
  have x2 : x ^ 2 = s * h ^ 2 := by rw [hx, mul_pow, Real.sq_sqrt s0.le]
  have y0 : 0 < y := by rw [hy]; positivity
  have x0 : 0 ≤ x := by rw [hx]; positivity
  have t0 : 0 ≤ t := tT ▸ T0
  have yx : y ≤ x := by rw [hx, hy]; gcongr
  have x1 : x ≤ 0.19 := by nlinarith
  have P := cosh_and_sinh x (by linarith) (by linarith)
  obtain ⟨W, hW⟩ : ∃ W, W = Real.sqrt s * U + V := ⟨_, rfl⟩
  have W0 : 0 ≤ W := by rw [hW]; positivity
  have rs : Real.sqrt s * Real.sqrt s = s := Real.mul_self_sqrt s0.le
  obtain ⟨A, hA⟩ : ∃ A, A = U * even (s * h ^ 2) + V * (h * odd (s * h ^ 2)) := ⟨_, rfl⟩
  obtain ⟨B, hB⟩ : ∃ B, B = V * even (s * h ^ 2) + U * (s * (h * odd (s * h ^ 2))) := ⟨_, rfl⟩
  have e0 : 0 ≤ even (s * h ^ 2) := by unfold even; positivity
  have o0 : 0 ≤ odd (s * h ^ 2) := by unfold odd; positivity
  have A0 : 0 ≤ A := by rw [hA]; positivity
  have B0 : 0 ≤ B := by rw [hB]; positivity
  have grown : Real.sqrt s * A + B = (even (x ^ 2) + x * odd (x ^ 2)) * W := by
    rw [x2, hA, hB, hW, hx]
    linear_combination (-(U * h * odd (s * h ^ 2))) * rs
  have grown' : Real.sqrt s * A + B ≤ Real.exp (x + x ^ 4 / 490) * W := by rw [grown]; gcongr
  rw [← hA, ← hB, ← hW]
  rcases le_total t s with c | c
  · have : Real.sqrt t * A ≤ Real.sqrt s * A := by gcongr
    have : Real.exp (x + x ^ 4 / 490) ≤ (2 : ℝ) ^ (0.307 : ℝ) := by
      rw [Real.rpow_def_of_pos (by norm_num)]
      apply Real.exp_le_exp.2
      have := Real.log_two_gt_d9
      have : x ^ 4 ≤ 0.19 ^ 4 := by gcongr
      linarith
    have : Real.exp (x + x ^ 4 / 490) * W ≤ (2 : ℝ) ^ (0.307 : ℝ) * W := by gcongr
    linarith
  · have q1 : 1 ≤ Real.sqrt (t / s) := Real.one_le_sqrt.2 ((one_le_div s0).2 c)
    have q : Real.sqrt t = Real.sqrt (t / s) * Real.sqrt s := by
      rw [← Real.sqrt_mul (by positivity)]; congr 1; field_simp
    have first : Real.sqrt t * A + B ≤ Real.sqrt (t / s) * (Real.sqrt s * A + B) := by
      rw [q]; nlinarith
    have second : Real.sqrt (t / s) * Real.exp (x + x ^ 4 / 490) ≤ (2 : ℝ) ^ (0.307 : ℝ) := by
      refine le_trans ?_ cost
      rw [← hy, ← tT, Real.sqrt_div (by linarith), Real.sqrt_div (by linarith)]
      have l := less_stiff_is_worse y x y0 yx x1
      rw [hx, hy] at l
      rw [← hx, ← hy] at l
      have l' : Real.sqrt S * Real.exp (x + x ^ 4 / 490)
          ≤ Real.sqrt s * Real.exp (y + y ^ 4 / 490) := by
        have : h * (Real.sqrt S * Real.exp (x + x ^ 4 / 490))
            ≤ h * (Real.sqrt s * Real.exp (y + y ^ 4 / 490)) := by
          calc _ = y * Real.exp (x + x ^ 4 / 490) := by rw [hy]; ring
            _ ≤ _ := l
            _ = _ := by rw [hx]; ring
        exact le_of_mul_le_mul_left this hh
      rw [div_mul_eq_mul_div, div_mul_eq_mul_div, div_le_div_iff₀ (by positivity) (by positivity)]
      have := mul_le_mul_of_nonneg_left l' (Real.sqrt_nonneg t)
      linarith
    calc Real.sqrt t * A + B ≤ Real.sqrt (t / s) * (Real.exp (x + x ^ 4 / 490) * W) :=
          first.trans (by gcongr)
      _ = Real.sqrt (t / s) * Real.exp (x + x ^ 4 / 490) * W := by ring
      _ ≤ _ := by gcongr
