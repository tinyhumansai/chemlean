import Mathlib

/-!
Why the bounds of a run in `three_body_fates.chem.py` hold the true motion of the three bodies.

The last theorem, `the_bounds_of_a_run_hold`, is the whole claim. It is about the structure `Step`,
which has the numbers of one call of `_Run.step` and the checks that they pass. Its lines were
written from the Python by hand. So this file shows that the method is right, and not that the
Python follows it. That Python's whole numbers are exact is assumed too.

The parts are: the stand-ins for cosh and sinh, the pull in complex time, what is cut off from a
series, how fast two motions drift apart, each kind of rounding, that the motion is a power series
whose coefficients follow the rules of `_series`, then one step, and then all of them.

`p i` is the strength of gravity times the mass of body `i`. Places are in any number of directions.
-/

open Metric Set
open scoped RealInnerProductSpace

/-- `_grow` uses this for `cosh`. The true series has `x ^ 4 / 24`, and the rest is smaller. -/
theorem cosh_is_below_its_stand_in (x : ℝ) (h0 : 0 ≤ x) (h1 : x ≤ 1) :
    Real.cosh x ≤ 1 + x ^ 2 / 2 + x ^ 4 / 23 := by
  have hx : |x| ≤ 1 := abs_le.mpr ⟨by linarith, h1⟩
  have hy : |(-x)| ≤ 1 := by rwa [abs_neg]
  have p := (abs_le.mp (Real.exp_bound hx (n := 8) (by norm_num))).2
  have q := (abs_le.mp (Real.exp_bound hy (n := 8) (by norm_num))).2
  rw [abs_neg] at q
  rw [abs_of_nonneg h0] at p q
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial] at p q
  norm_num at p q
  have h6 : x ^ 6 ≤ x ^ 4 := pow_le_pow_of_le_one h0 h1 (by norm_num)
  have h8 : x ^ 8 ≤ x ^ 4 := pow_le_pow_of_le_one h0 h1 (by norm_num)
  have h4 : 0 ≤ x ^ 4 := by positivity
  rw [Real.cosh_eq]
  ring_nf at p q ⊢
  linarith

/-- `_grow` uses this for `sinh`. The true series has `x ^ 4 / 120`, and the rest is smaller. -/
theorem sinh_is_below_its_stand_in (x : ℝ) (h0 : 0 ≤ x) (h1 : x ≤ 1) :
    Real.sinh x ≤ x * (1 + x ^ 2 / 6 + x ^ 4 / 117) := by
  have hx : |x| ≤ 1 := abs_le.mpr ⟨by linarith, h1⟩
  have hy : |(-x)| ≤ 1 := by rwa [abs_neg]
  have p := (abs_le.mp (Real.exp_bound hx (n := 10) (by norm_num))).2
  have q := (abs_le.mp (Real.exp_bound hy (n := 10) (by norm_num))).1
  rw [abs_neg] at q
  rw [abs_of_nonneg h0] at p q
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial] at p q
  norm_num at p q
  have h7 : x ^ 7 ≤ x ^ 5 := pow_le_pow_of_le_one h0 h1 (by norm_num)
  have h9 : x ^ 9 ≤ x ^ 5 := pow_le_pow_of_le_one h0 h1 (by norm_num)
  have h10 : x ^ 10 ≤ x ^ 5 := pow_le_pow_of_le_one h0 h1 (by norm_num)
  have h5 : 0 ≤ x ^ 5 := by positivity
  rw [Real.sinh_eq]
  ring_nf at p q ⊢
  linarith

/-- The square of a complex arrow that is near a real one. -/
theorem the_square_stays_away_from_zero {n : ℕ} (q : Fin n → ℝ) (c : Fin n → ℂ) (d : ℝ)
    (hd : 0 < d) (hq : ∑ i, q i ^ 2 = d ^ 2) (hc : ∑ i, ‖c i‖ ^ 2 ≤ (d / 4) ^ 2) :
    7 / 16 * d ^ 2 ≤ (∑ i, ((q i : ℂ) + c i) ^ 2).re := by
  have parts : (∑ i, ((q i : ℂ) + c i) ^ 2).re
      = ∑ i, q i ^ 2 + 2 * ∑ i, q i * (c i).re + ∑ i, ((c i) ^ 2).re := by
    rw [Complex.re_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    simp [pow_two]
    ring
  have small : -(d / 4) ^ 2 ≤ ∑ i, ((c i) ^ 2).re := by
    have : ∑ i, -‖c i‖ ^ 2 ≤ ∑ i, ((c i) ^ 2).re := by
      refine Finset.sum_le_sum fun i _ => ?_
      have := (abs_le.mp (Complex.abs_re_le_norm ((c i) ^ 2))).1
      rwa [norm_pow] at this
    rw [Finset.sum_neg_distrib] at this
    linarith
  have across : -(d * (d / 4)) ≤ ∑ i, q i * (c i).re := by
    have cs := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ q (fun i => (c i).re)
    have re : ∑ i, (c i).re ^ 2 ≤ (d / 4) ^ 2 := by
      refine le_trans (Finset.sum_le_sum fun i _ => ?_) hc
      have := Complex.abs_re_le_norm (c i)
      rw [← sq_abs]
      gcongr
    rw [hq] at cs
    have : (∑ i, q i * (c i).re) ^ 2 ≤ (d * (d / 4)) ^ 2 := by
      rw [mul_pow]
      exact cs.trans (by gcongr)
    exact (abs_le.mp (abs_le_of_sq_le_sq this (by positivity))).1
  rw [parts, hq]
  nlinarith

/-- The pull of the changed arrow is at most 4.32 / d^2. -/
theorem the_pull_stays_bounded {n : ℕ} (q : Fin n → ℝ) (c : Fin n → ℂ) (d : ℝ)
    (hd : 0 < d) (hq : ∑ i, q i ^ 2 = d ^ 2) (hc : ∑ i, ‖c i‖ ^ 2 ≤ (d / 4) ^ 2) :
    √(∑ i, ‖((q i : ℂ) + c i) * (∑ j, ((q j : ℂ) + c j) ^ 2) ^ (-(3 / 2 : ℝ) : ℂ)‖ ^ 2)
      ≤ 4.32 / d ^ 2 := by
  have low := the_square_stays_away_from_zero q c d hd hq hc
  set s := ∑ j, ((q j : ℂ) + c j) ^ 2
  have hs : 7 / 16 * d ^ 2 ≤ ‖s‖ := low.trans (Complex.re_le_norm s)
  have len : ∑ i, ‖(q i : ℂ) + c i‖ ^ 2 ≤ (5 / 4 * d) ^ 2 := by
    have cs := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun i => |q i|) (fun i => ‖c i‖)
    simp only [sq_abs] at cs
    rw [hq] at cs
    have h : (∑ i, |q i| * ‖c i‖) ^ 2 ≤ (d * (d / 4)) ^ 2 := by
      rw [mul_pow]
      exact cs.trans (by gcongr)
    have h := (abs_le.mp (abs_le_of_sq_le_sq h (by positivity))).2
    have : ∑ i, ‖(q i : ℂ) + c i‖ ^ 2 ≤ ∑ i, (q i ^ 2 + 2 * (|q i| * ‖c i‖) + ‖c i‖ ^ 2) := by
      refine Finset.sum_le_sum fun i _ => ?_
      have t := norm_add_le (q i : ℂ) (c i)
      rw [Complex.norm_real, Real.norm_eq_abs] at t
      calc ‖(q i : ℂ) + c i‖ ^ 2 ≤ (|q i| + ‖c i‖) ^ 2 := by gcongr
        _ = _ := by rw [← sq_abs (q i)]; ring
    rw [Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, hq] at this
    nlinarith
  have power : ‖s ^ (-(3 / 2 : ℝ) : ℂ)‖ ≤ (7 / 16 * d ^ 2) ^ (-(3 / 2) : ℝ) := by
    rw [← Complex.ofReal_neg, Complex.norm_cpow_real]
    exact Real.rpow_le_rpow_of_nonpos (by positivity) hs (by norm_num)
  have value : ((7 / 16 * d ^ 2) ^ (-(3 / 2) : ℝ)) ^ 2 = 1 / ((7 / 16) ^ 3 * d ^ 6) := by
    rw [← Real.rpow_natCast ((7 / 16 * d ^ 2) ^ (-(3 / 2) : ℝ)) 2, ← Real.rpow_mul (by positivity)]
    norm_num
    field_simp
    norm_num
  simp only [norm_mul, mul_pow]
  rw [← Finset.sum_mul]
  refine Real.sqrt_le_iff.mpr ⟨by positivity, ?_⟩
  calc _ ≤ (5 / 4 * d) ^ 2 * ((7 / 16 * d ^ 2) ^ (-(3 / 2) : ℝ)) ^ 2 := by gcongr
    _ = (5 / 4) ^ 2 / (7 / 16) ^ 3 / d ^ 4 := by rw [value]; field_simp
    _ ≤ 4.32 ^ 2 / d ^ 4 := by gcongr; norm_num
    _ = (4.32 / d ^ 2) ^ 2 := by field_simp

/-- Cauchy's bound. If `f` changes by at most `M` within `R` of 0, then its coefficient `k` is at
most `M / R ^ k`. So within `R / 4`, what comes after the first terms is tiny. -/
theorem a_rest_of_a_series_is_small {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
    [CompleteSpace E] (f : ℂ → E) (R M : ℝ) (hR : 0 < R)
    (hf : DifferentiableOn ℂ f (ball 0 R)) (hM : ∀ z ∈ ball (0 : ℂ) R, ‖f z - f 0‖ ≤ M) :
    (∀ k : ℕ, 0 < k → ‖((k.factorial : ℂ)⁻¹) • iteratedDeriv k f 0‖ ≤ M / R ^ k) ∧
    ∀ t : ℂ, ‖t‖ ≤ R / 4 → ∀ n : ℕ,
      ‖f t - ∑ k ∈ Finset.range (n + 1), t ^ k • ((k.factorial : ℂ)⁻¹) • iteratedDeriv k f 0‖
        ≤ M * (1 / 4) ^ (n + 1) * (4 / 3) := by
  have M0 : 0 ≤ M := (norm_nonneg _).trans (hM 0 (mem_ball_self hR))
  have cauchy : ∀ k : ℕ, 0 < k → ‖((k.factorial : ℂ)⁻¹) • iteratedDeriv k f 0‖ ≤ M / R ^ k := by
    intro k hk
    have fac : (0 : ℝ) < k.factorial := by exact_mod_cast k.factorial_pos
    have inner : ∀ r ∈ Ioo 0 R, ‖((k.factorial : ℂ)⁻¹) • iteratedDeriv k f 0‖ ≤ M / r ^ k := by
      intro r hr
      have sub : closedBall (0 : ℂ) r ⊆ ball 0 R := closedBall_subset_ball hr.2
      have d : DiffContOnCl ℂ (fun z => f z - f 0) (ball 0 r) := by
        refine DifferentiableOn.diffContOnCl ?_
        rw [closure_ball _ hr.1.ne']
        exact (hf.mono sub).sub_const _
      have b := Complex.norm_iteratedDeriv_le_of_forall_mem_sphere_norm_le k hr.1 d
        (C := M) fun z hz => hM z (sub (sphere_subset_closedBall hz))
      have e : iteratedDeriv k (fun z => f z - f 0) 0 = iteratedDeriv k f 0 := by
        obtain ⟨m, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hk.ne'
        rw [iteratedDeriv_succ', iteratedDeriv_succ']
        congr 1
        funext z
        simp
      rw [e] at b
      rw [norm_smul, norm_inv, Complex.norm_natCast, inv_mul_le_iff₀ fac]
      calc _ ≤ _ := b
        _ = _ := by ring
    have lim : Filter.Tendsto (fun r : ℝ => M / r ^ k) (nhdsWithin R (Iio R))
        (nhds (M / R ^ k)) := by
      refine Filter.Tendsto.mono_left ?_ nhdsWithin_le_nhds
      exact continuousAt_const.div (continuousAt_id.pow k) (pow_pos hR k).ne'
    refine ge_of_tendsto lim ?_
    filter_upwards [Ioo_mem_nhdsLT hR] with r hr using inner r hr
  refine ⟨cauchy, fun t ht n => ?_⟩
  have tb : t ∈ ball (0 : ℂ) R := by rw [mem_ball_zero_iff]; linarith
  have sum := Complex.hasSum_taylorSeries_on_ball (r := R.toNNReal)
    (by rwa [Real.coe_toNNReal _ hR.le]) (by rwa [Real.coe_toNNReal _ hR.le])
    (c := 0) (f := f) (z := t)
  simp only [sub_zero] at sum
  have tail := (hasSum_nat_add_iff' (n + 1)).mpr sum
  have geo : HasSum (fun k : ℕ => M * (1 / 4) ^ (n + 1) * (1 / 4) ^ k)
      (M * (1 / 4) ^ (n + 1) * (4 / 3)) := by
    have := (hasSum_geometric_of_lt_one (r := (1 / 4 : ℝ)) (by norm_num) (by norm_num)).mul_left
      (M * (1 / 4) ^ (n + 1))
    convert this using 2
    norm_num
  have bound : ∀ k : ℕ, ‖(((k + (n + 1)).factorial : ℂ)⁻¹) • t ^ (k + (n + 1)) •
      iteratedDeriv (k + (n + 1)) f 0‖ ≤ M * (1 / 4) ^ (n + 1) * (1 / 4) ^ k := by
    intro k
    rw [smul_comm, norm_smul, norm_pow]
    calc ‖t‖ ^ (k + (n + 1)) * _ ≤ (R / 4) ^ (k + (n + 1)) * (M / R ^ (k + (n + 1))) := by
          gcongr
          exact cauchy _ (by omega)
      _ = M * (1 / 4) ^ (k + (n + 1)) := by
          have : R ^ (k + (n + 1)) ≠ 0 := (pow_pos hR _).ne'
          rw [div_pow, one_div_pow]; field_simp
      _ = _ := by rw [pow_add]; ring
  have := tail.norm_le_of_bounded geo bound
  convert this using 3
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [smul_comm]

/-- The pull of a body at the end of the arrow `q`, for a strength and mass of 1. -/
noncomputable def pull {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F] (q : F) : F :=
  (‖q‖ ^ 3)⁻¹ • q

/-- The pull has a derivative away from 0, of size at most `2 / |q| ^ 3`. -/
theorem the_pull_has_a_derivative {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F]
    (q : F) (hq : q ≠ 0) : ∃ D : F →L[ℝ] F, HasFDerivAt pull D q ∧ ‖D‖ ≤ 2 / ‖q‖ ^ 3 := by
  have pos : 0 < ‖q‖ := norm_pos_iff.mpr hq
  have dn : HasFDerivAt (fun x : F => ‖x‖) ((‖q‖)⁻¹ • innerSL ℝ q) q := by
    have h := (hasStrictFDerivAt_norm_sq q).hasFDerivAt.sqrt (by positivity)
    simp only [Real.sqrt_sq (norm_nonneg _)] at h
    refine h.congr_fderiv ?_
    ext v
    simp
    field_simp
  have d3 := ((hasDerivAt_inv (by positivity)).comp_hasFDerivAt q (dn.pow 3)).smul
    (hasFDerivAt_id q)
  refine ⟨_, d3, ?_⟩
  refine ContinuousLinearMap.opNorm_le_bound _ (by positivity) fun v => ?_
  have cs := abs_real_inner_le_norm q v
  have val : ‖(‖q‖ ^ 3)⁻¹ • v - (3 * ⟪q, v⟫ / ‖q‖ ^ 5) • q‖ ≤ 2 / ‖q‖ ^ 3 * ‖v‖ := by
    refine abs_le_of_sq_le_sq' ?_ (by positivity) |>.2
    rw [norm_sub_sq_real, norm_smul, norm_smul, mul_pow, mul_pow, Real.norm_eq_abs,
      Real.norm_eq_abs, sq_abs, sq_abs, real_inner_smul_left, real_inner_smul_right,
      real_inner_comm q v]
    have : ⟪q, v⟫ ^ 2 ≤ ‖q‖ ^ 2 * ‖v‖ ^ 2 := by
      rw [← mul_pow, ← sq_abs]; gcongr
    have key : (2 / ‖q‖ ^ 3 * ‖v‖) ^ 2 - ((‖q‖ ^ 3)⁻¹ ^ 2 * ‖v‖ ^ 2 -
        2 * ((‖q‖ ^ 3)⁻¹ * (3 * ⟪q, v⟫ / ‖q‖ ^ 5 * ⟪q, v⟫)) +
        (3 * ⟪q, v⟫ / ‖q‖ ^ 5) ^ 2 * ‖q‖ ^ 2)
        = 3 * (‖q‖ ^ 2 * ‖v‖ ^ 2 - ⟪q, v⟫ ^ 2) / ‖q‖ ^ 8 := by
      field_simp
      ring
    have : 0 ≤ 3 * (‖q‖ ^ 2 * ‖v‖ ^ 2 - ⟪q, v⟫ ^ 2) / ‖q‖ ^ 8 := by
      have : 0 ≤ ‖q‖ ^ 2 * ‖v‖ ^ 2 - ⟪q, v⟫ ^ 2 := by linarith
      positivity
    linarith
  convert val using 2
  simp
  rw [sub_eq_add_neg]
  congr 1
  field_simp

/-- So the pull changes by at most `2 / r ^ 3` for each unit, on a straight way that
stays `r` from 0. -/
theorem the_pull_changes_by_at_most {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F]
    (a b : F) (r : ℝ) (hr : 0 < r) (far : ∀ q ∈ segment ℝ a b, r ≤ ‖q‖) :
    ‖pull b - pull a‖ ≤ 2 / r ^ 3 * ‖b - a‖ := by
  have nz : ∀ q ∈ segment ℝ a b, q ≠ 0 := fun q hq => norm_pos_iff.mp (hr.trans_le (far q hq))
  choose! D hD using fun q (hq : q ∈ segment ℝ a b) => the_pull_has_a_derivative q (nz q hq)
  refine (convex_segment a b).norm_image_sub_le_of_norm_hasFDerivWithin_le
    (f' := D) (fun q hq => (hD q hq).1.hasFDerivWithinAt) (fun q hq => ?_)
    (left_mem_segment ℝ a b) (right_mem_segment ℝ a b)
  refine (hD q hq).2.trans ?_
  have := far q hq
  gcongr

/-- `d i` is how far apart two motions are at body `i`, `g i j` how much the pull of `j` on `i`
differs. Weighted by the roots of the masses, the pulls differ by at most `s` times as much. -/
theorem the_weighted_pull_is_bounded {ι F : Type*} [Fintype ι] [DecidableEq ι]
    [NormedAddCommGroup F] [InnerProductSpace ℝ F]
    (p : ι → ℝ) (hp : ∀ i, 0 < p i) (d : ι → F) (g : ι → ι → F) (k : ι → ι → ℝ) (s : ℝ)
    (hk : ∀ i j, 0 ≤ k i j) (same : ∀ i j, k i j = k j i) (odd : ∀ i j, g i j = -g j i)
    (hg : ∀ i j, ‖g i j‖ ≤ k i j * ‖d j - d i‖)
    (hs : ∀ i, ∑ j ∈ Finset.univ.erase i, k i j * (p i + p j) ≤ s) :
    √(∑ i, p i * ‖∑ j ∈ Finset.univ.erase i, p j • g i j‖ ^ 2) ≤ s * √(∑ i, p i * ‖d i‖ ^ 2) := by
  have zero : ∀ i, g i i = 0 := fun i => by
    have := hg i i
    rw [sub_self, norm_zero, mul_zero] at this
    exact norm_le_zero_iff.mp this
  set f : ι → F := fun i => ∑ j ∈ Finset.univ.erase i, p j • g i j with hf
  have f' : ∀ i, f i = ∑ j, p j • g i j := fun i => by
    rw [hf, ← Finset.add_sum_erase Finset.univ _ (Finset.mem_univ i), zero, smul_zero, zero_add]
  rcases isEmpty_or_nonempty ι with h | ⟨⟨i₀⟩⟩
  · simp
  have hs0 : 0 ≤ s := (Finset.sum_nonneg fun j _ =>
    mul_nonneg (hk i₀ j) (add_pos (hp i₀) (hp j)).le).trans (hs i₀)
  -- Half the sum over ordered pairs of p_i p_j k |x_j - x_i|^2 is at most s times that of p |x|^2.
  have form : ∀ x : ι → F, ∑ i, ∑ j, p i * p j * k i j * ‖x j - x i‖ ^ 2
      ≤ 2 * (s * ∑ i, p i * ‖x i‖ ^ 2) := by
    intro x
    have one : ∀ i j, p i * p j * k i j * ‖x j - x i‖ ^ 2 ≤
        if i = j then 0 else k i j * (p i + p j) * (p i * ‖x i‖ ^ 2)
          + k i j * (p i + p j) * (p j * ‖x j‖ ^ 2) := by
      intro i j
      split_ifs with h
      · simp [h]
      have n : ‖x j - x i‖ ≤ ‖x j‖ + ‖x i‖ := norm_sub_le _ _
      have a := hp i
      have b := hp j
      have n2 : ‖x j - x i‖ ^ 2 ≤ (‖x j‖ + ‖x i‖) ^ 2 := by gcongr
      have m : p i * p j * ‖x j - x i‖ ^ 2 ≤ (p i + p j) * (p i * ‖x i‖ ^ 2 + p j * ‖x j‖ ^ 2) := by
        have := mul_le_mul_of_nonneg_left n2 (mul_pos a b).le
        nlinarith [sq_nonneg (p i * ‖x i‖ - p j * ‖x j‖)]
      have := mul_le_mul_of_nonneg_left m (hk i j)
      linarith
    refine (Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => one i j).trans ?_
    have split : ∑ i, ∑ j, (if i = j then 0 else k i j * (p i + p j) * (p i * ‖x i‖ ^ 2)
          + k i j * (p i + p j) * (p j * ‖x j‖ ^ 2))
        = ∑ i, ∑ j, (if i = j then 0 else k i j * (p i + p j) * (p i * ‖x i‖ ^ 2))
          + ∑ i, ∑ j, (if i = j then 0 else k i j * (p i + p j) * (p j * ‖x j‖ ^ 2)) := by
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun j _ => ?_
      split_ifs <;> simp
    have swap : ∑ i, ∑ j, (if i = j then 0 else k i j * (p i + p j) * (p j * ‖x j‖ ^ 2))
        = ∑ i, ∑ j, (if i = j then 0 else k i j * (p i + p j) * (p i * ‖x i‖ ^ 2)) := by
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      rw [same j i, add_comm (p j)]
      simp only [eq_comm]
    have half : ∑ i, ∑ j, (if i = j then 0 else k i j * (p i + p j) * (p i * ‖x i‖ ^ 2))
        ≤ s * ∑ i, p i * ‖x i‖ ^ 2 := by
      rw [Finset.mul_sum]
      refine Finset.sum_le_sum fun i _ => ?_
      have : ∑ j, (if i = j then 0 else k i j * (p i + p j) * (p i * ‖x i‖ ^ 2))
          = (∑ j ∈ Finset.univ.erase i, k i j * (p i + p j)) * (p i * ‖x i‖ ^ 2) := by
        rw [← Finset.add_sum_erase Finset.univ _ (Finset.mem_univ i), Finset.sum_mul]
        simp only [ite_true, zero_add]
        exact Finset.sum_congr rfl fun j hj => by rw [ite_eq_right (Finset.ne_of_mem_erase hj).symm]
      rw [this]
      exact mul_le_mul_of_nonneg_right (hs i) (by have := hp i; positivity)
    rw [split, swap]
    linarith
  -- Pair the weighted pull with itself.
  have twice : 2 * ∑ i, p i * ‖f i‖ ^ 2 = ∑ i, ∑ j, p i * p j * ⟪g i j, f i - f j⟫ := by
    have a : ∑ i, p i * ‖f i‖ ^ 2 = ∑ i, ∑ j, p i * p j * ⟪g i j, f i⟫ := by
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [← real_inner_self_eq_norm_sq]
      nth_rewrite 1 [f' i]
      rw [sum_inner, Finset.mul_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [real_inner_smul_left]; ring
    have b : ∑ i, p i * ‖f i‖ ^ 2 = -∑ i, ∑ j, p i * p j * ⟪g i j, f j⟫ := by
      rw [a, Finset.sum_comm, ← Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [← Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [odd j i, inner_neg_left]; ring
    rw [two_mul]
    nth_rewrite 1 [a]
    rw [b, ← sub_eq_add_neg, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [inner_sub_right]; ring
  set A := ∑ i, p i * ‖f i‖ ^ 2
  set B := ∑ i, p i * ‖d i‖ ^ 2
  have A0 : 0 ≤ A := Finset.sum_nonneg fun i _ => by have := hp i; positivity
  have B0 : 0 ≤ B := Finset.sum_nonneg fun i _ => by have := hp i; positivity
  have cross : (2 * A) ^ 2 ≤ (2 * (s * B)) * (2 * (s * A)) := by
    have le : 2 * A ≤ ∑ x : ι × ι, (√(p x.1 * p x.2 * k x.1 x.2) * ‖d x.2 - d x.1‖) *
        (√(p x.1 * p x.2 * k x.1 x.2) * ‖f x.2 - f x.1‖) := by
      rw [twice, Fintype.sum_prod_type]
      refine Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => ?_
      have a := hp i
      have b := hp j
      have h := hk i j
      have q : √(p i * p j * k i j) * √(p i * p j * k i j) = p i * p j * k i j :=
        Real.mul_self_sqrt (by positivity)
      calc p i * p j * ⟪g i j, f i - f j⟫ ≤ p i * p j * (‖g i j‖ * ‖f i - f j‖) := by
            gcongr; exact real_inner_le_norm _ _
        _ ≤ p i * p j * (k i j * ‖d j - d i‖ * ‖f i - f j‖) := by gcongr; exact hg i j
        _ = √(p i * p j * k i j) * √(p i * p j * k i j) * (‖d j - d i‖ * ‖f j - f i‖) := by
            rw [q, norm_sub_rev (f i)]; ring
        _ = _ := by ring
    have sq : ∀ x : ι → F, ∑ y : ι × ι, (√(p y.1 * p y.2 * k y.1 y.2) * ‖x y.2 - x y.1‖) ^ 2
        = ∑ i, ∑ j, p i * p j * k i j * ‖x j - x i‖ ^ 2 := by
      intro x
      rw [Fintype.sum_prod_type]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      rw [mul_pow, Real.sq_sqrt (mul_nonneg (mul_pos (hp i) (hp j)).le (hk i j))]
    have cs := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (ι × ι))
      (fun x => √(p x.1 * p x.2 * k x.1 x.2) * ‖d x.2 - d x.1‖)
      (fun x => √(p x.1 * p x.2 * k x.1 x.2) * ‖f x.2 - f x.1‖)
    rw [sq d, sq f] at cs
    calc (2 * A) ^ 2 ≤ _ := by gcongr
      _ ≤ _ := cs
      _ ≤ _ := mul_le_mul (form d) (form f) (Finset.sum_nonneg fun i _ => Finset.sum_nonneg
          fun j _ => by have := hp i; have := hp j; have := hk i j; positivity) (by positivity)
  have final : A ≤ s ^ 2 * B := by
    rcases A0.eq_or_lt with h | h
    · rw [← h]; positivity
    · have : A * A ≤ s ^ 2 * B * A := by nlinarith
      exact le_of_mul_le_mul_right this h
  calc √A ≤ √(s ^ 2 * B) := Real.sqrt_le_sqrt final
    _ = s * √B := by rw [Real.sqrt_mul (sq_nonneg s), Real.sqrt_sq hs0]

/-- If `w' = z` and `|z'| ≤ s |w|`, then both grow no faster than `cosh` and `sinh` do. -/
theorem drift_stays_below {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (w z f : ℝ → E) (s T : ℝ) (hs : 0 < s)
    (hw : ∀ t ∈ Set.Icc 0 T, HasDerivWithinAt w (z t) (Set.Icc 0 T) t)
    (hz : ∀ t ∈ Set.Icc 0 T, HasDerivWithinAt z (f t) (Set.Icc 0 T) t)
    (hf : ∀ t ∈ Set.Icc 0 T, ‖f t‖ ≤ s * ‖w t‖) :
    ∀ t ∈ Set.Icc 0 T,
      ‖w t‖ ≤ ‖w 0‖ * Real.cosh (√s * t) + ‖z 0‖ * (Real.sinh (√s * t) / √s) ∧
      ‖z t‖ ≤ ‖z 0‖ * Real.cosh (√s * t) + ‖w 0‖ * (√s * Real.sinh (√s * t)) := by
  intro t₀ ht₀
  have hT : (0 : ℝ) ≤ T := ht₀.1.trans ht₀.2
  set r := √s with hr
  have rpos : 0 < r := Real.sqrt_pos.mpr hs
  have rr : r * r = s := Real.mul_self_sqrt hs.le
  set U : ℝ → ℝ := fun t => ‖w 0‖ * Real.cosh (r * t) + ‖z 0‖ * (Real.sinh (r * t) / r)
  set V : ℝ → ℝ := fun t => ‖z 0‖ * Real.cosh (r * t) + ‖w 0‖ * (r * Real.sinh (r * t))
  have dU : ∀ t, HasDerivAt U (V t) t := by
    intro t
    have l : HasDerivAt (fun t => r * t) r t := by simpa using (hasDerivAt_id t).const_mul r
    have h := (l.cosh.const_mul ‖w 0‖).add ((l.sinh.div_const r).const_mul ‖z 0‖)
    refine h.congr_deriv ?_
    simp only [V]
    field_simp
    ring
  have dV : ∀ t, HasDerivAt V (s * U t) t := by
    intro t
    have l : HasDerivAt (fun t => r * t) r t := by simpa using (hasDerivAt_id t).const_mul r
    have h := (l.cosh.const_mul ‖z 0‖).add ((l.sinh.const_mul r).const_mul ‖w 0‖)
    refine h.congr_deriv ?_
    simp only [U, ← rr]
    field_simp
    ring
  have cw : ContinuousOn w (Set.Icc 0 T) := fun t ht => (hw t ht).continuousWithinAt
  have cz : ContinuousOn z (Set.Icc 0 T) := fun t ht => (hz t ht).continuousWithinAt
  -- The smallest c for which c e^(l t) covers what sticks out, with l^2 = 2 s.
  set l := √(2 * s)
  have lpos : 0 < l := Real.sqrt_pos.mpr (by positivity)
  have ll : l * l = 2 * s := Real.mul_self_sqrt (by positivity)
  have dE : ∀ k t : ℝ, HasDerivAt (fun t => k * Real.exp (l * t)) (k * l * Real.exp (l * t)) t := by
    intro k t
    have h : HasDerivAt (fun t => l * t) l t := by simpa using (hasDerivAt_id t).const_mul l
    refine (h.exp.const_mul k).congr_deriv (by ring)
  obtain ⟨m, hm, top⟩ := isCompact_Icc.exists_isMaxOn (Set.nonempty_Icc.mpr hT)
    (f := fun t => (‖w t‖ - U t) * Real.exp (-(l * t)))
    ((cw.norm.sub (fun t _ => (dU t).continuousAt.continuousWithinAt)).mul (by fun_prop))
  set c := max ((‖w m‖ - U m) * Real.exp (-(l * m))) 0
  have c0 : 0 ≤ c := le_max_right _ _
  have first : ∀ t ∈ Set.Icc 0 T, ‖w t‖ ≤ U t + c * Real.exp (l * t) := by
    intro t ht
    have h : (‖w t‖ - U t) * Real.exp (-(l * t)) ≤ c := (top ht).trans (le_max_left _ _)
    have h := mul_le_mul_of_nonneg_right h (Real.exp_pos (l * t)).le
    rw [mul_assoc, ← Real.exp_add, neg_add_cancel, Real.exp_zero] at h
    linarith
  have right : ∀ {g g' : ℝ → E}, (∀ t ∈ Set.Icc 0 T, HasDerivWithinAt g (g' t) (Set.Icc 0 T) t) →
      ∀ t ∈ Set.Ico 0 T, HasDerivWithinAt g (g' t) (Set.Ici t) t := by
    intro g g' h t ht
    exact (h t ⟨ht.1, ht.2.le⟩).mono_of_mem_nhdsWithin
      (Filter.mem_of_superset (Icc_mem_nhdsGE ht.2) (Set.Icc_subset_Icc_left ht.1))
  have second : ∀ t ∈ Set.Icc 0 T, ‖z t‖ ≤ V t + c * s / l * Real.exp (l * t) := by
    refine image_norm_le_of_norm_deriv_right_le_deriv_boundary cz (right hz) ?_
      (B' := fun t => s * U t + c * s / l * l * Real.exp (l * t)) ?_ ?_
    · simp only [V]
      simp
      positivity
    · exact fun t => (dV t).add (dE _ t)
    · intro t ht
      have h := first t ⟨ht.1, ht.2.le⟩
      calc ‖f t‖ ≤ s * ‖w t‖ := hf t ⟨ht.1, ht.2.le⟩
        _ ≤ s * (U t + c * Real.exp (l * t)) := by gcongr
        _ = _ := by field_simp
  have third : ∀ t ∈ Set.Icc 0 T, ‖w t‖ ≤ U t + c / 2 * Real.exp (l * t) := by
    refine image_norm_le_of_norm_deriv_right_le_deriv_boundary cw (right hw) ?_
      (B' := fun t => V t + c / 2 * l * Real.exp (l * t)) ?_ ?_
    · simp only [U]
      simp
      positivity
    · exact fun t => (dU t).add (dE _ t)
    · intro t ht
      refine (second t ⟨ht.1, ht.2.le⟩).trans (le_of_eq ?_)
      have : c * s / l = c / 2 * l := by field_simp; rw [pow_two, ll]; ring
      simp only [this]
  have none : c = 0 := by
    by_contra h
    have cpos : 0 < c := lt_of_le_of_ne c0 (Ne.symm h)
    have eq : c = (‖w m‖ - U m) * Real.exp (-(l * m)) := by
      rcases max_choice ((‖w m‖ - U m) * Real.exp (-(l * m))) 0 with h' | h'
      · exact h'
      · exact absurd h' h
    have b := third m hm
    have b : (‖w m‖ - U m) * Real.exp (-(l * m)) ≤ c / 2 := by
      have h := mul_le_mul_of_nonneg_right (sub_le_iff_le_add'.mpr b) (Real.exp_pos (-(l * m))).le
      rwa [mul_assoc, ← Real.exp_add, add_neg_cancel, Real.exp_zero, mul_one] at h
    linarith
  exact ⟨by simpa [none] using first t₀ ht₀, by simpa [none] using second t₀ ht₀⟩

/-- The bodies at `x`, with velocities `v`, move by Newton's law from time 0 to `T`. `p i` is the
strength of gravity times the mass of body `i`. -/
def Moves {ι F : Type*} [Fintype ι] [DecidableEq ι] [NormedAddCommGroup F] [InnerProductSpace ℝ F]
    (p : ι → ℝ) (x v : ι → ℝ → F) (T : ℝ) : Prop :=
  ∀ i, ∀ t ∈ Set.Icc 0 T, HasDerivWithinAt (x i) (v i t) (Set.Icc 0 T) t ∧
    HasDerivWithinAt (v i) (∑ j ∈ Finset.univ.erase i, p j • pull (x j t - x i t)) (Set.Icc 0 T) t

/-- The root of the sum of `p i` times the square of how long the difference at body `i` is. -/
noncomputable def weighted {ι F : Type*} [Fintype ι] [NormedAddCommGroup F]
    (p : ι → ℝ) (d : ι → F) : ℝ :=
  √(∑ i, p i * ‖d i‖ ^ 2)

/-- A bound on the weighted sum bounds each body. -/
theorem one_is_below_all {ι F : Type*} [Fintype ι] [NormedAddCommGroup F]
    (p : ι → ℝ) (hp : ∀ i, 0 < p i) (d : ι → F) (i : ι) : ‖d i‖ ≤ weighted p d * (1 / √(p i)) := by
  have pos := Real.sqrt_pos.mpr (hp i)
  rw [mul_one_div, le_div_iff₀ pos, weighted]
  refine Real.le_sqrt_of_sq_le ?_
  rw [mul_pow, Real.sq_sqrt (hp i).le, mul_comm]
  exact Finset.single_le_sum (f := fun i => p i * ‖d i‖ ^ 2)
    (fun i _ => by have := hp i; positivity) (Finset.mem_univ i)

/-- Two motions by the same law, where no arrow gets shorter than `r`, drift apart slowly. -/
theorem close_motions_drift_slowly {ι F : Type*} [Fintype ι] [DecidableEq ι]
    [NormedAddCommGroup F] [InnerProductSpace ℝ F]
    (p : ι → ℝ) (hp : ∀ i, 0 < p i) (x v y u : ι → ℝ → F) (T s : ℝ) (hs : 0 < s)
    (mx : Moves p x v T) (my : Moves p y u T) (r : ι → ι → ℝ)
    (hr : ∀ i j, i ≠ j → 0 < r i j) (same : ∀ i j, r i j = r j i)
    (far : ∀ i j, i ≠ j → ∀ t ∈ Set.Icc 0 T, ∀ q ∈ segment ℝ (y j t - y i t) (x j t - x i t),
      r i j ≤ ‖q‖)
    (hk : ∀ i, ∑ j ∈ Finset.univ.erase i, 2 * (p i + p j) / r i j ^ 3 ≤ s) :
    ∀ t ∈ Set.Icc 0 T,
      weighted p (fun i => x i t - y i t) ≤
        weighted p (fun i => x i 0 - y i 0) * Real.cosh (√s * t)
          + weighted p (fun i => v i 0 - u i 0) * (Real.sinh (√s * t) / √s) ∧
      weighted p (fun i => v i t - u i t) ≤
        weighted p (fun i => v i 0 - u i 0) * Real.cosh (√s * t)
          + weighted p (fun i => x i 0 - y i 0) * (√s * Real.sinh (√s * t)) := by
  set put : (ι → F) → PiLp 2 (fun _ : ι => F) := fun d => WithLp.toLp 2 (fun i => √(p i) • d i)
  have size : ∀ d, ‖put d‖ = weighted p d := by
    intro d
    rw [PiLp.norm_eq_of_L2, weighted]
    congr 1
    refine Finset.sum_congr rfl fun i _ => ?_
    simp only [put]
    rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, Real.sq_sqrt (hp i).le]
  have deriv : ∀ (a a' : ι → ℝ → F) (t : ℝ),
      (∀ i, HasDerivWithinAt (a i) (a' i t) (Set.Icc 0 T) t) →
      HasDerivWithinAt (fun t => put fun i => a i t) (put fun i => a' i t) (Set.Icc 0 T) t := by
    intro a a' t h
    have h1 : HasDerivWithinAt (fun t i => √(p i) • a i t) (fun i => √(p i) • a' i t)
        (Set.Icc 0 T) t := hasDerivWithinAt_pi.mpr fun i => (h i).const_smul _
    exact (PiLp.hasFDerivAt_toLp (𝕜 := ℝ) (E := fun _ : ι => F) 2 _).comp_hasDerivWithinAt t h1
  set f : ι → ℝ → F := fun i t => ∑ j ∈ Finset.univ.erase i, p j • pull (x j t - x i t)
    - ∑ j ∈ Finset.univ.erase i, p j • pull (y j t - y i t)
  have main := drift_stays_below (fun t => put fun i => x i t - y i t)
    (fun t => put fun i => v i t - u i t) (fun t => put fun i => f i t) s T hs
    (fun t ht => deriv (fun i t => x i t - y i t) (fun i t => v i t - u i t) t
      fun i => (mx i t ht).1.sub (my i t ht).1)
    (fun t ht => deriv (fun i t => v i t - u i t) f t fun i => (mx i t ht).2.sub (my i t ht).2)
    (fun t ht => by
      simp only [size]
      have e : ∀ i, f i t = ∑ j ∈ Finset.univ.erase i,
          p j • (pull (x j t - x i t) - pull (y j t - y i t)) := by
        intro i
        simp only [f, smul_sub, Finset.sum_sub_distrib]
      simp only [weighted, e]
      refine the_weighted_pull_is_bounded p hp (fun i => x i t - y i t)
        (fun i j => pull (x j t - x i t) - pull (y j t - y i t))
        (fun i j => if i = j then 0 else 2 / r i j ^ 3) s ?_ ?_ ?_ ?_ ?_
      · intro i j
        split_ifs with h
        · exact le_rfl
        · have := hr i j h; positivity
      · intro i j
        simp only [same i j, eq_comm]
      · intro i j
        have o : ∀ q : F, pull (-q) = -pull q := fun q => by simp [pull]
        rw [← neg_sub (x i t), ← neg_sub (y i t), o, o]
        abel
      · intro i j
        split_ifs with h
        · simp [h]
        · refine (the_pull_changes_by_at_most _ _ (r i j) (hr i j h) (far i j h t ht)).trans ?_
          refine le_of_eq ?_
          congr 2
          abel
      · intro i
        refine le_trans (le_of_eq (Finset.sum_congr rfl fun j hj => ?_)) (hk i)
        rw [ite_eq_right (Finset.ne_of_mem_erase hj).symm]
        ring)
  simpa only [size] using main

/-- The whole rule of `_grow`. `y` is the motion that is worked out, and `x` the true one. `d i j`
is the distance between two bodies of `y` at the start, or less. -/
theorem the_true_motion_stays_within {ι F : Type*} [Fintype ι] [DecidableEq ι]
    [NormedAddCommGroup F] [InnerProductSpace ℝ F]
    (p : ι → ℝ) (hp : ∀ i, 0 < p i) (x v y u : ι → ℝ → F) (T s off slip : ℝ) (hT : 0 ≤ T)
    (hs : 0 < s) (mx : Moves p x v T) (my : Moves p y u T) (d : ι → ι → ℝ)
    (hd : ∀ i j, i ≠ j → 0 < d i j) (same : ∀ i j, d i j = d j i)
    (start : ∀ i j, i ≠ j → d i j ≤ ‖y j 0 - y i 0‖)
    (moved : ∀ i j, i ≠ j → ∀ t ∈ Set.Icc 0 T,
      ‖(y j t - y i t) - (y j 0 - y i 0)‖ ≤ d i j / 16)
    (hk : ∀ i, ∑ j ∈ Finset.univ.erase i, 2 * (p i + p j) / (239 / 256 * d i j) ^ 3 ≤ s)
    (off0 : 0 < off) (hoff : weighted p (fun i => x i 0 - y i 0) ≤ off)
    (hslip : weighted p (fun i => v i 0 - u i 0) ≤ slip)
    (gap : ∀ i j, i ≠ j → (off * Real.cosh (√s * T) + slip * (Real.sinh (√s * T) / √s))
      * (1 / √(p i) + 1 / √(p j)) ≤ d i j / 256) :
    weighted p (fun i => x i T - y i T) ≤
        off * Real.cosh (√s * T) + slip * (Real.sinh (√s * T) / √s) ∧
      weighted p (fun i => v i T - u i T) ≤
        slip * Real.cosh (√s * T) + off * (√s * Real.sinh (√s * T)) ∧
      ∀ t ∈ Set.Icc 0 T, ∀ i j, i ≠ j → 239 / 256 * d i j ≤ ‖x j t - x i t‖ := by
  have rpos : 0 < √s := Real.sqrt_pos.mpr hs
  have slip0 : 0 ≤ slip := (Real.sqrt_nonneg _).trans hslip
  set U : ℝ → ℝ := fun t => off * Real.cosh (√s * t) + slip * (Real.sinh (√s * t) / √s)
  have grows : ∀ t, 0 ≤ t → t < T → U t < U T := by
    intro t h0 h
    have a : √s * t < √s * T := by gcongr
    have c : Real.cosh (√s * t) < Real.cosh (√s * T) :=
      Real.cosh_strictMonoOn (by simp; positivity) (by simp; positivity) a
    have d := Real.sinh_lt_sinh.mpr a
    have e := mul_lt_mul_of_pos_left c off0
    have f : slip * (Real.sinh (√s * t) / √s) ≤ slip * (Real.sinh (√s * T) / √s) := by gcongr
    simp only [U]
    linarith
  -- As long as the two motions were close, they are close.
  have step : ∀ t ∈ Set.Icc 0 T,
      (∀ t' ∈ Set.Icc 0 t, ∀ i j, i ≠ j →
        ‖(x j t' - x i t') - (y j t' - y i t')‖ ≤ d i j / 256) →
      weighted p (fun i => x i t - y i t) ≤ U t ∧ weighted p (fun i => v i t - u i t) ≤
        slip * Real.cosh (√s * t) + off * (√s * Real.sinh (√s * t)) := by
    intro t ht close
    have sub : Set.Icc 0 t ⊆ Set.Icc 0 T := Set.Icc_subset_Icc_right ht.2
    have short : ∀ {a b : ι → ℝ → F}, Moves p a b T → Moves p a b t := fun h i t' ht' =>
      ⟨(h i t' (sub ht')).1.mono sub, (h i t' (sub ht')).2.mono sub⟩
    have h := close_motions_drift_slowly p hp x v y u t s hs (short mx) (short my)
      (fun i j => 239 / 256 * d i j) (fun i j h => by have := hd i j h; positivity)
      (fun i j => by rw [same]) ?_ hk t ⟨ht.1, le_rfl⟩
    · have c := Real.cosh_pos (√s * t)
      have e : 0 ≤ Real.sinh (√s * t) := Real.sinh_nonneg_iff.mpr (mul_nonneg rpos.le ht.1)
      refine ⟨h.1.trans ?_, h.2.trans ?_⟩
      · simp only [U]; gcongr
      · gcongr
    · intro i j hij t' ht' q hq
      have a := start i j hij
      have b := moved i j hij t' (sub ht')
      have c := close t' ht' i j hij
      rw [segment_eq_image'] at hq
      obtain ⟨l, hl, rfl⟩ := hq
      have e : ‖l • ((x j t' - x i t') - (y j t' - y i t'))‖ ≤ d i j / 256 := by
        rw [norm_smul, Real.norm_of_nonneg hl.1]
        exact (mul_le_of_le_one_left (norm_nonneg _) hl.2).trans c
      have g := norm_sub_le (y j t' - y i t' + l • ((x j t' - x i t') - (y j t' - y i t')))
        (((y j t' - y i t') - (y j 0 - y i 0)) + l • ((x j t' - x i t') - (y j t' - y i t')))
      have g' := norm_add_le ((y j t' - y i t') - (y j 0 - y i 0))
        (l • ((x j t' - x i t') - (y j t' - y i t')))
      rw [add_sub_add_right_eq_sub, sub_sub_cancel] at g
      dsimp only
      linarith
  have near : ∀ t, weighted p (fun i => x i t - y i t) ≤ U T → ∀ i j, i ≠ j →
      ‖(x j t - x i t) - (y j t - y i t)‖ ≤ d i j / 256 := by
    intro t h i j hij
    have a := one_is_below_all p hp (fun i => x i t - y i t) i
    have b := one_is_below_all p hp (fun i => x i t - y i t) j
    have e : (x j t - x i t) - (y j t - y i t) = (x j t - y j t) - (x i t - y i t) := by abel
    rw [e]
    refine (norm_sub_le _ _).trans (le_trans ?_ (gap i j hij))
    calc _ ≤ weighted p (fun i => x i t - y i t) * (1 / √(p j))
          + weighted p (fun i => x i t - y i t) * (1 / √(p i)) := add_le_add b a
      _ = weighted p (fun i => x i t - y i t) * (1 / √(p i) + 1 / √(p j)) := by ring
      _ ≤ _ := by gcongr
  have cw : ContinuousOn (fun t => weighted p (fun i => x i t - y i t)) (Set.Icc 0 T) := by
    have each : ∀ i, ContinuousOn (fun t => x i t - y i t) (Set.Icc 0 T) := fun i t ht =>
      (mx i t ht).1.continuousWithinAt.sub (my i t ht).1.continuousWithinAt
    unfold weighted
    fun_prop
  have closed : IsClosed ({t | weighted p (fun i => x i t - y i t) ≤ U T} ∩ Set.Icc 0 T) := by
    rw [Set.inter_comm]
    exact cw.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Iic
  have all : ∀ t ∈ Set.Icc 0 T, ∀ t' ∈ Set.Icc 0 t,
      weighted p (fun i => x i t' - y i t') ≤ U T := by
    set S : Set ℝ := {t | ∀ t' ∈ Set.Icc 0 t, weighted p (fun i => x i t' - y i t') ≤ U T}
    have at0 : weighted p (fun i => x i 0 - y i 0) ≤ U T := by
      rcases hT.eq_or_lt with h | h
      · rw [← h]; simpa [U] using hoff
      · refine le_trans ?_ (grows 0 le_rfl h).le
        simpa [U] using hoff
    have cs : IsClosed (S ∩ Set.Icc 0 T) := by
      refine isClosed_of_closure_subset fun t ht => ?_
      have tT : t ∈ Set.Icc 0 T :=
        isClosed_Icc.closure_subset (closure_mono Set.inter_subset_right ht)
      refine ⟨fun t' ht' => ?_, tT⟩
      rcases ht'.2.eq_or_lt with h | h
      · have : t ∈ closure ({t | weighted p (fun i => x i t - y i t) ≤ U T} ∩ Set.Icc 0 T) :=
          by
          refine closure_mono ?_ ht
          rintro a ⟨ha, hb⟩
          exact ⟨ha a ⟨hb.1, le_rfl⟩, hb⟩
        rw [closed.closure_eq] at this
        rw [h]; exact this.1
      · obtain ⟨a, ha, hb⟩ := mem_closure_iff.mp ht (Set.Ioi t') isOpen_Ioi h
        exact hb.1 t' ⟨ht'.1, (le_of_lt ha)⟩
    refine cs.Icc_subset_of_forall_exists_gt ?_ ?_
    · intro t' ht'
      rw [le_antisymm ht'.2 ht'.1]; exact at0
    · intro t ht b hb
      have tT : t ∈ Set.Icc 0 T := ⟨ht.2.1, ht.2.2.le⟩
      have now := (step t tT fun t' ht' => near t' (ht.1 t' ht')).1
      have lt : weighted p (fun i => x i t - y i t) < U T := now.trans_lt (grows t tT.1 ht.2.2)
      have ev : ∀ᶠ a in nhdsWithin t (Set.Icc 0 T), weighted p (fun i => x i a - y i a) < U T :=
        (cw t tT).eventually (gt_mem_nhds lt)
      obtain ⟨e, he, hball⟩ := Metric.mem_nhdsWithin_iff.mp ev
      have mt : t < min (min b T) (t + e) :=
        lt_min (lt_min hb ht.2.2) (by linarith)
      obtain ⟨c, hc1, hc2⟩ := exists_between mt
      have hc3 := lt_min_iff.mp hc2
      have hc4 := lt_min_iff.mp hc3.1
      refine ⟨c, fun t' ht' => ?_, hc1, hc4.1.le⟩
      rcases le_total t' t with h | h
      · exact ht.1 t' ⟨ht'.1, h⟩
      · refine (hball ⟨?_, ht'.1, ht'.2.trans hc4.2.le⟩).le
        rw [Metric.mem_ball, Real.dist_eq, abs_of_nonneg (by linarith)]
        have := ht'.2
        linarith
  have end_ := step T ⟨hT, le_rfl⟩ fun t' ht' => near t' (all T ⟨hT, le_rfl⟩ t' ht')
  refine ⟨end_.1, end_.2, fun t ht i j hij => ?_⟩
  have a := start i j hij
  have b := moved i j hij t ht
  have c := near t (all T ⟨hT, le_rfl⟩ t ht) i j hij
  have e := norm_sub_le (x j t - x i t)
    (((x j t - x i t) - (y j t - y i t)) + ((y j t - y i t) - (y j 0 - y i 0)))
  have f := norm_add_le ((x j t - x i t) - (y j t - y i t)) ((y j t - y i t) - (y j 0 - y i 0))
  rw [sub_add_sub_cancel, sub_sub_cancel] at e
  rw [sub_add_sub_cancel] at f
  linarith

/-- Divide whole numbers, rounding up, as `_up` does. -/
def round_up (top bottom : ℤ) : ℤ := -(-top / bottom)

/-- `//` in Python, which is `/` here, loses less than 1. -/
theorem rounding_down_loses_less_than_one (a b : ℤ) (hb : 0 < b) :
    ((a / b : ℤ) : ℝ) ≤ a / b ∧ (a : ℝ) / b < (a / b : ℤ) + 1 := by
  have pos : (0 : ℝ) < b := by exact_mod_cast hb
  constructor
  · rw [le_div_iff₀ pos]
    exact_mod_cast Int.ediv_mul_le a hb.ne'
  · rw [div_lt_iff₀ pos]
    exact_mod_cast Int.lt_ediv_add_one_mul_self a hb

/-- `_up` never gives less than the exact share, and less than 1 more. -/
theorem rounding_up_is_enough (a b : ℤ) (hb : 0 < b) :
    (a : ℝ) / b ≤ round_up a b ∧ (round_up a b : ℝ) < a / b + 1 := by
  have h := rounding_down_loses_less_than_one (-a) b hb
  have e : ((round_up a b : ℤ) : ℝ) = -((-a / b : ℤ) : ℝ) := by simp [round_up]
  rw [e]
  push_cast at h ⊢
  rw [neg_div] at h
  constructor <;> linarith [h.1, h.2]

/-- A number times `top / bottom`, rounded down. -/
theorem a_share_is_counted (x e top bottom : ℤ) (X : ℝ) (ht : 0 ≤ top) (hb : 0 < bottom)
    (h : |X - x| ≤ e) :
    |X * top / bottom - (x * top / bottom : ℤ)| ≤ round_up (e * top) bottom + 1 := by
  have pos : (0 : ℝ) < bottom := by exact_mod_cast hb
  have top0 : (0 : ℝ) ≤ top := by exact_mod_cast ht
  have a := rounding_down_loses_less_than_one (x * top) bottom hb
  have b := (rounding_up_is_enough (e * top) bottom hb).1
  push_cast at a b
  have c : |X * top / bottom - x * top / bottom| ≤ e * top / bottom := by
    rw [← sub_div, ← sub_mul, abs_div, abs_mul, abs_of_nonneg top0, abs_of_pos pos]
    gcongr
  rw [abs_le] at c ⊢
  constructor <;> linarith [a.1, a.2, c.1, c.2]

/-- The size of a number in `_Factor`: a whole number of 2^drop, rounded up. -/
def size (drop : ℕ) (x : ℤ) : ℤ := |x| / 2 ^ drop + 1

/-- What `_Factor.add` keeps of a number is more than its size, without the last `drop` digits. -/
theorem a_size_is_enough (drop : ℕ) (x : ℤ) :
    (|x| : ℝ) ≤ size drop x * 2 ^ drop ∧ (1 : ℝ) ≤ size drop x := by
  have h := (rounding_down_loses_less_than_one |x| (2 ^ drop) (by positivity)).2
  have p : (0 : ℝ) < 2 ^ drop := by positivity
  have e : ((size drop x : ℤ) : ℝ) = ((|x| / 2 ^ drop : ℤ) : ℝ) + 1 := by simp [size]
  push_cast at h
  rw [div_lt_iff₀ p] at h
  refine ⟨by rw [e]; exact h.le, ?_⟩
  rw [e]
  have : (0 : ℤ) ≤ |x| / 2 ^ drop := by positivity
  have : (0 : ℝ) ≤ ((|x| / 2 ^ drop : ℤ) : ℝ) := by exact_mod_cast this
  linarith

/-- One product. Both errors are below 2^drop, which `_Factor.add` checks. -/
theorem one_product_is_counted (x s y t : ℤ) (X Y : ℝ) (d c : ℕ) (hs : s < 2 ^ d)
    (hx : |X - x| ≤ s) (hy : |Y - y| ≤ t) :
    |X * Y - x * y| ≤ 2 * (size d x * t * 2 ^ d + s * size c y * 2 ^ c) := by
  have s0 : (0 : ℝ) ≤ s := (abs_nonneg _).trans hx
  have t0 : (0 : ℝ) ≤ t := (abs_nonneg _).trans hy
  have hs' : (s : ℝ) ≤ 2 ^ d := by exact_mod_cast hs.le
  have a := a_size_is_enough d x
  have b := a_size_is_enough c y
  have e : X * Y - x * y = x * (Y - y) + (X - x) * y + (X - x) * (Y - y) := by ring
  have h1 : |(x : ℝ) * (Y - y)| ≤ size d x * 2 ^ d * t := by
    rw [abs_mul]; exact mul_le_mul a.1 hy (abs_nonneg _) (by linarith [abs_nonneg (x : ℝ), a.1])
  have h2 : |(X - x) * (y : ℝ)| ≤ s * (size c y * 2 ^ c) := by
    rw [abs_mul]; exact mul_le_mul hx b.1 (abs_nonneg _) s0
  have h3 : |(X - x) * (Y - y)| ≤ size d x * 2 ^ d * t := by
    rw [abs_mul]
    have : (s : ℝ) ≤ size d x * 2 ^ d :=
      hs'.trans (le_mul_of_one_le_left (by positivity) a.2)
    exact mul_le_mul (hx.trans this) hy (abs_nonneg _) (s0.trans this)
  have h4 : 0 ≤ s * (size c y * 2 ^ c : ℝ) := (abs_nonneg _).trans h2
  rw [e]
  calc _ ≤ |(x : ℝ) * (Y - y)| + |(X - x) * (y : ℝ)| + |(X - x) * (Y - y)| := abs_add_three _ _ _
    _ ≤ _ := by linarith

/-- Coefficient `k` of a product, as `_dot` works it out. -/
def dot (x y : ℕ → ℤ) (k : ℕ) : ℤ := ∑ i ∈ Finset.range (k + 1), x i * y (k - i)

/-- The second thing that `_dot` gives: half of a bound on the error. -/
def dot_error (d c : ℕ) (x s y t : ℕ → ℤ) (k : ℕ) : ℤ :=
  (∑ i ∈ Finset.range (k + 1), size d (x i) * t (k - i)) * 2 ^ d
    + (∑ i ∈ Finset.range (k + 1), s i * size c (y (k - i))) * 2 ^ c

/-- `_dot`: the true sum of products is within twice `dot_error` of the one of whole numbers. -/
theorem a_dot_is_counted (x s y t : ℕ → ℤ) (X Y : ℕ → ℝ) (d c k : ℕ)
    (hs : ∀ i ≤ k, s i < 2 ^ d)
    (hx : ∀ i ≤ k, |X i - x i| ≤ s i) (hy : ∀ i ≤ k, |Y i - y i| ≤ t i) :
    |∑ i ∈ Finset.range (k + 1), X i * Y (k - i) - dot x y k| ≤ 2 * dot_error d c x s y t k := by
  have e : ∑ i ∈ Finset.range (k + 1), X i * Y (k - i) - dot x y k
      = ∑ i ∈ Finset.range (k + 1), (X i * Y (k - i) - x i * y (k - i)) := by
    rw [Finset.sum_sub_distrib]; push_cast [dot]; rfl
  have f : (2 * dot_error d c x s y t k : ℝ) = ∑ i ∈ Finset.range (k + 1),
      2 * (size d (x i) * t (k - i) * 2 ^ d + s i * size c (y (k - i)) * 2 ^ c : ℝ) := by
    rw [← Finset.mul_sum, Finset.sum_add_distrib, ← Finset.sum_mul, ← Finset.sum_mul]
    push_cast [dot_error]; rfl
  rw [e, f]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i hi => ?_)
  have hi : i ≤ k := Nat.lt_succ_iff.mp (Finset.mem_range.mp hi)
  exact one_product_is_counted _ _ _ _ _ _ d c (hs i hi) (hx i hi) (hy _ (Nat.sub_le _ _))

/-- A sum of products is taken down by 2^bits, and its error is rounded up by 2. -/
theorem taking_it_down_is_counted (m e : ℤ) (M : ℝ) (bits : ℕ) (h : |M - m| ≤ 2 * e) :
    |M / 2 ^ bits - (m / 2 ^ bits : ℤ)| ≤ (2 * e / 2 ^ bits : ℤ) + 2 := by
  have p : (0 : ℝ) < 2 ^ bits := by positivity
  have a := rounding_down_loses_less_than_one m (2 ^ bits) (by positivity)
  have b := (rounding_down_loses_less_than_one (2 * e) (2 ^ bits) (by positivity)).2
  push_cast at a b
  have c : |M / 2 ^ bits - m / 2 ^ bits| ≤ 2 * e / 2 ^ bits := by
    rw [← sub_div, abs_div, abs_of_pos p]; gcongr
  rw [abs_le] at c ⊢
  constructor <;> linarith [a.1, a.2, c.1, c.2]

/-- `_root`, from some x: take the mean of x and n / x until it stops falling. -/
def root_from (n x : ℕ) : ℕ :=
  if (x + n / x) / 2 < x then root_from n ((x + n / x) / 2) else x
termination_by x

/-- Newton's method, from above the root, ends at the root rounded down. -/
theorem root_from_rounds_down (n x : ℕ) (hn : 0 < n) (hx : 0 < x) (h : Nat.sqrt n ≤ x) :
    root_from n x = Nat.sqrt n := by
  induction x using Nat.strong_induction_on with
  | _ x ih =>
    have mean : Nat.sqrt n ≤ (x + n / x) / 2 := by
      have rr : Nat.sqrt n * Nat.sqrt n ≤ n := Nat.sqrt_le n
      generalize Nat.sqrt n = r at h rr ⊢
      rw [Nat.le_div_iff_mul_le (by norm_num)]
      by_contra hc
      have lt : n < (2 * r - x) * x := by
        refine (Nat.div_lt_iff_lt_mul hx).mp ?_
        generalize n / x = q at hc
        omega
      have hr : x ≤ 2 * r := by
        generalize n / x = q at hc
        omega
      obtain ⟨a, ha⟩ := Nat.exists_eq_add_of_le h
      have e : 2 * r - x + a = r := by omega
      nlinarith [Nat.zero_le (a * a)]
    rw [root_from]
    split_ifs with hlt
    · exact ih _ hlt ((Nat.sqrt_pos.mpr hn).trans_le mean) mean
    · refine le_antisymm ?_ h
      rw [Nat.le_sqrt]
      have : x ≤ n / x := by omega
      exact (Nat.le_div_iff_mul_le hx).mp this

/-- `_root` as a whole. `n.size` is the number of binary digits of n. -/
def root (n : ℕ) : ℕ := if n < 2 then n else root_from n (2 ^ ((n.size + 1) / 2))

/-- `_root` is the root rounded down, for every whole number. -/
theorem a_root_is_rounded_down (n : ℕ) : root n = Nat.sqrt n := by
  unfold root
  split_ifs with h
  · interval_cases n <;> simp
  · refine root_from_rounds_down n _ (by omega) (by positivity) ?_
    have a : n < 2 ^ n.size := Nat.lt_size_self n
    have b : n < 2 ^ ((n.size + 1) / 2) * 2 ^ ((n.size + 1) / 2) := by
      rw [← pow_add]
      exact a.trans_le (Nat.pow_le_pow_right (by norm_num) (by omega))
    exact (Nat.sqrt_lt.mpr b).le

/-- So it is too small by less than 1. -/
theorem a_root_is_within_one (n : ℕ) : (root n : ℝ) ≤ √n ∧ √n < root n + 1 := by
  rw [a_root_is_rounded_down]
  exact ⟨Real.nat_sqrt_le_real_sqrt, Real.real_sqrt_lt_nat_sqrt_succ⟩

/-- What `_first` gives, from the square of the length and its error. -/
def first_most (bits : ℕ) (low : ℤ) : ℤ :=
  round_up (2 ^ (3 * bits)) (low * root (low * 2 ^ bits).toNat)

/-- `_first`: the least that 1 / length^3 can be, rounded down. -/
def first_least (bits : ℕ) (high : ℤ) : ℤ :=
  2 ^ (3 * bits) / (high * (root (high * 2 ^ bits).toNat + 1))

/-- `S` is the true square of the length, and `1 / (S √S)` is 1 / length^3. -/
theorem the_first_is_counted (bits : ℕ) (square error : ℤ) (S : ℝ) (low : 0 < square - error)
    (h : |2 ^ bits * S - square| ≤ error) :
    let most := first_most bits (square - error)
    let least := first_least bits (square + error)
    |2 ^ bits * (1 / (S * √S)) - ((most + least) / 2 : ℤ)| ≤ ((most - least) / 2 + 1 : ℤ) := by
  intro most least
  have B : (0 : ℝ) < 2 ^ bits := by positivity
  have hh := abs_le.mp h
  have hlow : (0 : ℝ) < square - error := by exact_mod_cast low
  have Spos : 0 < S := by
    have : 0 < 2 ^ bits * S := by linarith [hh.1]
    exact pos_of_mul_pos_right this B.le 
  have epos : (0 : ℝ) ≤ error := (abs_nonneg _).trans h
  -- The same value with the scale inside.
  have value : ∀ y : ℝ, 0 < y →
      2 ^ bits * (1 / (y / 2 ^ bits * √(y / 2 ^ bits)))
        = 2 ^ (3 * bits) / (y * √(y * 2 ^ bits)) := by
    intro y hy
    have a : √(y * 2 ^ bits) = √(y / 2 ^ bits) * 2 ^ bits := by
      rw [show y * 2 ^ bits = y / 2 ^ bits * (2 ^ bits) ^ 2 by field_simp,
        Real.sqrt_mul (by positivity), Real.sqrt_sq B.le]
    have b : 0 < √(y / 2 ^ bits) := Real.sqrt_pos.mpr (by positivity)
    rw [a, pow_mul']
    field_simp
  have toR : ∀ z : ℤ, 0 < z → (((z * 2 ^ bits).toNat : ℕ) : ℝ) = z * 2 ^ bits := by
    intro z hz
    have : (((z * 2 ^ bits).toNat : ℕ) : ℤ) = z * 2 ^ bits := Int.toNat_of_nonneg (by positivity)
    exact_mod_cast congrArg (fun z : ℤ => (z : ℝ)) this
  have mono : ∀ x y : ℝ, 0 < x → x ≤ y → 1 / (y * √y) ≤ 1 / (x * √x) := by
    intro x y hx hxy
    have := Real.sqrt_pos.mpr hx
    have : 0 ≤ y := hx.le.trans hxy
    gcongr
  have highZ : 0 < square + error := by
    have : (0 : ℤ) ≤ error := by exact_mod_cast epos
    omega
  have hhigh : (0 : ℝ) < square + error := by exact_mod_cast highZ
  have above : 2 ^ bits * (1 / (S * √S)) ≤ most := by
    have m := mono ((square - error) / 2 ^ bits) S (by positivity)
      (by rw [div_le_iff₀ B]; linarith [hh.1])
    have m := mul_le_mul_of_nonneg_left m B.le
    refine m.trans ?_
    rw [value _ hlow]
    have r := a_root_is_within_one ((square - error) * 2 ^ bits).toNat
    rw [toR _ low] at r
    have rpos : 0 < root ((square - error) * 2 ^ bits).toNat := by
      rw [a_root_is_rounded_down, Nat.sqrt_pos]
      have : 0 < (square - error) * 2 ^ bits := by positivity
      omega
    have rposR : (0 : ℝ) < root ((square - error) * 2 ^ bits).toNat := by exact_mod_cast rpos
    have u := (rounding_up_is_enough (2 ^ (3 * bits))
      ((square - error) * root ((square - error) * 2 ^ bits).toNat)
      (mul_pos low (by exact_mod_cast rpos))).1
    push_cast at u r
    refine le_trans ?_ u
    gcongr
    exact r.1
  have below : (least : ℝ) ≤ 2 ^ bits * (1 / (S * √S)) := by
    have m := mono S ((square + error) / 2 ^ bits) Spos
      (by rw [le_div_iff₀ B]; linarith [hh.2])
    have m := mul_le_mul_of_nonneg_left m B.le
    refine le_trans ?_ m
    rw [value _ hhigh]
    have r := a_root_is_within_one ((square + error) * 2 ^ bits).toNat
    rw [toR _ highZ] at r
    have u := (rounding_down_loses_less_than_one (2 ^ (3 * bits))
      ((square + error) * (root ((square + error) * 2 ^ bits).toNat + 1))
      (mul_pos highZ (by positivity))).1
    push_cast at u r
    refine u.trans ?_
    have : 0 < √((square + error : ℝ) * 2 ^ bits) := Real.sqrt_pos.mpr (by positivity)
    gcongr
    exact r.2.le
  have a : 2 * ((most + least) / 2) ≤ most + least := by omega
  have b : most + least ≤ 2 * ((most + least) / 2) + 1 := by omega
  have c : most - least ≤ 2 * ((most - least) / 2) + 1 := by omega
  have a : (2 : ℝ) * ((most + least) / 2 : ℤ) ≤ most + least := by exact_mod_cast a
  have b : (most : ℝ) + least ≤ 2 * ((most + least) / 2 : ℤ) + 1 := by exact_mod_cast b
  have c : (most : ℝ) - least ≤ 2 * ((most - least) / 2 : ℤ) + 1 := by exact_mod_cast c
  rw [abs_le]
  push_cast
  constructor <;> linarith

/-- Newton's series for a power: if w = s^(-3/2), so w^2 s^3 = 1, then 2 s w' = -3 s' w. -/
theorem the_rule_of_the_cube (S W : PowerSeries ℝ) (h : W ^ 2 * S ^ 3 = 1) (k : ℕ) (hk : 0 < k) :
    2 * k * S.coeff 0 * W.coeff k
      = ∑ j ∈ Finset.range k, (-3 * ((k : ℝ) - j) - 2 * j) * S.coeff (k - j) * W.coeff j := by
  have d : PowerSeries.derivative (W ^ 2 * S ^ 3) = PowerSeries.derivative 1 := congrArg _ h
  have W0 : W ≠ 0 := by rintro rfl; simp at h
  have S0 : S ≠ 0 := by rintro rfl; simp at h
  set W' := PowerSeries.derivative W with hW'
  set S' := PowerSeries.derivative S with hS'
  have eq : 2 * (W' * S) + 3 * (W * S') = 0 := by
    have z : (W * S ^ 2) * (2 * (W' * S) + 3 * (W * S')) = 0 := by
      rw [PowerSeries.derivative_one, Derivation.leibniz, PowerSeries.derivative_pow,
        PowerSeries.derivative_pow, ← hW', ← hS'] at d
      simp only [smul_eq_mul] at d
      push_cast at d
      linear_combination d
    exact (mul_eq_zero.mp z).resolve_left (mul_ne_zero W0 (pow_ne_zero 2 S0))
  obtain ⟨m, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hk.ne'
  have c := congrArg (PowerSeries.coeff m) eq
  have two : (2 : PowerSeries ℝ) = PowerSeries.C 2 := rfl
  have three : (3 : PowerSeries ℝ) = PowerSeries.C 3 := rfl
  rw [two, three, map_add, PowerSeries.coeff_C_mul, PowerSeries.coeff_C_mul,
    PowerSeries.coeff_mul, PowerSeries.coeff_mul,
    Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk,
    Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk, map_zero] at c
  simp only [hW', hS', PowerSeries.coeff_derivative] at c
  set g : ℕ → ℝ := fun j => j * W.coeff j * S.coeff (m + 1 - j) with hg
  have shift : ∑ i ∈ Finset.range (m + 1), W.coeff (i + 1) * ((i : ℝ) + 1) * S.coeff (m - i)
      = ∑ j ∈ Finset.range (m + 1), g j + g (m + 1) := by
    rw [← Finset.sum_range_succ, Finset.sum_range_succ' g (m + 1)]
    have zero : g 0 = 0 := by simp [hg]
    rw [zero, add_zero]
    refine Finset.sum_congr rfl fun i _ => ?_
    simp only [hg, Nat.add_sub_add_right]
    push_cast
    ring
  have other : ∑ i ∈ Finset.range (m + 1),
      W.coeff i * (S.coeff (m - i + 1) * (((m - i : ℕ) : ℝ) + 1))
      = ∑ j ∈ Finset.range (m + 1), ((m : ℝ) + 1 - j) * S.coeff (m + 1 - j) * W.coeff j := by
    refine Finset.sum_congr rfl fun i hi => ?_
    have hi : i ≤ m := Nat.lt_succ_iff.mp (Finset.mem_range.mp hi)
    rw [Nat.cast_sub hi, show m + 1 - i = m - i + 1 by omega]
    ring
  rw [Nat.succ_eq_add_one, shift, other] at c
  have last : g (m + 1) = (m + 1) * W.coeff (m + 1) * S.coeff 0 := by simp [hg]
  rw [last] at c
  have sum : ∑ j ∈ Finset.range (m + 1),
      (-3 * (((m + 1 : ℕ) : ℝ) - j) - 2 * j) * S.coeff (m + 1 - j) * W.coeff j
      = -3 * ∑ j ∈ Finset.range (m + 1), ((m : ℝ) + 1 - j) * S.coeff (m + 1 - j) * W.coeff j
        - 2 * ∑ j ∈ Finset.range (m + 1), g j := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun j _ => ?_
    simp only [hg]
    push_cast
    ring
  rw [Nat.succ_eq_add_one, sum]
  push_cast
  linarith

/-- The sum that `_later` takes, and half of a bound on its error, before the factor 3 k. -/
def later_middle (s w : ℕ → ℤ) (k : ℕ) : ℤ :=
  ∑ j ∈ Finset.range k, (-3 * ((k : ℤ) - j) - 2 * j) * w j * s (k - j)

/-- `_later`: the sum of errors, without the factors in front. -/
def later_error (d c : ℕ) (s e w g : ℕ → ℤ) (k : ℕ) : ℤ :=
  (∑ j ∈ Finset.range k, size d (s (k - j)) * g j) * 2 ^ d
    + (∑ j ∈ Finset.range k, e (k - j) * size c (w j)) * 2 ^ c

/-- `S` and `W` are the true values of `s` and `w`, in the same units, and `e` and `g` the errors.
`rule` is `the_rule_of_the_cube`. -/
theorem the_later_are_counted (s e w g : ℕ → ℤ) (S W : ℕ → ℝ) (d c k : ℕ) (hk : 0 < k)
    (he : ∀ j ≤ k, e j < 2 ^ d) (first : 0 < s 0 - e 0)
    (hS : ∀ j ≤ k, |S j - s j| ≤ e j) (hW : ∀ j < k, |W j - w j| ≤ g j)
    (rule : 2 * k * S 0 * W k
      = ∑ j ∈ Finset.range k, (-3 * ((k : ℝ) - j) - 2 * j) * S (k - j) * W j) :
    let result := later_middle s w k / (2 * k * s 0)
    |W k - result| ≤ round_up (6 * k * later_error d c s e w g k) (2 * k * (s 0 - e 0))
      + round_up ((|result| + 1) * e 0) (s 0 - e 0) + 2 := by
  intro result
  have k0 : (0 : ℝ) < k := by exact_mod_cast hk
  have s0 := abs_le.mp (hS 0 (Nat.zero_le _))
  have e0 : (0 : ℝ) ≤ e 0 := (abs_nonneg _).trans (hS 0 (Nat.zero_le _))
  have f0 : (0 : ℝ) < s 0 - e 0 := by exact_mod_cast first
  have S0 : s 0 - e 0 ≤ S 0 := by linarith [s0.1]
  have Spos : 0 < S 0 := f0.trans_le S0
  have spos : (0 : ℝ) < s 0 := by linarith
  have sposZ : 0 < s 0 := by exact_mod_cast spos
  set m := later_middle s w k
  -- The sum is off by at most 6 k `error`.
  have top : |2 * k * S 0 * W k - m| ≤ 6 * k * later_error d c s e w g k := by
    have a : 2 * k * S 0 * W k - m = ∑ j ∈ Finset.range k,
        (-3 * ((k : ℝ) - j) - 2 * j) * (S (k - j) * W j - s (k - j) * w j) := by
      rw [rule]
      push_cast [m, later_middle]
      rw [← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun j _ => by ring
    have b : (6 * k * later_error d c s e w g k : ℝ) = ∑ j ∈ Finset.range k,
        (3 * k * (2 * (size d (s (k - j)) * g j * 2 ^ d + e (k - j) * size c (w j) * 2 ^ c))
          : ℝ) := by
      rw [← Finset.mul_sum, ← Finset.mul_sum, Finset.sum_add_distrib, ← Finset.sum_mul,
        ← Finset.sum_mul]
      push_cast [later_error]
      ring
    rw [a, b]
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j hj => ?_)
    have hj : j < k := Finset.mem_range.mp hj
    have hj' : (j : ℝ) < k := by exact_mod_cast hj
    have j0 : (0 : ℝ) ≤ j := Nat.cast_nonneg j
    rw [abs_mul]
    refine mul_le_mul ?_ (one_product_is_counted _ _ _ _ _ _ d c (he _ (Nat.sub_le _ _))
      (hS _ (Nat.sub_le _ _)) (hW j hj)) (abs_nonneg _) (by positivity)
    rw [abs_le]
    constructor <;> linarith
  have r := rounding_down_loses_less_than_one m (2 * k * s 0) (by positivity)
  set R : ℝ := m / (2 * k * s 0) with hR
  have r : (result : ℝ) ≤ R ∧ R < result + 1 := by
    push_cast at r; exact r
  have split : W k - R = (2 * k * S 0 * W k - m) / (2 * k * S 0) + R * ((s 0 - S 0) / S 0) := by
    rw [hR]; field_simp; ring
  have one : |(2 * k * S 0 * W k - m) / (2 * k * S 0)| ≤
      round_up (6 * k * later_error d c s e w g k) (2 * k * (s 0 - e 0)) := by
    have u := (rounding_up_is_enough (6 * k * later_error d c s e w g k)
      (2 * k * (s 0 - e 0)) (by positivity)).1
    push_cast at u
    refine le_trans ?_ u
    rw [abs_div, abs_of_pos (by positivity : 0 < 2 * k * S 0)]
    have := (abs_nonneg _).trans top
    gcongr
  have two : |R * ((s 0 - S 0) / S 0)| ≤ round_up ((|result| + 1) * e 0) (s 0 - e 0) := by
    have u := (rounding_up_is_enough ((|result| + 1) * e 0) (s 0 - e 0) first).1
    push_cast at u
    refine le_trans ?_ u
    have a : |R| ≤ |(result : ℝ)| + 1 := by
      have : |R - result| ≤ 1 := abs_le.mpr ⟨by linarith [r.1], by linarith [r.2]⟩
      have := abs_sub_abs_le_abs_sub R result
      linarith
    have b : |(s 0 - S 0) / S 0| ≤ e 0 / (s 0 - e 0) := by
      rw [abs_div, abs_of_pos Spos, abs_sub_comm]
      have := hS 0 (Nat.zero_le _)
      gcongr
    rw [abs_mul, mul_div_assoc]
    gcongr
  have t : W k - result = (W k - R) + (R - result) := by ring
  rw [t, split]
  rw [abs_le] at one two ⊢
  constructor <;> linarith [one.1, one.2, two.1, two.2, r.1, r.2]

/-- The power series of three bodies that move by Newton's law, as formal series.

`Q i a n` and `V i a n` are coefficient `n` of the place and the velocity of body `i` in direction
`a`, times `h ^ n`, where `h` is the length of the step. `p i` is the strength of gravity times a
mass. `S i j` and `W i j` are the series of length^2 and 1 / length^3 of the arrow from `i` to `j`,
for `i < j`. -/
structure Newton (m : ℕ) (p : Fin 3 → ℝ) (h : ℝ) where
  Q : Fin 3 → Fin m → ℕ → ℝ
  V : Fin 3 → Fin m → ℕ → ℝ
  S : Fin 3 → Fin 3 → PowerSeries ℝ
  W : Fin 3 → Fin 3 → PowerSeries ℝ
  square : ∀ i j, i < j → ∀ n, (S i j).coeff n = ∑ a, ∑ l ∈ Finset.range (n + 1),
    (Q j a l - Q i a l) * (Q j a (n - l) - Q i a (n - l))
  cube : ∀ i j, i < j → W i j ^ 2 * S i j ^ 3 = 1 ∧ 0 < (W i j).coeff 0
  place : ∀ i a n, Q i a (n + 1) = V i a n * h / (n + 1)
  speed : ∀ i a n, V i a (n + 1) = (∑ j ∈ Finset.univ.erase i, p j *
    ∑ l ∈ Finset.range (n + 1),
      (Q j a l - Q i a l) * (W (min i j) (max i j)).coeff (n - l)) * h / (n + 1)

/-- What `_series` and `_Pull` work out, line by line, for coefficients up to `order`.

The step is `step / 2 ^ shift`, and `p i` is `top i / bottom i`. Names that start with `e` are
errors, and those that start with `d` are values of `drop`. -/
structure Worked (m bits shift order : ℕ) (step : ℤ) (top bottom : Fin 3 → ℤ) where
  q : Fin 3 → Fin m → ℕ → ℤ
  eq : Fin 3 → Fin m → ℕ → ℤ
  v : Fin 3 → Fin m → ℕ → ℤ
  ev : Fin 3 → Fin m → ℕ → ℤ
  square : Fin 3 → Fin 3 → ℕ → ℤ
  es : Fin 3 → Fin 3 → ℕ → ℤ
  cube : Fin 3 → Fin 3 → ℕ → ℤ
  ec : Fin 3 → Fin 3 → ℕ → ℤ
  pull : Fin 3 → Fin 3 → Fin m → ℕ → ℤ
  ep : Fin 3 → Fin 3 → Fin m → ℕ → ℤ
  da : Fin 3 → Fin 3 → ℕ
  ds : Fin 3 → Fin 3 → ℕ
  dc : Fin 3 → Fin 3 → ℕ
  -- The checks in `_Factor.add` and `_first`, which stop the run if they fail.
  fits_a : ∀ i j, i < j → ∀ a, ∀ n < order, eq i a n + eq j a n < 2 ^ da i j
  fits_s : ∀ i j, i < j → ∀ n < order, es i j n < 2 ^ ds i j
  fits_c : ∀ i j, i < j → ∀ n < order, ec i j n < 2 ^ dc i j
  apart : ∀ i j, i < j → 0 < square i j 0 - es i j 0
  -- `_Pull.next`
  square_is : ∀ i j, i < j → ∀ n < order, square i j n =
    (∑ a, dot (fun l => q j a l - q i a l) (fun l => q j a l - q i a l) n) / 2 ^ bits
  es_is : ∀ i j, i < j → ∀ n < order, es i j n =
    2 * (∑ a, dot_error (da i j) (da i j)
      (fun l => q j a l - q i a l) (fun l => eq i a l + eq j a l)
      (fun l => q j a l - q i a l) (fun l => eq i a l + eq j a l) n) / 2 ^ bits + 2
  pull_is : ∀ i j, i < j → ∀ a, ∀ n < order, pull i j a n =
    dot (fun l => q j a l - q i a l) (cube i j) n / 2 ^ bits
  ep_is : ∀ i j, i < j → ∀ a, ∀ n < order, ep i j a n =
    2 * dot_error (da i j) (dc i j) (fun l => q j a l - q i a l) (fun l => eq i a l + eq j a l)
      (cube i j) (ec i j) n / 2 ^ bits + 2
  -- `_first`
  cube_first : ∀ i j, i < j → cube i j 0 =
    (first_most bits (square i j 0 - es i j 0) + first_least bits (square i j 0 + es i j 0)) / 2
  ec_first : ∀ i j, i < j → ec i j 0 =
    (first_most bits (square i j 0 - es i j 0) - first_least bits (square i j 0 + es i j 0)) / 2 + 1
  -- `_later`
  cube_later : ∀ i j, i < j → ∀ n < order, 0 < n → cube i j n =
    later_middle (square i j) (cube i j) n / (2 * n * square i j 0)
  ec_later : ∀ i j, i < j → ∀ n < order, 0 < n → ec i j n =
    round_up (6 * n * later_error (ds i j) (dc i j) (square i j) (es i j) (cube i j) (ec i j) n)
        (2 * n * (square i j 0 - es i j 0))
      + round_up ((|cube i j n| + 1) * es i j 0) (square i j 0 - es i j 0) + 2
  -- `_series`
  q_next : ∀ i a, ∀ n < order, q i a (n + 1) = v i a n * step / ((n + 1) * 2 ^ shift)
  eq_next : ∀ i a, ∀ n < order, eq i a (n + 1) =
    round_up (ev i a n * step) ((n + 1) * 2 ^ shift) + 1
  v_next : ∀ i a, ∀ n < order, v i a (n + 1) =
    (∑ j ∈ Finset.univ.erase i,
      (if i < j then pull (min i j) (max i j) a n else -pull (min i j) (max i j) a n)
        * top j / bottom j) * step / ((n + 1) * 2 ^ shift)
  ev_next : ∀ i a, ∀ n < order, ev i a (n + 1) =
    round_up ((∑ j ∈ Finset.univ.erase i,
      (round_up (ep (min i j) (max i j) a n * top j) (bottom j) + 1)) * step)
      ((n + 1) * 2 ^ shift) + 1

/-- One pair: if the arrow is within its errors up to `n`, so is the pull. -/
theorem one_pull_is_counted {m bits shift order : ℕ} {step : ℤ} {top bottom : Fin 3 → ℤ}
    {p : Fin 3 → ℝ} {h : ℝ} (N : Newton m p h) (C : Worked m bits shift order step top bottom)
    (i j : Fin 3) (hij : i < j) (n : ℕ) (hn : n < order)
    (known : ∀ a, ∀ l ≤ n, |2 ^ bits * N.Q i a l - C.q i a l| ≤ C.eq i a l ∧
      |2 ^ bits * N.Q j a l - C.q j a l| ≤ C.eq j a l) (a : Fin m) :
    |2 ^ bits * (∑ l ∈ Finset.range (n + 1),
      (N.Q j a l - N.Q i a l) * (N.W i j).coeff (n - l)) - C.pull i j a n| ≤ C.ep i j a n := by
  have B : (0 : ℝ) < 2 ^ bits := by positivity
  have arrow : ∀ a, ∀ l ≤ n, |2 ^ bits * (N.Q j a l - N.Q i a l) - (C.q j a l - C.q i a l : ℤ)|
      ≤ (C.eq i a l + C.eq j a l : ℤ) := by
    intro a l hl
    have k := known a l hl
    have e : 2 ^ bits * (N.Q j a l - N.Q i a l) - (C.q j a l - C.q i a l : ℤ)
        = (2 ^ bits * N.Q j a l - C.q j a l) - (2 ^ bits * N.Q i a l - C.q i a l) := by
      push_cast; ring
    rw [e]
    push_cast
    exact (abs_sub _ _).trans (by linarith [k.1, k.2])
  have squares : ∀ l ≤ n, |2 ^ bits * (N.S i j).coeff l - C.square i j l| ≤ C.es i j l := by
    intro l hl
    have hl' := hl.trans_lt hn
    have each : ∀ a, _ := fun a => a_dot_is_counted (fun l => C.q j a l - C.q i a l)
      (fun l => C.eq i a l + C.eq j a l) (fun l => C.q j a l - C.q i a l)
      (fun l => C.eq i a l + C.eq j a l) (fun l => 2 ^ bits * (N.Q j a l - N.Q i a l))
      (fun l => 2 ^ bits * (N.Q j a l - N.Q i a l)) (C.da i j) (C.da i j) l
      (fun r hr => C.fits_a i j hij a r (hr.trans_lt hl'))
      (fun r hr => arrow a r (hr.trans hl)) (fun r hr => arrow a r (hr.trans hl))
    have all := (Finset.abs_sum_le_sum_abs _ Finset.univ).trans
      (Finset.sum_le_sum fun a _ => each a)
    rw [Finset.sum_sub_distrib, ← Finset.mul_sum] at all
    have t := taking_it_down_is_counted _ _ _ bits (by exact_mod_cast all)
    rw [C.square_is i j hij l hl', C.es_is i j hij l hl', N.square i j hij l]
    convert t using 3
    · rw [eq_div_iff B.ne', Finset.mul_sum, Finset.sum_mul]
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [Finset.mul_sum, Finset.sum_mul]
      exact Finset.sum_congr rfl fun r _ => by push_cast; ring
    · push_cast; rfl
  have n0 : 0 < order := (Nat.zero_le n).trans_lt hn
  have cubes : ∀ l ≤ n, |2 ^ bits * (N.W i j).coeff l - C.cube i j l| ≤ C.ec i j l := by
    intro l
    induction l using Nat.strong_induction_on with
    | _ l ih =>
      intro hl
      have hl' := hl.trans_lt hn
      have rule := N.cube i j hij
      rcases Nat.eq_zero_or_pos l with rfl | pos
      · have s0 := squares 0 (Nat.zero_le _)
        have f := the_first_is_counted bits _ _ _ (C.apart i j hij) s0
        have Spos : 0 < (N.S i j).coeff 0 := by
          have a : (0 : ℝ) < C.square i j 0 - C.es i j 0 := by exact_mod_cast C.apart i j hij
          have b := (abs_le.mp s0).1
          have : 0 < 2 ^ bits * (N.S i j).coeff 0 := by linarith
          exact pos_of_mul_pos_right this B.le
        have one : (N.W i j).coeff 0 ^ 2 * (N.S i j).coeff 0 ^ 3 = 1 := by
          have := congrArg (PowerSeries.coeff 0) rule.1
          simpa using this
        have value : (N.W i j).coeff 0
            = 1 / ((N.S i j).coeff 0 * √((N.S i j).coeff 0)) := by
          have r := Real.sqrt_pos.mpr Spos
          have rr := Real.sq_sqrt Spos.le
          refine (sq_eq_sq₀ rule.2.le (by positivity)).mp ?_
          rw [div_pow, mul_pow, rr, eq_div_iff (by positivity)]
          linarith
        rw [C.cube_first i j hij, C.ec_first i j hij, value]
        exact f
      · have c := the_later_are_counted (C.square i j) (C.es i j) (C.cube i j) (C.ec i j)
          (fun l => 2 ^ bits * (N.S i j).coeff l) (fun l => 2 ^ bits * (N.W i j).coeff l)
          (C.ds i j) (C.dc i j) l pos
          (fun r hr => C.fits_s i j hij r (hr.trans_lt hl')) (C.apart i j hij)
          (fun r hr => squares r (hr.trans hl)) (fun r hr => ih r hr (hr.le.trans hl)) (by
            have r := congrArg (fun x : ℝ => 2 ^ bits * 2 ^ bits * x)
              (the_rule_of_the_cube _ _ rule.1 l pos)
            beta_reduce at r ⊢
            rw [Finset.mul_sum] at r
            calc _ = 2 ^ bits * 2 ^ bits * (2 * l * (N.S i j).coeff 0 * (N.W i j).coeff l) := by
                  ring
              _ = _ := r
              _ = _ := Finset.sum_congr rfl fun r _ => by ring)
        rw [← C.cube_later i j hij l hl' pos] at c
        rw [C.ec_later i j hij l hl' pos]
        exact_mod_cast c
  have d := a_dot_is_counted (fun l => C.q j a l - C.q i a l) (fun l => C.eq i a l + C.eq j a l)
    (C.cube i j) (C.ec i j) (fun l => 2 ^ bits * (N.Q j a l - N.Q i a l))
    (fun l => 2 ^ bits * (N.W i j).coeff l) (C.da i j) (C.dc i j) n
    (fun r hr => C.fits_a i j hij a r (hr.trans_lt hn)) (arrow a) cubes
  have t := taking_it_down_is_counted _ _ _ bits d
  rw [C.pull_is i j hij a n hn, C.ep_is i j hij a n hn]
  have e : (∑ l ∈ Finset.range (n + 1),
      2 ^ bits * (N.Q j a l - N.Q i a l) * (2 ^ bits * (N.W i j).coeff (n - l))) / 2 ^ bits
      = 2 ^ bits * ∑ l ∈ Finset.range (n + 1),
        (N.Q j a l - N.Q i a l) * (N.W i j).coeff (n - l) := by
    rw [div_eq_iff B.ne', Finset.mul_sum, Finset.sum_mul]
    exact Finset.sum_congr rfl fun r _ => by ring
  rw [e] at t
  exact_mod_cast t

/-- Every coefficient that `_series` gives is within its error, in units of 2^-bits. -/
theorem every_coefficient_is_counted {m bits shift order : ℕ} {step : ℤ} {top bottom : Fin 3 → ℤ}
    (hstep : 0 ≤ step) (htop : ∀ i, 0 ≤ top i) (hbottom : ∀ i, 0 < bottom i)
    (N : Newton m (fun i => top i / bottom i) (step / 2 ^ shift))
    (C : Worked m bits shift order step top bottom)
    (start : ∀ i a, |2 ^ bits * N.Q i a 0 - C.q i a 0| ≤ C.eq i a 0 ∧
      |2 ^ bits * N.V i a 0 - C.v i a 0| ≤ C.ev i a 0) :
    ∀ n ≤ order, ∀ i a, |2 ^ bits * N.Q i a n - C.q i a n| ≤ C.eq i a n ∧
      |2 ^ bits * N.V i a n - C.v i a n| ≤ C.ev i a n := by
  intro n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    intro hn i a
    rcases n with _ | n
    · exact start i a
    have hn' : n < order := hn
    have before := ih n (Nat.lt_succ_self n) hn'.le i a
    have pos : (0 : ℤ) < ((n : ℤ) + 1) * 2 ^ shift := by positivity
    constructor
    · rw [C.q_next i a n hn', C.eq_next i a n hn', N.place i a n]
      have s := a_share_is_counted _ _ step _ _ hstep pos before.2
      convert s using 3
      · push_cast; field_simp
      · push_cast; rfl
    · have pulls : ∀ j ∈ Finset.univ.erase i,
          |2 ^ bits * (∑ l ∈ Finset.range (n + 1), (N.Q j a l - N.Q i a l) *
            (N.W (min i j) (max i j)).coeff (n - l)) -
            ((if i < j then C.pull (min i j) (max i j) a n else -C.pull (min i j) (max i j) a n
              : ℤ) : ℝ)| ≤ C.ep (min i j) (max i j) a n := by
        intro j hj
        have ne := Finset.ne_of_mem_erase hj
        have known : ∀ i j : Fin 3, ∀ a, ∀ l ≤ n, |2 ^ bits * N.Q i a l - C.q i a l| ≤ C.eq i a l ∧
            |2 ^ bits * N.Q j a l - C.q j a l| ≤ C.eq j a l := fun i j a l hl =>
          ⟨(ih l (Nat.lt_succ_of_le hl) (hl.trans hn'.le) i a).1,
            (ih l (Nat.lt_succ_of_le hl) (hl.trans hn'.le) j a).1⟩
        rcases lt_or_gt_of_ne ne with lt | lt
        · rw [min_eq_right lt.le, max_eq_left lt.le, ite_eq_right (not_lt.mpr lt.le)]
          have o := one_pull_is_counted N C j i lt n hn' (known j i) a
          rw [← abs_neg]
          convert o using 2
          push_cast
          rw [neg_sub, ← sub_eq_zero]
          have : ∑ l ∈ Finset.range (n + 1), (N.Q j a l - N.Q i a l) * (N.W j i).coeff (n - l)
              = -∑ l ∈ Finset.range (n + 1), (N.Q i a l - N.Q j a l) * (N.W j i).coeff (n - l) := by
            rw [← Finset.sum_neg_distrib]
            exact Finset.sum_congr rfl fun r _ => by ring
          rw [this]; ring
        · rw [min_eq_left (le_of_lt lt), max_eq_right (le_of_lt lt), ite_eq_left lt]
          exact one_pull_is_counted N C i j lt n hn' (known i j) a
      have shares := fun j hj => a_share_is_counted _ _ (top j) (bottom j) _ (htop j) (hbottom j)
        (pulls j hj)
      have total := (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum shares)
      rw [Finset.sum_sub_distrib] at total
      have s := a_share_is_counted _ _ step _ _ hstep pos (by exact_mod_cast total)
      rw [C.v_next i a n hn', C.ev_next i a n hn', N.speed i a n]
      convert s using 3
      · have e : ∑ j ∈ Finset.univ.erase i, 2 ^ bits * (∑ l ∈ Finset.range (n + 1),
            (N.Q j a l - N.Q i a l) * (N.W (min i j) (max i j)).coeff (n - l))
              * top j / bottom j
            = 2 ^ bits * ∑ j ∈ Finset.univ.erase i, (top j / bottom j : ℝ) *
              ∑ l ∈ Finset.range (n + 1),
                (N.Q j a l - N.Q i a l) * (N.W (min i j) (max i j)).coeff (n - l) := by
          rw [Finset.mul_sum]
          exact Finset.sum_congr rfl fun j _ => by ring
        push_cast
        rw [e]
        field_simp
      · push_cast; rfl

/-- The length of an arrow is at most the sum of bounds on its parts. -/
theorem a_length_is_at_most_a_sum {m : ℕ} (x b : Fin m → ℝ) (h : ∀ a, |x a| ≤ b a) :
    √(∑ a, x a ^ 2) ≤ ∑ a, b a := by
  have b0 : ∀ a, 0 ≤ b a := fun a => (abs_nonneg _).trans (h a)
  refine Real.sqrt_le_iff.mpr ⟨Finset.sum_nonneg fun a _ => b0 a, ?_⟩
  calc ∑ a, x a ^ 2 ≤ ∑ a, b a ^ 2 := Finset.sum_le_sum fun a _ => by
        rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (h a) 2
    _ ≤ (∑ a, b a) ^ 2 := Finset.sum_sq_le_sq_sum_of_nonneg fun a _ => b0 a

/-- `_Run.step`: the sum of the coefficients, with what is cut off. `x a` is the true place or speed
at the end of the step. It is the sum of its first terms `X a n` and a rest `R a`. The rest is at
most `4 / 3 / 4 ^ (order + 1)` of `change / 2 ^ fine`, which `what_is_cut_off_is_small` shows. -/
theorem the_end_of_a_step_is_counted {m : ℕ} (fine down order : ℕ) (change : ℤ)
    (x R : Fin m → ℝ) (X : Fin m → ℕ → ℝ) (n e : Fin m → ℕ → ℤ)
    (known : ∀ a, ∀ k ≤ order, |2 ^ (fine + down) * X a k - n a k| ≤ e a k)
    (whole : ∀ a, x a = ∑ k ∈ Finset.range (order + 1), X a k + R a)
    (rest : √(∑ a, R a ^ 2) ≤ change / 2 ^ fine * (1 / 4) ^ (order + 1) * (4 / 3))
    (change0 : 0 ≤ change) :
    √(∑ a, (2 ^ (fine + down) * x a - (∑ k ∈ Finset.range (order + 1), n a k : ℤ)) ^ 2) ≤
      (2 * (change + 1) * 2 ^ down / 2 ^ (2 * order + 2) + 1
        + ∑ a, (∑ k ∈ Finset.range (order + 1), e a k + 1) : ℤ) := by
  set B : ℝ := 2 ^ (fine + down)
  have B0 : 0 < B := by positivity
  have c0 : (0 : ℝ) ≤ change := by exact_mod_cast change0
  set D : Fin m → ℝ := fun a =>
    B * ∑ k ∈ Finset.range (order + 1), X a k - (∑ k ∈ Finset.range (order + 1), n a k : ℤ)
  have D' : ∀ a, |D a| ≤ ∑ k ∈ Finset.range (order + 1), (e a k : ℝ) := by
    intro a
    have : D a = ∑ k ∈ Finset.range (order + 1), (B * X a k - n a k) := by
      simp only [D]
      rw [Finset.mul_sum, Finset.sum_sub_distrib]; push_cast; rfl
    rw [this]
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun k hk => ?_)
    exact known a k (Nat.lt_succ_iff.mp (Finset.mem_range.mp hk))
  have split : ∀ a, B * x a - (∑ k ∈ Finset.range (order + 1), n a k : ℤ) = B * R a + D a := by
    intro a; simp only [D]; rw [whole a]; ring
  simp only [split]
  -- The triangle inequality for lengths.
  have tri : √(∑ a, (B * R a + D a) ^ 2) ≤ √(∑ a, (B * R a) ^ 2) + √(∑ a, D a ^ 2) := by
    have t := norm_add_le (WithLp.toLp 2 (fun a => B * R a) : EuclideanSpace ℝ (Fin m))
      (WithLp.toLp 2 D)
    simpa only [EuclideanSpace.norm_eq, PiLp.add_apply, Real.norm_eq_abs, sq_abs] using t
  have r : √(∑ a, (B * R a) ^ 2) = B * √(∑ a, R a ^ 2) := by
    simp only [mul_pow]
    rw [← Finset.mul_sum, Real.sqrt_mul (by positivity), Real.sqrt_sq B0.le]
  have cut : B * √(∑ a, R a ^ 2) ≤
      ((2 * (change + 1) * 2 ^ down / 2 ^ (2 * order + 2) : ℤ) : ℝ) + 1 := by
    have u := (rounding_down_loses_less_than_one (2 * (change + 1) * 2 ^ down)
      (2 ^ (2 * order + 2)) (by positivity)).2
    push_cast at u
    refine le_trans ?_ u.le
    refine (mul_le_mul_of_nonneg_left rest B0.le).trans ?_
    have four : ((1 : ℝ) / 4) ^ (order + 1) = 1 / 2 ^ (2 * order + 2) := by
      rw [one_div_pow, show 2 * order + 2 = 2 * (order + 1) by ring, pow_mul]; norm_num
    have e : B * (change / 2 ^ fine * (1 / 4) ^ (order + 1) * (4 / 3))
        = 4 / 3 * change * 2 ^ down / 2 ^ (2 * order + 2) := by
      rw [four]; simp only [B, pow_add]; field_simp
    rw [e]
    gcongr <;> linarith
  have d := a_length_is_at_most_a_sum D _ D'
  have one : ∑ a, ∑ k ∈ Finset.range (order + 1), (e a k : ℝ) ≤
      ∑ a, (∑ k ∈ Finset.range (order + 1), (e a k : ℝ) + 1) :=
    Finset.sum_le_sum fun a _ => by linarith
  push_cast at cut ⊢
  linarith

/-- The weights in `_Run`: the root of `top / bottom`, rounded up, in units of 2^-fine. -/
def weight (fine : ℕ) (top bottom : ℤ) : ℤ :=
  root (round_up (top * 2 ^ (2 * fine)) bottom).toNat + 1

/-- One over that root, rounded up too. -/
def lightness (fine : ℕ) (top bottom : ℤ) : ℤ :=
  round_up (2 ^ (2 * fine)) (root (top * 2 ^ (2 * fine) / bottom).toNat)

/-- The weight is at least the root of `G m`. -/
theorem a_weight_is_enough (fine : ℕ) (top bottom : ℤ) (ht : 0 ≤ top) (hb : 0 < bottom) :
    √((top : ℝ) / bottom) * 2 ^ fine ≤ weight fine top bottom := by
  have u := (rounding_up_is_enough (top * 2 ^ (2 * fine)) bottom hb).1
  have t0 : (0 : ℝ) ≤ top := by exact_mod_cast ht
  have b0 : (0 : ℝ) < bottom := by exact_mod_cast hb
  set y := round_up (top * 2 ^ (2 * fine)) bottom
  have y0 : (0 : ℝ) ≤ y := le_trans (by push_cast; positivity) u
  have y0' : 0 ≤ y := by exact_mod_cast y0
  have r := (a_root_is_within_one y.toNat).2
  have c : ((y.toNat : ℕ) : ℝ) = y := by exact_mod_cast Int.toNat_of_nonneg y0'
  rw [c] at r
  have e : √((top : ℝ) / bottom) * 2 ^ fine = √(top * 2 ^ (2 * fine) / bottom) := by
    rw [show (top : ℝ) * 2 ^ (2 * fine) / bottom = top / bottom * (2 ^ fine) ^ 2 by
      rw [← pow_mul, mul_comm fine]; ring, Real.sqrt_mul (by positivity),
      Real.sqrt_sq (by positivity)]
  rw [e]
  push_cast [weight]
  push_cast at u
  exact (Real.sqrt_le_sqrt u).trans r.le

/-- And this is at least 1 over the root of `G m`. -/
theorem a_lightness_is_enough (fine : ℕ) (top bottom : ℤ) (hb : 0 < bottom)
    (heavy : 0 < top * 2 ^ (2 * fine) / bottom) :
    1 / √((top : ℝ) / bottom) * 2 ^ fine ≤ lightness fine top bottom := by
  have d := (rounding_down_loses_less_than_one (top * 2 ^ (2 * fine)) bottom hb).1
  have b0 : (0 : ℝ) < bottom := by exact_mod_cast hb
  set y := top * 2 ^ (2 * fine) / bottom
  have y0 : (0 : ℝ) < y := by exact_mod_cast heavy
  have r := (a_root_is_within_one y.toNat).1
  have c : ((y.toNat : ℕ) : ℝ) = y := by exact_mod_cast Int.toNat_of_nonneg heavy.le
  rw [c] at r
  have rpos : 0 < root y.toNat := by rw [a_root_is_rounded_down, Nat.sqrt_pos]; omega
  have rposR : (0 : ℝ) < root y.toNat := by exact_mod_cast rpos
  have u := (rounding_up_is_enough (2 ^ (2 * fine)) (root y.toNat) (by exact_mod_cast rpos)).1
  push_cast at d u
  have e : √((top : ℝ) / bottom) * 2 ^ fine = √(top * 2 ^ (2 * fine) / bottom) := by
    have s : (top : ℝ) * 2 ^ (2 * fine) / bottom = top / bottom * (2 ^ fine) ^ 2 := by
      rw [← pow_mul, mul_comm fine]; ring
    rw [s, Real.sqrt_mul' _ (by positivity), Real.sqrt_sq (by positivity)]
  have big : (root y.toNat : ℝ) ≤ √((top : ℝ) / bottom) * 2 ^ fine := by
    rw [e]; exact r.trans (Real.sqrt_le_sqrt d)
  have pos : 0 < √((top : ℝ) / bottom) :=
    pos_of_mul_pos_left (rposR.trans_le big) (by positivity)
  refine le_trans ?_ u
  rw [one_div, inv_mul_eq_div, div_le_div_iff₀ pos rposR, pow_mul', pow_two]
  nlinarith [pow_pos (zero_lt_two' ℝ) fine]

/-- `_together`: errors of the three bodies, put together with the weights. -/
def together (fine : ℕ) (top bottom e : Fin 3 → ℤ) : ℤ :=
  ∑ i, round_up (e i * weight fine (top i) (bottom i)) (2 ^ fine) + 1

/-- `E i` is how long the true error at body `i` is. -/
theorem errors_are_put_together (fine : ℕ) (top bottom e : Fin 3 → ℤ) (E : Fin 3 → ℝ)
    (ht : ∀ i, 0 ≤ top i) (hb : ∀ i, 0 < bottom i) (E0 : ∀ i, 0 ≤ E i) (h : ∀ i, E i ≤ e i) :
    √(∑ i, (top i / bottom i : ℝ) * E i ^ 2) ≤ together fine top bottom e := by
  have b : ∀ i, (0 : ℝ) < bottom i := fun i => by exact_mod_cast hb i
  have t : ∀ i, (0 : ℝ) ≤ top i := fun i => by exact_mod_cast ht i
  have p : ∀ i, (0 : ℝ) ≤ top i / bottom i := fun i => div_nonneg (t i) (b i).le
  have each : ∀ i, |√(top i / bottom i : ℝ) * E i| ≤
      round_up (e i * weight fine (top i) (bottom i)) (2 ^ fine) := by
    intro i
    have w := a_weight_is_enough fine (top i) (bottom i) (ht i) (hb i)
    have u := (rounding_up_is_enough (e i * weight fine (top i) (bottom i)) (2 ^ fine)
      (by positivity)).1
    push_cast at u
    rw [abs_of_nonneg (mul_nonneg (Real.sqrt_nonneg _) (E0 i))]
    refine le_trans ?_ u
    rw [le_div_iff₀ (by positivity)]
    have e0 := (E0 i).trans (h i)
    calc √(top i / bottom i : ℝ) * E i * 2 ^ fine
        = E i * (√(top i / bottom i : ℝ) * 2 ^ fine) := by ring
      _ ≤ e i * weight fine (top i) (bottom i) := by
          exact mul_le_mul (h i) w (by positivity) e0
  have s := a_length_is_at_most_a_sum _ _ each
  simp only [mul_pow, Real.sq_sqrt (p _)] at s
  push_cast [together]
  linarith

/-- The start, `_shorten`: digits are dropped from each part of an arrow. -/
theorem dropping_digits_is_counted {m : ℕ} (x : Fin m → ℤ) (b : ℤ) (hb : 0 < b) :
    √(∑ a, ((x a : ℝ) / b - (x a / b : ℤ)) ^ 2) ≤ m := by
  have each : ∀ a, |(x a : ℝ) / b - (x a / b : ℤ)| ≤ 1 := fun a => by
    have r := rounding_down_loses_less_than_one (x a) b hb
    rw [abs_le]
    constructor <;> linarith [r.1, r.2]
  simpa using a_length_is_at_most_a_sum _ _ each

/-- `now`: `D` is how far body `i` is from its place in units of 2^-unit. -/
theorem the_error_of_one_body_is_counted (fine : ℕ) (top bottom gap : ℤ) (D : ℝ) (ht : 0 < top)
    (hb : 0 < bottom) (heavy : 0 < top * 2 ^ (2 * fine) / bottom) (gap0 : 0 ≤ gap)
    (h : √((top : ℝ) / bottom) * D ≤ gap) :
    D ≤ round_up (gap * lightness fine top bottom) (2 ^ fine) := by
  have l := a_lightness_is_enough fine top bottom hb heavy
  have u := (rounding_up_is_enough (gap * lightness fine top bottom) (2 ^ fine) (by positivity)).1
  push_cast at u
  have t0 : (0 : ℝ) < top := by exact_mod_cast ht
  have b0 : (0 : ℝ) < bottom := by exact_mod_cast hb
  have g0 : (0 : ℝ) ≤ gap := by exact_mod_cast gap0
  have pos : 0 < √((top : ℝ) / bottom) := Real.sqrt_pos.mpr (by positivity)
  refine le_trans ?_ u
  rw [le_div_iff₀ (by positivity)]
  calc D * 2 ^ fine ≤ gap / √((top : ℝ) / bottom) * 2 ^ fine := by
        gcongr; rw [le_div_iff₀ pos]; linarith
    _ = gap * (1 / √((top : ℝ) / bottom) * 2 ^ fine) := by ring
    _ ≤ _ := by gcongr

/-- The length of an arrow, rounded down, in units of 2^-fine. -/
def near {m : ℕ} (down : ℕ) (x : Fin m → ℤ) : ℤ := root (∑ a, x a ^ 2).toNat / 2 ^ down

/-- The distance is not more than the true one, and the true one is less than 2 more. -/
theorem a_distance_is_rounded_down {m : ℕ} (fine down : ℕ) (x : Fin m → ℤ) :
    (near down x : ℝ) / 2 ^ fine ≤ √(∑ a, (x a / 2 ^ (fine + down) : ℝ) ^ 2) ∧
      √(∑ a, (x a / 2 ^ (fine + down) : ℝ) ^ 2) ≤ ((near down x + 2 : ℤ) : ℝ) / 2 ^ fine := by
  set y := ∑ a, x a ^ 2
  have y0 : 0 ≤ y := Finset.sum_nonneg fun a _ => sq_nonneg _
  have r := a_root_is_within_one y.toNat
  have c : ((y.toNat : ℕ) : ℝ) = y := by exact_mod_cast Int.toNat_of_nonneg y0
  rw [c] at r
  have e : √(∑ a, (x a / 2 ^ (fine + down) : ℝ) ^ 2) = √y / 2 ^ down / 2 ^ fine := by
    have : ∑ a, (x a / 2 ^ (fine + down) : ℝ) ^ 2 = y / (2 ^ (fine + down)) ^ 2 := by
      simp only [div_pow, y]; rw [← Finset.sum_div]; push_cast; rfl
    rw [this, Real.sqrt_div' _ (by positivity), Real.sqrt_sq (by positivity), pow_add]
    field_simp
  have d := rounding_down_loses_less_than_one (root y.toNat) (2 ^ down) (by positivity)
  push_cast at d
  have one : (1 : ℝ) / 2 ^ down ≤ 1 := by
    rw [div_le_one (by positivity)]; exact one_le_pow₀ (by norm_num)
  have a : (root y.toNat : ℝ) / 2 ^ down ≤ √y / 2 ^ down := by gcongr; exact r.1
  have b : √y / 2 ^ down ≤ root y.toNat / 2 ^ down + 1 / 2 ^ down := by
    rw [← add_div]; gcongr; exact r.2.le
  have n : (near down x : ℝ) = ((root y.toNat / 2 ^ down : ℤ) : ℝ) := by simp [near, y]
  rw [e]
  constructor
  · gcongr; rw [n]; linarith [d.1]
  · gcongr; push_cast; rw [n]; linarith [d.2]

/-- `_plan`: the pull of one body at a distance of `near`, at most 4.32 p / d^2. -/
theorem a_pull_is_rounded_up (fine : ℕ) (top bottom near : ℤ) (hb : 0 < bottom) (hn : 0 < near) :
    (top / bottom : ℝ) * (4.32 / (near / 2 ^ fine) ^ 2) ≤
      round_up (top * 432 * 2 ^ (3 * fine)) (bottom * 100 * near ^ 2) / 2 ^ fine := by
  have u := (rounding_up_is_enough (top * 432 * 2 ^ (3 * fine)) (bottom * 100 * near ^ 2)
    (by positivity)).1
  have b0 : (0 : ℝ) < bottom := by exact_mod_cast hb
  have n0 : (0 : ℝ) < near := by exact_mod_cast hn
  rw [le_div_iff₀ (by positivity)]
  refine le_trans (le_of_eq ?_) u
  push_cast
  rw [pow_mul']
  field_simp
  norm_num
  ring

/-- `reach` in `_plan`, for one pair. -/
def reach (fine : ℕ) (v a d : ℤ) : ℤ :=
  d * 2 ^ fine / (2 * (v + root (v * v + round_up (a * d) 2).toNat + 1))

/-- No arrow of length `d` changes by more than a quarter of it up to `reach`. `v` is how fast it
changes at first, and `a` how much the pulls can change that. -/
theorem the_reach_is_short_enough (fine : ℕ) (v a d : ℤ) (r : ℝ) (v0 : 0 ≤ v) (a0 : 0 ≤ a)
    (d0 : 0 ≤ d) (r0 : 0 ≤ r) (h : r ≤ reach fine v a d / 2 ^ fine) :
    v / 2 ^ fine * r + a / 2 ^ fine * r ^ 2 / 2 ≤ d / 2 ^ fine / 4 := by
  set F : ℝ := 2 ^ fine
  have F0 : 0 < F := by positivity
  have v0' : (0 : ℝ) ≤ v := by exact_mod_cast v0
  have a0' : (0 : ℝ) ≤ a := by exact_mod_cast a0
  have d0' : (0 : ℝ) ≤ d := by exact_mod_cast d0
  have u := (rounding_up_is_enough (a * d) 2 (by norm_num)).1
  push_cast at u
  set w := v * v + round_up (a * d) 2 with hw
  have w1 : (v : ℝ) * v + a * d / 2 ≤ w := by rw [hw]; push_cast; linarith
  have w0 : (0 : ℝ) ≤ w := le_trans (by positivity) w1
  have w0' : 0 ≤ w := by exact_mod_cast w0
  have s := (a_root_is_within_one w.toNat).2
  have c : ((w.toNat : ℕ) : ℝ) = w := by exact_mod_cast Int.toNat_of_nonneg w0'
  rw [c] at s
  set P : ℝ := root w.toNat + 1
  have P0 : 0 < P := by positivity
  have PP : (v : ℝ) * v + a * d / 2 ≤ P * P := by
    have := (Real.sqrt_lt' P0).mp s
    nlinarith
  have q := (rounding_down_loses_less_than_one (d * 2 ^ fine)
    (2 * (v + root w.toNat + 1)) (by positivity)).1
  have R : r * (2 * (v + P)) ≤ d := by
    have : r ≤ d / (2 * (v + P)) := by
      refine h.trans ?_
      rw [div_le_iff₀ F0]
      refine q.trans (le_of_eq ?_)
      push_cast
      simp only [P, ← add_assoc]
      ring
    rwa [le_div_iff₀ (by positivity)] at this
  have half : a * r ^ 2 ≤ r * (P - v) := by
    refine le_of_mul_le_mul_right ?_ (by positivity : 0 < v + P)
    have m := mul_le_mul_of_nonneg_left R (mul_nonneg a0' r0)
    have n := mul_le_mul_of_nonneg_left PP r0
    nlinarith
  have goal : v * r + a * r ^ 2 / 2 ≤ d / 4 := by nlinarith
  calc _ = (v * r + a * r ^ 2 / 2) / F := by ring
    _ ≤ d / 4 / F := by gcongr
    _ = _ := by ring

/-- One term of `stiff` in `_grow`: 2 (p_i + p_j) / (239/256 d)^3, rounded up. `top / bottom` is
p_i + p_j. -/
theorem a_stiffness_is_rounded_up (fine : ℕ) (top bottom near : ℤ) (hb : 0 < bottom)
    (hn : 0 < near) :
    2 * (top / bottom : ℝ) / (239 / 256 * (near / 2 ^ fine)) ^ 3 ≤
      round_up (2 * top * 256 ^ 3 * 2 ^ (4 * fine)) (bottom * 239 ^ 3 * near ^ 3) / 2 ^ fine := by
  have u := (rounding_up_is_enough (2 * top * 256 ^ 3 * 2 ^ (4 * fine))
    (bottom * 239 ^ 3 * near ^ 3) (by positivity)).1
  have b0 : (0 : ℝ) < bottom := by exact_mod_cast hb
  have n0 : (0 : ℝ) < near := by exact_mod_cast hn
  rw [le_div_iff₀ (by positivity)]
  refine le_trans (le_of_eq ?_) u
  push_cast
  rw [pow_mul']
  field_simp
  norm_num
  ring

/-- The lines of `_grow` that follow `stiff`. -/
def angle (fine : ℕ) (stiff step : ℤ) : ℤ := round_up (stiff * step * step) (2 ^ fine * 2 ^ fine)
/-- The square of `angle`, rounded up. -/
def squared (fine : ℕ) (stiff step : ℤ) : ℤ :=
  round_up (angle fine stiff step * angle fine stiff step) (2 ^ fine)
/-- `even` in `_grow`, which is at least `cosh`. -/
def even (fine : ℕ) (stiff step : ℤ) : ℤ :=
  2 ^ fine + round_up (angle fine stiff step) 2 + round_up (squared fine stiff step) 23
/-- `odd` in `_grow`, which is at least `sinh x / x`. -/
def odd (fine : ℕ) (stiff step : ℤ) : ℤ :=
  2 ^ fine + round_up (angle fine stiff step) 6 + round_up (squared fine stiff step) 117
/-- `wait` in `_grow`. -/
def wait (fine : ℕ) (stiff step : ℤ) : ℤ := round_up (step * odd fine stiff step) (2 ^ fine)
/-- `off` as `_grow` gives it. -/
def new_off (fine : ℕ) (stiff step off slip : ℤ) : ℤ :=
  round_up (off * even fine stiff step + slip * wait fine stiff step) (2 ^ fine)
/-- `slip` as `_grow` gives it. -/
def new_slip (fine : ℕ) (stiff step off slip : ℤ) : ℤ :=
  round_up (slip * even fine stiff step + off * round_up (stiff * wait fine stiff step) (2 ^ fine))
    (2 ^ fine)

/-- `_grow` rounds up at each line. Here x = √s t, and `cosh_is_below_its_stand_in` and
`sinh_is_below_its_stand_in` say what the two brackets stand for. -/
theorem the_growth_is_rounded_up (fine : ℕ) (stiff step off slip : ℤ) (s : ℝ) (s0 : 0 ≤ s)
    (hs : s ≤ stiff / 2 ^ fine) (step0 : 0 ≤ step) (off0 : 0 ≤ off) (slip0 : 0 ≤ slip) :
    let t : ℝ := step / 2 ^ fine
    let x := √s * t
    off * (1 + x ^ 2 / 2 + x ^ 4 / 23) + slip * (t * (1 + x ^ 2 / 6 + x ^ 4 / 117))
        ≤ new_off fine stiff step off slip ∧
      slip * (1 + x ^ 2 / 2 + x ^ 4 / 23) + off * (s * t * (1 + x ^ 2 / 6 + x ^ 4 / 117))
        ≤ new_slip fine stiff step off slip := by
  intro t x
  set F : ℝ := 2 ^ fine with hF
  have F0 : 0 < F := by positivity
  have Z0 : (0 : ℤ) < 2 ^ fine := by positivity
  have st : (0 : ℝ) ≤ step := by exact_mod_cast step0
  have o0 : (0 : ℝ) ≤ off := by exact_mod_cast off0
  have l0 : (0 : ℝ) ≤ slip := by exact_mod_cast slip0
  have t0 : 0 ≤ t := by positivity
  have k0 : (0 : ℝ) ≤ stiff := by
    have := s0.trans hs
    by_contra h
    push Not at h
    linarith [div_neg_of_neg_of_pos h F0]
  have xx : x ^ 2 = s * t ^ 2 := by simp only [x]; rw [mul_pow, Real.sq_sqrt s0]
  have x4 : x ^ 4 = (x ^ 2) ^ 2 := by ring
  have a1 : x ^ 2 ≤ angle fine stiff step / F := by
    have u := (rounding_up_is_enough (stiff * step * step) (2 ^ fine * 2 ^ fine)
      (by positivity)).1
    push_cast at u
    rw [le_div_iff₀ F0, xx]
    refine le_trans ?_ u
    calc s * t ^ 2 * F ≤ stiff / F * t ^ 2 * F := by gcongr
      _ = _ := by simp only [t, ← hF]; field_simp
  have a0 : (0 : ℝ) ≤ angle fine stiff step / F := (sq_nonneg x).trans a1
  have b1 : x ^ 4 ≤ squared fine stiff step / F := by
    have u := (rounding_up_is_enough (angle fine stiff step * angle fine stiff step) (2 ^ fine)
      (by positivity)).1
    push_cast at u
    rw [le_div_iff₀ F0, x4]
    refine le_trans ?_ u
    calc (x ^ 2) ^ 2 * F ≤ (angle fine stiff step / F) ^ 2 * F := by gcongr
      _ = _ := by rw [← hF]; field_simp
  have term : ∀ (n k : ℤ), 0 < k → (n / F / k : ℝ) ≤ round_up n k / F := by
    intro n k hk
    have u := (rounding_up_is_enough n k hk).1
    rw [div_right_comm]
    gcongr
  have e1 : 1 + x ^ 2 / 2 + x ^ 4 / 23 ≤ even fine stiff step / F := by
    have p := term (angle fine stiff step) 2 (by norm_num)
    have q := term (squared fine stiff step) 23 (by norm_num)
    have : (even fine stiff step : ℝ) / F = 1 + round_up (angle fine stiff step) 2 / F
        + round_up (squared fine stiff step) 23 / F := by
      push_cast [even]; rw [← hF]; field_simp
    push_cast at p q
    rw [this]; linarith
  have o1 : 1 + x ^ 2 / 6 + x ^ 4 / 117 ≤ odd fine stiff step / F := by
    have p := term (angle fine stiff step) 6 (by norm_num)
    have q := term (squared fine stiff step) 117 (by norm_num)
    have : (odd fine stiff step : ℝ) / F = 1 + round_up (angle fine stiff step) 6 / F
        + round_up (squared fine stiff step) 117 / F := by
      push_cast [odd]; rw [← hF]; field_simp
    push_cast at p q
    rw [this]; linarith
  have w1 : t * (1 + x ^ 2 / 6 + x ^ 4 / 117) ≤ wait fine stiff step / F := by
    have u := (rounding_up_is_enough (step * odd fine stiff step) (2 ^ fine) Z0).1
    push_cast at u
    refine le_trans (mul_le_mul_of_nonneg_left o1 t0) ?_
    rw [le_div_iff₀ F0]
    refine le_trans (le_of_eq ?_) u
    simp only [t, ← hF]; field_simp
  have w0 : (0 : ℝ) ≤ wait fine stiff step / F := le_trans (by positivity) w1
  have v1 : s * t * (1 + x ^ 2 / 6 + x ^ 4 / 117)
      ≤ round_up (stiff * wait fine stiff step) (2 ^ fine) / F := by
    have u := (rounding_up_is_enough (stiff * wait fine stiff step) (2 ^ fine) Z0).1
    push_cast at u
    rw [le_div_iff₀ F0]
    refine le_trans ?_ u
    calc s * t * (1 + x ^ 2 / 6 + x ^ 4 / 117) * F
        = s * (t * (1 + x ^ 2 / 6 + x ^ 4 / 117)) * F := by ring
      _ ≤ stiff / F * (wait fine stiff step / F) * F := by gcongr
      _ = _ := by rw [← hF]; field_simp
  constructor
  · have u := (rounding_up_is_enough
      (off * even fine stiff step + slip * wait fine stiff step) (2 ^ fine) Z0).1
    push_cast at u
    refine le_trans ?_ u
    calc _ ≤ off * (even fine stiff step / F) + slip * (wait fine stiff step / F) := by gcongr
      _ = _ := by rw [← hF]; ring
  · have u := (rounding_up_is_enough (slip * even fine stiff step
      + off * round_up (stiff * wait fine stiff step) (2 ^ fine)) (2 ^ fine) Z0).1
    push_cast at u
    refine le_trans ?_ u
    calc _ ≤ slip * (even fine stiff step / F)
          + off * (round_up (stiff * wait fine stiff step) (2 ^ fine) / F) := by gcongr
      _ = _ := by rw [← hF]; ring

/-- If `g' = f` in a disc and `f` is at most `b` there, then `g` changes by at most `a`, with
`a' = b`. -/
theorem growth {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] (g f : ℂ → E) (R : ℝ)
    (hg : ∀ z ∈ ball (0 : ℂ) R, HasDerivAt g (f z) z) (a b : ℝ → ℝ) (a0 : a 0 = 0)
    (ha : ∀ r, HasDerivAt a (b r) r) (hf : ∀ z ∈ ball (0 : ℂ) R, ‖f z‖ ≤ b ‖z‖) :
    ∀ z ∈ ball (0 : ℂ) R, ‖g z - g 0‖ ≤ a ‖z‖ := by
  intro z hz
  have inside : ∀ t ∈ Icc (0 : ℝ) 1, (t : ℂ) * z ∈ ball (0 : ℂ) R ∧ ‖(t : ℂ) * z‖ = t * ‖z‖ := by
    intro t ht
    have e : ‖(t : ℂ) * z‖ = t * ‖z‖ := by
      rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg ht.1]
    refine ⟨?_, e⟩
    rw [mem_ball_zero_iff] at hz ⊢
    rw [e]
    exact (mul_le_of_le_one_left (norm_nonneg z) ht.2).trans_lt hz
  have d : ∀ t ∈ Icc (0 : ℝ) 1, HasDerivAt (fun t : ℝ => g ((t : ℂ) * z) - g 0)
      (z • f ((t : ℂ) * z)) t := by
    intro t ht
    have l : HasDerivAt (fun t : ℝ => (t : ℂ) * z) z t := by
      simpa using (Complex.ofRealCLM.hasDerivAt (x := t)).mul_const z
    exact ((hg _ (inside t ht).1).scomp t l).sub_const _
  have key := image_norm_le_of_norm_deriv_right_le_deriv_boundary
    (f := fun t : ℝ => g ((t : ℂ) * z) - g 0) (a := 0) (b := 1)
    (f' := fun t : ℝ => z • f ((t : ℂ) * z))
    (fun t ht => (d t ht).continuousAt.continuousWithinAt)
    (fun t ht => (d t ⟨ht.1, ht.2.le⟩).hasDerivWithinAt)
    (B := fun t => a (t * ‖z‖)) (B' := fun t => b (t * ‖z‖) * ‖z‖) (by simp [a0])
    (fun t => by
      have l : HasDerivAt (fun t : ℝ => t * ‖z‖) ‖z‖ t := by
        simpa using (hasDerivAt_id t).mul_const ‖z‖
      exact (ha _).comp t l)
    (fun t ht => by
      have i := inside t ⟨ht.1, ht.2.le⟩
      have h := hf _ i.1
      rw [i.2] at h
      rw [norm_smul, mul_comm]
      gcongr)
  simpa using key (x := 1) (by simp)

/-- A motion in complex time. `S` is where every arrow `L k x` has changed by at most `d k / 4`. -/
theorem a_motion_in_the_disc {ι E G E' : Type*} [NormedAddCommGroup E]
    [NormedSpace ℂ E] [CompleteSpace E] [NormedAddCommGroup G] [NormedSpace ℂ G]
    [NormedAddCommGroup E'] [NormedSpace ℝ E']
    (F : E → E) (L : ι → E →L[ℂ] G) (q v : E) (R K : ℝ) (hR : 0 < R) (hK : 0 ≤ K)
    (d w a : ι → ℝ)
    (hv : ∀ k, ‖L k v‖ ≤ w k) (d0 : ∀ k, 0 ≤ d k)
    (short : ∀ k, ∀ r ∈ Ico 0 R, w k * r + a k * r ^ 2 / 2 ≤ d k / 4)
    (pulls : ∀ x, (∀ k, ‖L k (x - q)‖ ≤ d k / 4) → ∀ k, ‖L k (F x)‖ ≤ a k)
    (lip : ∀ x y, (∀ k, ‖L k (x - q)‖ ≤ d k / 4) → (∀ k, ‖L k (y - q)‖ ≤ d k / 4) →
      ‖F x - F y‖ ≤ K * ‖x - y‖)
    (hol : ∀ x, (∀ k, ‖L k (x - q)‖ ≤ d k / 4) → DifferentiableAt ℂ F x)
    (I : E →L[ℝ] E') (Iq : I q = 0) (Iv : I v = 0)
    (IF : ∀ x, (∀ k, ‖L k (x - q)‖ ≤ d k / 4) → I x = 0 → I (F x) = 0) :
    ∃ x u : ℂ → E, x 0 = q ∧ u 0 = v ∧
      (∀ z ∈ ball (0 : ℂ) R, HasDerivAt x (u z) z ∧ HasDerivAt u (F (x z)) z ∧
        ∀ k, ‖L k (x z - q)‖ ≤ d k / 4) ∧
      ∀ t : ℝ, (t : ℂ) ∈ ball (0 : ℂ) R → I (x t) = 0 ∧ I (u t) = 0 := by
  set S : Set E := {x | ∀ k, ‖L k (x - q)‖ ≤ d k / 4} with hS
  set B := ball (0 : ℂ) R with hB
  have zB : (0 : ℂ) ∈ B := mem_ball_self hR
  have qS : q ∈ S := fun k => by have := d0 k; simp; linarith
  -- Good pairs: places and velocities that stay inside and are real at real times.
  let Good : (ℂ → E) → Prop := fun x => DifferentiableOn ℂ x B ∧ (∀ z ∈ B, x z ∈ S) ∧
    ∀ t : ℝ, (t : ℂ) ∈ B → I (x t) = 0
  -- One turn of Picard's method.
  have turn : ∀ x, Good x → ∃ y u : ℂ → E, y 0 = q ∧ u 0 = v ∧
      (∀ z ∈ B, HasDerivAt y (u z) z ∧ HasDerivAt u (F (x z)) z) ∧ Good y ∧
      ∀ t : ℝ, (t : ℂ) ∈ B → I (u t) = 0 := by
    intro x ⟨dx, sx, rx⟩
    have dF : DifferentiableOn ℂ (fun z => F (x z)) B := fun z hz =>
      ((hol _ (sx z hz)).comp z
        (dx.differentiableAt (isOpen_ball.mem_nhds hz))).differentiableWithinAt
    obtain ⟨u, hu0, hu⟩ := dF.isExactOn_ball.with_val_at 0 v
    have du : DifferentiableOn ℂ u B := fun z hz =>
      (hu z hz).differentiableAt.differentiableWithinAt
    obtain ⟨y, hy0, hy⟩ := du.isExactOn_ball.with_val_at 0 q
    have real : ∀ (g g' : ℂ → E), (∀ z ∈ B, HasDerivAt g (g' z) z) → I (g 0) = 0 →
        (∀ t : ℝ, (t : ℂ) ∈ B → I (g' t) = 0) → ∀ t : ℝ, (t : ℂ) ∈ B → I (g t) = 0 := by
      intro g g' hg g0 hg' t ht
      have e : ∀ s : ℝ, (s : ℂ) ∈ B ↔ s ∈ Ioo (-R) R := by
        intro s
        rw [hB, mem_ball_zero_iff, Complex.norm_real, Real.norm_eq_abs, abs_lt]; rfl
      have dd : ∀ s ∈ Ioo (-R) R, HasDerivAt (fun s : ℝ => I (g s)) 0 s := by
        intro s hs
        have l := (hg s ((e s).mpr hs)).scomp s (Complex.ofRealCLM.hasDerivAt (x := s))
        simp only [Complex.ofRealCLM_apply, Complex.ofReal_one, one_smul] at l
        have := I.hasFDerivAt.comp_hasDerivAt s l
        rwa [hg' s ((e s).mpr hs)] at this
      have const := isOpen_Ioo.is_const_of_deriv_eq_zero isPreconnected_Ioo
        (fun s hs => (dd s hs).differentiableAt.differentiableWithinAt)
        (fun s hs => (dd s hs).deriv) ((e t).mp ht) (y := 0) (by constructor <;> linarith)
      simpa [g0] using const
    have ru := real u _ hu (by rw [hu0, Iv]) (fun t ht => IF _ (sx _ ht) (rx t ht))
    refine ⟨y, u, hy0, hu0, fun z hz => ⟨hy z hz, hu z hz⟩, ⟨fun z hz =>
      (hy z hz).differentiableAt.differentiableWithinAt, fun z hz k => ?_,
      real y _ hy (by rw [hy0, Iq]) ru⟩, ru⟩
    have Lu : ∀ z ∈ B, ‖L k (u z)‖ ≤ w k + a k * ‖z‖ := by
      intro z hz
      have g := growth (fun z => L k (u z)) (fun z => L k (F (x z))) R
        (fun z hz => (L k).hasFDerivAt.comp_hasDerivAt z (hu z hz)) (fun r => a k * r)
        (fun _ => a k) (by simp) (fun r => by simpa using (hasDerivAt_id r).const_mul (a k))
        (fun z hz => pulls _ (sx z hz) k) z hz
      rw [hu0] at g
      calc ‖L k (u z)‖ = ‖L k v + (L k (u z) - L k v)‖ := by rw [add_sub_cancel]
        _ ≤ _ := (norm_add_le _ _).trans (add_le_add (hv k) g)
    have g := growth (fun z => L k (y z)) (fun z => L k (u z)) R
      (fun z hz => (L k).hasFDerivAt.comp_hasDerivAt z (hy z hz))
      (fun r => w k * r + a k * r ^ 2 / 2) (fun r => w k + a k * r) (by simp)
      (fun r => by
        have h := ((hasDerivAt_id r).const_mul (w k)).add
          ((((hasDerivAt_id r).pow 2).const_mul (a k)).div_const 2)
        refine h.congr_deriv ?_
        simp; ring)
      Lu z hz
    rw [hy0, ← map_sub] at g
    exact g.trans (short k _ ⟨norm_nonneg _, by simpa [hB] using hz⟩)
  have good0 : Good (fun _ => q) :=
    ⟨differentiableOn_const _, fun _ _ => qS, fun _ _ => Iq⟩
  choose! next vel n0 v0 deriv goodn realn using turn
  let X : ℕ → ℂ → E := fun n => next^[n] (fun _ => q)
  have XS : ∀ n, X (n + 1) = next (X n) := fun n => Function.iterate_succ_apply' _ _ _
  have GX : ∀ n, Good (X n) := by
    intro n
    induction n with
    | zero => exact good0
    | succ n ih => rw [XS]; exact goodn _ ih
  -- Each turn changes the places by less.
  obtain ⟨C, C0, first⟩ : ∃ C, 0 ≤ C ∧ ∀ z ∈ B, ‖X 1 z - X 0 z‖ ≤ C := by
    have hu : ∀ z ∈ B, ‖vel (X 0) z‖ ≤ ‖v‖ + ‖F q‖ * ‖z‖ := by
      intro z hz
      have g := growth (vel (X 0)) (fun z => F (X 0 z)) R (fun z hz => (deriv _ (GX 0) z hz).2)
        (fun r => ‖F q‖ * r) (fun _ => ‖F q‖) (by simp)
        (fun r => by simpa using (hasDerivAt_id r).const_mul ‖F q‖) (fun z _ => le_rfl) z hz
      rw [v0 _ (GX 0)] at g
      calc _ = ‖v + (vel (X 0) z - v)‖ := by rw [add_sub_cancel]
        _ ≤ _ := (norm_add_le _ _).trans (by gcongr)
    refine ⟨(‖v‖ + ‖F q‖ * R) * R, by positivity, fun z hz => ?_⟩
    have hz' : ‖z‖ ≤ R := by have := mem_ball_zero_iff.mp hz; linarith
    have g := growth (X 1) (vel (X 0)) R (fun z hz => by
        rw [XS 0]; exact (deriv _ (GX 0) z hz).1) (fun r => (‖v‖ + ‖F q‖ * R) * r)
      (fun _ => ‖v‖ + ‖F q‖ * R) (by simp)
      (fun r => by simpa using (hasDerivAt_id r).const_mul (‖v‖ + ‖F q‖ * R))
      (fun z hz => (hu z hz).trans (by
        have := (mem_ball_zero_iff.mp hz).le
        gcongr)) z hz
    have e : X 1 0 = q := by rw [XS 0]; exact n0 _ (GX 0)
    rw [e] at g
    exact g.trans (by gcongr)
  have change : ∀ n, ∀ z ∈ B,
      ‖X (n + 1) z - X n z‖ ≤ C * K ^ n * (‖z‖ ^ (2 * n) / (2 * n).factorial) := by
    intro n
    induction n with
    | zero => intro z hz; simpa using first z hz
    | succ n ih =>
      have pw : ∀ (c : ℝ) (m : ℕ) (r : ℝ),
          HasDerivAt (fun r => c * (r ^ (m + 1) / (m + 1).factorial))
          (c * (r ^ m / m.factorial)) r := by
        intro c m r
        have h := (((hasDerivAt_id r).pow (m + 1)).div_const ((m + 1).factorial : ℝ)).const_mul c
        refine h.congr_deriv ?_
        have : (m.factorial : ℝ) ≠ 0 := by positivity
        rw [Nat.factorial_succ]
        push_cast
        simp only [id, mul_one]
        field_simp
      have Du := fun m z hz => deriv (X m) (GX m) z hz
      have hu : ∀ z ∈ B, ‖vel (X (n + 1)) z - vel (X n) z‖
          ≤ C * K ^ (n + 1) * (‖z‖ ^ (2 * n + 1) / (2 * n + 1).factorial) := by
        intro z hz
        have g := growth (fun z => vel (X (n + 1)) z - vel (X n) z)
          (fun z => F (X (n + 1) z) - F (X n z)) R
          (fun z hz => (Du (n + 1) z hz).2.sub (Du n z hz).2) _ _ (by simp)
          (pw (C * K ^ (n + 1)) (2 * n)) (fun z hz => by
            refine (lip _ _ ((GX (n + 1)).2.1 z hz) ((GX n).2.1 z hz)).trans ?_
            calc _ ≤ K * (C * K ^ n * (‖z‖ ^ (2 * n) / (2 * n).factorial)) := by
                  gcongr; exact ih z hz
              _ = _ := by ring) z hz
        simpa [v0 _ (GX (n + 1)), v0 _ (GX n)] using g
      intro z hz
      have g := growth (fun z => X (n + 2) z - X (n + 1) z)
        (fun z => vel (X (n + 1)) z - vel (X n) z) R
        (fun z hz => by
          have one := (Du (n + 1) z hz).1
          have two := (Du n z hz).1
          rw [← XS] at one two
          exact one.sub two) _ _ (by simp)
        (pw (C * K ^ (n + 1)) (2 * n + 1)) hu z hz
      have e : ∀ n, X (n + 1) 0 = q := fun n => by rw [XS]; exact n0 _ (GX n)
      simpa [e, show 2 * (n + 1) = 2 * n + 1 + 1 by ring] using g
  -- So the turns settle, and evenly.
  set M : ℕ → ℝ := fun n => C * ((√K * R) ^ (2 * n) / (2 * n).factorial)
  have Msum : Summable M := by
    refine Summable.mul_left C ?_
    exact (Real.summable_pow_div_factorial (√K * R)).comp_injective
      (i := fun n : ℕ => 2 * n) (fun a b h => by simpa using h)
  have change' : ∀ n, ∀ z ∈ B, ‖X (n + 1) z - X n z‖ ≤ M n := by
    intro n z hz
    refine (change n z hz).trans ?_
    have hz' := (mem_ball_zero_iff.mp hz).le
    have : (√K * R) ^ (2 * n) = K ^ n * R ^ (2 * n) := by
      rw [mul_pow, pow_mul, Real.sq_sqrt hK]
    simp only [M]
    rw [this, mul_assoc, ← mul_div_assoc]
    gcongr
  set x : ℂ → E := fun z => q + ∑' n, (X (n + 1) z - X n z)
  have even : TendstoUniformlyOn X x Filter.atTop B := by
    have t := tendstoUniformlyOn_tsum_nat Msum change'
    rw [Metric.tendstoUniformlyOn_iff] at t ⊢
    intro e he
    filter_upwards [t e he] with n hn z hz
    have s : X n z = q + ∑ i ∈ Finset.range n, (X (i + 1) z - X i z) := by
      rw [Finset.sum_range_sub (fun i => X i z) n]
      simp [X]
    rw [s]
    simpa [x] using hn z hz
  have point : ∀ z ∈ B, Filter.Tendsto (fun n => X n z) Filter.atTop (nhds (x z)) :=
    fun z hz => even.tendsto_at hz
  have loc := even.tendstoLocallyUniformlyOn
  have dX : ∀ᶠ n in Filter.atTop, DifferentiableOn ℂ (X n) B := Filter.Eventually.of_forall
    fun n => (GX n).1
  have dx : DifferentiableOn ℂ x B := loc.differentiableOn dX isOpen_ball
  have xS : ∀ z ∈ B, x z ∈ S := by
    intro z hz k
    have c : Filter.Tendsto (fun n => ‖L k (X n z - q)‖) Filter.atTop (nhds ‖L k (x z - q)‖) :=
      ((L k).continuous.tendsto _ |>.comp ((point z hz).sub_const q)).norm
    exact le_of_tendsto c (Filter.Eventually.of_forall fun n => (GX n).2.1 z hz k)
  have loc1 := loc.deriv dX isOpen_ball
  have dX1 : ∀ᶠ n in Filter.atTop, DifferentiableOn ℂ ((_root_.deriv ∘ X) n) B :=
    Filter.Eventually.of_forall fun n => (GX n).1.deriv isOpen_ball
  have loc2 := loc1.deriv dX1 isOpen_ball
  have velocity : ∀ n, ∀ z ∈ B, _root_.deriv (X (n + 1)) z = vel (X n) z := by
    intro n z hz
    rw [XS]; exact (deriv _ (GX n) z hz).1.deriv
  have force : ∀ n, ∀ z ∈ B, _root_.deriv (_root_.deriv (X (n + 1))) z = F (X n z) := by
    intro n z hz
    have e : _root_.deriv (X (n + 1)) =ᶠ[nhds z] vel (X n) := by
      filter_upwards [isOpen_ball.mem_nhds hz] with y hy using velocity n y hy
    rw [e.deriv_eq]; exact (deriv _ (GX n) z hz).2.deriv
  have pointu : ∀ z ∈ B, Filter.Tendsto (fun n => vel (X n) z) Filter.atTop
      (nhds (_root_.deriv x z)) := by
    intro z hz
    have h := (Filter.tendsto_add_atTop_iff_nat 1).mpr (loc1.tendsto_at hz)
    exact h.congr fun n => velocity n z hz
  have law : ∀ z ∈ B, _root_.deriv (_root_.deriv x) z = F (x z) := by
    intro z hz
    have h := (Filter.tendsto_add_atTop_iff_nat 1).mpr (loc2.tendsto_at hz)
    have h : Filter.Tendsto (fun n => F (X n z)) Filter.atTop
        (nhds (_root_.deriv (_root_.deriv x) z)) := h.congr fun n => force n z hz
    refine tendsto_nhds_unique h ?_
    rw [tendsto_iff_norm_sub_tendsto_zero]
    have g : Filter.Tendsto (fun n => K * ‖X n z - x z‖) Filter.atTop (nhds 0) := by
      simpa using ((tendsto_iff_norm_sub_tendsto_zero.mp (point z hz)).const_mul K)
    exact squeeze_zero (fun _ => norm_nonneg _)
      (fun n => lip _ _ ((GX n).2.1 z hz) (xS z hz)) g
  have dx1 : DifferentiableOn ℂ (_root_.deriv x) B := dx.deriv isOpen_ball
  refine ⟨x, _root_.deriv x, ?_, ?_, fun z hz => ⟨?_, ?_, xS z hz⟩, fun t ht => ⟨?_, ?_⟩⟩
  · refine tendsto_nhds_unique (point 0 zB) ?_
    refine (Filter.tendsto_add_atTop_iff_nat 1).mp ?_
    refine tendsto_const_nhds.congr fun n => ?_
    rw [XS]; exact (n0 _ (GX n)).symm
  · refine tendsto_nhds_unique (pointu 0 zB) ?_
    exact tendsto_const_nhds.congr fun n => (v0 _ (GX n)).symm
  · exact (dx.differentiableAt (isOpen_ball.mem_nhds hz)).hasDerivAt
  · rw [← law z hz]
    exact (dx1.differentiableAt (isOpen_ball.mem_nhds hz)).hasDerivAt
  · refine tendsto_nhds_unique ((I.continuous.tendsto _).comp (point t ht)) ?_
    exact tendsto_const_nhds.congr fun n => ((GX n).2.2 t ht).symm
  · refine tendsto_nhds_unique ((I.continuous.tendsto _).comp (pointu t ht)) ?_
    exact tendsto_const_nhds.congr fun n => (realn _ (GX n) t ht).symm

/-- The pull at the end of a complex arrow, for a strength and mass of 1. -/
noncomputable def cpull {m : ℕ} (w : EuclideanSpace ℂ (Fin m)) : EuclideanSpace ℂ (Fin m) :=
  (∑ a, w a ^ 2) ^ (-(3 / 2 : ℝ) : ℂ) • w

/-- A real arrow, seen as a complex one. -/
noncomputable def lift {m : ℕ} (q : EuclideanSpace ℝ (Fin m)) : EuclideanSpace ℂ (Fin m) :=
  WithLp.toLp 2 fun a => (q a : ℂ)

/-- An arrow that is within `d / 4` of a real one of length `d` or more has a square with a real
part above 0, so its pull makes sense. -/
theorem near_a_real_arrow {m : ℕ} (q : EuclideanSpace ℝ (Fin m)) (d : ℝ) (hd : 0 < d)
    (hq : d ≤ ‖q‖) (w : EuclideanSpace ℂ (Fin m)) (hw : ‖w - lift q‖ ≤ d / 4) :
    0 < (∑ a, w a ^ 2).re ∧ ‖cpull w‖ ≤ 4.32 / d ^ 2 := by
  have pos : 0 < ‖q‖ := hd.trans_le hq
  have h1 : ∑ i, q i ^ 2 = ‖q‖ ^ 2 := by simp [EuclideanSpace.norm_sq_eq]
  have h2 : ∑ i, ‖w i - (q i : ℂ)‖ ^ 2 ≤ (‖q‖ / 4) ^ 2 := by
    have e : ∑ i, ‖w i - (q i : ℂ)‖ ^ 2 = ‖w - lift q‖ ^ 2 := by
      simp [EuclideanSpace.norm_sq_eq, lift]
    rw [e]
    have : ‖w - lift q‖ ≤ ‖q‖ / 4 := by linarith
    gcongr
  have a := the_square_stays_away_from_zero (fun i => q i) (fun i => w i - (q i : ℂ)) ‖q‖ pos h1 h2
  have b := the_pull_stays_bounded (fun i => q i) (fun i => w i - (q i : ℂ)) ‖q‖ pos h1 h2
  simp only [add_sub_cancel] at a b
  refine ⟨lt_of_lt_of_le (by positivity) a, ?_⟩
  have e : ‖cpull w‖ = √(∑ i, ‖w i * (∑ j, w j ^ 2) ^ (-(3 / 2 : ℝ) : ℂ)‖ ^ 2) := by
    rw [EuclideanSpace.norm_eq]
    simp only [cpull, PiLp.smul_apply, smul_eq_mul, mul_comm]
  rw [e]
  exact b.trans (by gcongr)

/-- The pull has a complex derivative there. -/
theorem cpull_is_smooth {m : ℕ} (w : EuclideanSpace ℂ (Fin m)) (h : 0 < (∑ a, w a ^ 2).re) :
    AnalyticAt ℂ cpull w := by
  have s : AnalyticAt ℂ (fun w : EuclideanSpace ℂ (Fin m) => ∑ a, w a ^ 2) w :=
    Finset.analyticAt_fun_sum _ fun a _ =>
      ((EuclideanSpace.proj a : EuclideanSpace ℂ (Fin m) →L[ℂ] ℂ).analyticAt w).pow 2
  exact (s.cpow analyticAt_const (Or.inl h)).smul analyticAt_id

/-- The pull changes by at most a fixed multiple there. -/
theorem cpull_is_lipschitz {m : ℕ} (q : EuclideanSpace ℝ (Fin m)) (d : ℝ) (hd : 0 < d)
    (hq : d ≤ ‖q‖) : ∃ K : ℝ, 0 ≤ K ∧ ∀ x y : EuclideanSpace ℂ (Fin m),
      ‖x - lift q‖ ≤ d / 4 → ‖y - lift q‖ ≤ d / 4 → ‖cpull x - cpull y‖ ≤ K * ‖x - y‖ := by
  have smooth : ContDiffOn ℝ 1 (cpull (m := m)) (closedBall (lift q) (d / 4)) := by
    intro w hw
    have h := near_a_real_arrow q d hd hq w (by simpa [dist_eq_norm] using hw)
    exact ((cpull_is_smooth w h.1).contDiffAt.restrict_scalars ℝ).contDiffWithinAt
  obtain ⟨K, hK⟩ := smooth.exists_lipschitzOnWith (by norm_num) (convex_closedBall _ _)
    (isCompact_closedBall _ _)
  refine ⟨K, K.2, fun x y hx hy => ?_⟩
  simpa [dist_eq_norm] using hK.dist_le_mul x (by simpa [dist_eq_norm] using hx) y
    (by simpa [dist_eq_norm] using hy)

/-- The pull of a real arrow is real. -/
theorem cpull_of_a_real_arrow {m : ℕ} (w : EuclideanSpace ℂ (Fin m)) (h : ∀ a, (w a).im = 0)
    (a : Fin m) : (cpull w a).im = 0 := by
  have e : ∀ a, w a = ((w a).re : ℂ) := fun a => Complex.ext rfl (by simp [h a])
  have s : ∑ a, w a ^ 2 = ((∑ a, (w a).re ^ 2 : ℝ) : ℂ) := by
    push_cast
    exact Finset.sum_congr rfl fun a _ => by rw [← e a]
  have n : 0 ≤ ∑ a, (w a).re ^ 2 := Finset.sum_nonneg fun a _ => sq_nonneg _
  simp only [cpull, PiLp.smul_apply, smul_eq_mul]
  rw [s, e a, ← Complex.ofReal_neg, ← Complex.ofReal_cpow n, ← Complex.ofReal_mul]
  exact Complex.ofReal_im _

/-- Three complex places, or three velocities. -/
abbrev Three (m : ℕ) : Type := Fin 3 → EuclideanSpace ℂ (Fin m)

/-- How fast the velocities change, by Newton's law. -/
noncomputable def field {m : ℕ} (p : Fin 3 → ℝ) (x : Three m) : Three m :=
  fun i => ∑ j ∈ Finset.univ.erase i, (p j : ℂ) • cpull (x j - x i)

/-- The place of one body. -/
noncomputable def at_body (m : ℕ) (i : Fin 3) : Three m →L[ℂ] EuclideanSpace ℂ (Fin m) :=
  ContinuousLinearMap.proj (R := ℂ) (φ := fun _ : Fin 3 => EuclideanSpace ℂ (Fin m)) i

/-- The arrow between two bodies. -/
noncomputable def arrow (m : ℕ) (k : {k : Fin 3 × Fin 3 // k.1 ≠ k.2}) :
    Three m →L[ℂ] EuclideanSpace ℂ (Fin m) :=
  at_body m k.1.2 - at_body m k.1.1

/-- What `arrow` gives. -/
theorem arrow_is {m : ℕ} (k : {k : Fin 3 × Fin 3 // k.1 ≠ k.2}) (x : Three m) :
    arrow m k x = x k.1.2 - x k.1.1 := rfl

/-- The parts that are not real. -/
noncomputable def unreal (m : ℕ) : Three m →L[ℝ] (Fin 3 × Fin m → ℝ) :=
  ContinuousLinearMap.pi fun k => Complex.imCLM.comp
    (((EuclideanSpace.proj k.2 : EuclideanSpace ℂ (Fin m) →L[ℂ] ℂ).comp
      (at_body m k.1)).restrictScalars ℝ)

/-- What `unreal` gives. -/
theorem unreal_is {m : ℕ} (x : Three m) (k : Fin 3 × Fin m) : unreal m x k = (x k.1 k.2).im := rfl

/-- `lift` keeps differences. -/
theorem lift_sub {m : ℕ} (a b : EuclideanSpace ℝ (Fin m)) : lift a - lift b = lift (a - b) := by
  ext k; simp [lift]

/-- `lift` keeps lengths. -/
theorem lift_norm {m : ℕ} (a : EuclideanSpace ℝ (Fin m)) : ‖lift a‖ = ‖a‖ := by
  simp [EuclideanSpace.norm_eq, lift]

/-- If no arrow has changed by more than `d / 4`, each is still within that of a real one. -/
theorem arrow_of_a_change {m : ℕ} (q : Fin 3 → EuclideanSpace ℝ (Fin m)) (d : Fin 3 → Fin 3 → ℝ)
    (x : Three m) (hx : ∀ k, ‖arrow m k (x - fun i => lift (q i))‖ ≤ d k.1.1 k.1.2 / 4)
    (i j : Fin 3) (hij : i ≠ j) : ‖(x j - x i) - lift (q j - q i)‖ ≤ d i j / 4 := by
  have h := hx ⟨(i, j), hij⟩
  rw [arrow_is] at h
  rw [← lift_sub]
  have e : (x j - x i) - (lift (q j) - lift (q i)) = (x j - lift (q j)) - (x i - lift (q i)) := by
    abel
  rw [e]
  exact h

/-- The pulls on the bodies change by at most a fixed multiple of how far the bodies move. -/
theorem field_is_lipschitz {m : ℕ} (p : Fin 3 → ℝ) (hp : ∀ i, 0 ≤ p i)
    (q : Fin 3 → EuclideanSpace ℝ (Fin m)) (d : Fin 3 → Fin 3 → ℝ)
    (hd : ∀ i j, i ≠ j → 0 < d i j) (apart : ∀ i j, i ≠ j → d i j ≤ ‖q j - q i‖) :
    ∃ K, 0 ≤ K ∧ ∀ x y : Three m,
      (∀ k, ‖arrow m k (x - fun i => lift (q i))‖ ≤ d k.1.1 k.1.2 / 4) →
      (∀ k, ‖arrow m k (y - fun i => lift (q i))‖ ≤ d k.1.1 k.1.2 / 4) →
      ‖field p x - field p y‖ ≤ K * ‖x - y‖ := by
  choose! K K0 hK using fun i j (hij : i ≠ j) =>
    cpull_is_lipschitz (q j - q i) (d i j) (hd i j hij) (apart i j hij)
  have pos : ∀ i, 0 ≤ ∑ j ∈ Finset.univ.erase i, p j * (K i j * 2) := fun i =>
    Finset.sum_nonneg fun j hj => by
      have := K0 i j (Finset.ne_of_mem_erase hj).symm
      have := hp j
      positivity
  refine ⟨∑ i, ∑ j ∈ Finset.univ.erase i, p j * (K i j * 2),
    Finset.sum_nonneg fun i _ => pos i, fun x y hx hy => ?_⟩
  refine (pi_norm_le_iff_of_nonneg (mul_nonneg (Finset.sum_nonneg fun i _ => pos i)
    (norm_nonneg _))).mpr fun i => ?_
  have one : ‖∑ j ∈ Finset.univ.erase i, (p j : ℂ) • cpull (x j - x i)
      - ∑ j ∈ Finset.univ.erase i, (p j : ℂ) • cpull (y j - y i)‖ ≤
      (∑ j ∈ Finset.univ.erase i, p j * (K i j * 2)) * ‖x - y‖ := by
    rw [← Finset.sum_sub_distrib, Finset.sum_mul]
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun j hj => ?_)
    have hij := (Finset.ne_of_mem_erase hj).symm
    rw [← smul_sub, norm_smul, Complex.norm_real, Real.norm_of_nonneg (hp j), mul_assoc]
    refine mul_le_mul_of_nonneg_left ?_ (hp j)
    refine (hK i j hij _ _ (arrow_of_a_change q d x hx i j hij)
      (arrow_of_a_change q d y hy i j hij)).trans ?_
    rw [mul_assoc]
    refine mul_le_mul_of_nonneg_left ?_ (K0 i j hij)
    have e : (x j - x i) - (y j - y i) = (x j - y j) - (x i - y i) := by abel
    rw [e, two_mul]
    exact (norm_sub_le _ _).trans
      (add_le_add (norm_le_pi_norm (x - y) j) (norm_le_pi_norm (x - y) i))
  refine one.trans (mul_le_mul_of_nonneg_right ?_ (norm_nonneg _))
  exact Finset.single_le_sum (f := fun i => ∑ j ∈ Finset.univ.erase i, p j * (K i j * 2))
    (fun i _ => pos i) (Finset.mem_univ i)

/-- The pull on body `i` stays below the sum that `_plan` works out. -/
theorem field_is_bounded {m : ℕ} (p : Fin 3 → ℝ) (hp : ∀ i, 0 ≤ p i)
    (q : Fin 3 → EuclideanSpace ℝ (Fin m)) (d : Fin 3 → Fin 3 → ℝ) (A : Fin 3 → ℝ)
    (hd : ∀ i j, i ≠ j → 0 < d i j) (apart : ∀ i j, i ≠ j → d i j ≤ ‖q j - q i‖)
    (hA : ∀ i, ∑ j ∈ Finset.univ.erase i, p j * (4.32 / d i j ^ 2) ≤ A i) (x : Three m)
    (hx : ∀ k, ‖arrow m k (x - fun i => lift (q i))‖ ≤ d k.1.1 k.1.2 / 4) (i : Fin 3) :
    ‖field p x i‖ ≤ A i := by
  refine (norm_sum_le _ _).trans ((Finset.sum_le_sum fun j hj => ?_).trans (hA i))
  have hij := (Finset.ne_of_mem_erase hj).symm
  rw [norm_smul, Complex.norm_real, Real.norm_of_nonneg (hp j)]
  exact mul_le_mul_of_nonneg_left (near_a_real_arrow _ _ (hd i j hij) (apart i j hij) _
    (arrow_of_a_change q d x hx i j hij)).2 (hp j)

/-- The pulls on the bodies have a complex derivative. -/
theorem field_is_smooth {m : ℕ} (p : Fin 3 → ℝ) (q : Fin 3 → EuclideanSpace ℝ (Fin m))
    (d : Fin 3 → Fin 3 → ℝ) (hd : ∀ i j, i ≠ j → 0 < d i j)
    (apart : ∀ i j, i ≠ j → d i j ≤ ‖q j - q i‖) (x : Three m)
    (hx : ∀ k, ‖arrow m k (x - fun i => lift (q i))‖ ≤ d k.1.1 k.1.2 / 4) :
    DifferentiableAt ℂ (field p) x := by
  refine differentiableAt_pi.mpr fun i => ?_
  refine DifferentiableAt.fun_sum fun j hj => ?_
  have hij := (Finset.ne_of_mem_erase hj).symm
  have s := (cpull_is_smooth _ (near_a_real_arrow _ _ (hd i j hij) (apart i j hij) _
    (arrow_of_a_change q d x hx i j hij)).1).differentiableAt
  have l : DifferentiableAt ℂ (fun x : Three m => x j - x i) x :=
    (at_body m j - at_body m i).differentiableAt
  exact (DifferentiableAt.comp x s l).const_smul (p j : ℂ)

/-- If the places are real, so are the pulls. -/
theorem field_is_real {m : ℕ} (p : Fin 3 → ℝ) (x : Three m) (h : unreal m x = 0) :
    unreal m (field p x) = 0 := by
  have h : ∀ i a, (x i a).im = 0 := fun i a => congrFun h (i, a)
  funext k
  rw [unreal_is]
  simp only [field, WithLp.ofLp_sum, Finset.sum_apply, PiLp.smul_apply, smul_eq_mul,
    Complex.im_sum, Pi.zero_apply]
  refine Finset.sum_eq_zero fun j _ => ?_
  rw [Complex.im_ofReal_mul, cpull_of_a_real_arrow _ (fun a => by simp [h]), mul_zero]

/-- Newton's law for three bodies in complex time, up to `R`. -/
theorem a_motion_of_three_bodies_in_the_disc {m : ℕ} (p : Fin 3 → ℝ) (hp : ∀ i, 0 ≤ p i)
    (q v : Fin 3 → EuclideanSpace ℝ (Fin m)) (d w : Fin 3 → Fin 3 → ℝ) (A : Fin 3 → ℝ) (R : ℝ)
    (hR : 0 < R) (hd : ∀ i j, i ≠ j → 0 < d i j) (apart : ∀ i j, i ≠ j → d i j ≤ ‖q j - q i‖)
    (hw : ∀ i j, i ≠ j → ‖v j - v i‖ ≤ w i j)
    (hA : ∀ i, ∑ j ∈ Finset.univ.erase i, p j * (4.32 / d i j ^ 2) ≤ A i)
    (short : ∀ i j, i ≠ j → ∀ r ∈ Ico 0 R, w i j * r + (A i + A j) * r ^ 2 / 2 ≤ d i j / 4) :
    ∃ x u : Fin 3 → ℂ → EuclideanSpace ℂ (Fin m),
      (∀ i, x i 0 = lift (q i) ∧ u i 0 = lift (v i)) ∧
      (∀ z ∈ ball (0 : ℂ) R, ∀ i, HasDerivAt (x i) (u i z) z ∧
        HasDerivAt (u i) (∑ j ∈ Finset.univ.erase i, (p j : ℂ) • cpull (x j z - x i z)) z ∧
        ∀ j, i ≠ j → ‖(x j z - x i z) - lift (q j - q i)‖ ≤ d i j / 4) ∧
      (∀ z ∈ ball (0 : ℂ) R, ∀ i, ‖u i z - lift (v i)‖ ≤ A i * ‖z‖ ∧
        ‖x i z - lift (q i)‖ ≤ ‖v i‖ * ‖z‖ + A i * ‖z‖ ^ 2 / 2 ∧
        ∀ j, i ≠ j → ‖(x j z - x i z) - lift (q j - q i)‖ ≤
          w i j * ‖z‖ + (A i + A j) * ‖z‖ ^ 2 / 2) ∧
      ∀ t : ℝ, (t : ℂ) ∈ ball (0 : ℂ) R → ∀ i a, (x i t a).im = 0 ∧ (u i t a).im = 0 := by
  obtain ⟨K, K0, lip⟩ := field_is_lipschitz p hp q d hd apart
  have each := field_is_bounded p hp q d A hd apart hA
  obtain ⟨x, u, x0, u0, law, real⟩ := a_motion_in_the_disc (field p) (arrow m)
    (fun i => lift (q i)) (fun i => lift (v i)) R K hR K0
    (fun k => d k.1.1 k.1.2) (fun k => w k.1.1 k.1.2) (fun k => A k.1.1 + A k.1.2)
    (fun k => by rw [arrow_is, lift_sub, lift_norm]; exact hw _ _ k.2)
    (fun k => (hd _ _ k.2).le) (fun k r hr => short _ _ k.2 r hr)
    (fun x hx k => by
      rw [arrow_is, add_comm]
      exact (norm_sub_le _ _).trans (add_le_add (each x hx _) (each x hx _)))
    lip (field_is_smooth p q d hd apart) (unreal m)
    (by funext k; simp [unreal_is, lift]) (by funext k; simp [unreal_is, lift])
    (fun x _ h => field_is_real p x h)
  have comp : ∀ z ∈ ball (0 : ℂ) R, ∀ i, HasDerivAt (fun z => x z i) (u z i) z ∧
      HasDerivAt (fun z => u z i) (field p (x z) i) z := fun z hz i =>
    ⟨hasDerivAt_pi.mp (law z hz).1 i, hasDerivAt_pi.mp (law z hz).2.1 i⟩
  have slow : ∀ z ∈ ball (0 : ℂ) R, ∀ i, ‖u z i - lift (v i)‖ ≤ A i * ‖z‖ := by
    intro z hz i
    have g := growth (fun z => u z i) (fun z => field p (x z) i) R (fun z hz => (comp z hz i).2)
      (fun r => A i * r) (fun _ => A i) (by simp)
      (fun r => by simpa using (hasDerivAt_id r).const_mul (A i))
      (fun z hz => each _ (law z hz).2.2 i) z hz
    simpa only [u0] using g
  have quad : ∀ b c r : ℝ, HasDerivAt (fun r => b * r + c * r ^ 2 / 2) (b + c * r) r := by
    intro b c r
    have h := ((hasDerivAt_id r).const_mul b).add
      ((((hasDerivAt_id r).pow 2).const_mul c).div_const 2)
    refine h.congr_deriv ?_
    simp; ring
  refine ⟨fun i z => x z i, fun i z => u z i, fun i => ⟨congrFun x0 i, congrFun u0 i⟩,
    fun z hz i => ⟨(comp z hz i).1, (comp z hz i).2, fun j hij =>
      arrow_of_a_change q d _ (law z hz).2.2 i j hij⟩,
    fun z hz i => ⟨slow z hz i, ?_, fun j hij => ?_⟩,
    fun t ht i a => ⟨congrFun (real t ht).1 (i, a), congrFun (real t ht).2 (i, a)⟩⟩
  · have g := growth (fun z => x z i) (fun z => u z i) R (fun z hz => (comp z hz i).1)
      _ _ (by simp) (quad ‖v i‖ (A i)) (fun z hz => by
        calc ‖u z i‖ = ‖lift (v i) + (u z i - lift (v i))‖ := by rw [add_sub_cancel]
          _ ≤ _ := (norm_add_le _ _).trans (add_le_add (lift_norm _).le (slow z hz i))) z hz
    simpa only [x0] using g
  · have g := growth (fun z => x z j - x z i) (fun z => u z j - u z i) R
      (fun z hz => (comp z hz j).1.sub (comp z hz i).1)
      _ _ (by simp) (quad (w i j) (A i + A j)) (fun z hz => by
        have e : u z j - u z i
            = lift (v j - v i) + ((u z j - lift (v j)) - (u z i - lift (v i))) := by
          rw [← lift_sub]; abel
        rw [e]
        refine (norm_add_le _ _).trans ?_
        have a := (norm_sub_le (u z j - lift (v j)) (u z i - lift (v i))).trans
          (add_le_add (slow z hz j) (slow z hz i))
        have b := hw i j hij
        rw [lift_norm]
        linarith) z hz
    simpa only [x0, lift_sub] using g

/-- The power series of a function at 0. -/
noncomputable def taylor (f : ℂ → ℂ) : PowerSeries ℂ :=
  PowerSeries.mk fun n => iteratedDeriv n f 0 / n.factorial

/-- The series of a product is the product of the series. -/
theorem taylor_of_a_product (f g : ℂ → ℂ) (hf : AnalyticAt ℂ f 0) (hg : AnalyticAt ℂ g 0) :
    taylor (fun z => f z * g z) = taylor f * taylor g := by
  ext n
  rw [PowerSeries.coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  simp only [taylor, PowerSeries.coeff_mk]
  rw [iteratedDeriv_fun_mul hf.contDiffAt hg.contDiffAt, Finset.sum_div]
  refine Finset.sum_congr rfl fun i hi => ?_
  have hi : i ≤ n := Nat.lt_succ_iff.mp (Finset.mem_range.mp hi)
  have c := Nat.choose_mul_factorial_mul_factorial hi
  have c : (n.choose i : ℂ) * i.factorial * (n - i).factorial = n.factorial := by exact_mod_cast c
  have a : (i.factorial : ℂ) ≠ 0 := by exact_mod_cast i.factorial_ne_zero
  have b : ((n - i).factorial : ℂ) ≠ 0 := by exact_mod_cast (n - i).factorial_ne_zero
  have d : (n.choose i : ℂ) ≠ 0 := by exact_mod_cast (Nat.choose_pos hi).ne'
  rw [← c]
  field_simp

/-- Functions that agree near 0 have the same series. -/
theorem taylor_of_equal (f g : ℂ → ℂ) (h : f =ᶠ[nhds 0] g) : taylor f = taylor g := by
  ext n
  simp only [taylor, PowerSeries.coeff_mk]
  rw [h.iteratedDeriv_eq n]

/-- The series of a derivative. -/
theorem taylor_of_a_derivative (f : ℂ → ℂ) (n : ℕ) :
    (taylor f).coeff (n + 1) = (taylor (deriv f)).coeff n / (n + 1) := by
  simp only [taylor, PowerSeries.coeff_mk]
  rw [iteratedDeriv_succ', Nat.factorial_succ]
  push_cast
  have : (n.factorial : ℂ) ≠ 0 := by exact_mod_cast n.factorial_ne_zero
  have : (n : ℂ) + 1 ≠ 0 := by exact_mod_cast n.succ_ne_zero
  field_simp

/-- The series of a sum. -/
theorem taylor_of_a_sum {ι : Type*} (s : Finset ι) (f : ι → ℂ → ℂ)
    (h : ∀ i ∈ s, AnalyticAt ℂ (f i) 0) :
    taylor (fun z => ∑ i ∈ s, f i z) = ∑ i ∈ s, taylor (f i) := by
  ext n
  rw [map_sum]
  simp only [taylor, PowerSeries.coeff_mk]
  rw [iteratedDeriv_fun_sum fun i hi => (h i hi).contDiffAt, Finset.sum_div]

/-- The series of a difference. -/
theorem taylor_of_a_difference (f g : ℂ → ℂ) (hf : AnalyticAt ℂ f 0) (hg : AnalyticAt ℂ g 0) :
    taylor (fun z => f z - g z) = taylor f - taylor g := by
  ext n
  rw [map_sub]
  simp only [taylor, PowerSeries.coeff_mk]
  rw [iteratedDeriv_fun_sub hf.contDiffAt hg.contDiffAt, sub_div]

/-- The series of a multiple. -/
theorem taylor_of_a_multiple (c : ℂ) (f : ℂ → ℂ) (n : ℕ) :
    (taylor (fun z => c * f z)).coeff n = c * (taylor f).coeff n := by
  simp only [taylor, PowerSeries.coeff_mk]
  rw [iteratedDeriv_const_mul_field, mul_div_assoc]

/-- A function that is real at real times has a real power series. -/
theorem taylor_is_real (R : ℝ) (hR : 0 < R) (n : ℕ) : ∀ f : ℂ → ℂ,
    DifferentiableOn ℂ f (ball 0 R) → (∀ t : ℝ, (t : ℂ) ∈ ball (0 : ℂ) R → (f t).im = 0) →
    ((taylor f).coeff n).im = 0 := by
  have main : ∀ n, ∀ f : ℂ → ℂ, DifferentiableOn ℂ f (ball 0 R) →
      (∀ t : ℝ, (t : ℂ) ∈ ball (0 : ℂ) R → (f t).im = 0) → (iteratedDeriv n f 0).im = 0 := by
    intro n
    induction n with
    | zero => intro f _ h; simpa using h 0 (by simpa using hR)
    | succ n ih =>
      intro f hf h
      rw [iteratedDeriv_succ']
      refine ih _ (hf.deriv isOpen_ball) fun t ht => ?_
      have d := (hf.differentiableAt (isOpen_ball.mem_nhds ht)).hasDerivAt
      have l := d.scomp t (Complex.ofRealCLM.hasDerivAt (x := t))
      simp only [Complex.ofRealCLM_apply, Complex.ofReal_one, one_smul] at l
      have i := Complex.imCLM.hasFDerivAt.comp_hasDerivAt t l
      have z : HasDerivAt (fun _ : ℝ => (0 : ℝ)) 0 t := hasDerivAt_const _ _
      refine i.unique (z.congr_of_eventuallyEq ?_)
      have o : IsOpen {s : ℝ | (s : ℂ) ∈ ball (0 : ℂ) R} :=
        isOpen_ball.preimage Complex.continuous_ofReal
      filter_upwards [o.mem_nhds ht] with s hs using h s hs
  intro f hf h
  simp only [taylor, PowerSeries.coeff_mk]
  rw [← Complex.ofReal_natCast, Complex.div_ofReal_im, main n f hf h, zero_div]

/-- The real series of such a function, with coefficient `n` times `h ^ n`. -/
noncomputable def series (h : ℝ) (f : ℂ → ℂ) : PowerSeries ℝ :=
  PowerSeries.mk fun n => ((taylor f).coeff n).re * h ^ n

/-- The coefficients of `series` are those of `f`, times `h ^ n`, if `f` is real. -/
theorem series_is {R : ℝ} (hR : 0 < R) (h : ℝ) (f : ℂ → ℂ) (hf : DifferentiableOn ℂ f (ball 0 R))
    (real : ∀ t : ℝ, (t : ℂ) ∈ ball (0 : ℂ) R → (f t).im = 0) :
    PowerSeries.map Complex.ofRealHom (series h f) = PowerSeries.rescale (h : ℂ) (taylor f) := by
  ext n
  have i := taylor_is_real R hR n f hf real
  rw [PowerSeries.coeff_map, PowerSeries.coeff_rescale]
  simp only [series, PowerSeries.coeff_mk, Complex.ofRealHom_eq_coe]
  push_cast
  rw [mul_comm]
  congr 1
  exact Complex.ext rfl (by simp [i])

/-- Two series of real numbers are equal if they are equal as complex ones. -/
theorem series_is_one_to_one (A B : PowerSeries ℝ)
    (h : PowerSeries.map Complex.ofRealHom A = PowerSeries.map Complex.ofRealHom B) : A = B := by
  ext n
  have := congrArg (PowerSeries.coeff n) h
  rw [PowerSeries.coeff_map, PowerSeries.coeff_map] at this
  exact Complex.ofReal_injective this

/-- The rule of `_series`: the next coefficient is that of the derivative, times `h / (n + 1)`. -/
theorem series_of_a_derivative (h R : ℝ) (hR : 0 < R) (f g : ℂ → ℂ)
    (d : ∀ z ∈ ball (0 : ℂ) R, HasDerivAt f (g z) z) (n : ℕ) :
    (series h f).coeff (n + 1) = (series h g).coeff n * h / (n + 1) := by
  have e : taylor (deriv f) = taylor g := taylor_of_equal _ _ (by
    filter_upwards [isOpen_ball.mem_nhds (mem_ball_self hR)] with z hz using (d z hz).deriv)
  simp only [series, PowerSeries.coeff_mk]
  rw [taylor_of_a_derivative, e]
  have c : ((n : ℂ) + 1) = ((n + 1 : ℝ) : ℂ) := by push_cast; rfl
  rw [c, Complex.div_ofReal_re, pow_succ]
  ring

/-- The motion in the disc has the series that `Newton` describes, and it is real. -/
theorem a_motion_has_the_series_of_newton {m : ℕ} (p : Fin 3 → ℝ) (h R : ℝ) (hR : 0 < R)
    (x u : Fin 3 → ℂ → EuclideanSpace ℂ (Fin m))
    (law : ∀ z ∈ ball (0 : ℂ) R, ∀ i, HasDerivAt (x i) (u i z) z ∧
      HasDerivAt (u i) (∑ j ∈ Finset.univ.erase i, (p j : ℂ) • cpull (x j z - x i z)) z)
    (apart : ∀ z ∈ ball (0 : ℂ) R, ∀ i j, i ≠ j → 0 < (∑ a, (x j z - x i z) a ^ 2).re)
    (real : ∀ t : ℝ, (t : ℂ) ∈ ball (0 : ℂ) R → ∀ i a, (x i t a).im = 0 ∧ (u i t a).im = 0) :
    ∃ N : Newton m p h, (∀ i a n, N.Q i a n = (series h fun z => x i z a).coeff n) ∧
      ∀ i a n, N.V i a n = (series h fun z => u i z a).coeff n := by
  have B0 : (0 : ℂ) ∈ ball (0 : ℂ) R := mem_ball_self hR
  have part : ∀ (f : ℂ → EuclideanSpace ℂ (Fin m)) (f' : EuclideanSpace ℂ (Fin m)) (z : ℂ) a,
      HasDerivAt f f' z → HasDerivAt (fun z => f z a) (f' a) z := fun f f' z a hf =>
    (EuclideanSpace.proj a : EuclideanSpace ℂ (Fin m) →L[ℂ] ℂ).hasFDerivAt.comp_hasDerivAt z hf
  have dx : ∀ i a, ∀ z ∈ ball (0 : ℂ) R, HasDerivAt (fun z => x i z a) (u i z a) z :=
    fun i a z hz => part _ _ z a (law z hz i).1
  let c : Fin 3 → Fin 3 → ℂ → ℂ := fun i j z =>
    (∑ a, (x j z - x i z) a ^ 2) ^ (-(3 / 2 : ℝ) : ℂ)
  let s : Fin 3 → Fin 3 → ℂ → ℂ := fun i j z => ∑ a, (x j z - x i z) a ^ 2
  let g : Fin 3 → Fin m → ℂ → ℂ := fun i a z =>
    ∑ j ∈ Finset.univ.erase i, (p j : ℂ) * ((x j z a - x i z a) * c i j z)
  have du : ∀ i a, ∀ z ∈ ball (0 : ℂ) R, HasDerivAt (fun z => u i z a) (g i a z) z := by
    intro i a z hz
    convert part _ _ z a (law z hz i).2 using 1
    simp only [g, c, cpull, WithLp.ofLp_sum, Finset.sum_apply, PiLp.smul_apply, smul_eq_mul,
      PiLp.sub_apply]
    exact Finset.sum_congr rfl fun j _ => by ring
  have Dx : ∀ i a, DifferentiableOn ℂ (fun z => x i z a) (ball 0 R) := fun i a z hz =>
    (dx i a z hz).differentiableAt.differentiableWithinAt
  have Du : ∀ i a, DifferentiableOn ℂ (fun z => u i z a) (ball 0 R) := fun i a z hz =>
    (du i a z hz).differentiableAt.differentiableWithinAt
  have Da : ∀ i j a, DifferentiableOn ℂ (fun z => x j z a - x i z a) (ball 0 R) := fun i j a =>
    (Dx j a).sub (Dx i a)
  have Ds : ∀ i j, DifferentiableOn ℂ (s i j) (ball 0 R) := fun i j =>
    DifferentiableOn.fun_sum fun a _ => (Da i j a).pow 2
  have Dc : ∀ i j, i ≠ j → DifferentiableOn ℂ (c i j) (ball 0 R) := fun i j hij =>
    (Ds i j).cpow_const fun z hz => Or.inl (apart z hz i j hij)
  have an : ∀ f : ℂ → ℂ, DifferentiableOn ℂ f (ball 0 R) → AnalyticAt ℂ f 0 := fun f hf =>
    hf.analyticAt (isOpen_ball.mem_nhds B0)
  have Rs : ∀ i j, ∀ t : ℝ, (t : ℂ) ∈ ball (0 : ℂ) R →
      s i j t = ((∑ a, ((x j t a).re - (x i t a).re) ^ 2 : ℝ) : ℂ) := by
    intro i j t ht
    simp only [s]
    push_cast
    refine Finset.sum_congr rfl fun a _ => ?_
    have e : ∀ i, x i t a = ((x i t a).re : ℂ) := fun i =>
      Complex.ext rfl (by simp [(real t ht i a).1])
    rw [PiLp.sub_apply, ← e, ← e]
  have Rc : ∀ i j, ∀ t : ℝ, (t : ℂ) ∈ ball (0 : ℂ) R → (c i j t) =
      (((∑ a, ((x j t a).re - (x i t a).re) ^ 2 : ℝ) ^ (-(3 / 2) : ℝ) : ℝ) : ℂ) := by
    intro i j t ht
    rw [Complex.ofReal_cpow (Finset.sum_nonneg fun a _ => sq_nonneg _), ← Rs i j t ht]
    simp only [c, s, Complex.ofReal_neg]
  -- The same equations for the series.
  let X : Fin 3 → Fin m → PowerSeries ℝ := fun i a => series h fun z => x i z a
  have up1 := fun i a => series_is hR h _ (Dx i a) fun t ht => (real t ht i a).1
  have up2 := fun i j => series_is hR h _ (Ds i j) fun t ht => by
    rw [Rs i j t ht]; exact Complex.ofReal_im _
  have up3 := fun i j (hij : i ≠ j) => series_is hR h _ (Dc i j hij) fun t ht => by
    rw [Rc i j t ht]; exact Complex.ofReal_im _
  have eq1 : ∀ i j, series h (s i j) = ∑ a, (X j a - X i a) * (X j a - X i a) := by
    intro i j
    refine series_is_one_to_one _ _ ?_
    rw [up2 i j, map_sum]
    have e : s i j = fun z => ∑ a, (x j z a - x i z a) * (x j z a - x i z a) := by
      funext z; simp only [s, PiLp.sub_apply, pow_two]
    have sum := taylor_of_a_sum Finset.univ
      (fun a z => (x j z a - x i z a) * (x j z a - x i z a))
      fun a _ => an _ ((Da i j a).mul (Da i j a))
    rw [e, sum, map_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [taylor_of_a_product _ _ (an _ (Da i j a)) (an _ (Da i j a)),
      taylor_of_a_difference _ _ (an _ (Dx j a)) (an _ (Dx i a)), map_mul, map_mul, map_sub,
      map_sub, up1, up1]
  have eq2 : ∀ i j, i ≠ j → series h (c i j) ^ 2 * series h (s i j) ^ 3 = 1 := by
    intro i j hij
    refine series_is_one_to_one _ _ ?_
    have Ac := an _ (Dc i j hij)
    have As := an _ (Ds i j)
    rw [map_mul, map_pow, map_pow, up2 i j, up3 i j hij, ← map_pow, ← map_pow, ← map_mul, map_one]
    have e : taylor (c i j) ^ 2 * taylor (s i j) ^ 3 = taylor fun _ => 1 := by
      have c2 := taylor_of_a_product _ _ Ac Ac
      have s2 := taylor_of_a_product _ _ As As
      have As2 : AnalyticAt ℂ (fun z => s i j z * s i j z) 0 := As.mul As
      have Ac2 : AnalyticAt ℂ (fun z => c i j z * c i j z) 0 := Ac.mul Ac
      have s3 := taylor_of_a_product _ _ As2 As
      have As3 : AnalyticAt ℂ (fun z => s i j z * s i j z * s i j z) 0 := As2.mul As
      have all := taylor_of_a_product _ _ Ac2 As3
      rw [pow_two, pow_succ, pow_two, ← c2, ← s2, ← s3, ← all]
      refine taylor_of_equal _ _ ?_
      filter_upwards [isOpen_ball.mem_nhds B0] with z hz
      have nz : s i j z ≠ 0 := by
        intro h0
        have := apart z hz i j hij
        simp only [s] at h0
        rw [h0] at this
        simp at this
      have e : c i j z * c i j z = (s i j z ^ 3)⁻¹ := by
        change s i j z ^ (-(3 / 2 : ℝ) : ℂ) * s i j z ^ (-(3 / 2 : ℝ) : ℂ) = _
        rw [← Complex.cpow_add _ _ nz, ← Complex.cpow_natCast, ← Complex.cpow_neg]
        congr 1
        push_cast
        ring
      rw [e]
      field_simp
    rw [e]
    have one : taylor (fun _ => 1) = 1 := by
      ext n
      rw [PowerSeries.coeff_one]
      simp only [taylor, PowerSeries.coeff_mk]
      rcases n with _ | n
      · simp
      · simp [iteratedDeriv_const]
    rw [one, map_one]
  have eq3 : ∀ i a, series h (g i a) = ∑ j ∈ Finset.univ.erase i,
      PowerSeries.C (p j) * ((X j a - X i a) * series h (c i j)) := by
    intro i a
    have Dp : ∀ j ∈ Finset.univ.erase i, DifferentiableOn ℂ
        (fun z => (x j z a - x i z a) * c i j z) (ball 0 R) := fun j hj =>
      (Da i j a).mul (Dc i j (Finset.ne_of_mem_erase hj).symm)
    have Dq : ∀ j ∈ Finset.univ.erase i, DifferentiableOn ℂ
        (fun z => (p j : ℂ) * ((x j z a - x i z a) * c i j z)) (ball 0 R) := fun j hj =>
      (Dp j hj).const_mul _
    have Dg : DifferentiableOn ℂ (g i a) (ball 0 R) := DifferentiableOn.fun_sum Dq
    have im : ∀ t : ℝ, (t : ℂ) ∈ ball (0 : ℂ) R → (g i a t).im = 0 := by
      intro t ht
      simp only [g, Complex.im_sum]
      refine Finset.sum_eq_zero fun j _ => ?_
      rw [Complex.im_ofReal_mul, Rc i j t ht, Complex.im_mul_ofReal, Complex.sub_im,
        (real t ht j a).1, (real t ht i a).1]
      ring
    refine series_is_one_to_one _ _ ?_
    rw [series_is hR h _ Dg im, map_sum]
    have e : taylor (g i a) = _ := taylor_of_a_sum _ _ fun j hj => an _ (Dq j hj)
    rw [e, map_sum]
    refine Finset.sum_congr rfl fun j hj => ?_
    have hij := (Finset.ne_of_mem_erase hj).symm
    have k : taylor (fun z => (p j : ℂ) * ((x j z a - x i z a) * c i j z))
        = PowerSeries.C (p j : ℂ) * taylor (fun z => (x j z a - x i z a) * c i j z) := by
      ext n; rw [taylor_of_a_multiple, PowerSeries.coeff_C_mul]
    rw [k, taylor_of_a_product _ _ (an _ (Da i j a)) (an _ (Dc i j hij)),
      taylor_of_a_difference _ _ (an _ (Dx j a)) (an _ (Dx i a)), map_mul, map_mul, map_mul,
      map_mul, map_sub, map_sub, up1, up1, up3 i j hij]
    congr 1
    ext n
    rcases n with _ | n <;> simp [PowerSeries.coeff_C]
  have swap : ∀ i j, c (min i j) (max i j) = c i j := by
    intro i j
    rcases le_total i j with l | l
    · rw [min_eq_left l, max_eq_right l]
    · rw [min_eq_right l, max_eq_left l]
      funext z
      simp only [c, PiLp.sub_apply]
      congr 1
      exact Finset.sum_congr rfl fun a _ => by ring
  refine ⟨{
    Q := fun i a n => (X i a).coeff n
    V := fun i a n => (series h fun z => u i z a).coeff n
    S := fun i j => series h (s i j)
    W := fun i j => series h (c i j)
    square := fun i j _ n => ?_
    cube := fun i j hij => ⟨eq2 i j hij.ne, ?_⟩
    place := fun i a n => series_of_a_derivative h R hR _ _ (dx i a) n
    speed := fun i a n => ?_ }, fun _ _ _ => rfl, fun _ _ _ => rfl⟩
  · rw [eq1, map_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [PowerSeries.coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
    simp only [map_sub]
  · have pos : 0 < (c i j 0).re := by
      have r := Rc i j 0 (by simpa using hR)
      have q := apart 0 B0 i j hij.ne
      have e := Rs i j 0 (by simpa using hR)
      simp only [Complex.ofReal_zero] at r e
      have e : (∑ a, (x j 0 - x i 0) a ^ 2) = _ := e
      rw [e, Complex.ofReal_re] at q
      rw [r, Complex.ofReal_re]
      exact Real.rpow_pos_of_pos q _
    simpa [series, taylor] using pos
  · rw [series_of_a_derivative h R hR _ _ (du i a) n, eq3, map_sum]
    congr 2
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [PowerSeries.coeff_C_mul, PowerSeries.coeff_mul,
      Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk, swap]
    simp only [map_sub]

/-- The real part of a complex arrow. -/
noncomputable def real_part {m : ℕ} (w : EuclideanSpace ℂ (Fin m)) : EuclideanSpace ℝ (Fin m) :=
  WithLp.toLp 2 fun a => (w a).re

/-- The real part of a path has the real part of its derivative, at real times. -/
theorem real_part_of_a_derivative {m : ℕ} (f : ℂ → EuclideanSpace ℂ (Fin m))
    (f' : EuclideanSpace ℂ (Fin m)) (t : ℝ) (h : HasDerivAt f f' (t : ℂ)) :
    HasDerivAt (fun t : ℝ => real_part (f t)) (real_part f') t := by
  have l := h.scomp t (Complex.ofRealCLM.hasDerivAt (x := t))
  simp only [Complex.ofRealCLM_apply, Complex.ofReal_one, one_smul] at l
  have c : HasDerivAt (fun (t : ℝ) (a : Fin m) => (f t a).re) (fun a => (f' a).re) t := by
    refine hasDerivAt_pi.mpr fun a => ?_
    exact (Complex.reCLM.comp ((EuclideanSpace.proj a :
      EuclideanSpace ℂ (Fin m) →L[ℂ] ℂ).restrictScalars ℝ)).hasFDerivAt.comp_hasDerivAt t l
  exact (PiLp.hasFDerivAt_toLp (𝕜 := ℝ) (E := fun _ : Fin m => ℝ) 2 _).comp_hasDerivAt t c

/-- The real part is not longer than the whole. -/
theorem real_part_is_shorter {m : ℕ} (w : EuclideanSpace ℂ (Fin m)) : ‖real_part w‖ ≤ ‖w‖ := by
  rw [EuclideanSpace.norm_eq, EuclideanSpace.norm_eq]
  refine Real.sqrt_le_sqrt (Finset.sum_le_sum fun a _ => ?_)
  exact pow_le_pow_left₀ (norm_nonneg _) (Complex.abs_re_le_norm _) 2

/-- For real arrows, the pull in complex time is the pull. -/
theorem cpull_is_pull {m : ℕ} (r : EuclideanSpace ℝ (Fin m)) : cpull (lift r) = lift (pull r) := by
  have s : ∑ a, lift r a ^ 2 = ((‖r‖ ^ 2 : ℝ) : ℂ) := by
    rw [EuclideanSpace.norm_sq_eq]
    push_cast
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [← Complex.ofReal_pow, Real.norm_eq_abs, sq_abs]
    simp [lift]
  have e : (‖r‖ ^ 2) ^ (-(3 / 2) : ℝ) = (‖r‖ ^ 3)⁻¹ := by
    rw [Real.rpow_neg (by positivity), ← Real.rpow_natCast ‖r‖ 2, ← Real.rpow_mul (norm_nonneg _),
      ← Real.rpow_natCast ‖r‖ 3]
    norm_num
  ext a
  simp only [cpull, PiLp.smul_apply, smul_eq_mul]
  rw [s, ← Complex.ofReal_neg, ← Complex.ofReal_cpow (by positivity), e]
  simp [lift, pull]

/-- What is real is its own real part. -/
theorem lift_of_the_real_part {m : ℕ} (w : EuclideanSpace ℂ (Fin m)) (h : ∀ a, (w a).im = 0) :
    lift (real_part w) = w := by
  ext a; exact Complex.ext rfl (by simp [lift, h a])

/-- And `lift` is undone by `real_part`. -/
theorem real_part_of_lift {m : ℕ} (r : EuclideanSpace ℝ (Fin m)) : real_part (lift r) = r := by
  ext a; simp [real_part, lift]

/-- `real_part` keeps differences. -/
theorem real_part_sub {m : ℕ} (a b : EuclideanSpace ℂ (Fin m)) :
    real_part (a - b) = real_part a - real_part b := by
  ext k; simp [real_part]

/-- The motion in the disc, at real times, is a motion by Newton's law. -/
theorem the_real_motion_moves {m : ℕ} (p : Fin 3 → ℝ) (R T : ℝ) (hT : T < R)
    (x u : Fin 3 → ℂ → EuclideanSpace ℂ (Fin m))
    (law : ∀ z ∈ ball (0 : ℂ) R, ∀ i, HasDerivAt (x i) (u i z) z ∧
      HasDerivAt (u i) (∑ j ∈ Finset.univ.erase i, (p j : ℂ) • cpull (x j z - x i z)) z)
    (real : ∀ t : ℝ, (t : ℂ) ∈ ball (0 : ℂ) R → ∀ i a, (x i t a).im = 0 ∧ (u i t a).im = 0) :
    Moves p (fun i t => real_part (x i t)) (fun i t => real_part (u i t)) T := by
  intro i t ht
  have tb : (t : ℂ) ∈ ball (0 : ℂ) R := by
    rw [mem_ball_zero_iff, Complex.norm_real, Real.norm_of_nonneg ht.1]; exact ht.2.trans_lt hT
  have l := law t tb i
  refine ⟨(real_part_of_a_derivative _ _ t l.1).hasDerivWithinAt, ?_⟩
  have d := (real_part_of_a_derivative _ _ t l.2).hasDerivWithinAt (s := Icc 0 T)
  convert d using 1
  ext a
  simp only [real_part, WithLp.ofLp_sum, Finset.sum_apply, PiLp.smul_apply, smul_eq_mul,
    Complex.re_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  have e : cpull (x j t - x i t) = lift (pull (real_part (x j t) - real_part (x i t))) := by
    rw [← cpull_is_pull, ← real_part_sub, lift_of_the_real_part]
    intro a; simp [(real t tb j a).1, (real t tb i a).1]
  rw [e, Complex.re_ofReal_mul]
  simp [lift, real_part]

/-- One direction of a coefficient is the coefficient of that direction. -/
theorem part_of_a_coefficient {m : ℕ} (f : ℂ → EuclideanSpace ℂ (Fin m)) (hf : AnalyticAt ℂ f 0)
    (a : Fin m) (n : ℕ) : iteratedDeriv n (fun z => f z a) 0 = iteratedDeriv n f 0 a := by
  have c := (EuclideanSpace.proj a : EuclideanSpace ℂ (Fin m) →L[ℂ] ℂ).iteratedFDeriv_comp_left
    (f := f) (x := 0) (n := n) (i := n) hf.contDiffAt le_rfl
  rw [iteratedDeriv_eq_iteratedFDeriv, iteratedDeriv_eq_iteratedFDeriv]
  have e : (fun z => f z a) = (EuclideanSpace.proj a : EuclideanSpace ℂ (Fin m) →L[ℂ] ℂ) ∘ f := rfl
  rw [e, c]
  rfl

/-- The end of a step, as the first terms of the series and a small rest. -/
theorem the_end_is_the_series_and_a_rest {m : ℕ} (f : ℂ → EuclideanSpace ℂ (Fin m)) (R M t : ℝ)
    (hR : 0 < R) (hf : DifferentiableOn ℂ f (ball 0 R)) (hM : ∀ z ∈ ball (0 : ℂ) R, ‖f z - f 0‖ ≤ M)
    (t0 : 0 ≤ t) (ht : t ≤ R / 4) (n : ℕ) :
    √(∑ a, (real_part (f t) a
      - ∑ k ∈ Finset.range (n + 1), (series t fun z => f z a).coeff k) ^ 2)
      ≤ M * (1 / 4) ^ (n + 1) * (4 / 3) := by
  have r := (a_rest_of_a_series_is_small f R M hR hf hM).2 t
    (by rwa [Complex.norm_real, Real.norm_of_nonneg t0]) n
  refine le_trans ?_ r
  have an : AnalyticAt ℂ f 0 := hf.analyticAt (isOpen_ball.mem_nhds (mem_ball_self hR))
  set w := f t - ∑ k ∈ Finset.range (n + 1),
    (t : ℂ) ^ k • ((k.factorial : ℂ)⁻¹) • iteratedDeriv k f 0 with hw
  have e : √(∑ a, (real_part (f t) a
      - ∑ k ∈ Finset.range (n + 1), (series t fun z => f z a).coeff k) ^ 2) = ‖real_part w‖ := by
    rw [EuclideanSpace.norm_eq]
    congr 1
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Real.norm_eq_abs, sq_abs]
    congr 1
    simp only [hw, real_part, PiLp.sub_apply, WithLp.ofLp_sum, Finset.sum_apply, PiLp.smul_apply,
      smul_eq_mul, Complex.sub_re, Complex.re_sum]
    congr 1
    refine Finset.sum_congr rfl fun k _ => ?_
    simp only [series, taylor, PowerSeries.coeff_mk]
    rw [part_of_a_coefficient f an a k, ← Complex.ofReal_pow, Complex.re_ofReal_mul,
      inv_mul_eq_div, mul_comm]
  rw [e]
  exact real_part_is_shorter w

/-- `weighted` is the length of one long arrow. -/
theorem weighted_is_a_length {m : ℕ} (p : Fin 3 → ℝ) (hp : ∀ i, 0 ≤ p i)
    (d : Fin 3 → EuclideanSpace ℝ (Fin m)) : weighted p d =
      ‖(WithLp.toLp 2 fun i => √(p i) • d i :
        PiLp 2 fun _ : Fin 3 => EuclideanSpace ℝ (Fin m))‖ := by
  rw [PiLp.norm_eq_of_L2, weighted]
  congr 1
  refine Finset.sum_congr rfl fun i _ => ?_
  simp only
  rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, Real.sq_sqrt (hp i)]

/-- So it obeys the rule of the triangle. -/
theorem weighted_triangle {m : ℕ} (p : Fin 3 → ℝ) (hp : ∀ i, 0 ≤ p i)
    (c d : Fin 3 → EuclideanSpace ℝ (Fin m)) :
    weighted p (fun i => c i + d i) ≤ weighted p c + weighted p d := by
  rw [weighted_is_a_length p hp, weighted_is_a_length p hp, weighted_is_a_length p hp]
  refine le_trans (le_of_eq ?_) (norm_add_le _ _)
  congr 1
  ext i a
  simp [mul_add]

/-- Whole numbers of 2^-bits, as an arrow. -/
noncomputable def exact_arrow {m : ℕ} (bits : ℕ) (x : Fin m → ℤ) : EuclideanSpace ℝ (Fin m) :=
  WithLp.toLp 2 fun a => (x a : ℝ) / 2 ^ bits

/-- The arrow between two exact places. -/
theorem exact_arrow_sub {m : ℕ} (bits : ℕ) (x y : Fin m → ℤ) :
    exact_arrow bits x - exact_arrow bits y = exact_arrow bits fun a => x a - y a := by
  ext a; simp [exact_arrow, sub_div]

/-- Its length, as `_plan` rounds it. -/
theorem length_of_an_exact_arrow {m : ℕ} (fine down : ℕ) (x : Fin m → ℤ) :
    (near down x : ℝ) / 2 ^ fine ≤ ‖exact_arrow (fine + down) x‖ ∧
      ‖exact_arrow (fine + down) x‖ ≤ ((near down x + 2 : ℤ) : ℝ) / 2 ^ fine := by
  have e : ‖exact_arrow (fine + down) x‖ = √(∑ a, (x a / 2 ^ (fine + down) : ℝ) ^ 2) := by
    rw [EuclideanSpace.norm_eq]
    congr 1
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Real.norm_eq_abs, sq_abs]
    rfl
  rw [e]
  exact a_distance_is_rounded_down fine down x

/-- If a share is not below 0, nor is its top. -/
theorem top_of_a_share (n : ℤ) (F : ℝ) (hF : 0 < F) (h : 0 ≤ (n : ℝ) / F) : 0 ≤ n := by
  have := (le_div_iff₀ hF).mp h
  rw [zero_mul] at this
  exact_mod_cast this

/-- The bounds on pulls in `_plan`, for body `i`. -/
def plan_pull (fine : ℕ) (top bottom : Fin 3 → ℤ) (n : Fin 3 → Fin 3 → ℤ) (i : Fin 3) : ℤ :=
  ∑ j ∈ Finset.univ.erase i, round_up (top j * 432 * 2 ^ (3 * fine)) (bottom j * 100 * n i j ^ 2)

/-- `turn` and `moved` in `step`: how much a velocity and a place change within the reach. -/
def turn (fine : ℕ) (pulls rch : ℤ) : ℤ := round_up (pulls * rch) (2 ^ fine)
/-- `moved` in `step`: the greatest change of a place within `reach`. -/
def moved (fine : ℕ) (pace pulls rch : ℤ) : ℤ :=
  round_up ((pace + turn fine pulls rch) * rch) (2 ^ fine)

/-- `place_errors` and `speed_errors` in `step`, from what is cut off and the errors `e`. -/
def end_error {m : ℕ} (down order : ℕ) (change : ℤ) (e : Fin m → ℕ → ℤ) : ℤ :=
  2 * (change + 1) * 2 ^ down / 2 ^ (2 * order + 2) + 1
    + ∑ a, (∑ k ∈ Finset.range (order + 1), e a k + 1)

/-- The motion that starts at exactly the numbers held: how it ends, and how little it moves. -/
theorem the_motion_from_the_numbers {m fine down shift order : ℕ} (X Y : Fin 3 → Fin m → ℤ)
    (top bottom : Fin 3 → ℤ) (ht : ∀ i, 0 < top i) (hb : ∀ i, 0 < bottom i) (rch step step' : ℤ)
    (n : Fin 3 → Fin 3 → ℤ) (hn : ∀ i j, n i j = near down fun a => X j a - X i a)
    (n0 : ∀ i j, i ≠ j → 0 < n i j) (step0 : 0 < step) (hstep : 4 * step ≤ rch)
    (same : (step' : ℝ) / 2 ^ shift = step / 2 ^ fine)
    (hr : ∀ i j, i ≠ j → rch ≤ reach fine (near down (fun a => Y j a - Y i a) + 2)
      (plan_pull fine top bottom n i + plan_pull fine top bottom n j) (n i j))
    (C : Worked m (fine + down) shift order step' top bottom)
    (startq : ∀ i a, C.q i a 0 = X i a ∧ C.eq i a 0 = 0)
    (startv : ∀ i a, C.v i a 0 = Y i a ∧ C.ev i a 0 = 0) :
    ∃ y u : Fin 3 → ℝ → EuclideanSpace ℝ (Fin m),
      Moves (fun i => (top i / bottom i : ℝ)) y u (step / 2 ^ fine) ∧
      (∀ i, y i 0 = exact_arrow (fine + down) (X i) ∧ u i 0 = exact_arrow (fine + down) (Y i)) ∧
      (∀ i j, i ≠ j → ∀ t ∈ Icc (0 : ℝ) (step / 2 ^ fine),
        ‖(y j t - y i t) - (y j 0 - y i 0)‖ ≤ n i j / 2 ^ fine / 16) ∧
      ∀ i, 2 ^ (fine + down) * ‖y i (step / 2 ^ fine)
            - exact_arrow (fine + down) fun a => ∑ k ∈ Finset.range (order + 1), C.q i a k‖
          ≤ end_error down order (moved fine (near down (Y i) + 2)
            (plan_pull fine top bottom n i) rch) (C.eq i) ∧
        2 ^ (fine + down) * ‖u i (step / 2 ^ fine)
            - exact_arrow (fine + down) fun a => ∑ k ∈ Finset.range (order + 1), C.v i a k‖
          ≤ end_error down order (turn fine (plan_pull fine top bottom n i) rch) (C.ev i) := by
  set F : ℝ := 2 ^ fine with hF
  have F0 : 0 < F := by positivity
  set p : Fin 3 → ℝ := fun i => (top i / bottom i : ℝ) with hp
  have b0 : ∀ i, (0 : ℝ) < bottom i := fun i => by exact_mod_cast hb i
  have t0 : ∀ i, (0 : ℝ) < top i := fun i => by exact_mod_cast ht i
  have p0 : ∀ i, 0 ≤ p i := fun i => (div_pos (t0 i) (b0 i)).le
  have step0' : (0 : ℝ) < step := by exact_mod_cast step0
  have rch0 : 0 < rch := by linarith
  have rch0' : (0 : ℝ) < rch := by exact_mod_cast rch0
  set T : ℝ := step / F with hT
  set R : ℝ := rch / F with hR
  have T0 : 0 < T := by positivity
  have R0 : 0 < R := by positivity
  have TR : T ≤ R / 4 := by
    have : (4 : ℝ) * step ≤ rch := by exact_mod_cast hstep
    rw [hT, hR, div_div, mul_comm F 4, ← div_div]
    gcongr
    linarith
  let Q : Fin 3 → EuclideanSpace ℝ (Fin m) := fun i => exact_arrow (fine + down) (X i)
  let V : Fin 3 → EuclideanSpace ℝ (Fin m) := fun i => exact_arrow (fine + down) (Y i)
  set A : Fin 3 → ℤ := plan_pull fine top bottom n with hA
  have A1 : ∀ i, ∑ j ∈ Finset.univ.erase i, p j * (4.32 / (n i j / F) ^ 2) ≤ A i / F := by
    intro i
    rw [hA, plan_pull, Int.cast_sum, Finset.sum_div]
    exact Finset.sum_le_sum fun j hj =>
      a_pull_is_rounded_up fine (top j) (bottom j) (n i j) (hb j)
        (n0 i j (Finset.ne_of_mem_erase hj).symm)
  have A0 : ∀ i, 0 ≤ (A i : ℝ) / F := fun i => le_trans (Finset.sum_nonneg fun j _ => by
    have := p0 j
    positivity) (A1 i)
  have A0' : ∀ i, 0 ≤ A i := fun i => top_of_a_share _ F F0 (A0 i)
  have near0 : ∀ x : Fin m → ℤ, 0 ≤ near down x := fun x => by unfold near; positivity
  have fast : ∀ i j, ‖V j - V i‖ ≤ ((near down (fun a => Y j a - Y i a) + 2 : ℤ) : ℝ) / F := by
    intro i j
    simp only [V]
    rw [exact_arrow_sub]
    exact (length_of_an_exact_arrow fine down _).2
  have short : ∀ i j, i ≠ j → ∀ r, 0 ≤ r → r ≤ R →
      ((near down (fun a => Y j a - Y i a) + 2 : ℤ) : ℝ) / F * r
        + (A i / F + A j / F) * r ^ 2 / 2 ≤ n i j / F / 4 := by
    intro i j hij r r0 hrR
    have h := the_reach_is_short_enough fine (near down (fun a => Y j a - Y i a) + 2)
      (A i + A j) (n i j) r (by have := near0 fun a => Y j a - Y i a; omega)
      (add_nonneg (A0' i) (A0' j)) (n0 i j hij).le r0
      (hrR.trans (by rw [hR]; gcongr; exact_mod_cast hr i j hij))
    have e : ((A i + A j : ℤ) : ℝ) / 2 ^ fine = A i / F + A j / F := by push_cast; rw [add_div]
    rw [e] at h
    exact h
  have dist : ∀ i j, (n i j : ℝ) / F ≤ ‖Q j - Q i‖ := by
    intro i j
    simp only [Q]
    rw [exact_arrow_sub, hn]
    exact (length_of_an_exact_arrow fine down _).1
  have n0' : ∀ i j, i ≠ j → (0 : ℝ) < n i j / F := fun i j hij =>
    div_pos (by exact_mod_cast n0 i j hij) F0
  obtain ⟨x, w, start, law, slow, real⟩ := a_motion_of_three_bodies_in_the_disc p p0 Q V
    (fun i j => n i j / F) (fun i j => ((near down (fun a => Y j a - Y i a) + 2 : ℤ) : ℝ) / F)
    (fun i => A i / F) R R0 n0' (fun i j _ => dist i j) (fun i j _ => fast i j) A1
    (fun i j hij r hr => short i j hij r hr.1 hr.2.le)
  have inB : ∀ t ∈ Icc (0 : ℝ) T, (t : ℂ) ∈ ball (0 : ℂ) R ∧ ‖(t : ℂ)‖ = t := by
    intro t ht
    have e : ‖(t : ℂ)‖ = t := by rw [Complex.norm_real, Real.norm_of_nonneg ht.1]
    refine ⟨?_, e⟩
    rw [mem_ball_zero_iff, e]
    linarith [ht.2]
  have law' : ∀ z ∈ ball (0 : ℂ) R, ∀ i, HasDerivAt (x i) (w i z) z ∧
      HasDerivAt (w i) (∑ j ∈ Finset.univ.erase i, (p j : ℂ) • cpull (x j z - x i z)) z :=
    fun z hz i => ⟨(law z hz i).1, (law z hz i).2.1⟩
  obtain ⟨N, NQ, NV⟩ := a_motion_has_the_series_of_newton p T R R0 x w law'
    (fun z hz i j hij => (near_a_real_arrow _ _ (n0' i j hij) (dist i j) _
      ((law z hz i).2.2 j hij)).1) real
  have y0 : ∀ i, real_part (x i ((0 : ℝ) : ℂ)) = Q i ∧ real_part (w i ((0 : ℝ) : ℂ)) = V i := by
    intro i
    rw [Complex.ofReal_zero, (start i).1, (start i).2, real_part_of_lift, real_part_of_lift]
    exact ⟨rfl, rfl⟩
  have B0 : (0 : ℂ) ∈ ball (0 : ℂ) R := mem_ball_self R0
  have first : ∀ (f : ℂ → ℂ), (series T f).coeff 0 = (f 0).re := by
    intro f; simp [series, taylor]
  have B : (0 : ℝ) < 2 ^ (fine + down) := by positivity
  have step1 : 0 ≤ step' := top_of_a_share _ (2 ^ shift) (by positivity) (by rw [same]; exact T0.le)
  -- The step is written in two ways, with and without its zeros.
  have count : ∀ h : ℝ, h = step' / 2 ^ shift → ∀ N : Newton m p h,
      (∀ i a, |2 ^ (fine + down) * N.Q i a 0 - C.q i a 0| ≤ C.eq i a 0 ∧
        |2 ^ (fine + down) * N.V i a 0 - C.v i a 0| ≤ C.ev i a 0) →
      ∀ k ≤ order, ∀ i a, |2 ^ (fine + down) * N.Q i a k - C.q i a k| ≤ C.eq i a k ∧
        |2 ^ (fine + down) * N.V i a k - C.v i a k| ≤ C.ev i a k := by
    intro h e N s
    subst e
    exact every_coefficient_is_counted step1 (fun i => (ht i).le) hb N C s
  have counted := count T same.symm N (by
    intro i a
    rw [NQ, NV, first, first, (startq i a).1, (startq i a).2, (startv i a).1, (startv i a).2,
      (start i).1, (start i).2]
    simp only [lift, Q, V, exact_arrow, Complex.ofReal_re, Int.cast_zero]
    constructor
    · rw [mul_div_cancel₀ _ B.ne', sub_self, abs_zero]
    · rw [mul_div_cancel₀ _ B.ne', sub_self, abs_zero])
  -- How much places and velocities change within the reach.
  have turns : ∀ i, (A i : ℝ) / F * R ≤ turn fine (A i) rch / F := by
    intro i
    have u := (rounding_up_is_enough (A i * rch) (2 ^ fine) (by positivity)).1
    push_cast at u
    rw [hR, div_mul_div_comm, ← div_div]
    gcongr
    exact u
  have turn0 : ∀ i, (0 : ℝ) ≤ turn fine (A i) rch / F := fun i =>
    (mul_nonneg (A0 i) R0.le).trans (turns i)
  have turn0' : ∀ i, 0 ≤ turn fine (A i) rch := fun i => top_of_a_share _ F F0 (turn0 i)
  have moves : ∀ i, ((near down (Y i) + 2 : ℤ) / F + turn fine (A i) rch / F) * R
      ≤ moved fine (near down (Y i) + 2) (A i) rch / F := by
    intro i
    have u := (rounding_up_is_enough ((near down (Y i) + 2 + turn fine (A i) rch) * rch)
      (2 ^ fine) (by positivity)).1
    push_cast at u ⊢
    rw [hR, ← add_div, div_mul_div_comm, ← div_div]
    gcongr
    exact u
  have Vi : ∀ i, ‖V i‖ ≤ ((near down (Y i) + 2 : ℤ) : ℝ) / F := fun i =>
    (length_of_an_exact_arrow fine down _).2
  have moved0 : ∀ i, 0 ≤ moved fine (near down (Y i) + 2) (A i) rch := fun i =>
    top_of_a_share _ F F0 ((mul_nonneg (add_nonneg ((norm_nonneg _).trans (Vi i)) (turn0 i))
      R0.le).trans (moves i))
  have Dx : ∀ i, DifferentiableOn ℂ (x i) (ball 0 R) := fun i z hz =>
    (law z hz i).1.differentiableAt.differentiableWithinAt
  have Dw : ∀ i, DifferentiableOn ℂ (w i) (ball 0 R) := fun i z hz =>
    (law z hz i).2.1.differentiableAt.differentiableWithinAt
  have restx := fun i => the_end_is_the_series_and_a_rest (x i) R
    (moved fine (near down (Y i) + 2) (A i) rch / F) T R0 (Dx i) (fun z hz => by
      have zR : ‖z‖ ≤ R := (mem_ball_zero_iff.mp hz).le
      rw [(start i).1]
      refine ((slow z hz i).2.1).trans (le_trans ?_ (moves i))
      have a := A0 i
      have s := turns i
      calc ‖V i‖ * ‖z‖ + A i / F * ‖z‖ ^ 2 / 2
          ≤ ‖V i‖ * ‖z‖ + A i / F * ‖z‖ ^ 2 := by
            have : 0 ≤ (A i : ℝ) / F * ‖z‖ ^ 2 := by positivity
            linarith
        _ = (‖V i‖ + A i / F * ‖z‖) * ‖z‖ := by ring
        _ ≤ (((near down (Y i) + 2 : ℤ) : ℝ) / F + A i / F * R) * R := by
            have v := Vi i
            have := (norm_nonneg _).trans v
            gcongr
        _ ≤ _ := by gcongr) T0.le TR order
  have restw := fun i => the_end_is_the_series_and_a_rest (w i) R
    (turn fine (A i) rch / F) T R0 (Dw i) (fun z hz => by
      have zR : ‖z‖ ≤ R := (mem_ball_zero_iff.mp hz).le
      rw [(start i).2]
      refine ((slow z hz i).1).trans (le_trans ?_ (turns i))
      have := A0 i
      gcongr) T0.le TR order
  have ends : ∀ (y : EuclideanSpace ℝ (Fin m)) (s : Fin m → ℤ),
      2 ^ (fine + down) * ‖y - exact_arrow (fine + down) s‖
        = √(∑ a, (2 ^ (fine + down) * y a - s a) ^ 2) := by
    intro y s
    rw [EuclideanSpace.norm_eq, ← Real.sqrt_sq B.le, ← Real.sqrt_mul (by positivity),
      Real.sqrt_sq B.le, Finset.mul_sum]
    congr 1
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Real.norm_eq_abs, sq_abs, ← mul_pow]
    congr 1
    simp only [exact_arrow, PiLp.sub_apply]
    field_simp
  refine ⟨fun i t => real_part (x i t), fun i t => real_part (w i t),
    the_real_motion_moves p R T (by linarith) x w law' real, fun i => y0 i, ?_, fun i => ⟨?_, ?_⟩⟩
  · intro i j hij t ht
    have tb := inB t ht
    have s := (slow t tb.1 i).2.2 j hij
    rw [tb.2] at s
    have k := short i j hij (4 * t) (by linarith [ht.1]) (by linarith [ht.2])
    have e : real_part (x j t) - real_part (x i t) - (real_part (x j ((0 : ℝ) : ℂ))
        - real_part (x i ((0 : ℝ) : ℂ))) = real_part ((x j t - x i t) - lift (Q j - Q i)) := by
      rw [(y0 i).1, (y0 j).1, real_part_sub, real_part_sub, real_part_of_lift]
    rw [e]
    refine (real_part_is_shorter _).trans (s.trans ?_)
    have : 0 ≤ (A i / F + A j / F : ℝ) * t ^ 2 :=
      mul_nonneg (add_nonneg (A0 i) (A0 j)) (sq_nonneg t)
    nlinarith
  · rw [ends]
    exact the_end_of_a_step_is_counted fine down order _ _
      (fun a => real_part (x i T) a - ∑ k ∈ Finset.range (order + 1), N.Q i a k)
      (N.Q i) (C.q i) (C.eq i) (fun a k hk => (counted k hk i a).1) (fun a => by ring)
      (by simpa only [NQ] using restx i) (moved0 i)
  · rw [ends]
    exact the_end_of_a_step_is_counted fine down order _ _
      (fun a => real_part (w i T) a - ∑ k ∈ Finset.range (order + 1), N.V i a k)
      (N.V i) (C.v i) (C.ev i) (fun a k hk => (counted k hk i a).2) (fun a => by ring)
      (by simpa only [NV] using restw i) (turn0' i)

/-- The check at the end of `_grow`: two motions differ by at most 1/256 of an arrow. -/
theorem the_gap_is_small {fine down scale : ℕ} (off n : ℤ) (off0 : 0 ≤ off)
    (top bottom top' bottom' : ℤ) (hb : 0 < bottom) (hb' : 0 < bottom')
    (heavy : 0 < top * 2 ^ (2 * fine) / bottom) (heavy' : 0 < top' * 2 ^ (2 * fine) / bottom')
    (gap : round_up (off * (lightness fine top bottom + lightness fine top' bottom')) (2 ^ fine)
      * 256 ≤ n * 2 ^ (down + scale)) :
    off / 2 ^ (fine + down + scale) * (1 / √((top : ℝ) / bottom) + 1 / √((top' : ℝ) / bottom'))
      ≤ n / 2 ^ fine / 256 := by
  have F0 : (0 : ℝ) < 2 ^ fine := by positivity
  have g : ((round_up (off * (lightness fine top bottom + lightness fine top' bottom')) (2 ^ fine)
      : ℤ) : ℝ) * 256 ≤ n * 2 ^ (down + scale) := by exact_mod_cast gap
  have r := (rounding_up_is_enough (off * (lightness fine top bottom
    + lightness fine top' bottom')) (2 ^ fine) (by positivity)).1
  have a := a_lightness_is_enough fine top bottom hb heavy
  have b := a_lightness_is_enough fine top' bottom' hb' heavy'
  push_cast at r
  rw [div_le_iff₀ F0] at r
  have o : (0 : ℝ) ≤ off := by exact_mod_cast off0
  have m : off * (1 / √((top : ℝ) / bottom) + 1 / √((top' : ℝ) / bottom')) * 2 ^ fine
      ≤ n * 2 ^ (down + scale) / 256 * 2 ^ fine := by
    rw [mul_assoc, add_mul]
    calc _ ≤ off * ((lightness fine top bottom : ℝ) + lightness fine top' bottom') :=
          mul_le_mul_of_nonneg_left (add_le_add a b) o
      _ ≤ _ := r.trans (by gcongr; linarith)
  have m := le_of_mul_le_mul_right m F0
  rw [add_assoc fine, pow_add, div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
  refine m.trans (le_of_eq ?_)
  field_simp

/-- One step of `_Run.step`, from the plan to the new `off` and `slip`. `x` and `v` are the true
motion, and `X` and `Y` the places and speeds held, in units of 2^-(fine + down). `off` and `slip`
are in units of 2^-(fine + down + scale), and `unit` is `fine + down + scale` in the program. -/
theorem one_step_holds_the_true_motion {m fine down scale shift order : ℕ}
    (X Y : Fin 3 → Fin m → ℤ) (top bottom : Fin 3 → ℤ) (ht : ∀ i, 0 < top i)
    (hb : ∀ i, 0 < bottom i) (heavy : ∀ i, 0 < top i * 2 ^ (2 * fine) / bottom i)
    -- `_plan`
    (rch step step' : ℤ) (n : Fin 3 → Fin 3 → ℤ)
    (hn : ∀ i j, n i j = near down fun a => X j a - X i a) (n0 : ∀ i j, i ≠ j → 0 < n i j)
    (step0 : 0 < step) (hstep : 4 * step ≤ rch)
    (hr : ∀ i j, i ≠ j → rch ≤ reach fine (near down (fun a => Y j a - Y i a) + 2)
      (plan_pull fine top bottom n i + plan_pull fine top bottom n j) (n i j))
    -- `_grow`
    (tops bottoms : Fin 3 → Fin 3 → ℤ) (hu : ∀ i j, 0 < bottoms i j)
    (both : ∀ i j, (tops i j / bottoms i j : ℝ) = top i / bottom i + top j / bottom j)
    (stiff : ℤ) (hstiff : ∀ i, ∑ j ∈ Finset.univ.erase i, round_up
      (2 * tops i j * 256 ^ 3 * 2 ^ (4 * fine)) (bottoms i j * 239 ^ 3 * n i j ^ 3) ≤ stiff)
    (brief : angle fine stiff step ≤ 2 ^ fine) (off slip : ℤ) (off0 : 0 < off)
    (gap : ∀ i j, i ≠ j → round_up (new_off fine stiff step off slip *
      (lightness fine (top i) (bottom i) + lightness fine (top j) (bottom j))) (2 ^ fine) * 256
        ≤ n i j * 2 ^ (down + scale))
    -- `_series`
    (same : (step' : ℝ) / 2 ^ shift = step / 2 ^ fine)
    (C : Worked m (fine + down) shift order step' top bottom)
    (startq : ∀ i a, C.q i a 0 = X i a ∧ C.eq i a 0 = 0)
    (startv : ∀ i a, C.v i a 0 = Y i a ∧ C.ev i a 0 = 0)
    -- The true motion, which was within the bounds before the step.
    (x v : Fin 3 → ℝ → EuclideanSpace ℝ (Fin m))
    (law : Moves (fun i => (top i / bottom i : ℝ)) x v (step / 2 ^ fine))
    (before : weighted (fun i => (top i / bottom i : ℝ))
      (fun i => x i 0 - exact_arrow (fine + down) (X i)) ≤ off / 2 ^ (fine + down + scale))
    (before' : weighted (fun i => (top i / bottom i : ℝ))
      (fun i => v i 0 - exact_arrow (fine + down) (Y i)) ≤ slip / 2 ^ (fine + down + scale)) :
    weighted (fun i => (top i / bottom i : ℝ)) (fun i => x i (step / 2 ^ fine)
        - exact_arrow (fine + down) fun a => ∑ k ∈ Finset.range (order + 1), C.q i a k) ≤
      (new_off fine stiff step off slip + together fine top bottom (fun i => end_error down order
        (moved fine (near down (Y i) + 2) (plan_pull fine top bottom n i) rch) (C.eq i))
          * 2 ^ scale : ℤ) / 2 ^ (fine + down + scale) ∧
    weighted (fun i => (top i / bottom i : ℝ)) (fun i => v i (step / 2 ^ fine)
        - exact_arrow (fine + down) fun a => ∑ k ∈ Finset.range (order + 1), C.v i a k) ≤
      (new_slip fine stiff step off slip + together fine top bottom (fun i => end_error down order
        (turn fine (plan_pull fine top bottom n i) rch) (C.ev i))
          * 2 ^ scale : ℤ) / 2 ^ (fine + down + scale) ∧
    ∀ t ∈ Icc 0 (step / 2 ^ fine : ℝ), ∀ i j, i ≠ j → x j t ≠ x i t := by
  obtain ⟨y, u, my, start, slow, ends⟩ := the_motion_from_the_numbers X Y top bottom ht hb rch step
    step' n hn n0 step0 hstep same hr C startq startv
  set F : ℝ := 2 ^ fine with hF
  have F0 : 0 < F := by positivity
  set p : Fin 3 → ℝ := fun i => (top i / bottom i : ℝ) with hp
  have b0 : ∀ i, (0 : ℝ) < bottom i := fun i => by exact_mod_cast hb i
  have t0 : ∀ i, (0 : ℝ) < top i := fun i => by exact_mod_cast ht i
  have p0 : ∀ i, 0 < p i := fun i => div_pos (t0 i) (b0 i)
  have n0' : ∀ i j, i ≠ j → (0 : ℝ) < n i j / F := fun i j hij =>
    div_pos (by exact_mod_cast n0 i j hij) F0
  set G : ℝ := 2 ^ (fine + down + scale) with hG
  have G0 : 0 < G := by positivity
  have step0' : (0 : ℝ) < step := by exact_mod_cast step0
  have T0 : 0 < (step : ℝ) / F := by positivity
  have slip0 : 0 ≤ slip := top_of_a_share _ G G0 ((Real.sqrt_nonneg _).trans before')
  -- The largest row of `stiff`.
  have rows : ∀ i, ∑ j ∈ Finset.univ.erase i, 2 * (p i + p j) / (239 / 256 * (n i j / F)) ^ 3
      ≤ stiff / F := by
    intro i
    have h : ∑ j ∈ Finset.univ.erase i, ((round_up (2 * tops i j * 256 ^ 3 * 2 ^ (4 * fine))
        (bottoms i j * 239 ^ 3 * n i j ^ 3) : ℤ) : ℝ) ≤ stiff := by exact_mod_cast hstiff i
    refine le_trans ?_ (div_le_div_of_nonneg_right h F0.le)
    rw [Finset.sum_div]
    refine Finset.sum_le_sum fun j hj => ?_
    have s := a_stiffness_is_rounded_up fine (tops i j) (bottoms i j) (n i j) (hu i j)
      (n0 i j (Finset.ne_of_mem_erase hj).symm)
    rwa [both i j] at s
  set s : ℝ := stiff / F with hs
  have s0 : 0 < s := by
    refine lt_of_lt_of_le ?_ (rows 0)
    refine Finset.sum_pos (fun j hj => ?_) ⟨1, by simp⟩
    have a := p0 0
    have b := p0 j
    have c := n0' 0 j (Finset.ne_of_mem_erase hj).symm
    positivity
  set T : ℝ := step / F with hT
  -- What the growth allows, with cosh and sinh below their stand-ins.
  have grown := the_growth_is_rounded_up fine stiff step off slip s s0.le le_rfl
    step0.le off0.le slip0
  have small : √s * T ≤ 1 := by
    have u := (rounding_up_is_enough (stiff * step * step) (2 ^ fine * 2 ^ fine) (by positivity)).1
    have b : (angle fine stiff step : ℝ) ≤ F := by rw [hF]; exact_mod_cast brief
    have e : (√s * T) ^ 2 ≤ 1 := by
      rw [mul_pow, Real.sq_sqrt s0.le]
      push_cast at u
      have : s * T ^ 2 * F ≤ F := by
        refine le_trans (le_of_eq ?_) (u.trans b)
        rw [hs, hT, ← hF]; field_simp
      exact le_of_mul_le_mul_right (by linarith) F0
    exact (abs_le_one_iff_mul_self_le_one.mpr (by rw [← pow_two]; exact e) |> abs_le.mp).2
  have x0 : 0 ≤ √s * T := by positivity
  have ch := cosh_is_below_its_stand_in _ x0 small
  have sh := sinh_is_below_its_stand_in _ x0 small
  have rs : √s * √s = s := Real.mul_self_sqrt s0.le
  have rpos : 0 < √s := Real.sqrt_pos.mpr s0
  have sh1 : Real.sinh (√s * T) / √s
      ≤ T * (1 + (√s * T) ^ 2 / 6 + (√s * T) ^ 4 / 117) := by
    rw [div_le_iff₀ rpos]; linarith
  have sh2 : √s * Real.sinh (√s * T)
      ≤ s * T * (1 + (√s * T) ^ 2 / 6 + (√s * T) ^ 4 / 117) := by
    refine (mul_le_mul_of_nonneg_left sh rpos.le).trans (le_of_eq ?_)
    calc _ = √s * √s * T * (1 + (√s * T) ^ 2 / 6 + (√s * T) ^ 4 / 117) := by ring
      _ = _ := by rw [rs]
  have off0' : (0 : ℝ) < off := by exact_mod_cast off0
  have slip0' : (0 : ℝ) ≤ slip := by exact_mod_cast slip0
  have U : off / G * Real.cosh (√s * T) + slip / G * (Real.sinh (√s * T) / √s)
      ≤ new_off fine stiff step off slip / G := by
    rw [div_mul_eq_mul_div, div_mul_eq_mul_div, ← add_div]
    refine div_le_div_of_nonneg_right (le_trans ?_ grown.1) G0.le
    gcongr
  have V : slip / G * Real.cosh (√s * T) + off / G * (√s * Real.sinh (√s * T))
      ≤ new_slip fine stiff step off slip / G := by
    rw [div_mul_eq_mul_div, div_mul_eq_mul_div, ← add_div]
    refine div_le_div_of_nonneg_right (le_trans ?_ grown.2) G0.le
    gcongr
  have sym : ∀ i j, n i j = n j i := by
    intro i j
    rw [hn, hn]
    unfold near
    congr 4
    exact Finset.sum_congr rfl fun a _ => by ring
  have drift := the_true_motion_stays_within p p0 x v y u T s (off / G) (slip / G) T0.le s0 law my
    (fun i j => n i j / F) n0' (fun i j => by rw [sym])
    (fun i j _ => by
      rw [(start i).1, (start j).1, exact_arrow_sub, hn]
      exact (length_of_an_exact_arrow fine down _).1)
    slow rows (by positivity) (by simpa only [(start _).1] using before)
    (by simpa only [(start _).2] using before')
    (fun i j hij => by
      refine (mul_le_mul_of_nonneg_right U (by positivity)).trans ?_
      have o : 0 ≤ new_off fine stiff step off slip := by
        have : (0 : ℝ) ≤ new_off fine stiff step off slip :=
          le_trans (by have := sh1; positivity) grown.1
        exact_mod_cast this
      exact the_gap_is_small (new_off fine stiff step off slip) (n i j) o _ _ _ _ (hb i) (hb j)
        (heavy i) (heavy j) (gap i j hij))
  -- The errors at the end of the step.
  have B : (0 : ℝ) < 2 ^ (fine + down) := by positivity
  have GB : G = 2 ^ (fine + down) * 2 ^ scale := by rw [hG, pow_add]
  have finish : ∀ (z : Fin 3 → EuclideanSpace ℝ (Fin m)) (e : Fin 3 → ℤ),
      (∀ i, 2 ^ (fine + down) * ‖z i‖ ≤ e i) →
      weighted p z ≤ (together fine top bottom e * 2 ^ scale : ℤ) / G := by
    intro z e he
    have t := errors_are_put_together fine top bottom e (fun i => 2 ^ (fine + down) * ‖z i‖)
      (fun i => (ht i).le) hb (fun i => by positivity) he
    have k : √(∑ i, (top i / bottom i : ℝ) * (2 ^ (fine + down) * ‖z i‖) ^ 2)
        = 2 ^ (fine + down) * weighted p z := by
      rw [weighted, ← Real.sqrt_sq B.le, ← Real.sqrt_mul (by positivity), Real.sqrt_sq B.le,
        Finset.mul_sum]
      congr 1
      exact Finset.sum_congr rfl fun i _ => by ring
    rw [k] at t
    rw [GB, le_div_iff₀ (by positivity)]
    push_cast
    calc _ = 2 ^ (fine + down) * weighted p z * 2 ^ scale := by ring
      _ ≤ _ := by gcongr
  refine ⟨?_, ?_, fun t ht i j hij same => ?_⟩
  · have tri := weighted_triangle p (fun i => (p0 i).le) (fun i => x i T - y i T) (fun i => y i T
      - exact_arrow (fine + down) fun a => ∑ k ∈ Finset.range (order + 1), C.q i a k)
    simp only [sub_add_sub_cancel] at tri
    refine tri.trans ?_
    rw [Int.cast_add, add_div]
    exact add_le_add (drift.1.trans U) (finish _ _ fun i => (ends i).1)
  · have tri := weighted_triangle p (fun i => (p0 i).le) (fun i => v i T - u i T) (fun i => u i T
      - exact_arrow (fine + down) fun a => ∑ k ∈ Finset.range (order + 1), C.v i a k)
    simp only [sub_add_sub_cancel] at tri
    refine tri.trans ?_
    rw [Int.cast_add, add_div]
    exact add_le_add (drift.2.1.trans V) (finish _ _ fun i => (ends i).2)
  · have far := drift.2.2 t ht i j hij
    rw [same, sub_self, norm_zero] at far
    linarith [n0' i j hij]

/-- A start near one from which the next `4 T` are calm has a motion for a time `T`. -/
theorem a_near_start_has_a_motion {m : ℕ} (p : Fin 3 → ℝ) (hp : ∀ i, 0 ≤ p i)
    (q v q' v' : Fin 3 → EuclideanSpace ℝ (Fin m)) (d w : Fin 3 → Fin 3 → ℝ) (A : Fin 3 → ℝ)
    (T : ℝ) (hT : 0 < T) (hd : ∀ i j, i ≠ j → 0 < d i j)
    (apart : ∀ i j, i ≠ j → d i j ≤ ‖q j - q i‖) (hw : ∀ i j, i ≠ j → ‖v j - v i‖ ≤ w i j)
    (hA : ∀ i, ∑ j ∈ Finset.univ.erase i, p j * (4.32 / d i j ^ 2) ≤ A i)
    (short : ∀ i j, i ≠ j → ∀ r ∈ Icc 0 (4 * T),
      w i j * r + (A i + A j) * r ^ 2 / 2 ≤ d i j / 4)
    (hq : ∀ i j, i ≠ j → ‖(q' j - q' i) - (q j - q i)‖ ≤ d i j / 256)
    (hv : ∀ i j, i ≠ j → ‖(v' j - v' i) - (v j - v i)‖ * T ≤ d i j / 256) :
    ∃ x u : Fin 3 → ℝ → EuclideanSpace ℝ (Fin m), Moves p x u T ∧
      ∀ i, x i 0 = q' i ∧ u i 0 = v' i := by
  have A0 : ∀ i, 0 ≤ A i := fun i => le_trans (Finset.sum_nonneg fun j hj => by
    have := hp j
    have := hd i j (Finset.ne_of_mem_erase hj).symm
    positivity) (hA i)
  obtain ⟨x, u, start, law, _, real⟩ := a_motion_of_three_bodies_in_the_disc p hp q' v'
    (fun i j => 255 / 256 * d i j) (fun i j => w i j + d i j / 256 / T)
    (fun i => (256 / 255) ^ 2 * A i) (2 * T) (by positivity)
    (fun i j hij => by have := hd i j hij; positivity)
    (fun i j hij => by
      have a := apart i j hij
      have b := hq i j hij
      have c := norm_sub_le (q' j - q' i) ((q' j - q' i) - (q j - q i))
      rw [sub_sub_cancel] at c
      linarith)
    (fun i j hij => by
      have a := hw i j hij
      have b := (le_div_iff₀ hT).mpr (hv i j hij)
      have c := norm_add_le (v j - v i) ((v' j - v' i) - (v j - v i))
      rw [add_sub_cancel] at c
      linarith)
    (fun i => by
      refine le_trans (le_of_eq ?_) (mul_le_mul_of_nonneg_left (hA i) (by positivity))
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun j hj => ?_
      have := hd i j (Finset.ne_of_mem_erase hj).symm
      field_simp)
    (fun i j hij r hr => by
      have s := short i j hij (2 * r) ⟨by linarith [hr.1], by linarith [hr.2]⟩
      have a : 0 ≤ (A i + A j) * r ^ 2 := mul_nonneg (add_nonneg (A0 i) (A0 j)) (sq_nonneg r)
      have dpos := hd i j hij
      have b : d i j / 256 / T * r ≤ d i j / 128 := by
        rw [div_mul_eq_mul_div, div_le_iff₀ hT]
        have := mul_le_mul_of_nonneg_left hr.2.le (by positivity : 0 ≤ d i j / 256)
        linarith
      have e : (w i j + d i j / 256 / T) * r
          + ((256 / 255) ^ 2 * A i + (256 / 255) ^ 2 * A j) * r ^ 2 / 2
          = w i j * r + d i j / 256 / T * r + (256 / 255) ^ 2 * ((A i + A j) * r ^ 2) / 2 := by ring
      rw [e]
      have f : w i j * (2 * r) + (A i + A j) * (2 * r) ^ 2 / 2
          = 2 * (w i j * r) + 2 * ((A i + A j) * r ^ 2) := by ring
      rw [f] at s
      norm_num
      linarith)
  refine ⟨_, _, the_real_motion_moves p (2 * T) T (by linarith) x u
    (fun z hz i => ⟨(law z hz i).1, (law z hz i).2.1⟩) real, fun i => ?_⟩
  simp only [Complex.ofReal_zero]
  rw [(start i).1, (start i).2, real_part_of_lift, real_part_of_lift]
  exact ⟨rfl, rfl⟩

/-- The true bodies do not collide within a step: from every start that the bounds allow, there is
a motion by Newton's law up to the end of it. The conditions are those that `_plan` and `_grow`
check, as in `one_step_holds_the_true_motion`. -/
theorem the_true_motion_goes_on {m fine down scale : ℕ}
    (X Y : Fin 3 → Fin m → ℤ) (top bottom : Fin 3 → ℤ) (ht : ∀ i, 0 < top i)
    (hb : ∀ i, 0 < bottom i) (heavy : ∀ i, 0 < top i * 2 ^ (2 * fine) / bottom i)
    (rch step : ℤ) (n : Fin 3 → Fin 3 → ℤ)
    (hn : ∀ i j, n i j = near down fun a => X j a - X i a) (n0 : ∀ i j, i ≠ j → 0 < n i j)
    (step0 : 0 < step) (hstep : 4 * step ≤ rch)
    (hr : ∀ i j, i ≠ j → rch ≤ reach fine (near down (fun a => Y j a - Y i a) + 2)
      (plan_pull fine top bottom n i + plan_pull fine top bottom n j) (n i j))
    (stiff off slip : ℤ) (stiff0 : 0 ≤ stiff) (off0 : 0 < off)
    (gap : ∀ i j, i ≠ j → round_up (new_off fine stiff step off slip *
      (lightness fine (top i) (bottom i) + lightness fine (top j) (bottom j))) (2 ^ fine) * 256
        ≤ n i j * 2 ^ (down + scale))
    (q v : Fin 3 → EuclideanSpace ℝ (Fin m))
    (before : weighted (fun i => (top i / bottom i : ℝ))
      (fun i => q i - exact_arrow (fine + down) (X i)) ≤ off / 2 ^ (fine + down + scale))
    (before' : weighted (fun i => (top i / bottom i : ℝ))
      (fun i => v i - exact_arrow (fine + down) (Y i)) ≤ slip / 2 ^ (fine + down + scale)) :
    ∃ x u : Fin 3 → ℝ → EuclideanSpace ℝ (Fin m),
      Moves (fun i => (top i / bottom i : ℝ)) x u (step / 2 ^ fine) ∧
      ∀ i, x i 0 = q i ∧ u i 0 = v i := by
  set F : ℝ := 2 ^ fine with hF
  have F0 : 0 < F := by positivity
  set p : Fin 3 → ℝ := fun i => (top i / bottom i : ℝ) with hp
  have b0 : ∀ i, (0 : ℝ) < bottom i := fun i => by exact_mod_cast hb i
  have t0 : ∀ i, (0 : ℝ) < top i := fun i => by exact_mod_cast ht i
  have p0 : ∀ i, 0 < p i := fun i => div_pos (t0 i) (b0 i)
  set G : ℝ := 2 ^ (fine + down + scale) with hG
  have G0 : 0 < G := by positivity
  have step0' : (0 : ℝ) < step := by exact_mod_cast step0
  have T0 : 0 < (step : ℝ) / F := by positivity
  have slip0 : 0 ≤ slip := top_of_a_share _ G G0 ((Real.sqrt_nonneg _).trans before')
  have off0' : (0 : ℝ) < off := by exact_mod_cast off0
  have slip0' : (0 : ℝ) ≤ slip := by exact_mod_cast slip0
  have stiff0' : (0 : ℝ) ≤ stiff := by exact_mod_cast stiff0
  have grown := (the_growth_is_rounded_up fine stiff step off slip (stiff / F) (by positivity)
    le_rfl step0.le off0.le slip0).1
  set z := √((stiff : ℝ) / F) * (step / F) with hz
  have more : (off : ℝ) ≤ new_off fine stiff step off slip ∧
      slip * (step / F) ≤ new_off fine stiff step off slip := by
    have a : 0 ≤ z ^ 2 := sq_nonneg z
    have b : 0 ≤ z ^ 4 := by positivity
    have c : (off : ℝ) ≤ off * (1 + z ^ 2 / 2 + z ^ 4 / 23) :=
      le_mul_of_one_le_right off0'.le (by linarith)
    have e : slip * (step / F) ≤ slip * (step / F * (1 + z ^ 2 / 6 + z ^ 4 / 117)) :=
      mul_le_mul_of_nonneg_left (le_mul_of_one_le_right T0.le (by linarith)) slip0'
    have c0 : 0 ≤ slip * (step / F : ℝ) := mul_nonneg slip0' T0.le
    constructor <;> linarith
  have o : 0 ≤ new_off fine stiff step off slip := by
    have := off0'.le.trans more.1
    exact_mod_cast this
  have small := fun i j (hij : i ≠ j) => the_gap_is_small (new_off fine stiff step off slip)
    (n i j) o _ _ _ _ (hb i) (hb j) (heavy i) (heavy j) (gap i j hij)
  have A0 : ∀ i, 0 ≤ plan_pull fine top bottom n i := fun i => Finset.sum_nonneg fun j hj => by
    have c := hb j
    have d := ht j
    have e := n0 i j (Finset.ne_of_mem_erase hj).symm
    have u := (rounding_up_is_enough (top j * 432 * 2 ^ (3 * fine)) (bottom j * 100 * n i j ^ 2)
      (by positivity)).1
    have : (0 : ℝ) ≤ round_up (top j * 432 * 2 ^ (3 * fine)) (bottom j * 100 * n i j ^ 2) := by
      refine le_trans ?_ u
      have := t0 j
      have := b0 j
      push_cast
      positivity
    exact_mod_cast this
  -- How far apart two weighted differences can make an arrow.
  have arrows : ∀ (a b : Fin 3 → EuclideanSpace ℝ (Fin m)) (g : ℝ),
      weighted p (fun i => a i - b i) ≤ g → ∀ i j,
      ‖(a j - a i) - (b j - b i)‖ ≤ g * (1 / √(p i) + 1 / √(p j)) := by
    intro a b g h i j
    have c := one_is_below_all p p0 (fun i => a i - b i) i
    have e := one_is_below_all p p0 (fun i => a i - b i) j
    have f : (a j - a i) - (b j - b i) = (a j - b j) - (a i - b i) := by abel
    rw [f]
    calc _ ≤ weighted p (fun i => a i - b i) * (1 / √(p j))
          + weighted p (fun i => a i - b i) * (1 / √(p i)) :=
            (norm_sub_le _ _).trans (add_le_add e c)
      _ = weighted p (fun i => a i - b i) * (1 / √(p i) + 1 / √(p j)) := by ring
      _ ≤ _ := by gcongr
  refine a_near_start_has_a_motion p (fun i => (p0 i).le)
    (fun i => exact_arrow (fine + down) (X i)) (fun i => exact_arrow (fine + down) (Y i)) q v
    (fun i j => n i j / F) (fun i j => ((near down (fun a => Y j a - Y i a) + 2 : ℤ) : ℝ) / F)
    (fun i => plan_pull fine top bottom n i / F) (step / F) T0
    (fun i j hij => div_pos (by exact_mod_cast n0 i j hij) F0)
    (fun i j _ => by rw [exact_arrow_sub, hn]; exact (length_of_an_exact_arrow fine down _).1)
    (fun i j _ => by rw [exact_arrow_sub]; exact (length_of_an_exact_arrow fine down _).2)
    (fun i => by
      rw [plan_pull, Int.cast_sum, Finset.sum_div]
      exact Finset.sum_le_sum fun j hj => a_pull_is_rounded_up fine (top j) (bottom j) (n i j)
        (hb j) (n0 i j (Finset.ne_of_mem_erase hj).symm))
    (fun i j hij r hr' => ?_) (fun i j hij => ?_) (fun i j hij => ?_)
  · have s : (4 : ℝ) * step ≤ rch := by exact_mod_cast hstep
    have k : (rch : ℝ) ≤ reach fine (near down (fun a => Y j a - Y i a) + 2)
      (plan_pull fine top bottom n i + plan_pull fine top bottom n j) (n i j) := by
        exact_mod_cast hr i j hij
    have y0 : 0 ≤ near down fun a => Y j a - Y i a := by unfold near; positivity
    have h := the_reach_is_short_enough fine (near down (fun a => Y j a - Y i a) + 2)
      (plan_pull fine top bottom n i + plan_pull fine top bottom n j) (n i j) r (by omega)
      (add_nonneg (A0 i) (A0 j)) (n0 i j hij).le hr'.1 (by
        rw [← hF, le_div_iff₀ F0]
        have := (le_div_iff₀ F0).mp (show r ≤ 4 * step / F by rw [mul_div_assoc]; exact hr'.2)
        linarith)
    have e : ((plan_pull fine top bottom n i + plan_pull fine top bottom n j : ℤ) : ℝ) / 2 ^ fine
        = plan_pull fine top bottom n i / F + plan_pull fine top bottom n j / F := by
      push_cast; rw [add_div]
    rw [e] at h
    exact h
  · refine (arrows _ _ _ before i j).trans (le_trans ?_ (small i j hij))
    gcongr
    exact_mod_cast more.1
  · have a := mul_le_mul_of_nonneg_right (arrows _ _ _ before' i j) T0.le
    refine a.trans (le_trans ?_ (small i j hij))
    have c : 0 ≤ 1 / √(p i) + 1 / √(p j) := by positivity
    calc (slip : ℝ) / G * (1 / √(p i) + 1 / √(p j)) * (step / F)
        = slip * (step / F) / G * (1 / √(p i) + 1 / √(p j)) := by ring
      _ ≤ _ := by
          refine mul_le_mul_of_nonneg_right ?_ c
          gcongr
          exact more.2

/-- `_shorten`: `less` digits are dropped from each place, or each velocity, and the bound grows.
`scale` is `unit - bits` after it. -/
theorem shortening_is_counted {m : ℕ} (fine less bits scale : ℕ) (top bottom : Fin 3 → ℤ)
    (ht : ∀ i, 0 < top i) (hb : ∀ i, 0 < bottom i) (X : Fin 3 → Fin m → ℤ) (off : ℤ)
    (x : Fin 3 → EuclideanSpace ℝ (Fin m))
    (before : weighted (fun i => (top i / bottom i : ℝ))
      (fun i => x i - exact_arrow (bits + less) (X i)) ≤ off / 2 ^ (bits + scale)) :
    weighted (fun i => (top i / bottom i : ℝ))
      (fun i => x i - exact_arrow bits fun a => X i a / 2 ^ less) ≤
      (off + together fine top bottom (fun _ => m) * 2 ^ scale : ℤ) / 2 ^ (bits + scale) := by
  set p : Fin 3 → ℝ := fun i => (top i / bottom i : ℝ) with hp
  have b0 : ∀ i, (0 : ℝ) < bottom i := fun i => by exact_mod_cast hb i
  have t0 : ∀ i, (0 : ℝ) < top i := fun i => by exact_mod_cast ht i
  have p0 : ∀ i, 0 ≤ p i := fun i => (div_pos (t0 i) (b0 i)).le
  have B : (0 : ℝ) < 2 ^ bits := by positivity
  set z : Fin 3 → EuclideanSpace ℝ (Fin m) := fun i =>
    exact_arrow (bits + less) (X i) - exact_arrow bits fun a => X i a / 2 ^ less
  have lost : ∀ i, 2 ^ bits * ‖z i‖ ≤ ((m : ℤ) : ℝ) := by
    intro i
    have d := dropping_digits_is_counted (X i) (2 ^ less) (by positivity)
    refine le_trans (le_of_eq ?_) d
    rw [EuclideanSpace.norm_eq, ← Real.sqrt_sq B.le, ← Real.sqrt_mul (by positivity),
      Finset.mul_sum]
    congr 1
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Real.norm_eq_abs, sq_abs, ← mul_pow]
    congr 1
    simp only [z, exact_arrow, PiLp.sub_apply]
    rw [pow_add]
    push_cast
    field_simp
  have t := errors_are_put_together fine top bottom (fun _ => m) (fun i => 2 ^ bits * ‖z i‖)
    (fun i => (ht i).le) hb (fun i => by positivity) lost
  have k : √(∑ i, (top i / bottom i : ℝ) * (2 ^ bits * ‖z i‖) ^ 2) = 2 ^ bits * weighted p z := by
    rw [weighted, ← Real.sqrt_sq B.le, ← Real.sqrt_mul (by positivity), Real.sqrt_sq B.le,
      Finset.mul_sum]
    congr 1
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [k] at t
  have tri := weighted_triangle p p0 (fun i => x i - exact_arrow (bits + less) (X i)) z
  simp only [z, sub_add_sub_cancel] at tri
  refine tri.trans ?_
  rw [Int.cast_add, add_div]
  refine add_le_add before ?_
  rw [pow_add, le_div_iff₀ (by positivity)]
  push_cast
  calc _ = 2 ^ bits * weighted p z * 2 ^ scale := by ring
    _ ≤ _ := by gcongr

/-- The start: `x` is exact, and held as `num * 2^bits // den` in each direction. -/
theorem the_start_is_counted {m : ℕ} (fine bits : ℕ) (top bottom : Fin 3 → ℤ)
    (ht : ∀ i, 0 < top i) (hb : ∀ i, 0 < bottom i) (num den : Fin 3 → Fin m → ℤ)
    (hden : ∀ i a, 0 < den i a) :
    weighted (fun i => (top i / bottom i : ℝ)) (fun i =>
      (WithLp.toLp 2 fun a => (num i a / den i a : ℝ) : EuclideanSpace ℝ (Fin m))
        - exact_arrow bits fun a => num i a * 2 ^ bits / den i a) ≤
      (together fine top bottom (fun _ => m) : ℝ) / 2 ^ bits := by
  set p : Fin 3 → ℝ := fun i => (top i / bottom i : ℝ) with hp
  have B : (0 : ℝ) < 2 ^ bits := by positivity
  set z : Fin 3 → EuclideanSpace ℝ (Fin m) := fun i =>
    (WithLp.toLp 2 fun a => (num i a / den i a : ℝ) : EuclideanSpace ℝ (Fin m))
      - exact_arrow bits fun a => num i a * 2 ^ bits / den i a with hz
  have lost : ∀ i, 2 ^ bits * ‖z i‖ ≤ ((m : ℤ) : ℝ) := by
    intro i
    have d : √(∑ a, ((num i a : ℝ) * 2 ^ bits / den i a
        - (num i a * 2 ^ bits / den i a : ℤ)) ^ 2) ≤ ∑ _a : Fin m, (1 : ℝ) := by
      refine a_length_is_at_most_a_sum _ _ fun a => ?_
      have r := rounding_down_loses_less_than_one (num i a * 2 ^ bits) (den i a) (hden i a)
      push_cast at r
      rw [abs_le]
      constructor <;> linarith [r.1, r.2]
    refine le_trans (le_of_eq ?_) (d.trans (by simp))
    rw [EuclideanSpace.norm_eq, ← Real.sqrt_sq B.le, ← Real.sqrt_mul (by positivity),
      Real.sqrt_sq B.le, Finset.mul_sum]
    congr 1
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Real.norm_eq_abs, sq_abs, ← mul_pow]
    congr 1
    simp only [z, exact_arrow, PiLp.sub_apply]
    field_simp
  have t := errors_are_put_together fine top bottom (fun _ => m) (fun i => 2 ^ bits * ‖z i‖)
    (fun i => (ht i).le) hb (fun i => by positivity) lost
  have k : √(∑ i, (top i / bottom i : ℝ) * (2 ^ bits * ‖z i‖) ^ 2) = 2 ^ bits * weighted p z := by
    rw [weighted, ← Real.sqrt_sq B.le, ← Real.sqrt_mul (by positivity), Real.sqrt_sq B.le,
      Finset.mul_sum]
    congr 1
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [k] at t
  rw [le_div_iff₀ B]
  linarith

/-- `_Run` measures length in units of `l` and time in units of `t`. The motion obeys the same law
there, with strengths `t ^ 2 / l ^ 3` times as large. -/
theorem other_units_change_nothing {ι F : Type*} [Fintype ι] [DecidableEq ι]
    [NormedAddCommGroup F] [InnerProductSpace ℝ F] (p : ι → ℝ) (x v : ι → ℝ → F) (l t T : ℝ)
    (hl : 0 < l) (ht : 0 < t) (law : Moves p x v (t * T)) :
    Moves (fun i => p i * t ^ 2 / l ^ 3) (fun i s => l⁻¹ • x i (t * s))
      (fun i s => (t / l) • v i (t * s)) T := by
  intro i s hs
  have inside : MapsTo (fun s => t * s) (Icc 0 T) (Icc 0 (t * T)) := fun s hs =>
    ⟨mul_nonneg ht.le hs.1, mul_le_mul_of_nonneg_left hs.2 ht.le⟩
  have c : HasDerivWithinAt (fun s => t * s) t (Icc 0 T) s := by
    simpa using ((hasDerivAt_id s).const_mul t).hasDerivWithinAt
  obtain ⟨a, b⟩ := law i (t * s) (inside hs)
  constructor
  · have h := (a.scomp s c inside).const_smul l⁻¹
    rwa [smul_smul, inv_mul_eq_div] at h
  · have h := (b.scomp s c inside).const_smul (t / l)
    refine h.congr_deriv ?_
    rw [Finset.smul_sum, Finset.smul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    have e : pull (l⁻¹ • x j (t * s) - l⁻¹ • x i (t * s))
        = l ^ 2 • pull (x j (t * s) - x i (t * s)) := by
      rw [← smul_sub, pull, pull, norm_smul, norm_inv, Real.norm_of_nonneg hl.le, smul_smul,
        smul_smul]
      congr 1
      field_simp
    rw [e, smul_smul, smul_smul, smul_smul]
    congr 1
    field_simp

/-- A step may start at any moment of the motion. -/
theorem a_motion_may_start_later {ι F : Type*} [Fintype ι] [DecidableEq ι]
    [NormedAddCommGroup F] [InnerProductSpace ℝ F] (p : ι → ℝ) (x v : ι → ℝ → F) (s T : ℝ)
    (hs : 0 ≤ s) (law : Moves p x v (s + T)) :
    Moves p (fun i r => x i (s + r)) (fun i r => v i (s + r)) T := by
  intro i r hr
  have inside : MapsTo (fun r => s + r) (Icc 0 T) (Icc 0 (s + T)) := fun r hr =>
    ⟨add_nonneg hs hr.1, by have := hr.2; simpa using this⟩
  have c : HasDerivWithinAt (fun r => s + r) 1 (Icc 0 T) r := by
    simpa using ((hasDerivAt_id r).const_add s).hasDerivWithinAt
  obtain ⟨a, b⟩ := law i (s + r) (inside hr)
  have a := a.scomp r c inside
  have b := b.scomp r c inside
  rw [one_smul] at a b
  exact ⟨a, b⟩

/-- A path that starts `S` later has the same derivative, `S` later. -/
theorem a_later_path_has_the_same_derivative {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]
    (f : ℝ → F) (g : F) (S T t : ℝ) (h : HasDerivWithinAt f g (Icc 0 T) (t - S)) :
    HasDerivWithinAt (fun r => f (r - S)) g (Icc S (S + T)) t := by
  have inside : MapsTo (fun r => r - S) (Icc S (S + T)) (Icc 0 T) := fun r hr =>
    ⟨by linarith [hr.1], by linarith [hr.2]⟩
  have c : HasDerivWithinAt (fun r => r - S) 1 (Icc S (S + T)) t :=
    ((hasDerivAt_id t).sub_const S).hasDerivWithinAt
  have k := HasDerivWithinAt.scomp (h := fun r => r - S) t h c inside
  rwa [one_smul] at k

/-- A motion up to `S`, and one that starts where it ends, make one motion. -/
theorem a_motion_goes_on_from_its_end {ι F : Type*} [Fintype ι] [DecidableEq ι]
    [NormedAddCommGroup F] [InnerProductSpace ℝ F] (p : ι → ℝ) (x v y u : ι → ℝ → F) (S T : ℝ)
    (hS : 0 ≤ S) (hT : 0 ≤ T) (first : Moves p x v S) (second : Moves p y u T)
    (meet : ∀ i, y i 0 = x i S ∧ u i 0 = v i S) :
    ∃ z w : ι → ℝ → F, Moves p z w (S + T) ∧ (∀ i, ∀ t ≤ S, z i t = x i t ∧ w i t = v i t) ∧
      ∀ i, ∀ t ∈ Icc 0 T, z i (S + t) = y i t ∧ w i (S + t) = u i t := by
  obtain ⟨z, hz⟩ : ∃ z : ι → ℝ → F, z = fun i t => if t ≤ S then x i t else y i (t - S) := ⟨_, rfl⟩
  obtain ⟨w, hw⟩ : ∃ w : ι → ℝ → F, w = fun i t => if t ≤ S then v i t else u i (t - S) := ⟨_, rfl⟩
  have early : ∀ i, ∀ t ≤ S, z i t = x i t ∧ w i t = v i t := fun i t ht => by
    simp only [hz, hw]; rw [ite_eq_left ht, ite_eq_left ht]; exact ⟨rfl, rfl⟩
  have late : ∀ i, ∀ t, S ≤ t → z i t = y i (t - S) ∧ w i t = u i (t - S) := fun i t ht => by
    rcases ht.eq_or_lt with rfl | lt
    · rw [(early i S le_rfl).1, (early i S le_rfl).2, sub_self, (meet i).1, (meet i).2]
      exact ⟨rfl, rfl⟩
    · simp only [hz, hw]
      rw [ite_eq_right (not_le.mpr lt), ite_eq_right (not_le.mpr lt)]
      exact ⟨rfl, rfl⟩
  have parts : Icc 0 (S + T) = Icc 0 S ∪ Icc S (S + T) :=
    (Icc_union_Icc_eq_Icc hS (by linarith)).symm
  have one : ∀ i, ∀ t ∈ Icc 0 S, HasDerivWithinAt (z i) (w i t) (Icc 0 S) t ∧ HasDerivWithinAt
      (w i) (∑ j ∈ Finset.univ.erase i, p j • pull (z j t - z i t)) (Icc 0 S) t := by
    intro i t ht
    obtain ⟨a, b⟩ := first i t ht
    have pulls : ∑ j ∈ Finset.univ.erase i, p j • pull (z j t - z i t)
        = ∑ j ∈ Finset.univ.erase i, p j • pull (x j t - x i t) :=
      Finset.sum_congr rfl fun j _ => by rw [(early j t ht.2).1, (early i t ht.2).1]
    rw [pulls, (early i t ht.2).2]
    exact ⟨a.congr (fun r hr => (early i r hr.2).1) (early i t ht.2).1,
      b.congr (fun r hr => (early i r hr.2).2) (early i t ht.2).2⟩
  have two : ∀ i, ∀ t ∈ Icc S (S + T), HasDerivWithinAt (z i) (w i t) (Icc S (S + T)) t ∧
      HasDerivWithinAt (w i) (∑ j ∈ Finset.univ.erase i, p j • pull (z j t - z i t))
        (Icc S (S + T)) t := by
    intro i t ht
    obtain ⟨a, b⟩ := second i (t - S) ⟨by linarith [ht.1], by linarith [ht.2]⟩
    have pulls : ∑ j ∈ Finset.univ.erase i, p j • pull (z j t - z i t)
        = ∑ j ∈ Finset.univ.erase i, p j • pull (y j (t - S) - y i (t - S)) :=
      Finset.sum_congr rfl fun j _ => by rw [(late j t ht.1).1, (late i t ht.1).1]
    rw [pulls, (late i t ht.1).2]
    have a := a_later_path_has_the_same_derivative _ _ _ _ _ a
    have b := a_later_path_has_the_same_derivative _ _ _ _ _ b
    exact ⟨a.congr (fun r hr => (late i r hr.1).1) (late i t ht.1).1,
      b.congr (fun r hr => (late i r hr.1).2) (late i t ht.1).2⟩
  have outside : ∀ (f : ℝ → F) (g : F) (s : Set ℝ) (t : ℝ), IsClosed s → t ∉ s →
      HasDerivWithinAt f g s t := fun f g s t hs ht =>
    HasFDerivWithinAt.of_notMem_closure (by rwa [hs.closure_eq])
  refine ⟨z, w, fun i t ht => ?_, early, fun i t ht => ?_⟩
  · rw [parts]
    constructor
    · refine HasDerivWithinAt.union ?_ ?_
      · by_cases h : t ∈ Icc 0 S
        · exact (one i t h).1
        · exact outside _ _ _ _ isClosed_Icc h
      · by_cases h : t ∈ Icc S (S + T)
        · exact (two i t h).1
        · exact outside _ _ _ _ isClosed_Icc h
    · refine HasDerivWithinAt.union ?_ ?_
      · by_cases h : t ∈ Icc 0 S
        · exact (one i t h).2
        · exact outside _ _ _ _ isClosed_Icc h
      · by_cases h : t ∈ Icc S (S + T)
        · exact (two i t h).2
        · exact outside _ _ _ _ isClosed_Icc h
  · have h := late i (S + t) (by linarith [ht.1])
    rwa [add_sub_cancel_left] at h

/-- Step after step. `Held k q v` says that bodies at `q` with velocities `v` are within the bounds
before step `k`, which takes a time `T k`. If each step goes on and keeps its bounds, then from a
start within the bounds there is a motion for all of the time, and every such motion is within the
bounds after every step. -/
theorem the_bounds_hold_after_every_step {ι F : Type*} [Fintype ι] [DecidableEq ι]
    [NormedAddCommGroup F] [InnerProductSpace ℝ F] (p : ι → ℝ) (N : ℕ) (T : ℕ → ℝ)
    (hT : ∀ k, 0 ≤ T k)
    (Held : ℕ → (ι → F) → (ι → F) → Prop)
    (goes_on : ∀ k < N, ∀ q v, Held k q v → ∃ x u : ι → ℝ → F, Moves p x u (T k) ∧
      ∀ i, x i 0 = q i ∧ u i 0 = v i)
    (holds : ∀ k < N, ∀ x u : ι → ℝ → F, Moves p x u (T k) → Held k (x · 0) (u · 0) →
      Held (k + 1) (x · (T k)) (u · (T k)))
    (q v : ι → F) (start : Held 0 q v) (n : ℕ) (hn : n ≤ N) :
    (∃ x u : ι → ℝ → F, Moves p x u (∑ k ∈ Finset.range n, T k) ∧
      ∀ i, x i 0 = q i ∧ u i 0 = v i) ∧
    ∀ x u : ι → ℝ → F, Moves p x u (∑ k ∈ Finset.range n, T k) →
      (∀ i, x i 0 = q i ∧ u i 0 = v i) →
      ∀ k ≤ n, Held k (x · (∑ l ∈ Finset.range k, T l)) (u · (∑ l ∈ Finset.range k, T l)) := by
  have pos : ∀ n, 0 ≤ ∑ k ∈ Finset.range n, T k := fun n => Finset.sum_nonneg fun k _ => hT k
  have every : ∀ n ≤ N, ∀ x u : ι → ℝ → F, Moves p x u (∑ k ∈ Finset.range n, T k) →
      (∀ i, x i 0 = q i ∧ u i 0 = v i) →
      ∀ k ≤ n, Held k (x · (∑ l ∈ Finset.range k, T l)) (u · (∑ l ∈ Finset.range k, T l)) := by
    intro n hn x u law at_start k
    induction k with
    | zero =>
      intro _
      simp only [Finset.range_zero, Finset.sum_empty, (at_start _).1, (at_start _).2]
      exact start
    | succ k ih =>
      intro hk
      have h := ih (by omega)
      have less : ∑ l ∈ Finset.range k, T l + T k ≤ ∑ l ∈ Finset.range n, T l := by
        rw [← Finset.sum_range_succ]
        exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.range_mono hk) fun l _ _ => hT l
      have sub : Icc 0 (∑ l ∈ Finset.range k, T l + T k) ⊆ Icc 0 (∑ l ∈ Finset.range n, T l) :=
        Icc_subset_Icc_right less
      have short : Moves p x u (∑ l ∈ Finset.range k, T l + T k) := fun i t ht =>
        ⟨(law i t (sub ht)).1.mono sub, (law i t (sub ht)).2.mono sub⟩
      have later := a_motion_may_start_later p x u _ _ (pos k) short
      have next := holds k (by omega) _ _ later (by simpa only [add_zero] using h)
      rw [Finset.sum_range_succ]
      exact next
  refine ⟨?_, every n hn⟩
  induction n with
  | zero =>
    -- Nothing has passed yet, so a path through the start will do.
    refine ⟨fun i _ => q i, fun i _ => v i, fun i t ht => ?_, fun i => ⟨rfl, rfl⟩⟩
    rw [Finset.range_zero, Finset.sum_empty, Icc_self]
    exact ⟨HasFDerivWithinAt.of_subsingleton subsingleton_singleton,
      HasFDerivWithinAt.of_subsingleton subsingleton_singleton⟩
  | succ n ih =>
    obtain ⟨x, u, law, h⟩ := ih (by omega)
    obtain ⟨y, w, more, meet⟩ := goes_on n (by omega) _ _ (every n (by omega) x u law h n le_rfl)
    obtain ⟨z, r, all, early, _⟩ := a_motion_goes_on_from_its_end p x u y w _ _ (pos n) (hT n)
      law more meet
    refine ⟨z, r, by rwa [Finset.sum_range_succ], fun i => ?_⟩
    rw [(early i 0 (pos n)).1, (early i 0 (pos n)).2]
    exact h i

/-- One call of `_Run.step`, before `_shorten`: the numbers it starts from, what it works out, and
the checks that it passes. A run that fails one of them is given up. The places are `X`, the
velocities `Y`, and `bits` is `fine + down`, and `unit` is `fine + down + scale`. -/
structure Step (m : ℕ) (top bottom : Fin 3 → ℤ) where
  fine : ℕ
  down : ℕ
  scale : ℕ
  shift : ℕ
  order : ℕ
  X : Fin 3 → Fin m → ℤ
  Y : Fin 3 → Fin m → ℤ
  off : ℤ
  slip : ℤ
  off0 : 0 < off
  heavy : ∀ i, 0 < top i * 2 ^ (2 * fine) / bottom i
  -- `_plan`
  rch : ℤ
  step : ℤ
  n : Fin 3 → Fin 3 → ℤ
  n_is : ∀ i j, n i j = near down fun a => X j a - X i a
  n0 : ∀ i j, i ≠ j → 0 < n i j
  step0 : 0 < step
  quarter : 4 * step ≤ rch
  rch_is : ∀ i j, i ≠ j → rch ≤ reach fine (near down (fun a => Y j a - Y i a) + 2)
    (plan_pull fine top bottom n i + plan_pull fine top bottom n j) (n i j)
  -- `_grow`
  tops : Fin 3 → Fin 3 → ℤ
  bottoms : Fin 3 → Fin 3 → ℤ
  bottoms0 : ∀ i j, 0 < bottoms i j
  both : ∀ i j, (tops i j / bottoms i j : ℝ) = top i / bottom i + top j / bottom j
  stiff : ℤ
  stiff0 : 0 ≤ stiff
  stiff_is : ∀ i, ∑ j ∈ Finset.univ.erase i, round_up
    (2 * tops i j * 256 ^ 3 * 2 ^ (4 * fine)) (bottoms i j * 239 ^ 3 * n i j ^ 3) ≤ stiff
  brief : angle fine stiff step * 25 ≤ 2 ^ fine
  gap : ∀ i j, i ≠ j → round_up (new_off fine stiff step off slip *
    (lightness fine (top i) (bottom i) + lightness fine (top j) (bottom j))) (2 ^ fine) * 256
      ≤ n i j * 2 ^ (down + scale)
  -- `_series`, where the step is written without its zeros
  step' : ℤ
  same : (step' : ℝ) / 2 ^ shift = step / 2 ^ fine
  C : Worked m (fine + down) shift order step' top bottom
  start_q : ∀ i a, C.q i a 0 = X i a ∧ C.eq i a 0 = 0
  start_v : ∀ i a, C.v i a 0 = Y i a ∧ C.ev i a 0 = 0

/-- How long the step takes. -/
noncomputable def Step.time {m : ℕ} {top bottom : Fin 3 → ℤ} (S : Step m top bottom) : ℝ :=
  S.step / 2 ^ S.fine

/-- The places after the step. -/
def Step.X' {m : ℕ} {top bottom : Fin 3 → ℤ} (S : Step m top bottom) (i : Fin 3) (a : Fin m) : ℤ :=
  ∑ k ∈ Finset.range (S.order + 1), S.C.q i a k

/-- The velocities after the step. -/
def Step.Y' {m : ℕ} {top bottom : Fin 3 → ℤ} (S : Step m top bottom) (i : Fin 3) (a : Fin m) : ℤ :=
  ∑ k ∈ Finset.range (S.order + 1), S.C.v i a k

/-- `off` after the step. -/
def Step.off' {m : ℕ} {top bottom : Fin 3 → ℤ} (S : Step m top bottom) : ℤ :=
  new_off S.fine S.stiff S.step S.off S.slip + together S.fine top bottom (fun i =>
    end_error S.down S.order (moved S.fine (near S.down (S.Y i) + 2)
      (plan_pull S.fine top bottom S.n i) S.rch) (S.C.eq i)) * 2 ^ S.scale

/-- `slip` after the step. -/
def Step.slip' {m : ℕ} {top bottom : Fin 3 → ℤ} (S : Step m top bottom) : ℤ :=
  new_slip S.fine S.stiff S.step S.off S.slip + together S.fine top bottom (fun i =>
    end_error S.down S.order (turn S.fine (plan_pull S.fine top bottom S.n i) S.rch)
      (S.C.ev i)) * 2 ^ S.scale

/-- Bodies at `q` with velocities `v` are within `off` and `slip` of the numbers `X` and `Y`. -/
def Within {m : ℕ} (top bottom : Fin 3 → ℤ) (bits unit : ℕ) (X Y : Fin 3 → Fin m → ℤ)
    (off slip : ℤ) (q v : Fin 3 → EuclideanSpace ℝ (Fin m)) : Prop :=
  weighted (fun i => (top i / bottom i : ℝ)) (fun i => q i - exact_arrow bits (X i))
      ≤ off / 2 ^ unit ∧
    weighted (fun i => (top i / bottom i : ℝ)) (fun i => v i - exact_arrow bits (Y i))
      ≤ slip / 2 ^ unit

/-- The bodies at `q` with velocities `v` are within the bounds that the step starts from. -/
def Step.Holds {m : ℕ} {top bottom : Fin 3 → ℤ} (S : Step m top bottom)
    (q v : Fin 3 → EuclideanSpace ℝ (Fin m)) : Prop :=
  Within top bottom (S.fine + S.down) (S.fine + S.down + S.scale) S.X S.Y S.off S.slip q v

/-- The bodies at `q` with velocities `v` are within the bounds that the step ends with. -/
def Step.Ends {m : ℕ} {top bottom : Fin 3 → ℤ} (S : Step m top bottom)
    (q v : Fin 3 → EuclideanSpace ℝ (Fin m)) : Prop :=
  Within top bottom (S.fine + S.down) (S.fine + S.down + S.scale) S.X' S.Y' S.off' S.slip' q v

/-- `next` starts from what `S` ends with. Either no digits are dropped between them, or
`_shorten` drops `less` of them and adds what is lost to both bounds. -/
def Step.Leads {m : ℕ} {top bottom : Fin 3 → ℤ} (S next : Step m top bottom) : Prop :=
  next.fine + next.down + next.scale = S.fine + S.down + S.scale ∧ ∃ less : ℕ,
    S.fine + S.down = next.fine + next.down + less ∧
    (∀ i a, next.X i a = S.X' i a / 2 ^ less ∧ next.Y i a = S.Y' i a / 2 ^ less) ∧
    (less = 0 ∧ next.off = S.off' ∧ next.slip = S.slip' ∨
      next.off = S.off' + together S.fine top bottom (fun _ => m) * 2 ^ next.scale ∧
      next.slip = S.slip' + together S.fine top bottom (fun _ => m) * 2 ^ next.scale)

/-- A step keeps every true motion within its bounds, and there is one. -/
theorem a_step_is_right {m : ℕ} {top bottom : Fin 3 → ℤ} (ht : ∀ i, 0 < top i)
    (hb : ∀ i, 0 < bottom i) (S : Step m top bottom) :
    (∀ q v, S.Holds q v → ∃ x u : Fin 3 → ℝ → EuclideanSpace ℝ (Fin m),
      Moves (fun i => (top i / bottom i : ℝ)) x u S.time ∧ ∀ i, x i 0 = q i ∧ u i 0 = v i) ∧
    ∀ x u : Fin 3 → ℝ → EuclideanSpace ℝ (Fin m),
      Moves (fun i => (top i / bottom i : ℝ)) x u S.time → S.Holds (x · 0) (u · 0) →
      S.Ends (x · S.time) (u · S.time) ∧
        ∀ t ∈ Icc 0 S.time, ∀ i j, i ≠ j → x j t ≠ x i t := by
  constructor
  · intro q v h
    exact the_true_motion_goes_on S.X S.Y top bottom ht hb S.heavy S.rch S.step S.n S.n_is S.n0
      S.step0 S.quarter S.rch_is S.stiff S.off S.slip S.stiff0 S.off0 S.gap q v h.1 h.2
  · intro x u law h
    have brief : angle S.fine S.stiff S.step ≤ 2 ^ S.fine := by
      have a := S.brief
      have b : (0 : ℤ) < 2 ^ S.fine := by positivity
      omega
    have all := one_step_holds_the_true_motion S.X S.Y top bottom ht hb S.heavy S.rch S.step S.step'
      S.n S.n_is S.n0 S.step0 S.quarter S.rch_is S.tops S.bottoms S.bottoms0 S.both S.stiff
      S.stiff_is brief S.off S.slip S.off0 S.gap S.same S.C S.start_q S.start_v x u law h.1 h.2
    exact ⟨⟨all.1, all.2.1⟩, all.2.2⟩

/-- What is within the bounds after a step is within those that the next step starts from. -/
theorem the_next_step_takes_over {m : ℕ} {top bottom : Fin 3 → ℤ} (ht : ∀ i, 0 < top i)
    (hb : ∀ i, 0 < bottom i) (S next : Step m top bottom) (leads : S.Leads next)
    (q v : Fin 3 → EuclideanSpace ℝ (Fin m))
    (h : S.Ends q v) : next.Holds q v := by
  obtain ⟨unit, less, bits, digits, how⟩ := leads
  have hX : next.X = fun i a => S.X' i a / 2 ^ less := funext₂ fun i a => (digits i a).1
  have hY : next.Y = fun i a => S.Y' i a / 2 ^ less := funext₂ fun i a => (digits i a).2
  unfold Step.Holds
  unfold Step.Ends at h
  rw [← unit, bits] at h
  rw [hX, hY]
  rcases how with ⟨rfl, a, b⟩ | ⟨a, b⟩
  · rw [a, b]
    simpa using h
  · rw [a, b]
    exact ⟨shortening_is_counted S.fine less _ _ top bottom ht hb S.X' S.off' q h.1,
      shortening_is_counted S.fine less _ _ top bottom ht hb S.Y' S.slip' v h.2⟩

/-- **The bounds of a run hold.** `S 0`, `S 1`, ... up to `S (N - 1)` are its steps, and each starts
from what the one before ends with. If the true bodies start within the first bounds, then they have
a motion by Newton's law up to the end of the last step. And every such motion is within the bounds
at the start and at the end of each step, and at no time are two of the bodies in one place. -/
theorem the_bounds_of_a_run_hold {m : ℕ} {top bottom : Fin 3 → ℤ} (ht : ∀ i, 0 < top i)
    (hb : ∀ i, 0 < bottom i) (N : ℕ) (S : ℕ → Step m top bottom)
    (leads : ∀ k, k + 1 < N → (S k).Leads (S (k + 1)))
    (q v : Fin 3 → EuclideanSpace ℝ (Fin m)) (start : (S 0).Holds q v) :
    (∃ x u : Fin 3 → ℝ → EuclideanSpace ℝ (Fin m),
      Moves (fun i => (top i / bottom i : ℝ)) x u (∑ k ∈ Finset.range N, (S k).time) ∧
      ∀ i, x i 0 = q i ∧ u i 0 = v i) ∧
    ∀ x u : Fin 3 → ℝ → EuclideanSpace ℝ (Fin m),
      Moves (fun i => (top i / bottom i : ℝ)) x u (∑ k ∈ Finset.range N, (S k).time) →
      (∀ i, x i 0 = q i ∧ u i 0 = v i) → ∀ k < N,
        (S k).Holds (x · (∑ l ∈ Finset.range k, (S l).time))
          (u · (∑ l ∈ Finset.range k, (S l).time)) ∧
        (S k).Ends (x · (∑ l ∈ Finset.range (k + 1), (S l).time))
          (u · (∑ l ∈ Finset.range (k + 1), (S l).time)) ∧
        ∀ t ∈ Icc 0 (S k).time, ∀ i j, i ≠ j →
          x j (∑ l ∈ Finset.range k, (S l).time + t) ≠
            x i (∑ l ∈ Finset.range k, (S l).time + t) := by
  have all := the_bounds_hold_after_every_step (fun i => (top i / bottom i : ℝ)) N
    (fun k => (S k).time) (fun k => div_nonneg (by exact_mod_cast (S k).step0.le) (by positivity))
    (fun k q v => (k < N → (S k).Holds q v) ∧ ∀ j, j + 1 = k → (S j).Ends q v)
    (fun k hk q v h => (a_step_is_right ht hb (S k)).1 q v (h.1 hk))
    (fun k hk x u law h => by
      have e := ((a_step_is_right ht hb (S k)).2 x u law (h.1 hk)).1
      refine ⟨fun more => the_next_step_takes_over ht hb _ _ (leads k more) _ _ e, ?_⟩
      intro j hj
      obtain rfl : j = k := by omega
      exact e)
    q v ⟨fun _ => start, fun j hj => by omega⟩ N le_rfl
  refine ⟨all.1, fun x u law h k hk => ?_⟩
  have now := (all.2 x u law h k hk.le).1 hk
  refine ⟨now, (all.2 x u law h (k + 1) hk).2 k rfl, ?_⟩
  have pos : ∀ n, 0 ≤ (S n).time := fun n =>
    div_nonneg (by exact_mod_cast (S n).step0.le) (by positivity)
  have less : ∑ l ∈ Finset.range k, (S l).time + (S k).time
      ≤ ∑ l ∈ Finset.range N, (S l).time := by
    rw [← Finset.sum_range_succ]
    exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.range_mono hk) fun l _ _ => pos l
  have sub : Icc 0 (∑ l ∈ Finset.range k, (S l).time + (S k).time)
      ⊆ Icc 0 (∑ l ∈ Finset.range N, (S l).time) := Icc_subset_Icc_right less
  have later := a_motion_may_start_later _ x u (∑ l ∈ Finset.range k, (S l).time) (S k).time
    (Finset.sum_nonneg fun l _ => pos l)
    fun i t ht => ⟨(law i t (sub ht)).1.mono sub, (law i t (sub ht)).2.mono sub⟩
  exact ((a_step_is_right ht hb (S k)).2 _ _ later (by simpa only [add_zero] using now)).2
