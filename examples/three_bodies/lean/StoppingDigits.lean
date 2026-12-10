import Mathlib

/-!
More bits take a run to any time. This has Lemmas 4 to 7 of `notes/2-every-escape-is-found.md`: how
long a step is, what it adds to the error, and what many steps make of that. The files of Python are
not read here. Each theorem says which rules it starts from.
-/

open Filter Topology

/-! ### What one step adds -/

/-- The bounds that a step works out for the errors of its coefficients, as it goes from one to the
next. `x` and `v` are the largest error of coefficient `n` of a place and of a speed, `s` and `c` of
a squared distance and of its power `-3/2`, and `p` of a pull. `u` is the last bit. A coefficient of
number `i` is at most a constant times `4⁻ⁱ`, and the program rounds its size up by a share `φ` of
the largest. -/
structure ErrorRules (α β γ θ κ φ u : ℝ) (N : ℕ) (x v s c p : ℕ → ℝ) : Prop where
  positive : ∀ n, 0 ≤ x n ∧ 0 ≤ v n ∧ 0 ≤ s n ∧ 0 ≤ c n ∧ 0 ≤ p n
  start : x 0 = 0 ∧ v 0 = 0
  square : ∀ n < N, s n ≤ α * ∑ j ∈ Finset.range (n + 1), ((1 / 4) ^ (n - j) + φ) * x j + κ * u
  cube : ∀ n < N, c n ≤ ∑ j ∈ Finset.range n, (1.7 * (1 / 4) ^ (n - j) + φ) * c j
    + γ * ∑ j ∈ Finset.range (n + 1), ((1 / 4) ^ (n - j) + φ) * s j + κ * u
  pull : ∀ n < N, p n ≤ β * ∑ j ∈ Finset.range (n + 1), ((1 / 4) ^ (n - j) + φ) * (c j + x j)
    + κ * u
  speed : ∀ n < N, v (n + 1) ≤ θ / (n + 1) * p n + κ * u
  place : ∀ n < N, x (n + 1) ≤ θ / (n + 1) * v n + κ * u

lemma quarter_sum (n : ℕ) :
    ∑ j ∈ Finset.range n, ((1 : ℝ) / 4) ^ (n - j) * 2 ^ j ≤ 2 ^ n / 7 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ]
    have : ∑ j ∈ Finset.range n, ((1 : ℝ) / 4) ^ (n + 1 - j) * 2 ^ j
        = 1 / 4 * ∑ j ∈ Finset.range n, ((1 : ℝ) / 4) ^ (n - j) * 2 ^ j := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun j hj => ?_
      rw [Nat.succ_sub (Finset.mem_range.1 hj).le, pow_succ]; ring
    rw [this, show n + 1 - n = 1 by omega, pow_one, pow_succ]
    linarith

lemma plain_sum (n : ℕ) : ∑ j ∈ Finset.range n, (2 : ℝ) ^ j ≤ 2 ^ n := by
  induction n with
  | zero => simp
  | succ n ih => rw [Finset.sum_range_succ, pow_succ]; linarith

/-- Sums with weights that fall by 4 do not grow faster than by 2. -/
lemma weighted {φ P : ℝ} (hφ0 : 0 ≤ φ) (hφ : φ ≤ 1 / 4) (hP : 0 ≤ P) (n : ℕ) (y : ℕ → ℝ)
    (h : ∀ j ≤ n, y j ≤ P * 2 ^ j) :
    ∑ j ∈ Finset.range (n + 1), ((1 / 4) ^ (n - j) + φ) * y j ≤ 2 * P * 2 ^ n := by
  have a : ∑ j ∈ Finset.range (n + 1), ((1 / 4) ^ (n - j) + φ) * y j
      ≤ ∑ j ∈ Finset.range (n + 1), P * (((1 : ℝ) / 4) ^ (n - j) * 2 ^ j + φ * 2 ^ j) := by
    refine Finset.sum_le_sum fun j hj => ?_
    have := h j (Nat.lt_succ_iff.1 (Finset.mem_range.1 hj))
    calc _ ≤ ((1 / 4) ^ (n - j) + φ) * (P * 2 ^ j) := by gcongr
      _ = _ := by ring
  refine a.trans ?_
  rw [← Finset.mul_sum, Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_range_succ]
  have b := quarter_sum n
  have c := plain_sum (n + 1)
  rw [pow_succ] at c
  have d : φ * ∑ j ∈ Finset.range (n + 1), (2 : ℝ) ^ j ≤ 1 / 4 * (2 ^ n * 2) := by
    gcongr
  rw [Nat.sub_self, pow_zero, one_mul]
  have e : (0 : ℝ) < 2 ^ n := by positivity
  nlinarith

/-- The recursion for the cube holds itself down. -/
lemma cube_settles {φ X : ℝ} (hφ0 : 0 ≤ φ) (hφ : φ ≤ 1 / 4) (hX : 0 ≤ X) (n : ℕ) (c : ℕ → ℝ)
    (h : ∀ m ≤ n, c m ≤ ∑ j ∈ Finset.range m, (1.7 * (1 / 4) ^ (m - j) + φ) * c j + X * 2 ^ m) :
    ∀ m ≤ n, c m ≤ 2 * X * 2 ^ m := by
  intro m
  induction m using Nat.strong_induction_on with
  | _ m ih =>
    intro hm
    have a : ∑ j ∈ Finset.range m, (1.7 * (1 / 4) ^ (m - j) + φ) * c j
        ≤ ∑ j ∈ Finset.range m, 2 * X * (1.7 * (((1 : ℝ) / 4) ^ (m - j) * 2 ^ j) + φ * 2 ^ j) := by
      refine Finset.sum_le_sum fun j hj => ?_
      have := ih j (Finset.mem_range.1 hj) (by have := Finset.mem_range.1 hj; omega)
      calc _ ≤ (1.7 * (1 / 4) ^ (m - j) + φ) * (2 * X * 2 ^ j) := by gcongr
        _ = _ := by ring
    rw [← Finset.mul_sum, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum] at a
    have b := quarter_sum m
    have d : φ * ∑ j ∈ Finset.range m, (2 : ℝ) ^ j ≤ 1 / 4 * 2 ^ m := by
      gcongr; exact plain_sum m
    have e : (0 : ℝ) < 2 ^ m := by positivity
    have f : 2 * X * (1.7 * ∑ j ∈ Finset.range m, ((1 : ℝ) / 4) ^ (m - j) * 2 ^ j
        + φ * ∑ j ∈ Finset.range m, (2 : ℝ) ^ j) ≤ 2 * X * (1 / 2 * 2 ^ m) := by
      gcongr; linarith
    linarith [h m hm]

/-- A bound that is multiplied by `a / (n + 1)` and then raised by `k` stays bounded. -/
lemma tamed (a k : ℝ) (hk : 0 ≤ k) :
    ∃ f : ℕ → ℝ, Monotone f ∧ (∀ n, 0 ≤ f n) ∧ (∀ n, a / (n + 1) * f n + k ≤ f (n + 1)) ∧
      ∃ K, ∀ n, f n ≤ K := by
  obtain ⟨n₀, hn₀⟩ := exists_nat_ge (2 * a)
  let f : ℕ → ℝ := fun n => Nat.rec (2 * k) (fun n y => max y (a / (n + 1) * y + k)) n
  have succ : ∀ n, f (n + 1) = max (f n) (a / (n + 1) * f n + k) := fun n => rfl
  have mono : Monotone f := monotone_nat_of_le_succ fun n => by rw [succ]; exact le_max_left _ _
  have pos : ∀ n, 2 * k ≤ f n := fun n => mono (Nat.zero_le n)
  refine ⟨f, mono, fun n => by linarith [pos n], fun n => by rw [succ]; exact le_max_right _ _,
    f n₀, fun n => ?_⟩
  rcases le_total n n₀ with h | h
  · exact mono h
  · induction n, h using Nat.le_induction with
    | base => exact le_rfl
    | succ n hn ih =>
      rw [succ]
      refine max_le ih ?_
      have c : (n₀ : ℝ) ≤ n := by exact_mod_cast hn
      have q : a / (n + 1) ≤ 1 / 2 := by
        rw [div_le_iff₀ (by positivity)]; linarith
      have : a / (n + 1) * f n ≤ 1 / 2 * f n₀ := by
        have : 0 ≤ f n := by linarith [pos n]
        gcongr
      linarith [pos n₀]

/-- Every error in a step is at most a constant times `2ⁿ` last bits. The constant does not depend
on how many bits there are. -/
lemma coefficients_stay_good (α β γ θ κ : ℝ) (hα : 0 ≤ α) (hβ : 0 ≤ β) (hγ : 0 ≤ γ) (hθ : 0 ≤ θ)
    (hκ : 0 ≤ κ) : ∃ C ≥ 0, ∀ φ u N x v s c p, 0 ≤ φ → φ ≤ 1 / 4 → 0 ≤ u →
      ErrorRules α β γ θ κ φ u N x v s c p →
      (∀ n ≤ N, x n ≤ C * u * 2 ^ n ∧ v n ≤ C * u * 2 ^ n) ∧
        ∀ n < N, s n ≤ C * u * 2 ^ n ∧ c n ≤ C * u * 2 ^ n ∧ p n ≤ C * u * 2 ^ n := by
  -- With places good to `P`, squares are good to `S P`, cubes to `Q P`, and pulls to `A P + k`.
  obtain ⟨A, hA⟩ : ∃ A, A = β * (2 * (2 * (γ * (2 * (α * 2))) + 1)) := ⟨_, rfl⟩
  obtain ⟨k, hk⟩ : ∃ k, k = β * (2 * (2 * (γ * (2 * κ) + κ))) + κ := ⟨_, rfl⟩
  have A0 : 0 ≤ A := by rw [hA]; positivity
  have k0 : 0 ≤ k := by rw [hk]; positivity
  obtain ⟨f, mono, pos, next, K, hK⟩ := tamed (θ * (A + 1)) (θ * k + κ)
    (by positivity)
  have K0 : 0 ≤ K := (pos 0).trans (hK 0)
  have core : ∀ φ u N x v s c p, 0 ≤ φ → φ ≤ 1 / 4 → 0 ≤ u →
      ErrorRules α β γ θ κ φ u N x v s c p → ∀ n < N, ∀ P, 0 ≤ P →
      (∀ j ≤ n, x j ≤ P * u * 2 ^ j) → s n ≤ (α * 2 * P + κ) * u * 2 ^ n ∧
        c n ≤ (2 * (γ * (2 * (α * 2 * P + κ)) + κ)) * u * 2 ^ n ∧
        p n ≤ (A * P + k) * u * 2 ^ n := by
    intro φ u N x v s c p φ0 hφ u0 r n hn P P0 hx
    have one : ∀ m : ℕ, κ * u ≤ κ * u * 2 ^ m := fun m => by
      have : (1 : ℝ) ≤ 2 ^ m := one_le_pow₀ (by norm_num)
      have : 0 ≤ κ * u := by positivity
      nlinarith
    have hs : ∀ m ≤ n, s m ≤ (α * 2 * P + κ) * u * 2 ^ m := by
      intro m hm
      have := weighted φ0 hφ (by positivity : 0 ≤ P * u) m x fun j hj => hx j (hj.trans hm)
      have := mul_le_mul_of_nonneg_left this hα
      linarith [r.square m (by omega), one m]
    have hc : ∀ m ≤ n, c m ≤ 2 * ((γ * (2 * (α * 2 * P + κ)) + κ) * u) * 2 ^ m := by
      refine cube_settles φ0 hφ (by positivity) n c fun m hm => ?_
      have := weighted φ0 hφ (by positivity : 0 ≤ (α * 2 * P + κ) * u) m s fun j hj =>
        hs j (hj.trans hm)
      have := mul_le_mul_of_nonneg_left this hγ
      linarith [r.cube m (by omega), one m]
    refine ⟨hs n le_rfl, by linarith [hc n le_rfl], ?_⟩
    have := weighted φ0 hφ
      (by positivity : 0 ≤ 2 * ((γ * (2 * (α * 2 * P + κ)) + κ) * u) + P * u) n
      (fun j => c j + x j) fun j hj => by linarith [hc j hj, hx j hj]
    have := mul_le_mul_of_nonneg_left this hβ
    have e : β * (2 * (2 * ((γ * (2 * (α * 2 * P + κ)) + κ) * u) + P * u) * 2 ^ n)
        + κ * u * 2 ^ n = (A * P + k) * u * 2 ^ n := by rw [hA, hk]; ring
    linarith [r.pull n hn, one n]
  have all : ∀ φ u N x v s c p, 0 ≤ φ → φ ≤ 1 / 4 → 0 ≤ u →
      ErrorRules α β γ θ κ φ u N x v s c p → ∀ n ≤ N, ∀ j ≤ n,
        x j ≤ f n * u * 2 ^ j ∧ v j ≤ f n * u * 2 ^ j := by
    intro φ u N x v s c p φ0 hφ u0 r n
    induction n with
    | zero =>
      intro _ j hj
      obtain rfl : j = 0 := by omega
      have := pos 0
      rw [r.start.1, r.start.2]; constructor <;> positivity
    | succ n ih =>
      intro hn j hj
      have before := ih (by omega)
      have fn := pos n
      rcases Nat.lt_or_ge j (n + 1) with h | h
      · have m := mono (Nat.le_succ n)
        have b := before j (by omega)
        have : f n * u * 2 ^ j ≤ f (n + 1) * u * 2 ^ j := by gcongr
        exact ⟨b.1.trans this, b.2.trans this⟩
      · obtain rfl : j = n + 1 := by omega
        have pulls := (core φ u N x v s c p φ0 hφ u0 r n (by omega) (f n) fn
          fun i hi => (before i hi).1).2.2
        have speeds := (before n le_rfl).2
        have t0 : 0 ≤ θ / ((n : ℝ) + 1) := by positivity
        have t1 : θ / ((n : ℝ) + 1) ≤ θ :=
          div_le_self hθ (by linarith [(n.cast_nonneg : (0 : ℝ) ≤ n)])
        have pw : (1 : ℝ) ≤ 2 ^ n := one_le_pow₀ (by norm_num)
        have pw' : (2 : ℝ) ^ (n + 1) = 2 * 2 ^ n := by ring
        have nx := next n
        have target : (θ / ((n : ℝ) + 1) * ((A + 1) * f n + k) + κ) * u * 2 ^ n
            ≤ f (n + 1) * u * 2 ^ (n + 1) := by
          have a : θ / ((n : ℝ) + 1) * ((A + 1) * f n + k) + κ ≤ f (n + 1) := by
            have : θ * (A + 1) / ((n : ℝ) + 1) * f n = θ / ((n : ℝ) + 1) * ((A + 1) * f n) := by
              ring
            have : θ / ((n : ℝ) + 1) * k ≤ θ * k := by gcongr
            linarith
          calc _ ≤ f (n + 1) * u * 2 ^ n := by gcongr
            _ ≤ f (n + 1) * u * 2 ^ (n + 1) := by
              have := pos (n + 1)
              gcongr
              · norm_num
              · omega
        have low : κ * u ≤ κ * u * 2 ^ n := by
          have : 0 ≤ κ * u := by positivity
          nlinarith
        constructor
        · have a := r.place n (by omega)
          have b : θ / ((n : ℝ) + 1) * v n ≤ θ / ((n : ℝ) + 1) * (f n * u * 2 ^ n) := by gcongr
          have c' : 0 ≤ θ / ((n : ℝ) + 1) * ((A * f n + k) * u * 2 ^ n) := by positivity
          refine le_trans ?_ target
          linarith
        · have a := r.speed n (by omega)
          have b : θ / ((n : ℝ) + 1) * p n ≤ θ / ((n : ℝ) + 1) * ((A * f n + k) * u * 2 ^ n) := by
            gcongr
          have c' : 0 ≤ θ / ((n : ℝ) + 1) * (f n * u * 2 ^ n) := by positivity
          refine le_trans ?_ target
          linarith
  obtain ⟨C, hC⟩ : ∃ C, C = max K (max (α * 2 * K + κ)
    (max (2 * (γ * (2 * (α * 2 * K + κ)) + κ)) (A * K + k))) := ⟨_, rfl⟩
  have c₁ : K ≤ C := hC ▸ le_max_left _ _
  have c₂ : α * 2 * K + κ ≤ C := hC ▸ (le_max_left _ _).trans (le_max_right _ _)
  have c₃ : 2 * (γ * (2 * (α * 2 * K + κ)) + κ) ≤ C :=
    hC ▸ ((le_max_left _ _).trans (le_max_right _ _)).trans (le_max_right _ _)
  have c₄ : A * K + k ≤ C :=
    hC ▸ ((le_max_right _ _).trans (le_max_right _ _)).trans (le_max_right _ _)
  refine ⟨C, K0.trans c₁, fun φ u N x v s c p φ0 hφ u0 r => ?_⟩
  have good : ∀ n ≤ N, x n ≤ K * u * 2 ^ n ∧ v n ≤ K * u * 2 ^ n := by
    intro n hn
    have a := all φ u N x v s c p φ0 hφ u0 r n hn n le_rfl
    have : f n * u * 2 ^ n ≤ K * u * 2 ^ n := by gcongr; exact hK n
    exact ⟨a.1.trans this, a.2.trans this⟩
  refine ⟨fun n hn => ⟨(good n hn).1.trans (by gcongr), (good n hn).2.trans (by gcongr)⟩,
    fun n hn => ?_⟩
  have a := core φ u N x v s c p φ0 hφ u0 r n hn K K0 fun j hj => (good j (by omega)).1
  exact ⟨a.1.trans (by gcongr), a.2.1.trans (by gcongr), a.2.2.trans (by gcongr)⟩

/-- With `b` bits and at most `b / 2 + 2` coefficients, every error bound in a step, and the sum of
all that a step adds, is at most a constant over `2 ^ (b / 2)`. The constant is the same for every
`b`. So the new error of a step goes to 0 as the bits grow, although the sizes are kept to a fixed
share `φ` only. -/
theorem the_new_error_of_a_step_vanishes (α β γ θ κ : ℝ) (hα : 0 ≤ α) (hβ : 0 ≤ β) (hγ : 0 ≤ γ)
    (hθ : 0 ≤ θ) (hκ : 0 ≤ κ) : ∃ C, ∀ (b N : ℕ) φ x v s c p, 0 ≤ φ → φ ≤ 1 / 4 → N ≤ b / 2 + 2 →
      ErrorRules α β γ θ κ φ ((1 / 2) ^ b) N x v s c p →
      (∀ n < N, x n ≤ C * (1 / 2) ^ (b / 2) ∧ s n ≤ C * (1 / 2) ^ (b / 2) ∧
        c n ≤ C * (1 / 2) ^ (b / 2)) ∧
      ∑ n ∈ Finset.range (N + 1), (x n + v n) ≤ C * (1 / 2) ^ (b / 2) := by
  obtain ⟨C, C0, h⟩ := coefficients_stay_good α β γ θ κ hα hβ hγ hθ hκ
  refine ⟨16 * C, fun b N φ x v s c p φ0 hφ hN r => ?_⟩
  obtain ⟨g, g'⟩ := h φ _ N x v s c p φ0 hφ (by positivity) r
  have bits : ((1 : ℝ) / 2) ^ b * 2 ^ (b / 2 + 3) ≤ 8 * (1 / 2) ^ (b / 2) := by
    have e : ((1 : ℝ) / 2) ^ b = (1 / 2) ^ (b - b / 2) * (1 / 2) ^ (b / 2) := by
      rw [← pow_add]; congr 1; omega
    have e' : ((1 : ℝ) / 2) ^ (b / 2) * 2 ^ (b / 2 + 3) = 8 := by
      rw [pow_add, ← mul_assoc, ← mul_pow]; norm_num
    rw [e, mul_assoc, e', mul_comm]
    gcongr ?_ * ?_
    exact pow_le_pow_of_le_one (by norm_num) (by norm_num) (by omega)
  have each : ∀ n ≤ N, C * (1 / 2) ^ b * 2 ^ n ≤ 16 * C * (1 / 2) ^ (b / 2) := by
    intro n hn
    have : (2 : ℝ) ^ n ≤ 2 ^ (b / 2 + 3) := pow_le_pow_right₀ (by norm_num) (by omega)
    calc _ ≤ C * (1 / 2) ^ b * 2 ^ (b / 2 + 3) := by gcongr
      _ = C * ((1 / 2) ^ b * 2 ^ (b / 2 + 3)) := by ring
      _ ≤ C * (8 * (1 / 2) ^ (b / 2)) := by gcongr
      _ ≤ _ := by have : 0 ≤ C * ((1 : ℝ) / 2) ^ (b / 2) := by positivity
                  linarith
  refine ⟨fun n hn => ⟨(g n hn.le).1.trans (each n hn.le), (g' n hn).1.trans (each n hn.le),
    (g' n hn).2.1.trans (each n hn.le)⟩, ?_⟩
  calc ∑ n ∈ Finset.range (N + 1), (x n + v n)
      ≤ ∑ n ∈ Finset.range (N + 1), 2 * (C * (1 / 2) ^ b) * 2 ^ n := by
        refine Finset.sum_le_sum fun n hn => ?_
        have := g n (Nat.lt_succ_iff.1 (Finset.mem_range.1 hn))
        linarith
    _ = 2 * (C * (1 / 2) ^ b) * ∑ n ∈ Finset.range (N + 1), 2 ^ n := by rw [Finset.mul_sum]
    _ ≤ 2 * (C * (1 / 2) ^ b) * 2 ^ (b / 2 + 3) := by
        gcongr
        exact (plain_sum _).trans (pow_le_pow_right₀ (by norm_num) (by omega))
    _ = 2 * C * ((1 / 2) ^ b * 2 ^ (b / 2 + 3)) := by ring
    _ ≤ 2 * C * (8 * (1 / 2) ^ (b / 2)) := by gcongr
    _ = _ := by ring

/-! ### How long a step is -/

variable {S : Type*} [NormedAddCommGroup S]

/-- What `_plan` allows for the pulls on bodies `i` and `j` together: `4.32` times `G m` over the
squared distance, summed over the others of each. -/
noncomputable def pulls (G : ℝ) (m : Fin 3 → ℝ) (y : Fin 3 → S) (i j : Fin 3) : ℝ :=
  ∑ k ∈ Finset.univ.erase i, 4.32 * (G * m k) / ‖y k - y i‖ ^ 2
    + ∑ k ∈ Finset.univ.erase j, 4.32 * (G * m k) / ‖y k - y j‖ ^ 2

/-- On a closed stretch of a motion without collisions, steps have a least length. `h` is a time in
which some pair can use up a quarter of its distance, such as the `reach` of `_plan`. The bound `η`
also holds for every followed motion that is within `ε` of the true one. -/
theorem steps_have_a_least_length (G T : ℝ) (m : Fin 3 → ℝ) (q v : ℝ → Fin 3 → S) (hG : 0 < G)
    (hm : ∀ i, 0 < m i) (hT : 0 ≤ T) (moves : ContinuousOn q (Set.Icc 0 T))
    (speeds : ContinuousOn v (Set.Icc 0 T))
    (apart : ∀ t ∈ Set.Icc 0 T, ∀ i j, i ≠ j → q t i ≠ q t j) :
    ∃ ε > 0, ∃ η > 0, ∀ t ∈ Set.Icc 0 T, ∀ y w : Fin 3 → S, (∀ i, ‖y i - q t i‖ ≤ ε) →
      (∀ i, ‖w i - v t i‖ ≤ ε) → ∀ i j, i ≠ j → ∀ h ≥ 0,
        ‖y j - y i‖ / 4 ≤ ‖w j - w i‖ * h + pulls G m y i j * h ^ 2 / 2 → η ≤ h := by
  have ne : (Set.Icc 0 T).Nonempty := ⟨0, Set.left_mem_Icc.2 hT⟩
  have qi : ∀ i, ContinuousOn (fun t => q t i) (Set.Icc 0 T) := fun i =>
    (continuous_apply i).comp_continuousOn moves
  have vi : ∀ i, ContinuousOn (fun t => v t i) (Set.Icc 0 T) := fun i =>
    (continuous_apply i).comp_continuousOn speeds
  -- The least distance, and the greatest speed.
  obtain ⟨d, d0, hd⟩ : ∃ d > 0, ∀ t ∈ Set.Icc 0 T, ∀ i j, i ≠ j → d ≤ ‖q t j - q t i‖ := by
    have each : ∀ p : Fin 3 × Fin 3, ∃ d > 0, ∀ t ∈ Set.Icc 0 T, p.1 ≠ p.2 →
        d ≤ ‖q t p.2 - q t p.1‖ := by
      intro p
      by_cases hp : p.1 = p.2
      · exact ⟨1, one_pos, fun _ _ h => (h hp).elim⟩
      · obtain ⟨s, hs, least⟩ := isCompact_Icc.exists_isMinOn ne ((qi p.2).sub (qi p.1)).norm
        exact ⟨_, norm_pos_iff.2 (sub_ne_zero.2 (apart s hs _ _ hp).symm), fun t ht _ => least ht⟩
    choose f f0 hf using each
    refine ⟨Finset.univ.inf' Finset.univ_nonempty f, (Finset.lt_inf'_iff _).2 fun p _ => f0 p,
      fun t ht i j hij => (Finset.inf'_le f (Finset.mem_univ (i, j))).trans (hf (i, j) t ht hij)⟩
  obtain ⟨V, V0, hV⟩ : ∃ V ≥ 0, ∀ t ∈ Set.Icc 0 T, ∀ i, ‖v t i‖ ≤ V := by
    obtain ⟨V, hV⟩ := isCompact_Icc.exists_bound_of_continuousOn speeds
    exact ⟨V, (norm_nonneg _).trans (hV 0 (Set.left_mem_Icc.2 hT)),
      fun t ht i => (norm_le_pi_norm (v t) i).trans (hV t ht)⟩
  obtain ⟨A, hA⟩ : ∃ A, A = ∑ k, 4.32 * (G * m k) / (d / 2) ^ 2 := ⟨_, rfl⟩
  have A0 : 0 ≤ A := by
    rw [hA]; exact Finset.sum_nonneg fun k _ => by have := hm k; positivity
  refine ⟨min 1 (d / 4), by positivity, min 1 (d / 8 / (2 * V + 2 + A + 1)), by positivity, ?_⟩
  intro t ht y w hy hw i j hij h h0 far
  have e1 : ∀ i, ‖y i - q t i‖ ≤ d / 4 := fun i => (hy i).trans (min_le_right _ _)
  have e2 : ∀ i, ‖w i - v t i‖ ≤ 1 := fun i => (hw i).trans (min_le_left _ _)
  have wide : ∀ i j, i ≠ j → d / 2 ≤ ‖y j - y i‖ := by
    intro i j hij
    have a := hd t ht i j hij
    have b : q t j - q t i = (y j - y i) - (y j - q t j) + (y i - q t i) := by abel
    have c := norm_add_le ((y j - y i) - (y j - q t j)) (y i - q t i)
    have c' := norm_sub_le (y j - y i) (y j - q t j)
    rw [← b] at c
    linarith [e1 i, e1 j]
  have pace : ‖w j - w i‖ ≤ 2 * V + 2 := by
    have b : w j - w i = ((w j - v t j) + v t j) - ((w i - v t i) + v t i) := by abel
    rw [b]
    linarith [norm_sub_le ((w j - v t j) + v t j) ((w i - v t i) + v t i),
      norm_add_le (w j - v t j) (v t j), norm_add_le (w i - v t i) (v t i), e2 i, e2 j,
      hV t ht i, hV t ht j]
  have one : ∀ i, ∑ k ∈ Finset.univ.erase i, 4.32 * (G * m k) / ‖y k - y i‖ ^ 2 ≤ A := by
    intro i
    rw [hA]
    refine (Finset.sum_le_sum fun k hk => ?_).trans (Finset.sum_le_sum_of_subset_of_nonneg
      (Finset.erase_subset i _) fun k _ _ => by have := hm k; positivity)
    have := hm k
    have := wide i k (Finset.ne_of_mem_erase hk).symm
    gcongr
  have pulled : pulls G m y i j ≤ 2 * A := by unfold pulls; linarith [one i, one j]
  by_contra c
  rw [not_le, lt_min_iff, lt_div_iff₀ (by positivity)] at c
  have a : ‖w j - w i‖ * h ≤ (2 * V + 2) * h := by gcongr
  have h2 : h ^ 2 ≤ h := by nlinarith
  have b : pulls G m y i j * h ^ 2 / 2 ≤ A * h := by
    have : pulls G m y i j * h ^ 2 ≤ 2 * A * h := by gcongr
    linarith
  have := wide i j hij
  nlinarith

/-- While some pair stays within `D`, no step is longer than a fixed time. -/
theorem steps_have_a_greatest_length (k D : ℝ) (hk : 0 < k) :
    ∃ τ, ∀ d v a h : ℝ, 0 < d → d ≤ D → 0 ≤ v → k / d ^ 2 ≤ a → 0 ≤ h →
      v * h + a * h ^ 2 / 2 ≤ d / 4 → h ≤ τ := by
  refine ⟨Real.sqrt (D ^ 3 / k), fun d v a h hd dD hv ha hh short => ?_⟩
  apply Real.le_sqrt_of_sq_le
  rw [le_div_iff₀ hk]
  have a1 : k / d ^ 2 * h ^ 2 ≤ a * h ^ 2 := by gcongr
  have a2 : k / d ^ 2 * h ^ 2 ≤ d := by nlinarith [mul_nonneg hv hh]
  have a3 : k * h ^ 2 ≤ d ^ 3 := by
    have : k * h ^ 2 = k / d ^ 2 * h ^ 2 * d ^ 2 := by field_simp
    rw [this]
    calc _ ≤ d * d ^ 2 := by gcongr
      _ = _ := by ring
  have : d ^ 3 ≤ D ^ 3 := by gcongr
  linarith

/-! ### Many steps -/

/-- `errors_vanish` below, for a run in which the rule holds only while `on b k` is true. -/
lemma errors_vanish_while (Z : ℕ → ℕ → ℝ) (new : ℕ → ℝ) (on : ℕ → ℕ → Prop) (B ε : ℝ) (n : ℕ)
    (hB : 0 ≤ B) (hε : 0 < ε) (small : Tendsto new atTop (𝓝 0)) (start : ∀ b, Z b 0 ≤ new b)
    (rule : ∀ b, ∀ k < n, (∀ j ≤ k, on b j) → (∀ j ≤ k, Z b j ≤ ε) →
      Z b (k + 1) ≤ B * Z b k + new b) :
    ∀ ε' > 0, ∃ b₀, ∀ b ≥ b₀, ∀ k ≤ n, (∀ j < k, on b j) → Z b k ≤ ε' := by
  have main : ∀ k ≤ n, ∀ ε' > 0, ∃ b₀, ∀ b ≥ b₀, ∀ j ≤ k, (∀ i < j, on b i) → Z b j ≤ ε' := by
    intro k
    induction k with
    | zero =>
      intro _ ε' h'
      obtain ⟨b₀, h⟩ := eventually_atTop.1 (small.eventually_lt_const h')
      exact ⟨b₀, fun b hb j hj _ => by
        obtain rfl : j = 0 := by omega
        exact (start b).trans (h b hb).le⟩
    | succ k ih =>
      intro hk ε' h'
      obtain ⟨b₁, h₁⟩ := ih (by omega) (min ε (min ε' (ε' / 2 / (B + 1)))) (by positivity)
      obtain ⟨b₂, h₂⟩ := eventually_atTop.1 (small.eventually_lt_const (half_pos h'))
      refine ⟨max b₁ b₂, fun b hb j hj ok => ?_⟩
      have g := h₁ b ((le_max_left _ _).trans hb)
      rcases Nat.lt_or_ge j (k + 1) with c | c
      · exact (g j (by omega) ok).trans ((min_le_right _ _).trans (min_le_left _ _))
      · obtain rfl : j = k + 1 := by omega
        have a := rule b k (by omega) (fun i hi => ok i (by omega)) fun i hi =>
          (g i hi fun l hl => ok l (by omega)).trans (min_le_left _ _)
        have z := (g k le_rfl fun l hl => ok l (by omega)).trans
          ((min_le_right _ _).trans (min_le_right _ _))
        rw [le_div_iff₀ (by positivity)] at z
        have new' := h₂ b ((le_max_right _ _).trans hb)
        rcases le_total 0 (Z b k) with p | p
        · nlinarith
        · nlinarith [mul_nonpos_of_nonneg_of_nonpos hB p]
  exact main n le_rfl

/-- If the errors grow at most `B` times in a step, and each step adds a new error that goes to 0 as
the bits `b` grow, then the errors after any fixed number of steps go to 0 as well. The rule for a
step is needed only as long as the errors so far are below some `ε`. -/
theorem errors_vanish (Z : ℕ → ℕ → ℝ) (new : ℕ → ℝ) (B ε : ℝ) (n : ℕ) (hB : 0 ≤ B) (hε : 0 < ε)
    (small : Tendsto new atTop (𝓝 0)) (start : ∀ b, Z b 0 ≤ new b)
    (rule : ∀ b, ∀ k < n, (∀ j ≤ k, Z b j ≤ ε) → Z b (k + 1) ≤ B * Z b k + new b) :
    ∀ ε' > 0, ∃ b₀, ∀ b ≥ b₀, ∀ k ≤ n, Z b k ≤ ε' := by
  intro ε' h'
  obtain ⟨b₀, h⟩ := errors_vanish_while Z new (fun _ _ => True) B ε n hB hε small start
    (fun b k hk _ => rule b k hk) ε' h'
  exact ⟨b₀, fun b hb k hk => h b hb k hk fun _ _ => trivial⟩

/-- With enough bits a run reaches a try after the time `T`, with errors as small as we like. `time`
and `Z` are the time and the error of the run with `b` bits after `k` steps. While the time is at
most `T + 9 τ` and the errors are at most `ε`, a step takes between `η` and `τ`. The program tries
its test at every eighth step. -/
theorem enough_bits_reach_a_late_try (time Z : ℕ → ℕ → ℝ) (new : ℕ → ℝ) (B ε η τ T : ℝ)
    (hB : 0 ≤ B) (hε : 0 < ε) (hη : 0 < η) (hτ : 0 ≤ τ) (small : Tendsto new atTop (𝓝 0))
    (start : ∀ b, time b 0 = 0 ∧ Z b 0 ≤ new b)
    (rule : ∀ b k, time b k ≤ T + 9 * τ → (∀ j ≤ k, Z b j ≤ ε) →
      time b k + η ≤ time b (k + 1) ∧ time b (k + 1) ≤ time b k + τ ∧
        Z b (k + 1) ≤ B * Z b k + new b) :
    ∀ ε' > 0, ∃ b₀, ∀ b ≥ b₀, ∃ k, 8 ∣ k ∧ T ≤ time b k ∧ (k = 0 ∨ time b k ≤ T + 8 * τ) ∧
      ∀ j ≤ k, Z b j ≤ ε' := by
  intro ε' h'
  obtain ⟨n, hn⟩ := exists_nat_gt (T / η)
  rw [div_lt_iff₀ hη] at hn
  obtain ⟨b₀, good⟩ := errors_vanish_while Z new (fun b j => time b j ≤ T + 9 * τ) B ε (n + 8) hB hε
    small (fun b => (start b).2) (fun b k _ on h => (rule b k (on k le_rfl) h).2.2) (min ε ε')
    (by positivity)
  refine ⟨b₀, fun b hb => ?_⟩
  have g := good b hb
  -- Within the first `n` steps the run gets to `T`.
  have arrives : ∃ k, k ≤ n ∧ T ≤ time b k := by
    by_contra no
    push Not at no
    have on : ∀ k ≤ n, time b k ≤ T + 9 * τ := fun k hk => by linarith [no k hk]
    have far : ∀ k ≤ n, k * η ≤ time b k := by
      intro k
      induction k with
      | zero => intro _; simp [(start b).1]
      | succ k ih =>
        intro hk
        have := (rule b k (on k (by omega)) fun j hj => (g j (by omega) fun i hi =>
          on i (by omega)).trans (min_le_left _ _)).1
        push_cast
        linarith [ih (by omega)]
    linarith [far n le_rfl, no n le_rfl]
  classical
  obtain ⟨k₀, hk₀⟩ : ∃ k₀, k₀ = Nat.find arrives := ⟨_, rfl⟩
  have first : k₀ ≤ n ∧ T ≤ time b k₀ := hk₀ ▸ Nat.find_spec arrives
  have before : ∀ j < k₀, time b j < T := fun j hj => by
    by_contra c
    exact Nat.find_min arrives (hk₀ ▸ hj) ⟨by omega, not_lt.1 c⟩
  rcases Nat.eq_zero_or_pos k₀ with rfl | pos
  · exact ⟨0, dvd_zero 8, first.2, Or.inl rfl, fun j hj => by
      obtain rfl : j = 0 := by omega
      exact (g 0 (by omega) fun i hi => by omega).trans (min_le_right _ _)⟩
  have fine : ∀ k ≤ n + 8, (∀ j < k, time b j ≤ T + 9 * τ) → ∀ j ≤ k, Z b j ≤ min ε ε' :=
    fun k hk on j hj => g j (by omega) fun i hi => on i (by omega)
  have on₀ : ∀ j < k₀, time b j ≤ T + 9 * τ := fun j hj => by linarith [before j hj]
  have next : ∀ i ≤ 7, T ≤ time b (k₀ + i) ∧ time b (k₀ + i) ≤ T + (1 + i) * τ ∧
      ∀ j < k₀ + i, time b j ≤ T + 9 * τ := by
    intro i
    induction i with
    | zero =>
      intro _
      refine ⟨first.2, ?_, on₀⟩
      have := (rule b (k₀ - 1) (on₀ _ (by omega)) fun j hj =>
        (fine k₀ (by omega) on₀ j (by omega)).trans (min_le_left _ _)).2.1
      rw [Nat.sub_add_cancel pos] at this
      have := before (k₀ - 1) (by omega)
      simp only [add_zero, Nat.cast_zero, one_mul]
      linarith
    | succ i ih =>
      intro hi
      obtain ⟨a, b', c⟩ := ih (by omega)
      have i7 : (i : ℝ) ≤ 6 := by exact_mod_cast (by omega : i ≤ 6)
      have now : time b (k₀ + i) ≤ T + 9 * τ := by nlinarith
      have r := rule b (k₀ + i) now fun j hj =>
        (fine (k₀ + i) (by omega) c j hj).trans (min_le_left _ _)
      rw [← add_assoc]
      refine ⟨by linarith [r.1], by push_cast; linarith [r.2.1], fun j hj => ?_⟩
      rcases Nat.lt_or_ge j (k₀ + i) with h | h
      · exact c j h
      · obtain rfl : j = k₀ + i := by omega
        exact now
  obtain ⟨i, hi, div⟩ : ∃ i ≤ 7, 8 ∣ k₀ + i := ⟨(8 - k₀ % 8) % 8, by omega, by omega⟩
  obtain ⟨a, b', c⟩ := next i hi
  have i7 : (i : ℝ) ≤ 7 := by exact_mod_cast hi
  exact ⟨k₀ + i, div, a, Or.inr (by nlinarith), fun j hj =>
    (fine _ (by omega) c j hj).trans (min_le_right _ _)⟩

/-- In `n` steps no two bodies come closer than a fixed share of where they began, get further apart
than a fixed multiple of it, or get faster than a fixed speed. `d k i` is the distance of pair `i`
after `k` steps, and `v k` a bound on all speeds. A step changes a distance by at most 1/16, and the
rounding after it by at most 1/16 more. `A d` is what the pulls add to a speed in a step when the
bodies are at distances `d`: whatever it is, it has a bound while the distances have a floor. -/
theorem distances_have_a_floor (d : ℕ → Fin 3 → ℝ) (least most : ℝ) (h0 : 0 < least)
    (start : ∀ i, least ≤ d 0 i ∧ d 0 i ≤ most)
    (rule : ∀ k i, |d (k + 1) i - d k i| ≤ d k i / 16 + d k i / 16) :
    ∀ n, ∀ k ≤ n, ∀ i, (7 / 8) ^ n * least ≤ d k i ∧ d k i ≤ (9 / 8) ^ n * most := by
  have each : ∀ k i, (7 / 8) ^ k * least ≤ d k i ∧ d k i ≤ (9 / 8) ^ k * most := by
    intro k i
    induction k with
    | zero => simpa using start i
    | succ k ih =>
      have := abs_le.1 (rule k i)
      rw [pow_succ, pow_succ]
      constructor <;> linarith [ih.1, ih.2]
  have m0 : 0 < most := h0.trans_le ((start 0).1.trans (start 0).2)
  intro n k hk i
  refine ⟨le_trans ?_ (each k i).1, (each k i).2.trans ?_⟩
  · gcongr ?_ * _
    exact pow_le_pow_of_le_one (by norm_num) (by norm_num) hk
  · gcongr
    norm_num

/-- The gain of a speed in a step is bounded while the distance is. If the pull `a` is at most
`A / least²`, a step that keeps `v h + a h² / 2` below a sixteenth of the distance adds a bounded
speed. -/
theorem speeds_have_a_ceiling (v a h : ℕ → ℝ) (n : ℕ) (A D : ℝ) (hA : 0 ≤ A) (hD : 0 ≤ D)
    (ha : ∀ k < n, 0 ≤ a k ∧ a k ≤ A) (hh : ∀ k < n, 0 ≤ h k ∧ a k * h k ^ 2 ≤ D)
    (rule : ∀ k < n, v (k + 1) ≤ v k + a k * h k + 1) :
    ∀ k ≤ n, v k ≤ v 0 + n * (A + D + 1) := by
  have each : ∀ k ≤ n, v k ≤ v 0 + k * (A + D + 1) := by
    intro k
    induction k with
    | zero => intro _; simp
    | succ k ih =>
      intro hk
      have a1 := ha k (by omega)
      have h1 := hh k (by omega)
      have : a k * h k ≤ A + D := by nlinarith [mul_nonneg a1.1 (sq_nonneg (h k - 1)), h1.1]
      push_cast
      linarith [ih (by omega), rule k (by omega)]
  intro k hk
  refine (each k hk).trans ?_
  have : (k : ℝ) ≤ n := by exact_mod_cast hk
  gcongr

/-- A run with a fixed number of bits ends, if one pair stays within `D`: each step adds at least
one last bit `u` to the error, and the run is given up once `c` times the error is above the
distance of the closest pair. -/
theorem every_run_ends (off : ℕ → ℝ) (u c D : ℝ) (hu : 0 < u) (hc : 0 < c)
    (rule : ∀ k, off k + u ≤ off (k + 1)) (start : 0 ≤ off 0) : ∃ n, D < c * off n := by
  have each : ∀ k : ℕ, k * u ≤ off k := by
    intro k
    induction k with
    | zero => simpa using start
    | succ k ih => push_cast; linarith [rule k]
  obtain ⟨n, hn⟩ := exists_nat_gt (D / (c * u))
  rw [div_lt_iff₀ (by positivity)] at hn
  exact ⟨n, by nlinarith [each n]⟩
