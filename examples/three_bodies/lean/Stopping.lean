import Mathlib

/-!
Every body that is thrown out with speed to spare passes the test of `least_speed` in the end. This
follows from Newton's law, in any number of directions, if no two bodies ever collide.
`notes/2-every-escape-is-found.md` has the same proof in words, as Lemma 1.
-/

open Filter Topology
open scoped RealInnerProductSpace

variable {S : Type*} [NormedAddCommGroup S] [InnerProductSpace ℝ S]

/-- The pull at `x` of a body at `y`, for `G m = 1`: towards `y`, and one over the squared
distance. -/
noncomputable def pull (x y : S) : S := (‖y - x‖ ^ 3)⁻¹ • (y - x)

/-- Three bodies that move by Newton's law from time 0 on, and never collide. `q` are the places and
`v` the velocities. `S` is space, with any number of directions. -/
structure Motion (G m₁ m₂ m₃ : ℝ) (q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → S) : Prop where
  strength : 0 < G
  mass₁ : 0 < m₁
  mass₂ : 0 < m₂
  mass₃ : 0 < m₃
  apart₁₂ : ∀ t ≥ 0, q₁ t ≠ q₂ t
  apart₁₃ : ∀ t ≥ 0, q₁ t ≠ q₃ t
  apart₂₃ : ∀ t ≥ 0, q₂ t ≠ q₃ t
  moves₁ : ∀ t ≥ 0, HasDerivAt q₁ (v₁ t) t
  moves₂ : ∀ t ≥ 0, HasDerivAt q₂ (v₂ t) t
  moves₃ : ∀ t ≥ 0, HasDerivAt q₃ (v₃ t) t
  falls₁ : ∀ t ≥ 0,
    HasDerivAt v₁ ((G * m₂) • pull (q₁ t) (q₂ t) + (G * m₃) • pull (q₁ t) (q₃ t)) t
  falls₂ : ∀ t ≥ 0,
    HasDerivAt v₂ ((G * m₁) • pull (q₂ t) (q₁ t) + (G * m₃) • pull (q₂ t) (q₃ t)) t
  falls₃ : ∀ t ≥ 0,
    HasDerivAt v₃ ((G * m₁) • pull (q₃ t) (q₁ t) + (G * m₂) • pull (q₃ t) (q₂ t)) t

/-- The arrow from the centre of mass of bodies 1 and 2 to body 3. The same for velocities. -/
noncomputable def fromCentre (m₁ m₂ : ℝ) (x₁ x₂ x₃ : S) : S :=
  x₃ - ((m₁ / (m₁ + m₂)) • x₁ + (m₂ / (m₁ + m₂)) • x₂)

/-- How fast the distance `R` of body 3 from the centre of the pair grows. -/
noncomputable def leaving (m₁ m₂ : ℝ) (x₁ x₂ x₃ u₁ u₂ u₃ : S) : ℝ :=
  ⟪fromCentre m₁ m₂ x₁ x₂ x₃, fromCentre m₁ m₂ u₁ u₂ u₃⟫ / ‖fromCentre m₁ m₂ x₁ x₂ x₃‖

/-- The energy of all three, as seen from their common centre: the formula of `energy`. -/
noncomputable def energy (G m₁ m₂ m₃ : ℝ) (x₁ x₂ x₃ u₁ u₂ u₃ : S) : ℝ :=
  m₁ * m₂ * ‖u₂ - u₁‖ ^ 2 / (2 * (m₁ + m₂ + m₃)) - G * (m₁ * m₂) / ‖x₂ - x₁‖
    + (m₁ * m₃ * ‖u₃ - u₁‖ ^ 2 / (2 * (m₁ + m₂ + m₃)) - G * (m₁ * m₃) / ‖x₃ - x₁‖)
    + (m₂ * m₃ * ‖u₃ - u₂‖ ^ 2 / (2 * (m₁ + m₂ + m₃)) - G * (m₂ * m₃) / ‖x₃ - x₂‖)

/-- `H`, the energy of the pair alone, as seen from its own centre. -/
noncomputable def pairEnergy (G m₁ m₂ : ℝ) (x₁ x₂ u₁ u₂ : S) : ℝ :=
  m₁ * m₂ / (m₁ + m₂) * ‖u₂ - u₁‖ ^ 2 / 2 - G * (m₁ * m₂) / ‖x₂ - x₁‖

/-! ### Limits -/

lemma norm_has_derivative {f : ℝ → S} {f' : S} {t : ℝ} (h : HasDerivAt f f' t) (h0 : f t ≠ 0) :
    HasDerivAt (fun s => ‖f s‖) (⟪f t, f'⟫ / ‖f t‖) t := by
  have a := h.norm_sq.sqrt (by positivity)
  have e : (fun s => Real.sqrt (‖f s‖ ^ 2)) = fun s => ‖f s‖ := by
    funext s; exact Real.sqrt_sq (norm_nonneg _)
  rw [e, Real.sqrt_sq (norm_nonneg _)] at a
  convert a using 1
  field_simp

lemma stays_near {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {f f' : ℝ → F} {L : F}
    {T C : ℝ} (h : ∀ t ≥ T, HasDerivAt f (f' t) t) (b : ∀ t ≥ T, ‖f' t - L‖ ≤ C) :
    ∀ t ≥ T, ‖f t - f T - (t - T) • L‖ ≤ C * (t - T) := by
  intro t ht
  have g : ∀ s ∈ Set.Icc T t, HasDerivWithinAt (fun s => f s - s • L) (f' s - L)
      (Set.Icc T t) s := by
    intro s hs
    have := (h s hs.1).sub ((hasDerivAt_id s).smul_const L)
    rw [one_smul] at this
    exact this.hasDerivWithinAt
  have := (convex_Icc T t).norm_image_sub_le_of_norm_hasDerivWithin_le g (fun s hs => b s hs.1)
    (Set.left_mem_Icc.2 ht) (Set.right_mem_Icc.2 ht)
  rw [Real.norm_of_nonneg (by linarith)] at this
  convert this using 2
  module

/-- If the speed has a limit, the average speed has the same one. -/
lemma average {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {f f' : ℝ → F} {L : F}
    (h : ∀ᶠ t in atTop, HasDerivAt f (f' t) t) (b : Tendsto f' atTop (𝓝 L)) :
    Tendsto (fun t : ℝ => t⁻¹ • f t) atTop (𝓝 L) := by
  rw [Metric.tendsto_atTop]
  intro ε hε
  obtain ⟨T, hT⟩ := (Metric.tendsto_atTop.1 b) (ε / 2) (by positivity)
  obtain ⟨T₀, hT₀⟩ := eventually_atTop.1 h
  obtain ⟨T', hT'⟩ : ∃ T', T' = max T (max T₀ 1) := ⟨_, rfl⟩
  have T1 : 1 ≤ T' := hT' ▸ (le_max_right _ _).trans (le_max_right _ _)
  have T2 : T₀ ≤ T' := hT' ▸ (le_max_left _ _).trans (le_max_right _ _)
  have near := stays_near (f := f) (f' := f') (L := L) (T := T') (C := ε / 2)
    (fun t ht => hT₀ t (T2.trans ht))
    (fun t ht => by
      rw [← dist_eq_norm]; exact (hT t (le_trans (hT' ▸ le_max_left _ _) ht)).le)
  obtain ⟨K, hK⟩ : ∃ K, K = ‖f T' - T' • L‖ := ⟨_, rfl⟩
  have K0 : 0 ≤ K := hK ▸ norm_nonneg _
  refine ⟨max T' (2 * K / ε + 1), fun t ht => ?_⟩
  have t1 : T' ≤ t := le_trans (le_max_left _ _) ht
  have t2 : 2 * K / ε < t := by linarith [le_trans (le_max_right _ _) ht]
  have t0 : 0 < t := by linarith
  have e : t⁻¹ • f t - L = t⁻¹ • ((f t - f T' - (t - T') • L) + (f T' - T' • L)) := by
    have : L = t⁻¹ • (t • L) := by rw [smul_smul, inv_mul_cancel₀ t0.ne', one_smul]
    nth_rewrite 1 [this]
    rw [← smul_sub]; congr 1; module
  rw [dist_eq_norm, e, norm_smul, norm_inv, Real.norm_of_nonneg t0.le, inv_mul_lt_iff₀ t0]
  have := norm_add_le (f t - f T' - (t - T') • L) (f T' - T' • L)
  have := near t t1
  rw [div_lt_iff₀ hε] at t2
  nlinarith

/-- If the slope stays above something positive, there is no bound. -/
lemma grows {f f' : ℝ → ℝ} {c : ℝ} (hc : 0 < c) (h : ∀ t ≥ 0, HasDerivAt f (f' t) t)
    (b : ∀ᶠ t in atTop, c ≤ f' t) : Tendsto f atTop atTop := by
  obtain ⟨T, hT⟩ := eventually_atTop.1 (b.and (eventually_ge_atTop 0))
  have low : ∀ t ≥ T, f T + c * (t - T) ≤ f t := by
    intro t ht
    have := (convex_Icc T t).mul_sub_le_image_sub_of_le_deriv (f := f) (C := c)
      (fun s hs => (h s (hT s hs.1).2).continuousAt.continuousWithinAt)
      (fun s hs => (h s (hT s (interior_subset hs).1).2).differentiableAt.differentiableWithinAt)
      (fun s hs => by rw [(h s (hT s (interior_subset hs).1).2).deriv]
                      exact (hT s (interior_subset hs).1).1)
      T (Set.left_mem_Icc.2 ht) t (Set.right_mem_Icc.2 ht) ht
    linarith
  refine tendsto_atTop_mono' _ (eventually_atTop.2 ⟨T, low⟩) ?_
  have : Tendsto (fun t : ℝ => f T - c * T + c * t) atTop atTop :=
    tendsto_atTop_add_const_left _ _ (tendsto_id.const_mul_atTop hc)
  refine this.congr fun t => by ring

/-! ### The energy -/

lemma pull_norm {x y : S} (h : x ≠ y) : ‖pull x y‖ = 1 / ‖y - x‖ ^ 2 := by
  have : 0 < ‖y - x‖ := norm_pos_iff.2 (sub_ne_zero.2 h.symm)
  rw [pull, norm_smul, norm_inv, norm_pow, norm_norm]
  field_simp

lemma pull_comm (x y : S) : pull y x = -pull x y := by
  unfold pull; rw [norm_sub_rev, ← smul_neg, neg_sub]

variable {G m₁ m₂ m₃ : ℝ} {q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → S}

lemma one_term {f f' : ℝ → S} {a : S} {t c M : ℝ} (hf : HasDerivAt f (f' t) t)
    (hf' : HasDerivAt f' a t) (h0 : f t ≠ 0) :
    HasDerivAt (fun s => c * ‖f' s‖ ^ 2 / (2 * M) - G * c / ‖f s‖)
      (c * ⟪f' t, a⟫ / M + G * c * ⟪f t, f' t⟫ / ‖f t‖ ^ 3) t := by
  have n : ‖f t‖ ≠ 0 := norm_ne_zero_iff.2 h0
  have a1 := (hf'.norm_sq.const_mul c).div_const (2 * M)
  have a2 := ((norm_has_derivative hf h0).inv n).const_mul (G * c)
  have e : (fun s => c * ‖f' s‖ ^ 2 / (2 * M) - G * c / ‖f s‖)
      = (fun s => c * ‖f' s‖ ^ 2 / (2 * M)) - fun s => G * c * (fun s => ‖f s‖)⁻¹ s := by
    funext s; simp [div_eq_mul_inv]
  rw [e]
  refine (a1.sub a2).congr_deriv ?_
  rcases eq_or_ne M 0 with rfl | hM
  · simp; field_simp
  · field_simp
    ring

/-- The energy does not change. -/
theorem energy_stays_the_same (w : Motion G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃) :
    ∀ t ≥ 0, energy G m₁ m₂ m₃ (q₁ t) (q₂ t) (q₃ t) (v₁ t) (v₂ t) (v₃ t)
      = energy G m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0) (v₁ 0) (v₂ 0) (v₃ 0) := by
  have M0 : m₁ + m₂ + m₃ ≠ 0 := by linarith [w.mass₁, w.mass₂, w.mass₃]
  have d : ∀ t ≥ 0, HasDerivAt
      (fun t => energy G m₁ m₂ m₃ (q₁ t) (q₂ t) (q₃ t) (v₁ t) (v₂ t) (v₃ t)) 0 t := by
    intro t ht
    have e := ((one_term (G := G) (c := m₁ * m₂) (M := m₁ + m₂ + m₃)
        ((w.moves₂ t ht).sub (w.moves₁ t ht)) ((w.falls₂ t ht).sub (w.falls₁ t ht))
        (sub_ne_zero.2 (w.apart₁₂ t ht).symm)).add
      (one_term (G := G) (c := m₁ * m₃) (M := m₁ + m₂ + m₃)
        ((w.moves₃ t ht).sub (w.moves₁ t ht)) ((w.falls₃ t ht).sub (w.falls₁ t ht))
        (sub_ne_zero.2 (w.apart₁₃ t ht).symm))).add
      (one_term (G := G) (c := m₂ * m₃) (M := m₁ + m₂ + m₃)
        ((w.moves₃ t ht).sub (w.moves₂ t ht)) ((w.falls₃ t ht).sub (w.falls₂ t ht))
        (sub_ne_zero.2 (w.apart₂₃ t ht).symm))
    refine HasDerivAt.congr_deriv (f := fun t => energy G m₁ m₂ m₃ (q₁ t) (q₂ t) (q₃ t)
      (v₁ t) (v₂ t) (v₃ t)) e ?_
    simp only [Pi.sub_apply]
    rw [pull_comm (q₁ t) (q₂ t), pull_comm (q₁ t) (q₃ t), pull_comm (q₂ t) (q₃ t)]
    unfold pull
    obtain ⟨x, hx⟩ : ∃ x, x = q₂ t - q₁ t := ⟨_, rfl⟩
    obtain ⟨y, hy⟩ : ∃ y, y = q₃ t - q₁ t := ⟨_, rfl⟩
    obtain ⟨a, ha⟩ : ∃ a, a = v₂ t - v₁ t := ⟨_, rfl⟩
    obtain ⟨b, hb⟩ : ∃ b, b = v₃ t - v₁ t := ⟨_, rfl⟩
    have hz : q₃ t - q₂ t = y - x := by rw [hx, hy]; abel
    have hc : v₃ t - v₂ t = b - a := by rw [ha, hb]; abel
    rw [hz, hc, ← hx, ← hy, ← ha, ← hb]
    simp only [inner_add_right, inner_sub_right, inner_neg_right, inner_smul_right, inner_sub_left,
      smul_neg]
    rw [real_inner_comm a x, real_inner_comm a y, real_inner_comm b x, real_inner_comm b y]
    field_simp
    ring
  intro t ht
  have := stays_near (L := (0 : ℝ)) (C := 0) (T := 0) d (by simp) t ht
  simp at this
  linarith

/-! ### The leaving body -/

lemma kinetic_splits (hm : m₁ + m₂ ≠ 0) (hM : m₁ + m₂ + m₃ ≠ 0) (u₁ u₂ u₃ : S) :
    (m₁ * m₂ * ‖u₂ - u₁‖ ^ 2 + m₁ * m₃ * ‖u₃ - u₁‖ ^ 2 + m₂ * m₃ * ‖u₃ - u₂‖ ^ 2)
        / (2 * (m₁ + m₂ + m₃))
      = m₁ * m₂ / (m₁ + m₂) * ‖u₂ - u₁‖ ^ 2 / 2
        + m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃) * ‖fromCentre m₁ m₂ u₁ u₂ u₃‖ ^ 2 / 2 := by
  obtain ⟨a, ha⟩ : ∃ a, a = u₂ - u₁ := ⟨_, rfl⟩
  obtain ⟨b, hb⟩ : ∃ b, b = u₃ - u₁ := ⟨_, rfl⟩
  have hc : u₃ - u₂ = b - a := by rw [ha, hb]; abel
  have hV : fromCentre m₁ m₂ u₁ u₂ u₃ = b - (m₂ / (m₁ + m₂)) • a := by
    have : m₁ / (m₁ + m₂) = 1 - m₂ / (m₁ + m₂) := by field_simp; ring
    rw [fromCentre, this, ha, hb]; module
  rw [hc, hV, ← ha, ← hb, norm_sub_sq_real, norm_sub_sq_real, norm_smul, inner_smul_right,
    mul_pow, Real.norm_eq_abs, sq_abs]
  field_simp
  ring

/-- `E = H + n |V|² / 2 - G m₃ (m₁ / d₁₃ + m₂ / d₂₃)`. -/
lemma energy_splits (hm : m₁ + m₂ ≠ 0) (hM : m₁ + m₂ + m₃ ≠ 0) (x₁ x₂ x₃ u₁ u₂ u₃ : S) :
    energy G m₁ m₂ m₃ x₁ x₂ x₃ u₁ u₂ u₃ = pairEnergy G m₁ m₂ x₁ x₂ u₁ u₂
      + m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃) * ‖fromCentre m₁ m₂ u₁ u₂ u₃‖ ^ 2 / 2
      - (G * (m₁ * m₃) * ‖x₃ - x₁‖⁻¹ + G * (m₂ * m₃) * ‖x₃ - x₂‖⁻¹) := by
  have := kinetic_splits hm hM u₁ u₂ u₃
  unfold energy pairEnergy
  rw [add_div, add_div] at this
  simp only [div_eq_mul_inv] at this ⊢
  linarith

/-- Each of the pair is further than `R - r` from body 3. -/
lemma both_are_far (h₁ : 0 < m₁) (h₂ : 0 < m₂) (x₁ x₂ x₃ : S) :
    ‖fromCentre m₁ m₂ x₁ x₂ x₃‖ - ‖x₂ - x₁‖ ≤ ‖x₃ - x₁‖ ∧
      ‖fromCentre m₁ m₂ x₁ x₂ x₃‖ - ‖x₂ - x₁‖ ≤ ‖x₃ - x₂‖ := by
  have e : m₁ / (m₁ + m₂) = 1 - m₂ / (m₁ + m₂) := by field_simp; ring
  have e' : m₂ / (m₁ + m₂) = 1 - m₁ / (m₁ + m₂) := by field_simp; ring
  have b : ∀ s : ℝ, 0 ≤ s → s ≤ 1 → ‖s • (x₂ - x₁)‖ ≤ ‖x₂ - x₁‖ := by
    intro s s0 s1
    rw [norm_smul, Real.norm_of_nonneg s0]; nlinarith [norm_nonneg (x₂ - x₁)]
  constructor
  · have : fromCentre m₁ m₂ x₁ x₂ x₃ = (x₃ - x₁) - (m₂ / (m₁ + m₂)) • (x₂ - x₁) := by
      rw [fromCentre, e]; module
    have := norm_sub_le (x₃ - x₁) ((m₂ / (m₁ + m₂)) • (x₂ - x₁))
    have := b (m₂ / (m₁ + m₂)) (by positivity) (by rw [div_le_one (by positivity)]; linarith)
    simp_all; linarith
  · have : fromCentre m₁ m₂ x₁ x₂ x₃ = (x₃ - x₂) + (m₁ / (m₁ + m₂)) • (x₂ - x₁) := by
      rw [fromCentre, e']; module
    have := norm_add_le (x₃ - x₂) ((m₁ / (m₁ + m₂)) • (x₂ - x₁))
    have := b (m₁ / (m₁ + m₂)) (by positivity) (by rw [div_le_one (by positivity)]; linarith)
    simp_all; linarith

lemma far_grows (w : Motion G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃) (t : ℝ) (ht : 0 ≤ t) :
    HasDerivAt (fun t => fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t))
      (fromCentre m₁ m₂ (v₁ t) (v₂ t) (v₃ t)) t :=
  (w.moves₃ t ht).sub (((w.moves₁ t ht).const_smul _).add ((w.moves₂ t ht).const_smul _))

lemma leaver_is_pulled (w : Motion G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃) (t : ℝ) (ht : 0 ≤ t) :
    HasDerivAt (fun t => fromCentre m₁ m₂ (v₁ t) (v₂ t) (v₃ t))
      (-((G * (m₁ + m₂ + m₃) / (m₁ + m₂)) •
        (m₁ • pull (q₁ t) (q₃ t) + m₂ • pull (q₂ t) (q₃ t)))) t := by
  have hm : m₁ + m₂ ≠ 0 := by linarith [w.mass₁, w.mass₂]
  refine ((w.falls₃ t ht).sub (((w.falls₁ t ht).const_smul (m₁ / (m₁ + m₂))).add
    ((w.falls₂ t ht).const_smul (m₂ / (m₁ + m₂))))).congr_deriv ?_
  rw [pull_comm (q₁ t) (q₂ t), pull_comm (q₁ t) (q₃ t), pull_comm (q₂ t) (q₃ t)]
  match_scalars <;> field_simp <;> ring

/-- A body that leaves with speed to spare: the pair stays within `most`, the distance `R` of
body 3 from its centre goes to infinity, and `R'` goes to `v > 0`. -/
structure Escape (m₁ m₂ : ℝ) (q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → S) (most v : ℝ) : Prop where
  near : ∀ t ≥ 0, ‖q₂ t - q₁ t‖ ≤ most
  far : Tendsto (fun t => ‖fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)‖) atTop atTop
  spare : 0 < v
  speed : Tendsto (fun t => leaving m₁ m₂ (q₁ t) (q₂ t) (q₃ t) (v₁ t) (v₂ t) (v₃ t)) atTop (𝓝 v)

variable {most v : ℝ}

lemma distances_grow (w : Motion G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃)
    (e : Escape m₁ m₂ q₁ q₂ q₃ v₁ v₂ v₃ most v) :
    Tendsto (fun t => ‖q₃ t - q₁ t‖) atTop atTop ∧
      Tendsto (fun t => ‖q₃ t - q₂ t‖) atTop atTop := by
  have a : Tendsto (fun t => ‖fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)‖ - most) atTop atTop :=
    tendsto_atTop_add_const_right _ _ e.far
  constructor <;> refine tendsto_atTop_mono' _ ?_ a <;>
    filter_upwards [eventually_ge_atTop 0] with t ht
  · linarith [(both_are_far w.mass₁ w.mass₂ (q₁ t) (q₂ t) (q₃ t)).1, e.near t ht]
  · linarith [(both_are_far w.mass₁ w.mass₂ (q₁ t) (q₂ t) (q₃ t)).2, e.near t ht]

lemma steady (w : Motion G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃)
    (e : Escape m₁ m₂ q₁ q₂ q₃ v₁ v₂ v₃ most v) :
    Tendsto (fun t => t⁻¹ • ‖fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)‖) atTop (𝓝 v) := by
  refine average ?_ e.speed
  filter_upwards [eventually_ge_atTop 0, e.far.eventually_gt_atTop 0] with t ht h0
  exact norm_has_derivative (far_grows w t ht) (norm_pos_iff.1 h0)

/-- The whole velocity of body 3 past the centre goes to the same limit as `R'`. -/
lemma no_sideways_speed [CompleteSpace S] (w : Motion G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃)
    (e : Escape m₁ m₂ q₁ q₂ q₃ v₁ v₂ v₃ most v) :
    Tendsto (fun t => ‖fromCentre m₁ m₂ (v₁ t) (v₂ t) (v₃ t)‖) atTop (𝓝 v) := by
  have hv := e.spare
  have h₁ := w.mass₁
  have h₂ := w.mass₂
  have h₃ := w.mass₃
  have hG := w.strength
  obtain ⟨V, hV⟩ : ∃ V, V = fun t => fromCentre m₁ m₂ (v₁ t) (v₂ t) (v₃ t) := ⟨_, rfl⟩
  obtain ⟨C, hC⟩ : ∃ C, C = G * (m₁ + m₂ + m₃) / (m₁ + m₂) * ((m₁ + m₂) * (16 / v ^ 2)) := ⟨_, rfl⟩
  have C0 : 0 < C := by rw [hC]; positivity
  -- The pull on body 3 falls as one over the time squared.
  obtain ⟨T, T1, hT⟩ : ∃ T ≥ 1, ∀ t ≥ T, ‖-((G * (m₁ + m₂ + m₃) / (m₁ + m₂)) •
      (m₁ • pull (q₁ t) (q₃ t) + m₂ • pull (q₂ t) (q₃ t)))‖ ≤ C / t ^ 2 := by
    have fast := (steady w e).eventually_const_lt (show v / 2 < v by linarith)
    obtain ⟨T, hT⟩ := eventually_atTop.1 fast
    refine ⟨max 1 (max T (4 * most / v)), le_max_left _ _, fun t ht => ?_⟩
    have t1 : 1 ≤ t := (le_max_left _ _).trans ht
    have t2 : T ≤ t := ((le_max_left _ _).trans (le_max_right _ _)).trans ht
    have t3 : 4 * most / v ≤ t := ((le_max_right _ _).trans (le_max_right _ _)).trans ht
    have t0 : 0 < t := by linarith
    have a := hT t t2
    rw [smul_eq_mul, inv_mul_eq_div, lt_div_iff₀ t0] at a
    rw [div_le_iff₀ hv] at t3
    have b := both_are_far w.mass₁ w.mass₂ (q₁ t) (q₂ t) (q₃ t)
    have c := e.near t t0.le
    have small : ∀ d : ℝ, v * t / 4 ≤ d → 1 / d ^ 2 ≤ 16 / v ^ 2 / t ^ 2 := by
      intro d hd
      calc 1 / d ^ 2 ≤ 1 / (v * t / 4) ^ 2 := by gcongr
        _ = _ := by field_simp; norm_num
    have p₁ : ‖pull (q₁ t) (q₃ t)‖ ≤ 16 / v ^ 2 / t ^ 2 := by
      rw [pull_norm (w.apart₁₃ t t0.le)]; exact small _ (by nlinarith [b.1])
    have p₂ : ‖pull (q₂ t) (q₃ t)‖ ≤ 16 / v ^ 2 / t ^ 2 := by
      rw [pull_norm (w.apart₂₃ t t0.le)]; exact small _ (by nlinarith [b.2])
    rw [norm_neg, norm_smul, Real.norm_of_nonneg (by positivity)]
    calc _ ≤ G * (m₁ + m₂ + m₃) / (m₁ + m₂)
          * (m₁ * (16 / v ^ 2 / t ^ 2) + m₂ * (16 / v ^ 2 / t ^ 2)) := by
          gcongr
          refine (norm_add_le _ _).trans ?_
          rw [norm_smul, norm_smul, Real.norm_of_nonneg h₁.le, Real.norm_of_nonneg h₂.le]
          gcongr
      _ = C / t ^ 2 := by rw [hC]; ring
  -- So the velocity settles.
  have close : ∀ s ≥ T, ∀ t ≥ s, ‖V t - V s‖ ≤ C / s := by
    intro s hs t ht
    have s0 : 0 < s := by linarith
    have d : ∀ u ∈ Set.Icc s t, HasDerivAt (fun u => V u - V s) _ u := fun u hu => by
      rw [hV]; exact (leaver_is_pulled w u (by linarith [hu.1])).sub_const _
    have b : ∀ u ∈ Set.Icc s t, HasDerivAt (fun u => C / s - C * u⁻¹) (C / u ^ 2) u := by
      intro u hu
      have u0 : u ≠ 0 := by linarith [hu.1]
      refine (((hasDerivAt_inv u0).const_mul C).const_sub (C / s)).congr_deriv ?_
      field_simp
    have := image_norm_le_of_norm_deriv_right_le_deriv_boundary' (a := s) (b := t)
      (f := fun u => V u - V s)
      (fun u hu => (d u hu).continuousAt.continuousWithinAt)
      (fun u hu => (d u (Set.Ico_subset_Icc_self hu)).hasDerivWithinAt)
      (B := fun u => C / s - C * u⁻¹) (B' := fun u => C / u ^ 2) (by simp [div_eq_mul_inv])
      (fun u hu => (b u hu).continuousAt.continuousWithinAt)
      (fun u hu => (b u (Set.Ico_subset_Icc_self hu)).hasDerivWithinAt)
      (fun u hu => hT u (by linarith [hu.1])) (Set.right_mem_Icc.2 ht)
    have : 0 ≤ C * t⁻¹ := by have : 0 < t := by linarith
                             positivity
    linarith
  obtain ⟨L, hL⟩ : ∃ L, Tendsto V atTop (𝓝 L) := by
    refine cauchySeq_tendsto_of_complete (Metric.cauchySeq_iff'.2 fun ε hε => ?_)
    refine ⟨max T (2 * C / ε), fun t ht => ?_⟩
    obtain ⟨N, hN⟩ : ∃ N, N = max T (2 * C / ε) := ⟨_, rfl⟩
    rw [← hN] at ht ⊢
    have a : T ≤ N := hN ▸ le_max_left _ _
    have b : 2 * C / ε ≤ N := hN ▸ le_max_right _ _
    have N0 : 0 < N := by linarith
    rw [div_le_iff₀ hε] at b
    rw [dist_eq_norm]
    refine (close N a t ht).trans_lt ?_
    rw [div_lt_iff₀ N0]; linarith
  have away : Tendsto (fun t : ℝ => t⁻¹ • fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)) atTop (𝓝 L) :=
    average (f' := V) ((eventually_ge_atTop 0).mono fun t ht => hV ▸ far_grows w t ht) hL
  have same : v = ‖L‖ := by
    refine tendsto_nhds_unique (steady w e) (away.norm.congr' ?_)
    filter_upwards [eventually_gt_atTop 0] with t ht
    rw [norm_smul, norm_inv, Real.norm_of_nonneg ht.le, smul_eq_mul]
  rw [same]
  have := hL.norm
  rw [hV] at this
  exact this

/-- `H` has a limit. -/
lemma pair_energy_settles [CompleteSpace S] (w : Motion G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃)
    (e : Escape m₁ m₂ q₁ q₂ q₃ v₁ v₂ v₃ most v) :
    Tendsto (fun t => pairEnergy G m₁ m₂ (q₁ t) (q₂ t) (v₁ t) (v₂ t)) atTop
      (𝓝 (energy G m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0) (v₁ 0) (v₂ 0) (v₃ 0)
        - m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃) * v ^ 2 / 2)) := by
  have hm : m₁ + m₂ ≠ 0 := by linarith [w.mass₁, w.mass₂]
  have hM : m₁ + m₂ + m₃ ≠ 0 := by linarith [w.mass₁, w.mass₂, w.mass₃]
  obtain ⟨d₁, d₂⟩ := distances_grow w e
  have a := (((no_sideways_speed w e).pow 2).const_mul
    (m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃))).div_const 2
  have b := (d₁.inv_tendsto_atTop.const_mul (G * (m₁ * m₃))).add
    (d₂.inv_tendsto_atTop.const_mul (G * (m₂ * m₃)))
  have c := (a.const_sub (energy G m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0) (v₁ 0) (v₂ 0) (v₃ 0))).add b
  simp only [mul_zero, add_zero] at c
  refine c.congr' ?_
  filter_upwards [eventually_ge_atTop 0] with t ht
  rw [← energy_stays_the_same w t ht, energy_splits hm hM]
  simp only [Pi.inv_apply]
  ring

/-- In a clean escape the energy of the pair alone has a limit, and the limit is below 0. -/
theorem the_pair_ends_up_bound [CompleteSpace S] (w : Motion G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃)
    (e : Escape m₁ m₂ q₁ q₂ q₃ v₁ v₂ v₃ most v) :
    ∃ h < 0, Tendsto (fun t => pairEnergy G m₁ m₂ (q₁ t) (q₂ t) (v₁ t) (v₂ t)) atTop (𝓝 h) ∧
      h = energy G m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0) (v₁ 0) (v₂ 0) (v₃ 0)
        - m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃) * v ^ 2 / 2 := by
  refine ⟨_, ?_, pair_energy_settles w e, rfl⟩
  have settles := pair_energy_settles w e
  obtain ⟨h, hh⟩ : ∃ h, h = energy G m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0) (v₁ 0) (v₂ 0) (v₃ 0)
        - m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃) * v ^ 2 / 2 := ⟨_, rfl⟩
  rw [← hh] at settles ⊢
  by_contra no
  have h0 : 0 ≤ h := not_lt.1 no
  have h₁ := w.mass₁
  have h₂ := w.mass₂
  have h₃ := w.mass₃
  have hG := w.strength
  have r0 : ∀ t ≥ 0, 0 < ‖q₂ t - q₁ t‖ := fun t ht =>
    norm_pos_iff.2 (sub_ne_zero.2 (w.apart₁₂ t ht).symm)
  have most0 : 0 < most := (r0 0 le_rfl).trans_le (e.near 0 le_rfl)
  obtain ⟨c, hc⟩ : ∃ c, c = G * (m₁ + m₂) / most := ⟨_, rfl⟩
  have c0 : 0 < c := by rw [hc]; positivity
  -- The first and second slopes of half the squared distance.
  obtain ⟨A, hA⟩ : ∃ A, A = fun t => ((G * m₁) • pull (q₂ t) (q₁ t) + (G * m₃) • pull (q₂ t) (q₃ t))
      - ((G * m₂) • pull (q₁ t) (q₂ t) + (G * m₃) • pull (q₁ t) (q₃ t)) := ⟨_, rfl⟩
  have dx : ∀ t ≥ 0, HasDerivAt (fun t => q₂ t - q₁ t) (v₂ t - v₁ t) t := fun t ht =>
    (w.moves₂ t ht).sub (w.moves₁ t ht)
  have da : ∀ t ≥ 0, HasDerivAt (fun t => v₂ t - v₁ t) (A t) t := fun t ht => by
    rw [hA]; exact (w.falls₂ t ht).sub (w.falls₁ t ht)
  have d1 : ∀ t ≥ 0, HasDerivAt (fun t => ‖q₂ t - q₁ t‖ ^ 2) (2 * ⟪q₂ t - q₁ t, v₂ t - v₁ t⟫) t :=
    fun t ht => (dx t ht).norm_sq
  have d2 : ∀ t ≥ 0, HasDerivAt (fun t => 2 * ⟪q₂ t - q₁ t, v₂ t - v₁ t⟫)
      (2 * (⟪q₂ t - q₁ t, A t⟫ + ⟪v₂ t - v₁ t, v₂ t - v₁ t⟫)) t :=
    fun t ht => ((dx t ht).inner ℝ (da t ht)).const_mul 2
  obtain ⟨g₁, g₂⟩ := distances_grow w e
  have tide : Tendsto (fun t => 2 * (G * m₃) * most *
      ((‖q₃ t - q₁ t‖⁻¹) ^ 2 + (‖q₃ t - q₂ t‖⁻¹) ^ 2)) atTop (𝓝 0) := by
    have := (((g₁.inv_tendsto_atTop.pow 2).add (g₂.inv_tendsto_atTop.pow 2)).const_mul
      (2 * (G * m₃) * most))
    simpa using this
  have energetic := (settles.const_mul (4 * (m₁ + m₂) / (m₁ * m₂))).eventually_const_lt
    (show -(c / 2) < _ by
      have : 0 ≤ 4 * (m₁ + m₂) / (m₁ * m₂) * h := by positivity
      linarith)
  have pushed : ∀ᶠ t in atTop, c ≤ 2 * (⟪q₂ t - q₁ t, A t⟫ + ⟪v₂ t - v₁ t, v₂ t - v₁ t⟫) := by
    filter_upwards [eventually_ge_atTop 0, energetic,
      tide.eventually_lt_const (show 0 < c / 2 by linarith)] with t ht en ti
    have r := r0 t ht
    have inner_A : ⟪q₂ t - q₁ t, A t⟫ = -(G * (m₁ + m₂) / ‖q₂ t - q₁ t‖)
        + G * m₃ * (⟪q₂ t - q₁ t, pull (q₂ t) (q₃ t)⟫ - ⟪q₂ t - q₁ t, pull (q₁ t) (q₃ t)⟫) := by
      have own : ⟪q₂ t - q₁ t, pull (q₁ t) (q₂ t)⟫ = 1 / ‖q₂ t - q₁ t‖ := by
        rw [pull, inner_smul_right, real_inner_self_eq_norm_sq]; field_simp
      rw [hA]
      simp only [inner_add_right, inner_sub_right, inner_smul_right, pull_comm (q₁ t) (q₂ t),
        inner_neg_right, own]
      ring
    have p₁ := abs_real_inner_le_norm (q₂ t - q₁ t) (pull (q₁ t) (q₃ t))
    have p₂ := abs_real_inner_le_norm (q₂ t - q₁ t) (pull (q₂ t) (q₃ t))
    rw [pull_norm (w.apart₁₃ t ht), one_div, ← inv_pow] at p₁
    rw [pull_norm (w.apart₂₃ t ht), one_div, ← inv_pow] at p₂
    have n := e.near t ht
    have p₁' := (abs_le.1 (p₁.trans (mul_le_mul_of_nonneg_right n (by positivity)))).2
    have p₂' := (abs_le.1 (p₂.trans (mul_le_mul_of_nonneg_right n (by positivity)))).1
    have both : -(2 * (G * m₃) * most * ((‖q₃ t - q₁ t‖⁻¹) ^ 2 + (‖q₃ t - q₂ t‖⁻¹) ^ 2))
        ≤ 2 * (G * m₃ * (⟪q₂ t - q₁ t, pull (q₂ t) (q₃ t)⟫
          - ⟪q₂ t - q₁ t, pull (q₁ t) (q₃ t)⟫)) := by
      have : 0 < G * m₃ := by positivity
      nlinarith
    have kin : 2 * ⟪v₂ t - v₁ t, v₂ t - v₁ t⟫
        = 4 * (m₁ + m₂) / (m₁ * m₂) * pairEnergy G m₁ m₂ (q₁ t) (q₂ t) (v₁ t) (v₂ t)
          + 4 * (G * (m₁ + m₂) / ‖q₂ t - q₁ t‖) := by
      rw [real_inner_self_eq_norm_sq, pairEnergy]; field_simp; ring
    have low : c ≤ G * (m₁ + m₂) / ‖q₂ t - q₁ t‖ := by rw [hc]; gcongr
    linarith
  have up := grows c0 d2 pushed
  have up' := grows one_pos d1 (up.eventually_ge_atTop 1)
  obtain ⟨t, ht, big⟩ := ((eventually_ge_atTop 0).and (up'.eventually_gt_atTop (most ^ 2))).exists
  have := e.near t ht
  have := r0 t ht
  nlinarith

/-- The test of `least_speed` with a length `A`, with at least `δ` to spare in each inequality. `E`
is the energy. The body that leaves is number 3. -/
def Passes (G m₁ m₂ m₃ A δ E : ℝ) (x₁ x₂ x₃ u₁ u₂ u₃ : S) : Prop :=
  let r := ‖x₂ - x₁‖
  let R := ‖fromCentre m₁ m₂ x₁ x₂ x₃‖
  let R' := leaving m₁ m₂ x₁ x₂ x₃ u₁ u₂ u₃
  let ww := R' ^ 2 - 2 * G * (m₁ + m₂ + m₃) / (R - A)
  let K := m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃) * ww / 2 - G * m₃ * (m₁ + m₂) / (R - A) - E
  r + δ ≤ A ∧ A + δ ≤ R ∧ δ ≤ R' ∧ δ ≤ ww ∧ δ ≤ K ∧ G * m₁ * m₂ / K + δ ≤ A

/-- In a clean escape the test with `A = R / 8` holds at every late enough time, with room to
spare. -/
theorem the_test_holds_from_some_time_on [CompleteSpace S]
    (w : Motion G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃) (e : Escape m₁ m₂ q₁ q₂ q₃ v₁ v₂ v₃ most v) :
    ∃ δ > 0, ∃ T, ∀ t ≥ T, Passes G m₁ m₂ m₃
      (‖fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)‖ / 8) δ
      (energy G m₁ m₂ m₃ (q₁ t) (q₂ t) (q₃ t) (v₁ t) (v₂ t) (v₃ t))
      (q₁ t) (q₂ t) (q₃ t) (v₁ t) (v₂ t) (v₃ t) := by
  obtain ⟨h, h0, -, hh⟩ := the_pair_ends_up_bound w e
  have hv := e.spare
  have room : Tendsto (fun t => ‖fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)‖
      - ‖fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)‖ / 8) atTop atTop :=
    (e.far.const_mul_atTop (show (0 : ℝ) < 7 / 8 by norm_num)).congr fun t => by ring
  have eighth : Tendsto (fun t => ‖fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)‖ / 8) atTop atTop :=
    e.far.atTop_div_const (by norm_num)
  have ww := (e.speed.pow 2).sub (room.const_div_atTop (2 * G * (m₁ + m₂ + m₃)))
  have K := ((((ww.const_mul (m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃))).div_const 2).sub
    (room.const_div_atTop (G * m₃ * (m₁ + m₂)))).sub_const
      (energy G m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0) (v₁ 0) (v₂ 0) (v₃ 0)))
  have Klim : m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃) * (v ^ 2 - 0) / 2 - 0
      - energy G m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0) (v₁ 0) (v₂ 0) (v₃ 0) = -h := by rw [hh]; ring
  rw [Klim] at K
  have longest := (tendsto_const_nhds (x := G * m₁ * m₂)).div K (by linarith : -h ≠ 0)
  obtain ⟨δ, hδ⟩ : ∃ δ, δ = min (v / 2) (min (v ^ 2 / 2) (-h / 2)) := ⟨_, rfl⟩
  have δ0 : 0 < δ := by
    rw [hδ]; exact lt_min (by linarith) (lt_min (by positivity) (by linarith))
  have a₁ : δ ≤ v / 2 := hδ ▸ min_le_left _ _
  have a₂ : δ ≤ v ^ 2 / 2 := hδ ▸ (min_le_right _ _).trans (min_le_left _ _)
  have a₃ : δ ≤ -h / 2 := hδ ▸ (min_le_right _ _).trans (min_le_right _ _)
  refine ⟨δ, δ0, eventually_atTop.1 ?_⟩
  filter_upwards [eventually_ge_atTop 0, eighth.eventually_ge_atTop (most + δ),
    e.speed.eventually_const_lt (show δ < v by linarith),
    ww.eventually_const_lt (show δ < v ^ 2 - 0 by nlinarith),
    K.eventually_const_lt (show δ < -h by linarith),
    longest.eventually_lt_const (show _ < G * m₁ * m₂ / -h + 1 by linarith),
    eighth.eventually_ge_atTop (G * m₁ * m₂ / -h + 1 + δ)] with t t0 c₁ c₂ c₃ c₄ c₅ c₆
  rw [energy_stays_the_same w t t0]
  simp only [Pi.div_apply] at c₅
  have n := e.near t t0
  have n0 := norm_nonneg (q₂ t - q₁ t)
  exact ⟨by linarith, by linarith, c₂.le, c₃.le, c₄.le, by linarith⟩

/-- From some time on the pair is the shortest side of the triangle by far: less than half of each
other side, by as much as we like. This is what `loner` asks. -/
theorem the_leaver_stands_out (w : Motion G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃)
    (e : Escape m₁ m₂ q₁ q₂ q₃ v₁ v₂ v₃ most v) (c : ℝ) :
    ∃ T, ∀ t ≥ T, 2 * ‖q₂ t - q₁ t‖ + c ≤ ‖q₃ t - q₁ t‖ ∧
      2 * ‖q₂ t - q₁ t‖ + c ≤ ‖q₃ t - q₂ t‖ := by
  obtain ⟨a, b⟩ := distances_grow w e
  refine eventually_atTop.1 ?_
  filter_upwards [eventually_ge_atTop 0, a.eventually_ge_atTop (2 * most + c),
    b.eventually_ge_atTop (2 * most + c)] with t ht a b
  have := e.near t ht
  exact ⟨by linarith, by linarith⟩
