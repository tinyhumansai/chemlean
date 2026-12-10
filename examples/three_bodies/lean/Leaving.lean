import Mathlib

open Set Filter Topology
open scoped RealInnerProductSpace

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- Newton's law: how a body at `x` speeds up because of a mass `m` at `y`. -/
noncomputable def pull (G m : ℝ) (x y : V) : V := (G * m / ‖y - x‖ ^ 3) • (y - x)

/-- At each time in `s`, the `v` are the velocities of the `q`, and they change by Newton's law. -/
structure Newton (G m₁ m₂ m₃ : ℝ) (q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V) (s : Set ℝ) : Prop where
  q₁' : ∀ t ∈ s, HasDerivAt q₁ (v₁ t) t
  q₂' : ∀ t ∈ s, HasDerivAt q₂ (v₂ t) t
  q₃' : ∀ t ∈ s, HasDerivAt q₃ (v₃ t) t
  v₁' : ∀ t ∈ s, HasDerivAt v₁ (pull G m₂ (q₁ t) (q₂ t) + pull G m₃ (q₁ t) (q₃ t)) t
  v₂' : ∀ t ∈ s, HasDerivAt v₂ (pull G m₁ (q₂ t) (q₁ t) + pull G m₃ (q₂ t) (q₃ t)) t
  v₃' : ∀ t ∈ s, HasDerivAt v₃ (pull G m₁ (q₃ t) (q₁ t) + pull G m₂ (q₃ t) (q₂ t)) t

/-- From the centre of the first two (masses `m₁`, `m₂`) to the third. For places or velocities. -/
noncomputable def fromCentre (m₁ m₂ : ℝ) (a b c : V) : V := c - (m₁ + m₂)⁻¹ • (m₁ • a + m₂ • b)

/-- How fast the length of the arrow `x` grows, if `x` changes with velocity `v`. -/
noncomputable def growth (x v : V) : ℝ := ⟪x, v⟫ / ‖x‖

/-- The energy seen from the common centre, pair by pair, as `energy` in Chemlean has it. -/
noncomputable def energy (G m₁ m₂ m₃ : ℝ) (x₁ x₂ x₃ v₁ v₂ v₃ : V) : ℝ :=
  (m₁ * m₂ * ‖v₂ - v₁‖ ^ 2 / (2 * (m₁ + m₂ + m₃)) - G * (m₁ * m₂) / ‖x₂ - x₁‖)
  + (m₁ * m₃ * ‖v₃ - v₁‖ ^ 2 / (2 * (m₁ + m₂ + m₃)) - G * (m₁ * m₃) / ‖x₃ - x₁‖)
  + (m₂ * m₃ * ‖v₃ - v₂‖ ^ 2 / (2 * (m₁ + m₂ + m₃)) - G * (m₂ * m₃) / ‖x₃ - x₂‖)

/-- `growth` is what it says: the change of the length of a moving arrow that is not zero. -/
theorem growth_is_the_change_of_length {x : ℝ → V} {v : V} {t : ℝ} (hx : HasDerivAt x v t)
    (h0 : x t ≠ 0) : HasDerivAt (fun s => ‖x s‖) (growth (x t) v) t := by
  have hn : ‖x t‖ ≠ 0 := norm_ne_zero_iff.2 h0
  have h := (hx.norm_sq).sqrt (by positivity)
  have e : (fun s => ‖x s‖) = fun s => √(‖x s‖ ^ 2) := by
    funext s
    rw [Real.sqrt_sq (norm_nonneg _)]
  rw [e]
  convert h using 1
  rw [Real.sqrt_sq (norm_nonneg _)]
  unfold growth
  field_simp

/-- A length that is not zero: how one over it changes. -/
theorem change_of_one_over_length {x : ℝ → V} {v : V} {t : ℝ} (c : ℝ) (hx : HasDerivAt x v t)
    (h0 : x t ≠ 0) : HasDerivAt (fun s => c / ‖x s‖) (-(c * ⟪x t, v⟫ / ‖x t‖ ^ 3)) t := by
  have hn : ‖x t‖ ≠ 0 := norm_ne_zero_iff.2 h0
  have h := (growth_is_the_change_of_length hx h0).inv hn |>.const_mul c
  have e : (fun s => c / ‖x s‖) = fun s => c * ‖x s‖⁻¹ := by
    funext s
    exact div_eq_mul_inv _ _
  rw [e]
  convert h using 1
  unfold growth
  field_simp

/-- A quantity that changes without a jump, and is at most `B < A` whenever it has been below `A`
so far, never gets to `A`. -/
theorem neither_can_fail_first {r : ℝ → ℝ} {A B T : ℝ} (hr : ContinuousOn r (Icc 0 T))
    (h0 : r 0 < A) (hBA : B < A)
    (step : ∀ t ∈ Icc 0 T, (∀ s ∈ Icc 0 t, r s < A) → r t ≤ B) : ∀ t ∈ Icc 0 T, r t < A := by
  by_contra hne
  push Not at hne
  obtain ⟨t, ht, hA⟩ := hne
  have hclosed : IsClosed {t ∈ Icc 0 T | A ≤ r t} :=
    isClosed_Icc.isClosed_le continuousOn_const hr
  have hcomp : IsCompact {t ∈ Icc 0 T | A ≤ r t} :=
    isCompact_Icc.of_isClosed_subset hclosed (fun x hx => hx.1)
  obtain ⟨u, ⟨hu, hAu⟩, hleast⟩ := hcomp.exists_isLeast ⟨t, ht, hA⟩
  have before : ∀ s ∈ Ico 0 u, r s < A := fun s hs => by
    by_contra h
    exact absurd (hleast ⟨⟨hs.1, hs.2.le.trans hu.2⟩, not_lt.1 h⟩) (not_le.2 hs.2)
  have hu0 : 0 < u := lt_of_le_of_ne hu.1 (fun h => by rw [← h] at hAu; linarith)
  have small : ∀ s ∈ Ico 0 u, r s ≤ B := fun s hs =>
    step s ⟨hs.1, hs.2.le.trans hu.2⟩ fun p hp => before p ⟨hp.1, hp.2.trans_lt hs.2⟩
  have hc : ContinuousWithinAt r (Ico 0 u) u :=
    (hr u hu).mono fun s hs => ⟨hs.1, hs.2.le.trans hu.2⟩
  have : u ∈ closure (Ico 0 u) := by rw [closure_Ico hu0.ne]; exact ⟨hu0.le, le_rfl⟩
  have hB : r u ≤ B := hc.closure_le this continuousWithinAt_const small
  linarith

/-- The distance `R` grows at first faster than needed to get away from a pull of at most
`k / (R - A)²`. Then it always grows at `w` or more. -/
theorem a_leaver_keeps_its_speed {R s a : ℝ → ℝ} {A k w T : ℝ} (hk : 0 ≤ k) (hw : 0 < w)
    (hR : ∀ t ∈ Icc 0 T, HasDerivAt R (s t) t) (hs : ∀ t ∈ Icc 0 T, HasDerivAt s (a t) t)
    (hA : A < R 0) (hs0 : 0 < s 0) (hw2 : w ^ 2 ≤ s 0 ^ 2 - 2 * k / (R 0 - A))
    (ha : ∀ t ∈ Icc 0 T, A < R t → -(k / (R t - A) ^ 2) ≤ a t) :
    ∀ t ∈ Icc 0 T, w ≤ s t ∧ R 0 + w * t ≤ R t := by
  -- While the speed stays above some `c ≥ 0`, the distance grows at `c` or more.
  have grows : ∀ c, ∀ t ∈ Icc 0 T, (∀ p ∈ Ico 0 t, c ≤ s p) → R 0 + c * t ≤ R t := by
    intro c t ht hc
    have mono : MonotoneOn (fun p => R p - c * p) (Icc 0 t) := by
      apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc 0 t) (f' := fun p => s p - c * 1)
      · intro p hp
        exact ((hR p ⟨hp.1, hp.2.trans ht.2⟩).continuousAt.sub
          (by fun_prop)).continuousWithinAt
      · intro p hp
        rw [interior_Icc] at hp
        exact ((hR p ⟨hp.1.le, hp.2.le.trans ht.2⟩).sub
          ((hasDerivAt_id p).const_mul c)).hasDerivWithinAt
      · intro p hp
        rw [interior_Icc] at hp
        have := hc p ⟨hp.1.le, hp.2⟩
        linarith
    have := mono ⟨le_rfl, ht.1⟩ ⟨ht.1, le_rfl⟩ ht.1
    simp only at this
    linarith
  have hd0 : 0 < R 0 - A := by linarith
  have hfrac0 : 0 ≤ 2 * k / (R 0 - A) := by positivity
  have fast : ∀ t ∈ Icc 0 T, w ≤ s t := by
    by_contra hne
    push Not at hne
    obtain ⟨t, ht, hlt⟩ := hne
    have hsc : ContinuousOn s (Icc 0 T) := fun p hp => (hs p hp).continuousAt.continuousWithinAt
    have hw0 : w ≤ s 0 := by nlinarith
    -- The first time at which the speed is down to `w`, if `w < s 0`; `s 0 = w` needs `k = 0`.
    have never : ∀ t ∈ Icc 0 T, (∀ p ∈ Ico 0 t, 0 < s p) → w ≤ s t ∨ s t < 0 := by
      intro t ht hpos
      have far : ∀ p ∈ Icc 0 t, R 0 ≤ R p := fun p hp => by
        have := grows 0 p ⟨hp.1, hp.2.trans ht.2⟩
          fun q hq => (hpos q ⟨hq.1, hq.2.trans_le hp.2⟩).le
        linarith
      have mono : MonotoneOn (fun p => s p ^ 2 - 2 * k * (R p - A)⁻¹) (Icc 0 t) := by
        apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc 0 t)
          (f' := fun p => 2 * s p * (a p + k / (R p - A) ^ 2))
        · intro p hp
          have hp' : p ∈ Icc 0 T := ⟨hp.1, hp.2.trans ht.2⟩
          have hd : R p - A ≠ 0 := by linarith [far p hp]
          exact (((hs p hp').continuousAt.pow 2).sub (continuousAt_const.mul
            (((hR p hp').continuousAt.sub continuousAt_const).inv₀ hd))).continuousWithinAt
        · intro p hp
          rw [interior_Icc] at hp
          have hp' : p ∈ Icc 0 T := ⟨hp.1.le, hp.2.le.trans ht.2⟩
          have hd : R p - A ≠ 0 := by linarith [far p ⟨hp.1.le, hp.2.le⟩]
          have h := ((hs p hp').pow 2).sub
            ((((hR p hp').sub_const A).inv hd).const_mul (2 * k))
          refine HasDerivAt.hasDerivWithinAt ?_
          convert h using 1
          simp only [Nat.cast_ofNat]
          field_simp
          ring
        · intro p hp
          rw [interior_Icc] at hp
          have := hpos p ⟨hp.1.le, hp.2⟩
          have h2 := ha p ⟨hp.1.le, hp.2.le.trans ht.2⟩ (by linarith [far p ⟨hp.1.le, hp.2.le⟩])
          have : 0 ≤ a p + k / (R p - A) ^ 2 := by linarith
          positivity
      have h := mono ⟨le_rfl, ht.1⟩ ⟨ht.1, le_rfl⟩ ht.1
      simp only [← div_eq_mul_inv] at h
      have hd : 0 < R t - A := by linarith [far t ⟨ht.1, le_rfl⟩]
      have hf : 0 ≤ 2 * k / (R t - A) := by positivity
      by_cases hn : s t < 0
      · exact Or.inr hn
      · exact Or.inl (by nlinarith)
    -- So the speed cannot be in `[0, w)` at the first time it leaves `[w, ∞)`.
    have pos : ∀ t ∈ Icc 0 T, -s t < 0 := by
      refine neither_can_fail_first (B := -w) hsc.neg (by linarith) (by linarith) ?_
      intro t ht hb
      rcases never t ht fun p hp => by linarith [hb p ⟨hp.1, hp.2.le⟩] with h | h
      · linarith
      · linarith [hb t ⟨ht.1, le_rfl⟩]
    rcases never t ht fun p hp => by linarith [pos p ⟨hp.1, hp.2.le.trans ht.2⟩] with h | h
    · linarith
    · linarith [pos t ht]
  intro t ht
  exact ⟨fast t ht, grows w t ht fun p hp => fast p ⟨hp.1, hp.2.le.trans ht.2⟩⟩

/-- How the arrow from the centre of the pair to the leaver speeds up. Within the pair, the two
pulls cancel. -/
theorem how_the_leaver_speeds_up {G m₁ m₂ m₃ : ℝ} (h₁ : 0 < m₁) (h₂ : 0 < m₂) (x₁ x₂ x₃ : V) :
    fromCentre m₁ m₂ (pull G m₂ x₁ x₂ + pull G m₃ x₁ x₃) (pull G m₁ x₂ x₁ + pull G m₃ x₂ x₃)
      (pull G m₁ x₃ x₁ + pull G m₂ x₃ x₂)
    = -((G * (m₁ + m₂ + m₃) / (m₁ + m₂)) • ((m₁ / ‖x₃ - x₁‖ ^ 3) • (x₃ - x₁)
        + (m₂ / ‖x₃ - x₂‖ ^ 3) • (x₃ - x₂))) := by
  have hm : m₁ + m₂ ≠ 0 := by positivity
  unfold fromCentre pull
  rw [norm_sub_rev x₁ x₂, norm_sub_rev x₁ x₃, norm_sub_rev x₂ x₃]
  match_scalars <;> field_simp <;> ring

/-- While the pair is closer than `A` and the leaver further than `A`, the arrow to the leaver
speeds up by at most `G M / (R - A)²`, and each of the pair is over `R - A` from the leaver. -/
theorem the_pull_is_small_from_afar {G m₁ m₂ m₃ A : ℝ} (hG : 0 < G) (h₁ : 0 < m₁)
    (h₂ : 0 < m₂) (h₃ : 0 < m₃) (x₁ x₂ x₃ : V) (hr : ‖x₂ - x₁‖ < A)
    (hR : A < ‖fromCentre m₁ m₂ x₁ x₂ x₃‖) :
    ‖fromCentre m₁ m₂ x₁ x₂ x₃‖ - A < ‖x₃ - x₁‖ ∧ ‖fromCentre m₁ m₂ x₁ x₂ x₃‖ - A < ‖x₃ - x₂‖ ∧
    ‖fromCentre m₁ m₂ (pull G m₂ x₁ x₂ + pull G m₃ x₁ x₃) (pull G m₁ x₂ x₁ + pull G m₃ x₂ x₃)
      (pull G m₁ x₃ x₁ + pull G m₂ x₃ x₂)‖
      ≤ G * (m₁ + m₂ + m₃) / (‖fromCentre m₁ m₂ x₁ x₂ x₃‖ - A) ^ 2 := by
  have hm : 0 < m₁ + m₂ := by positivity
  set D := ‖fromCentre m₁ m₂ x₁ x₂ x₃‖ - A with hD
  have hDpos : 0 < D := by linarith
  have part : ∀ m : ℝ, 0 < m → m ≤ m₁ + m₂ → ‖(m / (m₁ + m₂)) • (x₂ - x₁)‖ < A := by
    intro m h0 h
    rw [norm_smul, Real.norm_of_nonneg (by positivity)]
    have : m / (m₁ + m₂) ≤ 1 := (div_le_one hm).2 h
    nlinarith [norm_nonneg (x₂ - x₁)]
  have e1 : fromCentre m₁ m₂ x₁ x₂ x₃ = (x₃ - x₁) - (m₂ / (m₁ + m₂)) • (x₂ - x₁) := by
    unfold fromCentre
    match_scalars <;> field_simp
    ring
  have e2 : fromCentre m₁ m₂ x₁ x₂ x₃ = (x₃ - x₂) + (m₁ / (m₁ + m₂)) • (x₂ - x₁) := by
    unfold fromCentre
    match_scalars <;> field_simp
    ring
  have d1 : D < ‖x₃ - x₁‖ := by
    have := norm_sub_le (x₃ - x₁) ((m₂ / (m₁ + m₂)) • (x₂ - x₁))
    rw [← e1] at this
    linarith [part m₂ h₂ (by linarith)]
  have d2 : D < ‖x₃ - x₂‖ := by
    have := norm_add_le (x₃ - x₂) ((m₁ / (m₁ + m₂)) • (x₂ - x₁))
    rw [← e2] at this
    linarith [part m₁ h₁ (by linarith)]
  refine ⟨d1, d2, ?_⟩
  have one : ∀ (m : ℝ) (d : V), 0 < m → D < ‖d‖ → ‖(m / ‖d‖ ^ 3) • d‖ ≤ m / D ^ 2 := by
    intro m d h0 hd
    have hd0 : 0 < ‖d‖ := hDpos.trans hd
    rw [norm_smul, Real.norm_of_nonneg (by positivity)]
    have : m / ‖d‖ ^ 3 * ‖d‖ = m / ‖d‖ ^ 2 := by field_simp
    rw [this]
    gcongr
  rw [how_the_leaver_speeds_up h₁ h₂, norm_neg, norm_smul, Real.norm_of_nonneg (by positivity)]
  calc _ ≤ G * (m₁ + m₂ + m₃) / (m₁ + m₂) * (m₁ / D ^ 2 + m₂ / D ^ 2) := by
        gcongr
        exact (norm_add_le _ _).trans (add_le_add (one m₁ _ h₁ d1) (one m₂ _ h₂ d2))
    _ = _ := by field_simp

/-- The change of `growth`: the part of the pull along the arrow, and a part that is never
negative. So it is at least minus the size of the pull. -/
theorem growth_changes_no_faster_than_the_pull {x v : ℝ → V} {a : V} {t : ℝ}
    (hx : HasDerivAt x (v t) t) (hv : HasDerivAt v a t) (h0 : x t ≠ 0) :
    ∃ b, HasDerivAt (fun s => growth (x s) (v s)) b t ∧ -‖a‖ ≤ b := by
  have hn : 0 < ‖x t‖ := norm_pos_iff.2 h0
  refine ⟨_, (hx.inner ℝ hv).div (growth_is_the_change_of_length hx h0) hn.ne', ?_⟩
  unfold growth
  have c1 := abs_le.1 (abs_real_inner_le_norm (x t) a)
  have c2 := real_inner_mul_inner_self_le (x t) (v t)
  rw [real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq] at c2
  rw [real_inner_self_eq_norm_sq, le_div_iff₀ (by positivity)]
  have e : (⟪x t, a⟫ + ‖v t‖ ^ 2) * ‖x t‖ - ⟪x t, v t⟫ * (⟪x t, v t⟫ / ‖x t‖)
      = ⟪x t, a⟫ * ‖x t‖ + (‖x t‖ ^ 2 * ‖v t‖ ^ 2 - ⟪x t, v t⟫ * ⟪x t, v t⟫) / ‖x t‖ := by
    field_simp
    ring
  rw [e]
  have : 0 ≤ (‖x t‖ ^ 2 * ‖v t‖ ^ 2 - ⟪x t, v t⟫ * ⟪x t, v t⟫) / ‖x t‖ :=
    div_nonneg (by linarith) hn.le
  nlinarith

/-- While the pair is closer than `A` and the leaver further: `R` grows at `growth`, which changes
at `-G M / (R - A)²` or more, and each of the pair is over `R - A` from the leaver. -/
theorem the_pull_on_the_leaver_is_bounded {G m₁ m₂ m₃ A t : ℝ} {q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V}
    {s : Set ℝ} (hG : 0 < G) (h₁ : 0 < m₁) (h₂ : 0 < m₂) (h₃ : 0 < m₃)
    (law : Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ s) (ht : t ∈ s) (hA : 0 ≤ A)
    (hr : ‖q₂ t - q₁ t‖ < A) (hR : A < ‖fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)‖) :
    (‖fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)‖ - A < ‖q₃ t - q₁ t‖ ∧
      ‖fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)‖ - A < ‖q₃ t - q₂ t‖) ∧
    HasDerivAt (fun p => ‖fromCentre m₁ m₂ (q₁ p) (q₂ p) (q₃ p)‖)
      (growth (fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)) (fromCentre m₁ m₂ (v₁ t) (v₂ t) (v₃ t))) t ∧
    ∃ b, HasDerivAt (fun p => growth (fromCentre m₁ m₂ (q₁ p) (q₂ p) (q₃ p))
        (fromCentre m₁ m₂ (v₁ p) (v₂ p) (v₃ p))) b t ∧
      -(G * (m₁ + m₂ + m₃) / (‖fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)‖ - A) ^ 2) ≤ b := by
  have hx : HasDerivAt (fun p => fromCentre m₁ m₂ (q₁ p) (q₂ p) (q₃ p))
      (fromCentre m₁ m₂ (v₁ t) (v₂ t) (v₃ t)) t :=
    (law.q₃' t ht).sub ((((law.q₁' t ht).const_smul m₁).add
      ((law.q₂' t ht).const_smul m₂)).const_smul (m₁ + m₂)⁻¹)
  have hv := (law.v₃' t ht).sub ((((law.v₁' t ht).const_smul m₁).add
      ((law.v₂' t ht).const_smul m₂)).const_smul (m₁ + m₂)⁻¹)
  have h0 : fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t) ≠ 0 := norm_pos_iff.1 (hA.trans_lt hR)
  obtain ⟨d1, d2, hp⟩ := the_pull_is_small_from_afar hG h₁ h₂ h₃ (q₁ t) (q₂ t) (q₃ t) hr hR
  obtain ⟨b, hb, hle⟩ := growth_changes_no_faster_than_the_pull
    (v := fun p => fromCentre m₁ m₂ (v₁ p) (v₂ p) (v₃ p)) hx hv h0
  refine ⟨⟨d1, d2⟩, growth_is_the_change_of_length hx h0, b, hb, ?_⟩
  exact (neg_le_neg hp).trans hle

/-- For as long as the pair stays closer than `A`, the leaver grows its distance at `w` or more. -/
theorem the_leaver_goes_while_the_pair_is_close {G m₁ m₂ m₃ A w T : ℝ}
    {q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V} (hG : 0 < G) (h₁ : 0 < m₁) (h₂ : 0 < m₂) (h₃ : 0 < m₃)
    (law : Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ (Icc 0 T))
    (hr : ∀ t ∈ Icc 0 T, ‖q₂ t - q₁ t‖ < A)
    (hR : A < ‖fromCentre m₁ m₂ (q₁ 0) (q₂ 0) (q₃ 0)‖)
    (hout : 0 < growth (fromCentre m₁ m₂ (q₁ 0) (q₂ 0) (q₃ 0))
      (fromCentre m₁ m₂ (v₁ 0) (v₂ 0) (v₃ 0)))
    (hw : 0 < w)
    (hw2 : w ^ 2 ≤ growth (fromCentre m₁ m₂ (q₁ 0) (q₂ 0) (q₃ 0))
        (fromCentre m₁ m₂ (v₁ 0) (v₂ 0) (v₃ 0)) ^ 2
      - 2 * (G * (m₁ + m₂ + m₃)) / (‖fromCentre m₁ m₂ (q₁ 0) (q₂ 0) (q₃ 0)‖ - A)) :
    ∀ t ∈ Icc 0 T,
      w ≤ growth (fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)) (fromCentre m₁ m₂ (v₁ t) (v₂ t) (v₃ t)) ∧
      ‖fromCentre m₁ m₂ (q₁ 0) (q₂ 0) (q₃ 0)‖ + w * t
        ≤ ‖fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)‖ := by
  intro t ht
  have hA : 0 ≤ A := (norm_nonneg _).trans (hr t ht).le
  set R := fun p => ‖fromCentre m₁ m₂ (q₁ p) (q₂ p) (q₃ p)‖ with hRdef
  set g := fun p => growth (fromCentre m₁ m₂ (q₁ p) (q₂ p) (q₃ p))
    (fromCentre m₁ m₂ (v₁ p) (v₂ p) (v₃ p)) with hg
  have hk : 0 ≤ G * (m₁ + m₂ + m₃) := by positivity
  have facts := fun p (hp : p ∈ Icc 0 T) (h : A < R p) =>
    (the_pull_on_the_leaver_is_bounded hG h₁ h₂ h₃ law hp hA (hr p hp) h).2
  -- If the leaver has been further than `A` all the time up to `u`, the claim holds up to `u`.
  have upto : ∀ u ∈ Icc 0 T, (∀ p ∈ Icc 0 u, A < R p) → ∀ p ∈ Icc 0 u,
      w ≤ g p ∧ R 0 + w * p ≤ R p := by
    intro u hu far
    have inT : ∀ p ∈ Icc 0 u, p ∈ Icc 0 T := fun p hp => ⟨hp.1, hp.2.trans hu.2⟩
    refine a_leaver_keeps_its_speed (a := deriv g) hk hw
      (fun p hp => (facts p (inT p hp) (far p hp)).1) (fun p hp => ?_) hR hout hw2
      (fun p hp h => ?_)
    · obtain ⟨b, hb, -⟩ := (facts p (inT p hp) (far p hp)).2
      rwa [hb.deriv]
    · obtain ⟨b, hb, hle⟩ := (facts p (inT p hp) h).2
      rwa [hb.deriv]
  have hcont : ContinuousOn (fun p => -R p) (Icc 0 T) := by
    have c1 : ContinuousOn q₁ (Icc 0 T) := fun p hp => (law.q₁' p hp).continuousAt.continuousWithinAt
    have c2 : ContinuousOn q₂ (Icc 0 T) := fun p hp => (law.q₂' p hp).continuousAt.continuousWithinAt
    have c3 : ContinuousOn q₃ (Icc 0 T) := fun p hp => (law.q₃' p hp).continuousAt.continuousWithinAt
    simp only [hRdef, fromCentre]
    fun_prop
  have far : ∀ p ∈ Icc 0 T, -R p < -A := by
    refine neither_can_fail_first (B := -R 0) hcont (neg_lt_neg hR) (neg_lt_neg hR) ?_
    intro u hu h
    have := (upto u hu (fun p hp => by linarith [h p hp]) u ⟨hu.1, le_rfl⟩).2
    nlinarith [hu.1]
  exact upto T ⟨ht.1.trans ht.2, le_rfl⟩ (fun p hp => by linarith [far p hp]) t ht

/-- The energy of motion is that within the pair, and that of the leaver against the pair. -/
theorem the_energy_of_motion_splits {m₁ m₂ m₃ : ℝ} (h₁ : 0 < m₁) (h₂ : 0 < m₂) (h₃ : 0 < m₃)
    (v₁ v₂ v₃ : V) :
    m₁ * m₂ * ‖v₂ - v₁‖ ^ 2 / (2 * (m₁ + m₂ + m₃)) + m₁ * m₃ * ‖v₃ - v₁‖ ^ 2 / (2 * (m₁ + m₂ + m₃))
      + m₂ * m₃ * ‖v₃ - v₂‖ ^ 2 / (2 * (m₁ + m₂ + m₃))
    = m₁ * m₂ / (m₁ + m₂) * ‖v₂ - v₁‖ ^ 2 / 2
      + m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃) * ‖fromCentre m₁ m₂ v₁ v₂ v₃‖ ^ 2 / 2 := by
  simp only [← real_inner_self_eq_norm_sq, fromCentre, inner_sub_left, inner_sub_right,
    inner_add_left, inner_add_right, real_inner_smul_left, real_inner_smul_right]
  rw [real_inner_comm v₁ v₂, real_inner_comm v₁ v₃, real_inner_comm v₂ v₃]
  field_simp
  ring

/-- With the leaver at least `D` from each of the pair, and leaving at `w` or more, the energy `E`
leaves the pair no more room than `G m₁ m₂ / K`. -/
theorem the_pair_stays_small {G m₁ m₂ m₃ D w K : ℝ} (hG : 0 < G) (h₁ : 0 < m₁) (h₂ : 0 < m₂)
    (h₃ : 0 < m₃) (x₁ x₂ x₃ v₁ v₂ v₃ : V) (hD : 0 < D) (d₁ : D ≤ ‖x₃ - x₁‖) (d₂ : D ≤ ‖x₃ - x₂‖)
    (h12 : x₁ ≠ x₂) (hw : 0 < w)
    (hout : w ≤ growth (fromCentre m₁ m₂ x₁ x₂ x₃) (fromCentre m₁ m₂ v₁ v₂ v₃))
    (hK : K = m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃) * w ^ 2 / 2 - G * (m₃ * (m₁ + m₂)) / D
      - energy G m₁ m₂ m₃ x₁ x₂ x₃ v₁ v₂ v₃)
    (hK0 : 0 < K) : K ≤ G * (m₁ * m₂) / ‖x₂ - x₁‖ ∧ ‖x₂ - x₁‖ ≤ G * (m₁ * m₂) / K := by
  have hr : 0 < ‖x₂ - x₁‖ := norm_pos_iff.2 (sub_ne_zero.2 h12.symm)
  set x := fromCentre m₁ m₂ x₁ x₂ x₃
  set v := fromCentre m₁ m₂ v₁ v₂ v₃ with hv
  have fast : w ≤ ‖v‖ := hout.trans (by
    unfold growth
    exact div_le_of_le_mul₀ (norm_nonneg _) (norm_nonneg _)
      ((real_inner_le_norm x v).trans_eq (mul_comm _ _)))
  have split := the_energy_of_motion_splits h₁ h₂ h₃ v₁ v₂ v₃
  have inner : 0 ≤ m₁ * m₂ / (m₁ + m₂) * ‖v₂ - v₁‖ ^ 2 / 2 := by positivity
  have outer : m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃) * w ^ 2 / 2
      ≤ m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃) * ‖v‖ ^ 2 / 2 := by gcongr
  have p1 : G * (m₁ * m₃) / ‖x₃ - x₁‖ ≤ G * (m₁ * m₃) / D := by gcongr
  have p2 : G * (m₂ * m₃) / ‖x₃ - x₂‖ ≤ G * (m₂ * m₃) / D := by gcongr
  have p3 : G * (m₃ * (m₁ + m₂)) / D = G * (m₁ * m₃) / D + G * (m₂ * m₃) / D := by ring
  have key : K ≤ G * (m₁ * m₂) / ‖x₂ - x₁‖ := by
    rw [hK]
    unfold energy
    rw [← hv] at split
    linarith
  exact ⟨key, by rw [le_div_iff₀ hK0]; rw [le_div_iff₀ hr] at key; linarith⟩

/-- Newton's law keeps the energy the same, at any time when no two bodies are in one place. -/
theorem the_energy_stays_the_same {G m₁ m₂ m₃ t : ℝ} {q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V} {s : Set ℝ}
    (h₁ : 0 < m₁) (h₂ : 0 < m₂) (h₃ : 0 < m₃)
    (law : Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ s) (ht : t ∈ s)
    (h12 : q₁ t ≠ q₂ t) (h13 : q₁ t ≠ q₃ t) (h23 : q₂ t ≠ q₃ t) :
    HasDerivAt (fun p => energy G m₁ m₂ m₃ (q₁ p) (q₂ p) (q₃ p) (v₁ p) (v₂ p) (v₃ p)) 0 t := by
  have pair : ∀ {x y u v : ℝ → V} {a b : V} (m : ℝ), HasDerivAt x (u t) t → HasDerivAt y (v t) t →
      HasDerivAt u a t → HasDerivAt v b t → x t ≠ y t →
      HasDerivAt (fun p => m * ‖v p - u p‖ ^ 2 / (2 * (m₁ + m₂ + m₃)) - G * m / ‖y p - x p‖)
        (m * (2 * ⟪v t - u t, b - a⟫) / (2 * (m₁ + m₂ + m₃))
          - -(G * m * ⟪y t - x t, v t - u t⟫ / ‖y t - x t‖ ^ 3)) t := by
    intro x y u v a b m hx hy hu hv hne
    exact ((((hv.sub hu).norm_sq).const_mul m).div_const _).sub
      (change_of_one_over_length (G * m) (hy.sub hx) (sub_ne_zero.2 hne.symm))
  have h := ((pair (m₁ * m₂) (law.q₁' t ht) (law.q₂' t ht) (law.v₁' t ht) (law.v₂' t ht) h12).add
    (pair (m₁ * m₃) (law.q₁' t ht) (law.q₃' t ht) (law.v₁' t ht) (law.v₃' t ht) h13)).add
    (pair (m₂ * m₃) (law.q₂' t ht) (law.q₃' t ht) (law.v₂' t ht) (law.v₃' t ht) h23)
  refine h.congr_deriv ?_
  unfold pull
  rw [norm_sub_rev (q₁ t) (q₂ t), norm_sub_rev (q₁ t) (q₃ t), norm_sub_rev (q₂ t) (q₃ t)]
  simp only [div_eq_mul_inv]
  generalize (‖q₂ t - q₁ t‖ ^ 3)⁻¹ = a
  generalize (‖q₃ t - q₁ t‖ ^ 3)⁻¹ = b
  generalize (‖q₃ t - q₂ t‖ ^ 3)⁻¹ = c
  simp only [inner_sub_left, inner_sub_right, inner_add_right, real_inner_smul_right]
  simp only [real_inner_comm (v₁ t), real_inner_comm (v₂ t), real_inner_comm (v₃ t)]
  field_simp
  ring

/-- **Thrown out.** What `least_speed` checks at time 0 holds at each later time up to which the
motion goes on without a collision of the pair: the pair stays closer than `A`, the leaver stays
over `R - A` from both, and its distance grows at `w` or more. -/
theorem thrown_out {G m₁ m₂ m₃ A w K T : ℝ} {q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V}
    (hG : 0 < G) (h₁ : 0 < m₁) (h₂ : 0 < m₂) (h₃ : 0 < m₃)
    (law : Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ (Icc 0 T))
    (apart : ∀ t ∈ Icc 0 T, q₁ t ≠ q₂ t)
    (hr : ‖q₂ 0 - q₁ 0‖ < A) (hR : A < ‖fromCentre m₁ m₂ (q₁ 0) (q₂ 0) (q₃ 0)‖)
    (hout : 0 < growth (fromCentre m₁ m₂ (q₁ 0) (q₂ 0) (q₃ 0))
      (fromCentre m₁ m₂ (v₁ 0) (v₂ 0) (v₃ 0)))
    (hw : 0 < w)
    (hw2 : w ^ 2 = growth (fromCentre m₁ m₂ (q₁ 0) (q₂ 0) (q₃ 0))
        (fromCentre m₁ m₂ (v₁ 0) (v₂ 0) (v₃ 0)) ^ 2
      - 2 * (G * (m₁ + m₂ + m₃)) / (‖fromCentre m₁ m₂ (q₁ 0) (q₂ 0) (q₃ 0)‖ - A))
    (hK : K = m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃) * w ^ 2 / 2
      - G * (m₃ * (m₁ + m₂)) / (‖fromCentre m₁ m₂ (q₁ 0) (q₂ 0) (q₃ 0)‖ - A)
      - energy G m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0) (v₁ 0) (v₂ 0) (v₃ 0))
    (hK0 : 0 < K) (hKA : G * (m₁ * m₂) / K < A) :
    ∀ t ∈ Icc 0 T, ‖q₂ t - q₁ t‖ < A ∧
      HasDerivAt (fun p => ‖fromCentre m₁ m₂ (q₁ p) (q₂ p) (q₃ p)‖)
        (growth (fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t))
          (fromCentre m₁ m₂ (v₁ t) (v₂ t) (v₃ t))) t ∧
      w ≤ growth (fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)) (fromCentre m₁ m₂ (v₁ t) (v₂ t) (v₃ t)) ∧
      ‖fromCentre m₁ m₂ (q₁ 0) (q₂ 0) (q₃ 0)‖ + w * t
        ≤ ‖fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)‖ ∧
      ‖fromCentre m₁ m₂ (q₁ 0) (q₂ 0) (q₃ 0)‖ - A < ‖q₃ t - q₁ t‖ ∧
      ‖fromCentre m₁ m₂ (q₁ 0) (q₂ 0) (q₃ 0)‖ - A < ‖q₃ t - q₂ t‖ := by
  have hA : 0 ≤ A := (norm_nonneg _).trans hr.le
  set R₀ := ‖fromCentre m₁ m₂ (q₁ 0) (q₂ 0) (q₃ 0)‖ with hR₀
  -- What follows up to `u`, if the pair has been closer than `A` all the time up to `u`.
  have upto : ∀ u ∈ Icc 0 T, (∀ p ∈ Icc 0 u, ‖q₂ p - q₁ p‖ < A) → ∀ p ∈ Icc 0 u,
      HasDerivAt (fun p => ‖fromCentre m₁ m₂ (q₁ p) (q₂ p) (q₃ p)‖)
        (growth (fromCentre m₁ m₂ (q₁ p) (q₂ p) (q₃ p))
          (fromCentre m₁ m₂ (v₁ p) (v₂ p) (v₃ p))) p ∧
      w ≤ growth (fromCentre m₁ m₂ (q₁ p) (q₂ p) (q₃ p)) (fromCentre m₁ m₂ (v₁ p) (v₂ p) (v₃ p)) ∧
      R₀ + w * p ≤ ‖fromCentre m₁ m₂ (q₁ p) (q₂ p) (q₃ p)‖ ∧
      R₀ - A < ‖q₃ p - q₁ p‖ ∧ R₀ - A < ‖q₃ p - q₂ p‖ := by
    intro u hu close p hp
    have sub : Icc 0 u ⊆ Icc 0 T := Icc_subset_Icc le_rfl hu.2
    have law' : Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ (Icc 0 u) :=
      ⟨fun t h => law.q₁' t (sub h), fun t h => law.q₂' t (sub h), fun t h => law.q₃' t (sub h),
        fun t h => law.v₁' t (sub h), fun t h => law.v₂' t (sub h), fun t h => law.v₃' t (sub h)⟩
    obtain ⟨hs, hd⟩ := the_leaver_goes_while_the_pair_is_close hG h₁ h₂ h₃ law' close hR hout hw
      hw2.le p hp
    have hp0 : 0 ≤ w * p := mul_nonneg hw.le hp.1
    have far : A < ‖fromCentre m₁ m₂ (q₁ p) (q₂ p) (q₃ p)‖ := by linarith
    obtain ⟨⟨d1, d2⟩, hg, -⟩ :=
      the_pull_on_the_leaver_is_bounded hG h₁ h₂ h₃ law' hp hA (close p hp) far
    exact ⟨hg, hs, hd, by linarith, by linarith⟩
  have hD : 0 < R₀ - A := by linarith
  have close : ∀ t ∈ Icc 0 T, ‖q₂ t - q₁ t‖ < A := by
    refine neither_can_fail_first (B := G * (m₁ * m₂) / K) ?_ hr hKA ?_
    · exact fun p hp => ((law.q₂' p hp).continuousAt.sub
        (law.q₁' p hp).continuousAt).norm.continuousWithinAt
    intro u hu h
    have now := upto u hu h
    have e : ∀ p ∈ Icc 0 u, HasDerivAt
        (fun p => energy G m₁ m₂ m₃ (q₁ p) (q₂ p) (q₃ p) (v₁ p) (v₂ p) (v₃ p)) 0 p := by
      intro p hp
      obtain ⟨-, -, -, d1, d2⟩ := now p hp
      have hpT : p ∈ Icc 0 T := ⟨hp.1, hp.2.trans hu.2⟩
      refine the_energy_stays_the_same h₁ h₂ h₃ law hpT (apart p hpT) ?_ ?_
      · intro h; rw [h, sub_self, norm_zero] at d1; linarith
      · intro h; rw [h, sub_self, norm_zero] at d2; linarith
    have same := constant_of_has_deriv_right_zero
      (fun p hp => (e p hp).continuousAt.continuousWithinAt)
      (fun p hp => (e p ⟨hp.1, hp.2.le⟩).hasDerivWithinAt) u ⟨hu.1, le_rfl⟩
    obtain ⟨-, hs, -, d1, d2⟩ := now u ⟨hu.1, le_rfl⟩
    refine (the_pair_stays_small hG h₁ h₂ h₃ _ _ _ _ _ _ hD d1.le d2.le (apart u hu) hw hs ?_
      hK0).2
    rw [hK, ← same]
  intro t ht
  exact ⟨close t ht, upto t ht (fun p hp => close p ⟨hp.1, hp.2.trans ht.2⟩) t ⟨ht.1, le_rfl⟩⟩

/-- The size `I`: the sum of `m |x - c|²`, with `c` the common centre. -/
noncomputable def size (m₁ m₂ m₃ : ℝ) (x₁ x₂ x₃ : V) : ℝ :=
  m₁ * ‖x₁ - (m₁ + m₂ + m₃)⁻¹ • (m₁ • x₁ + m₂ • x₂ + m₃ • x₃)‖ ^ 2
  + m₂ * ‖x₂ - (m₁ + m₂ + m₃)⁻¹ • (m₁ • x₁ + m₂ • x₂ + m₃ • x₃)‖ ^ 2
  + m₃ * ‖x₃ - (m₁ + m₂ + m₃)⁻¹ • (m₁ • x₁ + m₂ • x₂ + m₃ • x₃)‖ ^ 2

/-- How fast `size` grows. -/
noncomputable def sizeGrowth (m₁ m₂ m₃ : ℝ) (x₁ x₂ x₃ v₁ v₂ v₃ : V) : ℝ :=
  (m₁ * m₂ * (2 * ⟪x₂ - x₁, v₂ - v₁⟫) + m₁ * m₃ * (2 * ⟪x₃ - x₁, v₃ - v₁⟫)
    + m₂ * m₃ * (2 * ⟪x₃ - x₂, v₃ - v₂⟫)) / (m₁ + m₂ + m₃)

/-- The energy of motion about the common centre. -/
noncomputable def motion (m₁ m₂ m₃ : ℝ) (v₁ v₂ v₃ : V) : ℝ := size m₁ m₂ m₃ v₁ v₂ v₃ / 2

/-- The size, pair by pair. -/
theorem size_by_pairs {m₁ m₂ m₃ : ℝ} (h₁ : 0 < m₁) (h₂ : 0 < m₂) (h₃ : 0 < m₃) (x₁ x₂ x₃ : V) :
    size m₁ m₂ m₃ x₁ x₂ x₃ = (m₁ * m₂ * ‖x₂ - x₁‖ ^ 2 + m₁ * m₃ * ‖x₃ - x₁‖ ^ 2
      + m₂ * m₃ * ‖x₃ - x₂‖ ^ 2) / (m₁ + m₂ + m₃) := by
  unfold size
  simp only [← real_inner_self_eq_norm_sq, inner_sub_left, inner_sub_right,
    inner_add_left, inner_add_right, real_inner_smul_left, real_inner_smul_right]
  rw [real_inner_comm x₁ x₂, real_inner_comm x₁ x₃, real_inner_comm x₂ x₃]
  field_simp
  ring

/-- **Lagrange and Jacobi.** `I' ` is `sizeGrowth`, and `I'' = 2 T + 2 E`. -/
theorem the_size_bends_up {G m₁ m₂ m₃ t : ℝ} {q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V} {s : Set ℝ}
    (h₁ : 0 < m₁) (h₂ : 0 < m₂) (h₃ : 0 < m₃)
    (law : Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ s) (ht : t ∈ s)
    (h12 : q₁ t ≠ q₂ t) (h13 : q₁ t ≠ q₃ t) (h23 : q₂ t ≠ q₃ t) :
    HasDerivAt (fun p => size m₁ m₂ m₃ (q₁ p) (q₂ p) (q₃ p))
      (sizeGrowth m₁ m₂ m₃ (q₁ t) (q₂ t) (q₃ t) (v₁ t) (v₂ t) (v₃ t)) t ∧
    HasDerivAt (fun p => sizeGrowth m₁ m₂ m₃ (q₁ p) (q₂ p) (q₃ p) (v₁ p) (v₂ p) (v₃ p))
      (2 * motion m₁ m₂ m₃ (v₁ t) (v₂ t) (v₃ t)
        + 2 * energy G m₁ m₂ m₃ (q₁ t) (q₂ t) (q₃ t) (v₁ t) (v₂ t) (v₃ t)) t := by
  have d12 := (law.q₂' t ht).sub (law.q₁' t ht)
  have d13 := (law.q₃' t ht).sub (law.q₁' t ht)
  have d23 := (law.q₃' t ht).sub (law.q₂' t ht)
  have e12 := (law.v₂' t ht).sub (law.v₁' t ht)
  have e13 := (law.v₃' t ht).sub (law.v₁' t ht)
  have e23 := (law.v₃' t ht).sub (law.v₂' t ht)
  constructor
  · simp only [size_by_pairs h₁ h₂ h₃]
    exact (((d12.norm_sq.const_mul (m₁ * m₂)).add (d13.norm_sq.const_mul (m₁ * m₃))).add
      (d23.norm_sq.const_mul (m₂ * m₃))).div_const _
  · have h := ((((d12.inner ℝ e12).const_mul 2).const_mul (m₁ * m₂)).add
      (((d13.inner ℝ e13).const_mul 2).const_mul (m₁ * m₃))).add
      (((d23.inner ℝ e23).const_mul 2).const_mul (m₂ * m₃)) |>.div_const (m₁ + m₂ + m₃)
    refine h.congr_deriv ?_
    have n12 : 0 < ‖q₂ t - q₁ t‖ := norm_pos_iff.2 (sub_ne_zero.2 h12.symm)
    have n13 : 0 < ‖q₃ t - q₁ t‖ := norm_pos_iff.2 (sub_ne_zero.2 h13.symm)
    have n23 : 0 < ‖q₃ t - q₂ t‖ := norm_pos_iff.2 (sub_ne_zero.2 h23.symm)
    -- One over a distance is the square of the arrow over the cube.
    have inv : ∀ d : V, 0 < ‖d‖ → ‖d‖⁻¹ = ⟪d, d⟫ * (‖d‖ ^ 3)⁻¹ := fun d hd => by
      rw [real_inner_self_eq_norm_sq]; field_simp
    unfold motion energy pull
    rw [size_by_pairs h₁ h₂ h₃, norm_sub_rev (q₁ t) (q₂ t), norm_sub_rev (q₁ t) (q₃ t),
      norm_sub_rev (q₂ t) (q₃ t)]
    simp only [div_eq_mul_inv]
    rw [inv _ n12, inv _ n13, inv _ n23]
    generalize (‖q₂ t - q₁ t‖ ^ 3)⁻¹ = a
    generalize (‖q₃ t - q₁ t‖ ^ 3)⁻¹ = b
    generalize (‖q₃ t - q₂ t‖ ^ 3)⁻¹ = c
    simp only [← real_inner_self_eq_norm_sq, Pi.sub_apply, inner_sub_left, inner_sub_right,
      inner_add_right, real_inner_smul_right]
    rw [real_inner_comm (q₁ t) (q₂ t), real_inner_comm (q₁ t) (q₃ t),
      real_inner_comm (q₂ t) (q₃ t)]
    field_simp
    ring

/-- With no collision up to `T`, the size is at least `I + I' t + E t²`, from the start's values. -/
theorem the_size_outgrows_a_parabola {G m₁ m₂ m₃ T : ℝ} {q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V}
    (h₁ : 0 < m₁) (h₂ : 0 < m₂) (h₃ : 0 < m₃)
    (law : Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ (Icc 0 T))
    (apart : ∀ t ∈ Icc 0 T, q₁ t ≠ q₂ t ∧ q₁ t ≠ q₃ t ∧ q₂ t ≠ q₃ t) :
    ∀ t ∈ Icc 0 T, size m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0)
      + sizeGrowth m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0) (v₁ 0) (v₂ 0) (v₃ 0) * t
      + energy G m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0) (v₁ 0) (v₂ 0) (v₃ 0) * t ^ 2
      ≤ size m₁ m₂ m₃ (q₁ t) (q₂ t) (q₃ t) := by
  set I := fun p => size m₁ m₂ m₃ (q₁ p) (q₂ p) (q₃ p)
  set J := fun p => sizeGrowth m₁ m₂ m₃ (q₁ p) (q₂ p) (q₃ p) (v₁ p) (v₂ p) (v₃ p)
  set E := fun p => energy G m₁ m₂ m₃ (q₁ p) (q₂ p) (q₃ p) (v₁ p) (v₂ p) (v₃ p)
  have bends := fun p (hp : p ∈ Icc 0 T) =>
    the_size_bends_up h₁ h₂ h₃ law hp (apart p hp).1 (apart p hp).2.1 (apart p hp).2.2
  have e := fun p (hp : p ∈ Icc 0 T) =>
    the_energy_stays_the_same h₁ h₂ h₃ law hp (apart p hp).1 (apart p hp).2.1 (apart p hp).2.2
  have same : ∀ p ∈ Icc 0 T, E p = E 0 := constant_of_has_deriv_right_zero
    (fun p hp => (e p hp).continuousAt.continuousWithinAt)
    (fun p hp => (e p ⟨hp.1, hp.2.le⟩).hasDerivWithinAt)
  have climb : ∀ f f' : ℝ → ℝ, (∀ p ∈ Icc 0 T, HasDerivAt f (f' p) p) → (∀ p ∈ Icc 0 T, 0 ≤ f' p) →
      ∀ t ∈ Icc 0 T, f 0 ≤ f t := fun f f' hf h0 t ht =>
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc 0 T)
      (fun p hp => (hf p hp).continuousAt.continuousWithinAt)
      (fun p hp => (hf p (interior_subset hp)).hasDerivWithinAt)
      (fun p hp => h0 p (interior_subset hp)) ⟨le_rfl, ht.1.trans ht.2⟩ ht ht.1
  have first : ∀ p ∈ Icc 0 T, J 0 + 2 * E 0 * p ≤ J p := by
    intro p hp
    have := climb (fun p => J p - 2 * E 0 * p) _
      (fun p hp => (bends p hp).2.sub ((hasDerivAt_id p).const_mul (2 * E 0)))
      (fun p hp => by
        have h := same p hp
        have : 0 ≤ motion m₁ m₂ m₃ (v₁ p) (v₂ p) (v₃ p) := by unfold motion size; positivity
        simp only [E] at h ⊢
        linarith) p hp
    linarith
  intro t ht
  have := climb (fun p => I p - J 0 * p - E 0 * p ^ 2) _
    (fun p hp => ((bends p hp).1.sub ((hasDerivAt_id p).const_mul (J 0))).sub
      ((hasDerivAt_pow 2 p).const_mul (E 0)))
    (fun p hp => by
      have := first p hp
      simp only [J] at this ⊢
      norm_num
      linarith) t ht
  nlinarith

/-- **Flies apart.** With energy above zero and no collision ever, the size grows without end, and
from some time on there are always two bodies further apart than any given distance `D`. -/
theorem flies_apart {G m₁ m₂ m₃ : ℝ} {q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V}
    (h₁ : 0 < m₁) (h₂ : 0 < m₂) (h₃ : 0 < m₃)
    (law : Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ (Ici 0))
    (apart : ∀ t ∈ Ici (0 : ℝ), q₁ t ≠ q₂ t ∧ q₁ t ≠ q₃ t ∧ q₂ t ≠ q₃ t)
    (hE : 0 < energy G m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0) (v₁ 0) (v₂ 0) (v₃ 0)) :
    Tendsto (fun t => size m₁ m₂ m₃ (q₁ t) (q₂ t) (q₃ t)) atTop atTop ∧
    ∀ D : ℝ, ∀ᶠ t in atTop, D < ‖q₂ t - q₁ t‖ ∨ D < ‖q₃ t - q₁ t‖ ∨ D < ‖q₃ t - q₂ t‖ := by
  have grows : Tendsto (fun t => size m₁ m₂ m₃ (q₁ t) (q₂ t) (q₃ t)) atTop atTop := by
    set I₀ := size m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0)
    set J₀ := sizeGrowth m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0) (v₁ 0) (v₂ 0) (v₃ 0)
    set E₀ := energy G m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0) (v₁ 0) (v₂ 0) (v₃ 0)
    have para : Tendsto (fun t : ℝ => I₀ + t * (J₀ + E₀ * t)) atTop atTop :=
      tendsto_atTop_add_const_left _ _ (tendsto_id.atTop_mul_atTop₀
        (tendsto_atTop_add_const_left _ _ (tendsto_id.const_mul_atTop hE)))
    refine tendsto_atTop_mono' _ ?_ para
    filter_upwards [eventually_ge_atTop 0] with t ht
    have sub : Icc 0 t ⊆ Ici 0 := fun p hp => hp.1
    have := the_size_outgrows_a_parabola h₁ h₂ h₃
      ⟨fun t h => law.q₁' t (sub h), fun t h => law.q₂' t (sub h), fun t h => law.q₃' t (sub h),
        fun t h => law.v₁' t (sub h), fun t h => law.v₂' t (sub h), fun t h => law.v₃' t (sub h)⟩
      (fun p hp => apart p (sub hp)) t ⟨ht, le_rfl⟩
    linarith
  refine ⟨grows, fun D => ?_⟩
  filter_upwards [grows.eventually_gt_atTop
    ((m₁ * m₂ * D ^ 2 + m₁ * m₃ * D ^ 2 + m₂ * m₃ * D ^ 2) / (m₁ + m₂ + m₃))] with t ht
  by_contra h
  push Not at h
  obtain ⟨a, b, c⟩ := h
  rw [size_by_pairs h₁ h₂ h₃] at ht
  refine absurd ht (not_lt.2 ?_)
  gcongr
