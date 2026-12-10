import Mathlib

/-!
Why a body that is thrown out never comes back, and why energy above zero drives three bodies apart.

The bodies move in `V`, any space with lengths and angles: a line, a plane, space, or
`EuclideanSpace ℝ (Fin n)`. `q₁ q₂ q₃` are their places at each time and `v₁ v₂ v₃` their
velocities. In the first half, `q₃` is the leaver and the other two are the pair. The main theorems
are `thrown_out`, `only_the_pair_can_end_it`, `thrown_out_for_ever`, `the_size_bends_up`,
`flies_apart`, `only_a_collision_ends_the_motion`, and `flies_apart_or_collides`.
-/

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
    have c1 : ContinuousOn q₁ (Icc 0 T) :=
      fun p hp => (law.q₁' p hp).continuousAt.continuousWithinAt
    have c2 : ContinuousOn q₂ (Icc 0 T) :=
      fun p hp => (law.q₂' p hp).continuousAt.continuousWithinAt
    have c3 : ContinuousOn q₃ (Icc 0 T) :=
      fun p hp => (law.q₃' p hp).continuousAt.continuousWithinAt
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

/-- **Lagrange and Jacobi.** `I'` is `sizeGrowth`, and `I'' = 2 T + 2 E`. -/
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

/-- A curve whose speed stays bounded gets to a point. -/
theorem a_curve_of_bounded_speed_arrives {W : Type*} [NormedAddCommGroup W] [NormedSpace ℝ W]
    [CompleteSpace W] {f f' : ℝ → W} {T C : ℝ}
    (h : ∀ᶠ t in 𝓝[<] T, HasDerivAt f (f' t) t ∧ ‖f' t‖ ≤ C) :
    ∃ L, Tendsto f (𝓝[<] T) (𝓝 L) := by
  obtain ⟨a, ha, hs⟩ := (mem_nhdsLT_iff_exists_Ioo_subset).1 h
  have lip := (convex_Ioo a T).lipschitzOnWith_of_nnNorm_hasDerivWithin_le (C := C.toNNReal)
    (fun t ht => (hs ht).1.hasDerivWithinAt)
    (fun t ht => by
      rw [← NNReal.coe_le_coe, coe_nnNorm]
      exact (hs ht).2.trans (Real.le_coe_toNNReal C))
  have hc : Cauchy (map f (𝓝[<] T)) :=
    (cauchy_nhds.mono nhdsWithin_le_nhds).map_of_le lip.uniformContinuousOn
      (le_principal_iff.2 (Ioo_mem_nhdsLT ha))
  exact CompleteSpace.complete hc

/-- The whole state, and how Newton's law changes it. -/
noncomputable def flow (G m₁ m₂ m₃ : ℝ) (z : (V × V × V) × (V × V × V)) :
    (V × V × V) × (V × V × V) :=
  (z.2, pull G m₂ z.1.1 z.1.2.1 + pull G m₃ z.1.1 z.1.2.2,
    pull G m₁ z.1.2.1 z.1.1 + pull G m₃ z.1.2.1 z.1.2.2,
    pull G m₁ z.1.2.2 z.1.1 + pull G m₂ z.1.2.2 z.1.2.1)

/-- Newton's law for all three at once. -/
theorem newton_iff_flow {G m₁ m₂ m₃ : ℝ} {q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V} {s : Set ℝ} :
    Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ s ↔ ∀ t ∈ s,
      HasDerivAt (fun p => ((q₁ p, q₂ p, q₃ p), (v₁ p, v₂ p, v₃ p)))
        (flow G m₁ m₂ m₃ ((q₁ t, q₂ t, q₃ t), (v₁ t, v₂ t, v₃ t))) t := by
  constructor
  · intro h t ht
    exact ((h.q₁' t ht).prodMk ((h.q₂' t ht).prodMk (h.q₃' t ht))).prodMk
      ((h.v₁' t ht).prodMk ((h.v₂' t ht).prodMk (h.v₃' t ht)))
  · intro h
    exact ⟨fun t ht => (h t ht).fst.fst, fun t ht => (h t ht).fst.snd.fst,
      fun t ht => (h t ht).fst.snd.snd, fun t ht => (h t ht).snd.fst,
      fun t ht => (h t ht).snd.snd.fst, fun t ht => (h t ht).snd.snd.snd⟩

/-- The motion up to `T` is a part of one that goes on for longer, with no collision. -/
def GoesOn (G m₁ m₂ m₃ : ℝ) (q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V) (T : ℝ) : Prop :=
  ∃ T' > T, ∃ p₁ p₂ p₃ u₁ u₂ u₃ : ℝ → V, Newton G m₁ m₂ m₃ p₁ p₂ p₃ u₁ u₂ u₃ (Ico 0 T') ∧
    (∀ t ∈ Ico 0 T', p₁ t ≠ p₂ t ∧ p₁ t ≠ p₃ t ∧ p₂ t ≠ p₃ t) ∧
    ∀ t ∈ Ico 0 T, p₁ t = q₁ t ∧ p₂ t = q₂ t ∧ p₃ t = q₃ t ∧ u₁ t = v₁ t ∧ u₂ t = v₂ t ∧ u₃ t = v₃ t

/-- The pull changes smoothly with the places, away from a collision. -/
theorem pull_is_smooth (G m : ℝ) {W : Type*} [NormedAddCommGroup W] [NormedSpace ℝ W]
    {f g : W → V} {z : W} (hf : ContDiffAt ℝ 1 f z) (hg : ContDiffAt ℝ 1 g z) (h : f z ≠ g z) :
    ContDiffAt ℝ 1 (fun w => pull G m (f w) (g w)) z := by
  have hd : g z - f z ≠ 0 := sub_ne_zero.2 h.symm
  unfold pull
  exact (contDiffAt_const.div (((hg.sub hf).norm ℝ hd).pow 3)
    (pow_ne_zero 3 (norm_ne_zero_iff.2 hd))).smul (hg.sub hf)

/-- Newton's law changes smoothly with the state, away from collisions. -/
theorem flow_is_smooth (G m₁ m₂ m₃ : ℝ) (z : (V × V × V) × (V × V × V)) (n12 : z.1.1 ≠ z.1.2.1)
    (n13 : z.1.1 ≠ z.1.2.2) (n23 : z.1.2.1 ≠ z.1.2.2) : ContDiffAt ℝ 1 (flow G m₁ m₂ m₃) z := by
  have c1 : ContDiffAt ℝ 1 (fun w : (V × V × V) × (V × V × V) => w.1.1) z := by fun_prop
  have c2 : ContDiffAt ℝ 1 (fun w : (V × V × V) × (V × V × V) => w.1.2.1) z := by fun_prop
  have c3 : ContDiffAt ℝ 1 (fun w : (V × V × V) × (V × V × V) => w.1.2.2) z := by fun_prop
  unfold flow
  exact contDiffAt_snd.prodMk
    (((pull_is_smooth G m₂ c1 c2 n12).add (pull_is_smooth G m₃ c1 c3 n13)).prodMk
    (((pull_is_smooth G m₁ c2 c1 n12.symm).add (pull_is_smooth G m₃ c2 c3 n23)).prodMk
    ((pull_is_smooth G m₁ c3 c1 n13.symm).add (pull_is_smooth G m₂ c3 c2 n23.symm))))

/-- If no two bodies come closer than some `δ > 0` near `T`, the motion goes on past `T`. -/
theorem bodies_apart_go_on [CompleteSpace V] {G m₁ m₂ m₃ T δ : ℝ} {q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V}
    (hG : 0 < G) (h₁ : 0 < m₁) (h₂ : 0 < m₂) (h₃ : 0 < m₃) (hT : 0 < T)
    (law : Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ (Ico 0 T))
    (apart : ∀ t ∈ Ico 0 T, q₁ t ≠ q₂ t ∧ q₁ t ≠ q₃ t ∧ q₂ t ≠ q₃ t) (hδ : 0 < δ)
    (wide : ∀ᶠ t in 𝓝[<] T, δ ≤ ‖q₂ t - q₁ t‖ ∧ δ ≤ ‖q₃ t - q₁ t‖ ∧ δ ≤ ‖q₃ t - q₂ t‖) :
    GoesOn G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ T := by
  have near : ∀ᶠ t in 𝓝[<] T, t ∈ Ico 0 T := Ico_mem_nhdsLT hT
  have weak : ∀ (m : ℝ) (x y : V), 0 < m → δ ≤ ‖y - x‖ → ‖pull G m x y‖ ≤ G * m / δ ^ 2 := by
    intro m x y hm h
    have h0 : 0 < ‖y - x‖ := hδ.trans_le h
    unfold pull
    rw [norm_smul, Real.norm_of_nonneg (by positivity)]
    have : G * m / ‖y - x‖ ^ 3 * ‖y - x‖ = G * m / ‖y - x‖ ^ 2 := by field_simp
    rw [this]
    gcongr
  -- The speeds, and then the places, get to a limit.
  have arrive : ∀ {q v a : ℝ → V} {C : ℝ}, (∀ t ∈ Ico 0 T, HasDerivAt q (v t) t) →
      (∀ t ∈ Ico 0 T, HasDerivAt v (a t) t) → (∀ᶠ t in 𝓝[<] T, ‖a t‖ ≤ C) →
      ∃ x u, Tendsto q (𝓝[<] T) (𝓝 x) ∧ Tendsto v (𝓝[<] T) (𝓝 u) := by
    intro q v a C hq hv ha
    obtain ⟨u, hu⟩ := a_curve_of_bounded_speed_arrives (f := v) (f' := a) (T := T) (C := C)
      (by filter_upwards [near, ha] with t ht hat using ⟨hv t ht, hat⟩)
    obtain ⟨x, hx⟩ := a_curve_of_bounded_speed_arrives (f := q) (f' := v) (T := T) (C := ‖u‖ + 1)
      (by filter_upwards [near, hu.norm.eventually_le_const (lt_add_one ‖u‖)] with t ht hat
            using ⟨hq t ht, hat⟩)
    exact ⟨x, u, hx, hu⟩
  obtain ⟨x₁, u₁, hx₁, hu₁⟩ := arrive law.q₁' law.v₁' (C := G * m₂ / δ ^ 2 + G * m₃ / δ ^ 2) (by
    filter_upwards [wide] with t ht
    exact (norm_add_le _ _).trans (add_le_add (weak _ _ _ h₂ ht.1) (weak _ _ _ h₃ ht.2.1)))
  obtain ⟨x₂, u₂, hx₂, hu₂⟩ := arrive law.q₂' law.v₂' (C := G * m₁ / δ ^ 2 + G * m₃ / δ ^ 2) (by
    filter_upwards [wide] with t ht
    exact (norm_add_le _ _).trans (add_le_add
      (weak _ _ _ h₁ (by rw [norm_sub_rev]; exact ht.1)) (weak _ _ _ h₃ ht.2.2)))
  obtain ⟨x₃, u₃, hx₃, hu₃⟩ := arrive law.q₃' law.v₃' (C := G * m₁ / δ ^ 2 + G * m₂ / δ ^ 2) (by
    filter_upwards [wide] with t ht
    exact (norm_add_le _ _).trans (add_le_add
      (weak _ _ _ h₁ (by rw [norm_sub_rev]; exact ht.2.1))
      (weak _ _ _ h₂ (by rw [norm_sub_rev]; exact ht.2.2))))
  have still : ∀ {f g : ℝ → V} {x y : V}, Tendsto f (𝓝[<] T) (𝓝 x) → Tendsto g (𝓝[<] T) (𝓝 y) →
      (∀ᶠ t in 𝓝[<] T, δ ≤ ‖g t - f t‖) → x ≠ y := by
    intro f g x y hf hg h e
    have := ge_of_tendsto (hg.sub hf).norm h
    rw [e, sub_self, norm_zero] at this
    linarith
  have n12 : x₁ ≠ x₂ := still hx₁ hx₂ (wide.mono fun t h => h.1)
  have n13 : x₁ ≠ x₃ := still hx₁ hx₃ (wide.mono fun t h => h.2.1)
  have n23 : x₂ ≠ x₃ := still hx₂ hx₃ (wide.mono fun t h => h.2.2)
  -- From the limit, a new motion starts.
  set z : (V × V × V) × (V × V × V) := ((x₁, x₂, x₃), (u₁, u₂, u₃)) with hz
  have smooth := flow_is_smooth G m₁ m₂ m₃ z n12 n13 n23
  obtain ⟨α, hα0, ε, hε, hα⟩ :=
    smooth.exists_forall_mem_closedBall_exists_eq_forall_mem_Ioo_hasDerivAt₀ T
  set y : ℝ → (V × V × V) × (V × V × V) := fun p => ((q₁ p, q₂ p, q₃ p), (v₁ p, v₂ p, v₃ p)) with hy
  have hyT : Tendsto y (𝓝[<] T) (𝓝 z) :=
    (hx₁.prodMk_nhds (hx₂.prodMk_nhds hx₃)).prodMk_nhds (hu₁.prodMk_nhds (hu₂.prodMk_nhds hu₃))
  have hy' := newton_iff_flow.1 law
  set Y : ℝ → (V × V × V) × (V × V × V) := fun t => if t < T then y t else α t with hYdef
  have Yl : ∀ t, t < T → Y t = y t := fun t h => ite_eq_left h
  have Yr : ∀ t, T ≤ t → Y t = α t := fun t h => ite_eq_right (not_lt.2 h)
  have YT : Y T = z := (Yr T le_rfl).trans hα0
  have Yevl : ∀ t, t < T → Y =ᶠ[𝓝 t] y := fun t h => by
    filter_upwards [Iio_mem_nhds h] with p hp using Yl p hp
  have Yflow : ∀ t ∈ Ico 0 (T + ε), HasDerivAt Y (flow G m₁ m₂ m₃ (Y t)) t := by
    intro t ht
    rcases lt_trichotomy t T with h | h | h
    · rw [Yl t h]
      exact (hy' t ⟨ht.1, h⟩).congr_of_eventuallyEq (Yevl t h)
    · subst h
      have right : HasDerivWithinAt Y (flow G m₁ m₂ m₃ (Y t)) (Ici t) t := by
        rw [YT, ← hα0]
        exact (hα t ⟨by linarith, by linarith⟩).hasDerivWithinAt.congr
          (fun p hp => Yr p hp) (Yr t le_rfl)
      have left : HasDerivWithinAt Y (flow G m₁ m₂ m₃ (Y t)) (Iic t) t := by
        refine hasDerivWithinAt_Iic_of_tendsto_deriv (s := Ico 0 t) ?_ ?_ (Ico_mem_nhdsLT hT) ?_
        · intro p hp
          exact ((hy' p hp).congr_of_eventuallyEq
            (Yevl p hp.2)).differentiableAt.differentiableWithinAt
        · rw [ContinuousWithinAt, YT]
          have : Tendsto Y (𝓝[<] t) (𝓝 z) := hyT.congr' (by
            filter_upwards [self_mem_nhdsWithin] with p hp using (Yl p hp).symm)
          exact this.mono_left (nhdsWithin_mono _ fun p hp => hp.2)
        · rw [YT]
          refine ((smooth.continuousAt.tendsto).comp hyT).congr' ?_
          filter_upwards [near] with p hp
          exact ((hy' p hp).congr_of_eventuallyEq (Yevl p hp.2)).deriv.symm
      have := left.union right
      rwa [Iic_union_Ici, hasDerivWithinAt_univ] at this
    · rw [Yr t h.le]
      refine (hα t ⟨by linarith, ht.2⟩).congr_of_eventuallyEq ?_
      filter_upwards [Ioi_mem_nhds h] with p hp using Yr p (le_of_lt hp)
  -- For a while after `T` the bodies are still apart.
  have cα : ContinuousAt α T := (hα T ⟨by linarith, by linarith⟩).continuousAt
  have free : ∀ᶠ t in 𝓝 T, (α t).1.1 ≠ (α t).1.2.1 ∧ (α t).1.1 ≠ (α t).1.2.2 ∧
      (α t).1.2.1 ≠ (α t).1.2.2 := by
    have a1 : ContinuousAt (fun t => (α t).1.1) T := by fun_prop
    have a2 : ContinuousAt (fun t => (α t).1.2.1) T := by fun_prop
    have a3 : ContinuousAt (fun t => (α t).1.2.2) T := by fun_prop
    refine ((a1.ne_iff_eventually_ne a2).1 ?_).and (((a1.ne_iff_eventually_ne a3).1 ?_).and
      ((a2.ne_iff_eventually_ne a3).1 ?_)) <;> simpa only [hα0]
  obtain ⟨η, hη, hfree⟩ := Metric.eventually_nhds_iff.1 free
  refine ⟨T + min ε η, by have := lt_min hε hη; linarith, fun t => (Y t).1.1,
    fun t => (Y t).1.2.1, fun t => (Y t).1.2.2, fun t => (Y t).2.1, fun t => (Y t).2.2.1,
    fun t => (Y t).2.2.2, newton_iff_flow.2 fun t ht => Yflow t
      ⟨ht.1, ht.2.trans_le (by linarith [min_le_left ε η])⟩, fun t ht => ?_, fun t ht => ?_⟩
  · rcases lt_or_ge t T with h | h
    · simp only [Yl t h]
      exact apart t ⟨ht.1, h⟩
    · simp only [Yr t h]
      refine hfree ?_
      rw [Real.dist_eq, abs_of_nonneg (by linarith)]
      linarith [ht.2, min_le_right ε η]
  · simp [Yl t ht.2, hy]

/-- A moving arrow `d` gets shorter than any length again and again before `T`. While it is short,
its length times its speed stays bounded. Then its length goes to 0: it has no time to grow back. -/
theorem an_arrow_with_no_time_to_grow_back {d d' : ℝ → V} {T C η : ℝ} (hη : 0 < η)
    (hd : ∀ᶠ t in 𝓝[<] T, HasDerivAt d (d' t) t ∧ (‖d t‖ < η → ‖d t‖ * ‖d' t‖ ≤ C))
    (often : ∀ δ > 0, ∃ᶠ t in 𝓝[<] T, ‖d t‖ < δ) :
    Tendsto (fun t => ‖d t‖) (𝓝[<] T) (𝓝 0) := by
  obtain ⟨a, ha, hs⟩ := mem_nhdsLT_iff_exists_Ioo_subset.1 hd
  have hC : 0 ≤ C := by
    obtain ⟨t, h1, h2⟩ := ((often η hη).and_eventually hd).exists
    exact (by positivity : 0 ≤ ‖d t‖ * ‖d' t‖).trans (h2.2 h1)
  rw [Metric.tendsto_nhds]
  intro ε₀ hε₀
  set ε := min ε₀ η with hεdef
  have hε : 0 < ε := lt_min hε₀ hη
  set τ := ε ^ 2 / (8 * (C + 1)) with hτ
  have hτ0 : 0 < τ := by positivity
  have hb : max a (T - τ) < T := max_lt ha (by linarith)
  obtain ⟨b, hb1, hb2⟩ := ((often (ε / 2) (by positivity)).and_eventually
    (Ioo_mem_nhdsLT hb)).exists
  have hba : a < b := (le_max_left _ _).trans_lt hb2.1
  have hbτ : T - τ < b := (le_max_right _ _).trans_lt hb2.1
  filter_upwards [Ioo_mem_nhdsLT hb2.2] with t ht
  have inside : ∀ p ∈ Icc 0 (t - b), b + p ∈ Ioo a T := fun p hp =>
    ⟨by linarith [hp.1], by linarith [hp.2, ht.2]⟩
  have hder : ∀ p ∈ Icc 0 (t - b),
      HasDerivAt (fun p => ‖d (b + p)‖ ^ 2) (2 * ⟪d (b + p), d' (b + p)⟫) p := fun p hp =>
    ((hs (inside p hp)).1.comp_const_add b p).norm_sq
  have sq : ‖d (b + (t - b))‖ ^ 2 < ε ^ 2 := by
    refine neither_can_fail_first (r := fun p => ‖d (b + p)‖ ^ 2) (T := t - b)
      (B := ε ^ 2 / 2) (fun p hp => (hder p hp).continuousAt.continuousWithinAt) ?_ ?_ ?_
      (t - b) ⟨by linarith [ht.1], le_rfl⟩
    · rw [add_zero]; nlinarith [norm_nonneg (d b)]
    · linarith [pow_pos hε 2]
    · intro u hu h
      have short : ∀ p ∈ Icc 0 u, ‖d (b + p)‖ < η := fun p hp =>
        (lt_of_pow_lt_pow_left₀ 2 hε.le (h p hp)).trans_le (min_le_right _ _)
      have sub : ∀ p ∈ Icc 0 u, p ∈ Icc 0 (t - b) := fun p hp => ⟨hp.1, hp.2.trans hu.2⟩
      have slow := (convex_Icc 0 u).norm_image_sub_le_of_norm_hasDerivWithin_le (C := 2 * C)
        (fun p hp => (hder p (sub p hp)).hasDerivWithinAt)
        (fun p hp => by
          rw [norm_mul, Real.norm_ofNat]
          have := (norm_inner_le_norm (𝕜 := ℝ) (d (b + p)) (d' (b + p))).trans
            ((hs (inside p (sub p hp))).2 (short p hp))
          linarith) ⟨le_rfl, hu.1⟩ ⟨hu.1, le_rfl⟩
      rw [add_zero, sub_zero, Real.norm_of_nonneg hu.1] at slow
      have up := (le_abs_self _).trans slow
      have u0 := hu.1
      have hu' : u ≤ τ := by linarith [hu.2, ht.2]
      have : 2 * C * u ≤ ε ^ 2 / 4 := by
        calc 2 * C * u ≤ 2 * (C + 1) * τ := by gcongr; linarith
          _ = ε ^ 2 / 4 := by rw [hτ]; field_simp; norm_num
      have : ‖d b‖ ^ 2 ≤ ε ^ 2 / 4 := by nlinarith [norm_nonneg (d b)]
      linarith
  rw [add_sub_cancel] at sq
  rw [Real.dist_eq, sub_zero, abs_norm]
  exact (lt_of_pow_lt_pow_left₀ 2 hε.le sq).trans_le (min_le_left _ _)

/-- Length times speed, from a bound on the energy of motion by `e + k / d`. -/
theorem short_times_fast_is_bounded {a e k d v η : ℝ} (ha : 0 < a) (he : 0 ≤ e) (hk : 0 ≤ k)
    (hd : 0 < d) (hη : d < η) (h : a * v ^ 2 ≤ e + k / d) :
    d * v ≤ 1 + (e * η ^ 2 + k * η) / a := by
  have h1 : a * (d * v) ^ 2 ≤ e * η ^ 2 + k * η := by
    calc a * (d * v) ^ 2 = d ^ 2 * (a * v ^ 2) := by ring
      _ ≤ d ^ 2 * (e + k / d) := by gcongr
      _ = e * d ^ 2 + k * d := by field_simp
      _ ≤ _ := by gcongr
  have h2 : (d * v) ^ 2 ≤ (e * η ^ 2 + k * η) / a := by
    rw [le_div_iff₀ ha]; linarith
  nlinarith [sq_nonneg (d * v - 1)]

/-- The size either goes to 0 as `T` comes, or it stays above some `c > 0`. The reason is that
`I - E t²` bends up, so that it cannot go up and down again and again. -/
theorem the_size_settles {I J M : ℝ → ℝ} {E T : ℝ} (hT : 0 < T)
    (hI : ∀ t ∈ Ico 0 T, HasDerivAt I (J t) t)
    (hJ : ∀ t ∈ Ico 0 T, HasDerivAt J (2 * M t + 2 * E) t)
    (hM : ∀ t ∈ Ico 0 T, 0 ≤ M t) (hpos : ∀ t ∈ Ico 0 T, 0 ≤ I t) :
    Tendsto I (𝓝[<] T) (𝓝 0) ∨ ∃ c > 0, ∀ᶠ t in 𝓝[<] T, c ≤ I t := by
  by_cases hc : ∃ c > 0, ∀ᶠ t in 𝓝[<] T, c ≤ I t
  · exact Or.inr hc
  left
  push Not at hc
  have near : ∀ {a}, a < T → Ioo a T ∈ 𝓝[<] T := fun h => Ioo_mem_nhdsLT h
  have hK : ∀ t ∈ Ico 0 T, HasDerivAt (fun t => I t - E * t ^ 2) (J t - 2 * E * t) t :=
    fun t ht => ((hI t ht).sub ((hasDerivAt_pow 2 t).const_mul E)).congr_deriv (by norm_num; ring)
  have hL : MonotoneOn (fun t => J t - 2 * E * t) (Ico 0 T) := by
    refine monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ico 0 T) (f' := fun t => 2 * M t)
      (fun t ht => ((hJ t ht).continuousAt.sub (by fun_prop)).continuousWithinAt)
      (fun t ht => (((hJ t (interior_subset ht)).sub
        ((hasDerivAt_id t).const_mul (2 * E))).congr_deriv (by ring)).hasDerivWithinAt)
      (fun t ht => by have := hM t (interior_subset ht); positivity)
  rw [Metric.tendsto_nhds]
  intro ε hε
  -- Close to `T`, the part `E t²` hardly changes.
  have flat : ∀ᶠ t in 𝓝[<] T, |E| * (T ^ 2 - t ^ 2) < ε / 2 := by
    have : Tendsto (fun t : ℝ => |E| * (T ^ 2 - t ^ 2)) (𝓝[<] T) (𝓝 (|E| * (T ^ 2 - T ^ 2))) :=
      (Continuous.tendsto (by fun_prop) T).mono_left nhdsWithin_le_nhds
    rw [sub_self, mul_zero] at this
    exact this.eventually_lt_const (by positivity)
  have low := hc (ε / 2) (by positivity)
  have hEle := le_abs_self E
  have hEge := neg_abs_le E
  by_cases up : ∃ a ∈ Ico 0 T, 0 ≤ J a - 2 * E * a
  · obtain ⟨a, ha, hup⟩ := up
    have mono : MonotoneOn (fun t => I t - E * t ^ 2) (Ico a T) :=
      monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ico a T)
        (fun t ht => (hK t ⟨ha.1.trans ht.1, ht.2⟩).continuousAt.continuousWithinAt)
        (fun t ht => (hK t ⟨ha.1.trans (interior_subset ht).1,
          (interior_subset ht).2⟩).hasDerivWithinAt)
        (fun t ht => hup.trans (hL ha ⟨ha.1.trans (interior_subset ht).1, (interior_subset ht).2⟩
          (interior_subset ht).1))
    filter_upwards [near ha.2, flat] with t ht hft
    obtain ⟨s, hs1, hs2⟩ := (low.and_eventually (near ht.2)).exists
    have := mono ⟨ht.1.le, ht.2⟩ ⟨(ht.1.trans hs2.1).le, hs2.2⟩ hs2.1.le
    simp only at this
    have h0 := hpos t ⟨ha.1.trans ht.1.le, ht.2⟩
    have t0 : 0 ≤ t := ha.1.trans ht.1.le
    rw [Real.dist_eq, sub_zero, abs_of_nonneg h0]
    have a1 : 0 ≤ s ^ 2 - t ^ 2 := by nlinarith [hs2.1]
    have a2 : s ^ 2 ≤ T ^ 2 := by nlinarith [hs2.1, hs2.2]
    have a3 : E * (t ^ 2 - s ^ 2) ≤ |E| * (T ^ 2 - t ^ 2) := by nlinarith [abs_nonneg E]
    linarith
  · push Not at up
    have anti : AntitoneOn (fun t => I t - E * t ^ 2) (Ico 0 T) :=
      antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ico 0 T)
        (fun t ht => (hK t ht).continuousAt.continuousWithinAt)
        (fun t ht => (hK t (interior_subset ht)).hasDerivWithinAt)
        (fun t ht => (up t (interior_subset ht)).le)
    have after : ∀ᶠ t in 𝓝[<] T, t ∈ Ioo 0 T := near hT
    obtain ⟨s, hs1, hs2, hs3⟩ := (low.and_eventually (after.and flat)).exists
    filter_upwards [near hs2.2] with t ht
    have := anti ⟨hs2.1.le, hs2.2⟩ ⟨hs2.1.le.trans ht.1.le, ht.2⟩ ht.1.le
    simp only at this
    have h0 := hpos t ⟨hs2.1.le.trans ht.1.le, ht.2⟩
    have s0 : 0 ≤ s := hs2.1.le
    rw [Real.dist_eq, sub_zero, abs_of_nonneg h0]
    have a1 : 0 ≤ t ^ 2 - s ^ 2 := by nlinarith [ht.1]
    have a2 : t ^ 2 ≤ T ^ 2 := by nlinarith [ht.1, ht.2]
    have a3 : E * (t ^ 2 - s ^ 2) ≤ |E| * (T ^ 2 - s ^ 2) := by nlinarith [abs_nonneg E]
    linarith

/-- **Painlevé, for three bodies.** A motion with no collision before `T` that cannot go on past `T`
ends in a collision: the distance of some two bodies goes to 0. -/
theorem only_a_collision_ends_the_motion [CompleteSpace V] {G m₁ m₂ m₃ T : ℝ}
    {q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V}
    (hG : 0 < G) (h₁ : 0 < m₁) (h₂ : 0 < m₂) (h₃ : 0 < m₃) (hT : 0 < T)
    (law : Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ (Ico 0 T))
    (apart : ∀ t ∈ Ico 0 T, q₁ t ≠ q₂ t ∧ q₁ t ≠ q₃ t ∧ q₂ t ≠ q₃ t)
    (ends : ¬ GoesOn G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ T) :
    Tendsto (fun t => ‖q₂ t - q₁ t‖) (𝓝[<] T) (𝓝 0) ∨
    Tendsto (fun t => ‖q₃ t - q₁ t‖) (𝓝[<] T) (𝓝 0) ∨
    Tendsto (fun t => ‖q₃ t - q₂ t‖) (𝓝[<] T) (𝓝 0) := by
  have near : ∀ᶠ t in 𝓝[<] T, t ∈ Ico 0 T := Ico_mem_nhdsLT hT
  set E := energy G m₁ m₂ m₃ (q₁ 0) (q₂ 0) (q₃ 0) (v₁ 0) (v₂ 0) (v₃ 0) with hE
  have same : ∀ t ∈ Ico 0 T, energy G m₁ m₂ m₃ (q₁ t) (q₂ t) (q₃ t) (v₁ t) (v₂ t) (v₃ t) = E := by
    intro t ht
    have e := fun p (hp : p ∈ Icc 0 t) =>
      have hp' : p ∈ Ico 0 T := ⟨hp.1, hp.2.trans_lt ht.2⟩
      the_energy_stays_the_same h₁ h₂ h₃ law hp' (apart p hp').1 (apart p hp').2.1 (apart p hp').2.2
    exact constant_of_has_deriv_right_zero (fun p hp => (e p hp).continuousAt.continuousWithinAt)
      (fun p hp => (e p ⟨hp.1, hp.2.le⟩).hasDerivWithinAt) t ⟨ht.1, le_rfl⟩
  have bends := fun t (ht : t ∈ Ico 0 T) =>
    the_size_bends_up h₁ h₂ h₃ law ht (apart t ht).1 (apart t ht).2.1 (apart t ht).2.2
  have hM : 0 < m₁ + m₂ + m₃ := by positivity
  rcases the_size_settles hT (fun t ht => (bends t ht).1)
    (fun t ht => by have := (bends t ht).2; rwa [same t ht] at this)
    (fun t _ => by unfold motion size; positivity) (fun t _ => by unfold size; positivity)
    with zero | ⟨c, hc, big⟩
  · -- The size goes to 0, so all three meet.
    left
    have sq : Tendsto (fun t => ‖q₂ t - q₁ t‖ ^ 2) (𝓝[<] T) (𝓝 0) := by
      have up := zero.const_mul ((m₁ + m₂ + m₃) / (m₁ * m₂))
      rw [mul_zero] at up
      refine squeeze_zero (fun t => by positivity) (fun t => ?_) up
      rw [size_by_pairs h₁ h₂ h₃]
      have : 0 ≤ m₁ * m₃ * ‖q₃ t - q₁ t‖ ^ 2 + m₂ * m₃ * ‖q₃ t - q₂ t‖ ^ 2 := by positivity
      field_simp
      linarith
    have := sq.sqrt
    simpa only [Real.sqrt_sq (norm_nonneg _), Real.sqrt_zero] using this
  -- The size stays above `c`, so near `T` some two are always at least `3 η` apart.
  set S := (m₁ * m₂ + m₁ * m₃ + m₂ * m₃) / (m₁ + m₂ + m₃) with hS
  have hS0 : 0 < S := by positivity
  set η := √(c / S) / 3 with hη
  have hη0 : 0 < η := by positivity
  have wide : ∀ᶠ t in 𝓝[<] T, 3 * η ≤ ‖q₂ t - q₁ t‖ ∨ 3 * η ≤ ‖q₃ t - q₁ t‖ ∨
      3 * η ≤ ‖q₃ t - q₂ t‖ := by
    filter_upwards [big] with t ht
    by_contra h
    push Not at h
    obtain ⟨a, b, d⟩ := h
    have e : S * (3 * η) ^ 2 = c := by
      rw [hη, mul_div_cancel₀ _ (by norm_num), Real.sq_sqrt (by positivity)]
      field_simp
    rw [size_by_pairs h₁ h₂ h₃] at ht
    have : (m₁ * m₂ * ‖q₂ t - q₁ t‖ ^ 2 + m₁ * m₃ * ‖q₃ t - q₁ t‖ ^ 2
        + m₂ * m₃ * ‖q₃ t - q₂ t‖ ^ 2) / (m₁ + m₂ + m₃)
        < (m₁ * m₂ * (3 * η) ^ 2 + m₁ * m₃ * (3 * η) ^ 2 + m₂ * m₃ * (3 * η) ^ 2)
          / (m₁ + m₂ + m₃) := by gcongr
    have e2 : (m₁ * m₂ * (3 * η) ^ 2 + m₁ * m₃ * (3 * η) ^ 2 + m₂ * m₃ * (3 * η) ^ 2)
          / (m₁ + m₂ + m₃) = S * (3 * η) ^ 2 := by rw [hS]; ring
    linarith
  -- So if one pair is closer than `η`, both other distances are at least `η`.
  have tri1 : ∀ t, ‖q₃ t - q₁ t‖ ≤ ‖q₃ t - q₂ t‖ + ‖q₂ t - q₁ t‖ := fun t => by
    simpa using norm_add_le (q₃ t - q₂ t) (q₂ t - q₁ t)
  have tri2 : ∀ t, ‖q₃ t - q₂ t‖ ≤ ‖q₃ t - q₁ t‖ + ‖q₂ t - q₁ t‖ := fun t => by
    simpa using norm_sub_le (q₃ t - q₁ t) (q₂ t - q₁ t)
  have tri3 : ∀ t, ‖q₂ t - q₁ t‖ ≤ ‖q₃ t - q₁ t‖ + ‖q₃ t - q₂ t‖ := fun t => by
    simpa using norm_sub_le (q₃ t - q₁ t) (q₃ t - q₂ t)
  -- The energy of motion is at most `|E|` and the three pulls.
  set Q := G * (m₁ * m₂) / η + G * (m₁ * m₃) / η + G * (m₂ * m₃) / η with hQ
  have hQ0 : 0 ≤ |E| + Q := by positivity
  have p12 : ∀ d, η ≤ d → G * (m₁ * m₂) / d ≤ G * (m₁ * m₂) / η := fun d h => by gcongr
  have p13 : ∀ d, η ≤ d → G * (m₁ * m₃) / d ≤ G * (m₁ * m₃) / η := fun d h => by gcongr
  have p23 : ∀ d, η ≤ d → G * (m₂ * m₃) / d ≤ G * (m₂ * m₃) / η := fun d h => by gcongr
  have z12 : 0 ≤ G * (m₁ * m₂) / η := by positivity
  have z13 : 0 ≤ G * (m₁ * m₃) / η := by positivity
  have z23 : 0 ≤ G * (m₂ * m₃) / η := by positivity
  have k12 : ∀ t, 0 ≤ m₁ * m₂ * ‖v₂ t - v₁ t‖ ^ 2 / (2 * (m₁ + m₂ + m₃)) := fun t => by positivity
  have k13 : ∀ t, 0 ≤ m₁ * m₃ * ‖v₃ t - v₁ t‖ ^ 2 / (2 * (m₁ + m₂ + m₃)) := fun t => by positivity
  have k23 : ∀ t, 0 ≤ m₂ * m₃ * ‖v₃ t - v₂ t‖ ^ 2 / (2 * (m₁ + m₂ + m₃)) := fun t => by positivity
  have hEabs := le_abs_self E
  -- If no pair came close again and again, the motion would go on.
  by_contra none
  push Not at none
  obtain ⟨n12, n13, n23⟩ := none
  have rare : ∀ {d : ℝ → ℝ}, ¬ (∀ δ > 0, ∃ᶠ t in 𝓝[<] T, d t < δ) →
      ∃ δ > 0, ∀ᶠ t in 𝓝[<] T, δ ≤ d t := by
    intro d h
    push Not at h
    exact h
  obtain ⟨δ₁, hδ₁, w₁⟩ := rare fun h => n12 (an_arrow_with_no_time_to_grow_back hη0
    (d' := fun t => v₂ t - v₁ t)
    (C := 1 + ((|E| + Q) * η ^ 2 + G * (m₁ * m₂) * η) / (m₁ * m₂ / (2 * (m₁ + m₂ + m₃)))) (by
      filter_upwards [near, wide] with t ht hw
      refine ⟨(law.q₂' t ht).sub (law.q₁' t ht), fun hs => ?_⟩
      have d0 : 0 < ‖q₂ t - q₁ t‖ := norm_pos_iff.2 (sub_ne_zero.2 (apart t ht).1.symm)
      refine short_times_fast_is_bounded (by positivity) hQ0 (by positivity) d0 hs ?_
      have far : η ≤ ‖q₃ t - q₁ t‖ ∧ η ≤ ‖q₃ t - q₂ t‖ := by
        rcases hw with h | h | h <;> constructor <;> linarith [tri1 t, tri2 t]
      have e := same t ht
      unfold energy at e
      rw [div_mul_eq_mul_div]
      linarith [p13 _ far.1, p23 _ far.2, k13 t, k23 t]) h)
  obtain ⟨δ₂, hδ₂, w₂⟩ := rare fun h => n13 (an_arrow_with_no_time_to_grow_back hη0
    (d' := fun t => v₃ t - v₁ t)
    (C := 1 + ((|E| + Q) * η ^ 2 + G * (m₁ * m₃) * η) / (m₁ * m₃ / (2 * (m₁ + m₂ + m₃)))) (by
      filter_upwards [near, wide] with t ht hw
      refine ⟨(law.q₃' t ht).sub (law.q₁' t ht), fun hs => ?_⟩
      have d0 : 0 < ‖q₃ t - q₁ t‖ := norm_pos_iff.2 (sub_ne_zero.2 (apart t ht).2.1.symm)
      refine short_times_fast_is_bounded (by positivity) hQ0 (by positivity) d0 hs ?_
      have far : η ≤ ‖q₂ t - q₁ t‖ ∧ η ≤ ‖q₃ t - q₂ t‖ := by
        rcases hw with h | h | h <;> constructor <;> linarith [tri3 t, tri2 t]
      have e := same t ht
      unfold energy at e
      rw [div_mul_eq_mul_div]
      linarith [p12 _ far.1, p23 _ far.2, k12 t, k23 t]) h)
  obtain ⟨δ₃, hδ₃, w₃⟩ := rare fun h => n23 (an_arrow_with_no_time_to_grow_back hη0
    (d' := fun t => v₃ t - v₂ t)
    (C := 1 + ((|E| + Q) * η ^ 2 + G * (m₂ * m₃) * η) / (m₂ * m₃ / (2 * (m₁ + m₂ + m₃)))) (by
      filter_upwards [near, wide] with t ht hw
      refine ⟨(law.q₃' t ht).sub (law.q₂' t ht), fun hs => ?_⟩
      have d0 : 0 < ‖q₃ t - q₂ t‖ := norm_pos_iff.2 (sub_ne_zero.2 (apart t ht).2.2.symm)
      refine short_times_fast_is_bounded (by positivity) hQ0 (by positivity) d0 hs ?_
      have far : η ≤ ‖q₂ t - q₁ t‖ ∧ η ≤ ‖q₃ t - q₁ t‖ := by
        rcases hw with h | h | h <;> constructor <;> linarith [tri3 t, tri1 t]
      have e := same t ht
      unfold energy at e
      rw [div_mul_eq_mul_div]
      linarith [p12 _ far.1, p13 _ far.2, k12 t, k13 t]) h)
  refine ends (bodies_apart_go_on hG h₁ h₂ h₃ hT law apart
    (δ := min δ₁ (min δ₂ δ₃)) (lt_min hδ₁ (lt_min hδ₂ hδ₃)) ?_)
  filter_upwards [w₁, w₂, w₃] with t a b d
  exact ⟨(min_le_left _ _).trans a, ((min_le_right _ _).trans (min_le_left _ _)).trans b,
    ((min_le_right _ _).trans (min_le_right _ _)).trans d⟩

/-- **Thrown out, until the pair collides.** If the start passes the checks of `least_speed`, and
the motion cannot go on past `T`, then it is the pair that collides at `T`. -/
theorem only_the_pair_can_end_it [CompleteSpace V] {G m₁ m₂ m₃ A w K T : ℝ}
    {q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V}
    (hG : 0 < G) (h₁ : 0 < m₁) (h₂ : 0 < m₂) (h₃ : 0 < m₃) (hT : 0 < T)
    (law : Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ (Ico 0 T))
    (apart : ∀ t ∈ Ico 0 T, q₁ t ≠ q₂ t)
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
    (hK0 : 0 < K) (hKA : G * (m₁ * m₂) / K < A)
    (ends : ¬ GoesOn G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ T) :
    Tendsto (fun t => ‖q₂ t - q₁ t‖) (𝓝[<] T) (𝓝 0) := by
  set D := ‖fromCentre m₁ m₂ (q₁ 0) (q₂ 0) (q₃ 0)‖ - A with hD
  have hD0 : 0 < D := by linarith
  have far : ∀ t ∈ Ico 0 T, D < ‖q₃ t - q₁ t‖ ∧ D < ‖q₃ t - q₂ t‖ := by
    intro t ht
    have sub : Icc 0 t ⊆ Ico 0 T := fun p hp => ⟨hp.1, hp.2.trans_lt ht.2⟩
    exact (thrown_out hG h₁ h₂ h₃
      ⟨fun t h => law.q₁' t (sub h), fun t h => law.q₂' t (sub h), fun t h => law.q₃' t (sub h),
        fun t h => law.v₁' t (sub h), fun t h => law.v₂' t (sub h), fun t h => law.v₃' t (sub h)⟩
      (fun p hp => apart p (sub hp)) hr hR hout hw hw2 hK hK0 hKA t ⟨ht.1, le_rfl⟩).2.2.2.2
  have near : ∀ᶠ t in 𝓝[<] T, t ∈ Ico 0 T := Ico_mem_nhdsLT hT
  have not0 : ∀ {x y : V}, D < ‖y - x‖ → x ≠ y := by
    intro x y h e
    rw [e, sub_self, norm_zero] at h
    linarith
  rcases only_a_collision_ends_the_motion hG h₁ h₂ h₃ hT law
    (fun t ht => ⟨apart t ht, not0 (far t ht).1, not0 (far t ht).2⟩) ends with h | h | h
  · exact h
  · exact absurd (ge_of_tendsto h (near.mono fun t ht => (far t ht).1.le)) (not_le.2 hD0)
  · exact absurd (ge_of_tendsto h (near.mono fun t ht => (far t ht).2.le)) (not_le.2 hD0)

/-- `y` solves `y' = F y` and stays in `U`, at each time in `s`. -/
def Solves {W : Type*} [NormedAddCommGroup W] [NormedSpace ℝ W] (F : W → W) (U : Set W)
    (y : ℝ → W) (s : Set ℝ) : Prop := ∀ t ∈ s, y t ∈ U ∧ HasDerivAt y (F (y t)) t

/-- A start has only one motion. -/
theorem one_start_has_one_motion {W : Type*} [NormedAddCommGroup W] [NormedSpace ℝ W]
    {F : W → W} {U : Set W} (smooth : ∀ z ∈ U, ContDiffAt ℝ 1 F z) {x y : ℝ → W} {T : ℝ}
    (hx : Solves F U x (Ico 0 T)) (hy : Solves F U y (Ico 0 T)) (h0 : x 0 = y 0) :
    ∀ t ∈ Ico 0 T, x t = y t := by
  intro t ht
  have sub : Icc 0 t ⊆ Ico 0 T := fun p hp => ⟨hp.1, hp.2.trans_lt ht.2⟩
  have cx : ContinuousOn x (Icc 0 t) := fun p hp =>
    (hx p (sub hp)).2.continuousAt.continuousWithinAt
  have cy : ContinuousOn y (Icc 0 t) := fun p hp =>
    (hy p (sub hp)).2.continuousAt.continuousWithinAt
  have closed : IsClosed ({p | x p = y p} ∩ Icc 0 t) := by
    have := (cx.prodMk cy).preimage_isClosed_of_isClosed isClosed_Icc isClosed_diagonal
    convert this using 1
    ext p
    simp [and_comm]
  refine closed.Icc_subset_of_forall_mem_nhdsWithin h0 ?_ ⟨ht.1, le_rfl⟩
  rintro p ⟨hp, hpt⟩
  have hp' : p ∈ Ico 0 T := sub ⟨hpt.1, hpt.2.le⟩
  obtain ⟨K, s, hs, lip⟩ := (smooth _ (hx p hp').1).exists_lipschitzOnWith
  have e1 : ∀ᶠ r in 𝓝 p, x r ∈ s := (hx p hp').2.continuousAt hs
  have e2 : ∀ᶠ r in 𝓝 p, y r ∈ s :=
    (hy p hp').2.continuousAt (by rw [← show x p = y p from hp]; exact hs)
  obtain ⟨ε, hε, hball⟩ := Metric.eventually_nhds_iff.1 (e1.and e2)
  set b := min (p + ε) t with hb
  have hpb : p < b := lt_min (by linarith) hpt.2
  have inT : ∀ r ∈ Icc p b, r ∈ Ico 0 T := fun r hr =>
    sub ⟨hpt.1.trans hr.1, hr.2.trans (min_le_right _ _)⟩
  have ins : ∀ r ∈ Ico p b, x r ∈ s ∧ y r ∈ s := fun r hr => hball (by
    rw [Real.dist_eq, abs_of_nonneg (by linarith [hr.1])]
    linarith [hr.2, min_le_left (p + ε) t])
  have eq := ODE_solution_unique_of_mem_Icc_right (v := fun _ => F) (s := fun _ => s) (K := K)
    (f := x) (g := y) (a := p) (b := b) (fun _ _ => lip)
    (fun r hr => (hx r (inT r hr)).2.continuousAt.continuousWithinAt)
    (fun r hr => (hx r (inT r ⟨hr.1, hr.2.le⟩)).2.hasDerivWithinAt) (fun r hr => (ins r hr).1)
    (fun r hr => (hy r (inT r hr)).2.continuousAt.continuousWithinAt)
    (fun r hr => (hy r (inT r ⟨hr.1, hr.2.le⟩)).2.hasDerivWithinAt) (fun r hr => (ins r hr).2) hp
  filter_upwards [Ioo_mem_nhdsGT hpb] with r hr using eq ⟨hr.1.le, hr.2.le⟩

/-- Each start has a motion that goes on for ever, or one that cannot be made any longer. -/
theorem each_start_has_a_longest_motion {W : Type*} [NormedAddCommGroup W] [NormedSpace ℝ W]
    [CompleteSpace W] {F : W → W} {U : Set W} (hU : IsOpen U)
    (smooth : ∀ z ∈ U, ContDiffAt ℝ 1 F z) {z : W} (hz : z ∈ U) :
    ∃ y : ℝ → W, y 0 = z ∧ (Solves F U y (Ici 0) ∨ ∃ T > 0, Solves F U y (Ico 0 T) ∧
      ¬ ∃ T' > T, ∃ x, Solves F U x (Ico 0 T') ∧ ∀ t ∈ Ico 0 T, x t = y t) := by
  classical
  set S : Set ℝ := {T | 0 < T ∧ ∃ y : ℝ → W, y 0 = z ∧ Solves F U y (Ico 0 T)} with hS
  have first : ∃ T, T ∈ S := by
    obtain ⟨α, h0, ε, hε, hα⟩ :=
      (smooth z hz).exists_forall_mem_closedBall_exists_eq_forall_mem_Ioo_hasDerivAt₀ 0
    have c : ContinuousAt α 0 := (hα 0 ⟨by linarith, by linarith⟩).continuousAt
    obtain ⟨η, hη, hin⟩ := Metric.eventually_nhds_iff.1
      (c.eventually (hU.mem_nhds (by rwa [h0])))
    refine ⟨min ε η, lt_min hε hη, α, h0, fun t ht => ⟨hin ?_, hα t ⟨?_, ?_⟩⟩⟩
    · rw [Real.dist_eq, sub_zero, abs_of_nonneg ht.1]
      exact ht.2.trans_le (min_le_right _ _)
    · linarith [ht.1]
    · linarith [ht.2, min_le_left ε η]
  obtain ⟨T₀, hT₀⟩ := first
  -- For each time that some motion reaches, take one that reaches it.
  have pick : ∀ t : ℝ, ∃ T y, (∃ T ∈ S, t < T) → t < T ∧ 0 < T ∧ y 0 = z ∧
      Solves F U y (Ico 0 T) := by
    intro t
    by_cases h : ∃ T ∈ S, t < T
    · obtain ⟨T, ⟨h0, y, hy⟩, ht⟩ := h
      exact ⟨T, y, fun _ => ⟨ht, h0, hy⟩⟩
    · exact ⟨0, fun _ => z, fun h' => absurd h' h⟩
  choose len mot hmot using pick
  set Y : ℝ → W := fun t => mot (max t 0) t with hY
  have agree : ∀ t, 0 ≤ t → (∃ T ∈ S, t < T) → ∀ᶠ p in 𝓝 t, Y p = mot t p := by
    intro t ht0 ht
    obtain ⟨l1, l2, l3, l4⟩ := hmot t ht
    have same : ∀ p, 0 ≤ p → p < len t → Y p = mot t p := by
      intro p hp0 hp
      obtain ⟨k1, k2, k3, k4⟩ := hmot p ⟨len t, ⟨l2, mot t, l3, l4⟩, hp⟩
      simp only [hY, max_eq_left hp0]
      exact one_start_has_one_motion smooth (T := min (len p) (len t))
        (fun r hr => k4 r ⟨hr.1, hr.2.trans_le (min_le_left _ _)⟩)
        (fun r hr => l4 r ⟨hr.1, hr.2.trans_le (min_le_right _ _)⟩) (k3.trans l3.symm) p
        ⟨hp0, lt_min k1 hp⟩
    rcases ht0.eq_or_lt with h | h
    · subst h
      filter_upwards [Iio_mem_nhds l1] with p hp
      rcases le_total 0 p with h | h
      · exact same p h hp
      · simp only [hY, max_eq_right h]
    · filter_upwards [Ioo_mem_nhds h l1] with p hp using same p hp.1.le hp.2
  have sol : ∀ t, 0 ≤ t → (∃ T ∈ S, t < T) → Y t ∈ U ∧ HasDerivAt Y (F (Y t)) t := by
    intro t ht0 ht
    obtain ⟨l1, l2, l3, l4⟩ := hmot t ht
    have ev := agree t ht0 ht
    obtain ⟨a, b⟩ := l4 t ⟨ht0, l1⟩
    rw [ev.self_of_nhds]
    exact ⟨a, b.congr_of_eventuallyEq ev⟩
  have start : Y 0 = z := by
    rw [(agree 0 le_rfl ⟨T₀, hT₀, hT₀.1⟩).self_of_nhds]
    exact (hmot 0 ⟨T₀, hT₀, hT₀.1⟩).2.2.1
  refine ⟨Y, start, ?_⟩
  by_cases hb : BddAbove S
  · right
    have pos : 0 < sSup S := hT₀.1.trans_le (le_csSup hb hT₀)
    refine ⟨sSup S, pos, fun t ht => sol t ht.1 (exists_lt_of_lt_csSup ⟨T₀, hT₀⟩ ht.2), ?_⟩
    rintro ⟨T', hT', x, hx, hxy⟩
    exact absurd (le_csSup hb ⟨pos.trans hT', x, (hxy 0 ⟨le_rfl, pos⟩).trans start, hx⟩)
      (not_le.2 hT')
  · left
    intro t ht
    obtain ⟨T, hT, h⟩ := not_bddAbove_iff.1 hb t
    exact sol t ht ⟨T, hT, h⟩

/-- Three bodies that start apart have a motion by Newton's law. It goes on for ever, or up to a `T`
at which some two collide. -/
theorem every_start_has_a_motion [CompleteSpace V] {G m₁ m₂ m₃ : ℝ} (hG : 0 < G) (h₁ : 0 < m₁)
    (h₂ : 0 < m₂) (h₃ : 0 < m₃) (x₁ x₂ x₃ u₁ u₂ u₃ : V) (h12 : x₁ ≠ x₂) (h13 : x₁ ≠ x₃)
    (h23 : x₂ ≠ x₃) :
    ∃ q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V,
      (q₁ 0 = x₁ ∧ q₂ 0 = x₂ ∧ q₃ 0 = x₃ ∧ v₁ 0 = u₁ ∧ v₂ 0 = u₂ ∧ v₃ 0 = u₃) ∧
      ((Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ (Ici 0) ∧
          ∀ t ∈ Ici (0 : ℝ), q₁ t ≠ q₂ t ∧ q₁ t ≠ q₃ t ∧ q₂ t ≠ q₃ t) ∨
        ∃ T > 0, Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ (Ico 0 T) ∧
          (∀ t ∈ Ico 0 T, q₁ t ≠ q₂ t ∧ q₁ t ≠ q₃ t ∧ q₂ t ≠ q₃ t) ∧
          ¬ GoesOn G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ T ∧
          (Tendsto (fun t => ‖q₂ t - q₁ t‖) (𝓝[<] T) (𝓝 0) ∨
            Tendsto (fun t => ‖q₃ t - q₁ t‖) (𝓝[<] T) (𝓝 0) ∨
            Tendsto (fun t => ‖q₃ t - q₂ t‖) (𝓝[<] T) (𝓝 0))) := by
  set U : Set ((V × V × V) × (V × V × V)) :=
    {z | z.1.1 ≠ z.1.2.1 ∧ z.1.1 ≠ z.1.2.2 ∧ z.1.2.1 ≠ z.1.2.2} with hUdef
  have hU : IsOpen U := by
    refine (isOpen_ne_fun ?_ ?_).inter ((isOpen_ne_fun ?_ ?_).inter (isOpen_ne_fun ?_ ?_)) <;>
      fun_prop
  obtain ⟨y, y0, hy⟩ := each_start_has_a_longest_motion hU
    (fun z hz => flow_is_smooth G m₁ m₂ m₃ z hz.1 hz.2.1 hz.2.2)
    (z := ((x₁, x₂, x₃), (u₁, u₂, u₃))) ⟨h12, h13, h23⟩
  refine ⟨fun t => (y t).1.1, fun t => (y t).1.2.1, fun t => (y t).1.2.2, fun t => (y t).2.1,
    fun t => (y t).2.2.1, fun t => (y t).2.2.2, by simp [y0], ?_⟩
  rcases hy with hy | ⟨T, hT, hy, longest⟩
  · exact Or.inl ⟨newton_iff_flow.2 fun t ht => (hy t ht).2, fun t ht => (hy t ht).1⟩
  · have law := newton_iff_flow.2 fun t ht => (hy t ht).2
    have ends : ¬ GoesOn G m₁ m₂ m₃ (fun t => (y t).1.1) (fun t => (y t).1.2.1)
        (fun t => (y t).1.2.2) (fun t => (y t).2.1) (fun t => (y t).2.2.1)
        (fun t => (y t).2.2.2) T := by
      rintro ⟨T', hT', p₁, p₂, p₃, w₁, w₂, w₃, lawp, ap, e⟩
      refine longest ⟨T', hT', fun t => ((p₁ t, p₂ t, p₃ t), (w₁ t, w₂ t, w₃ t)),
        fun t ht => ⟨ap t ht, newton_iff_flow.1 lawp t ht⟩, fun t ht => ?_⟩
      obtain ⟨e1, e2, e3, e4, e5, e6⟩ := e t ht
      simp only [e1, e2, e3, e4, e5, e6]
    exact Or.inr ⟨T, hT, law, fun t ht => (hy t ht).1, ends,
      only_a_collision_ends_the_motion hG h₁ h₂ h₃ hT law (fun t ht => (hy t ht).1) ends⟩

/-- **Thrown out, from the start alone.** If a start passes the checks of `least_speed`, then the
motion from it goes on for ever, or up to a collision of the pair. All that time the pair stays
closer than `A`, and the distance of the leaver grows at `w` or more. -/
theorem thrown_out_for_ever [CompleteSpace V] {G m₁ m₂ m₃ A w K : ℝ} (hG : 0 < G) (h₁ : 0 < m₁)
    (h₂ : 0 < m₂) (h₃ : 0 < m₃) (x₁ x₂ x₃ u₁ u₂ u₃ : V) (h12 : x₁ ≠ x₂)
    (hr : ‖x₂ - x₁‖ < A) (hR : A < ‖fromCentre m₁ m₂ x₁ x₂ x₃‖)
    (hout : 0 < growth (fromCentre m₁ m₂ x₁ x₂ x₃) (fromCentre m₁ m₂ u₁ u₂ u₃)) (hw : 0 < w)
    (hw2 : w ^ 2 = growth (fromCentre m₁ m₂ x₁ x₂ x₃) (fromCentre m₁ m₂ u₁ u₂ u₃) ^ 2
      - 2 * (G * (m₁ + m₂ + m₃)) / (‖fromCentre m₁ m₂ x₁ x₂ x₃‖ - A))
    (hK : K = m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃) * w ^ 2 / 2
      - G * (m₃ * (m₁ + m₂)) / (‖fromCentre m₁ m₂ x₁ x₂ x₃‖ - A)
      - energy G m₁ m₂ m₃ x₁ x₂ x₃ u₁ u₂ u₃)
    (hK0 : 0 < K) (hKA : G * (m₁ * m₂) / K < A) :
    ∃ q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V, ∃ s : Set ℝ,
      (q₁ 0 = x₁ ∧ q₂ 0 = x₂ ∧ q₃ 0 = x₃ ∧ v₁ 0 = u₁ ∧ v₂ 0 = u₂ ∧ v₃ 0 = u₃) ∧
      Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ s ∧
      (s = Ici 0 ∨ ∃ T > 0, s = Ico 0 T ∧ Tendsto (fun t => ‖q₂ t - q₁ t‖) (𝓝[<] T) (𝓝 0)) ∧
      ∀ t ∈ s, ‖q₂ t - q₁ t‖ < A ∧
        HasDerivAt (fun p => ‖fromCentre m₁ m₂ (q₁ p) (q₂ p) (q₃ p)‖)
          (growth (fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t))
            (fromCentre m₁ m₂ (v₁ t) (v₂ t) (v₃ t))) t ∧
        w ≤ growth (fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t))
          (fromCentre m₁ m₂ (v₁ t) (v₂ t) (v₃ t)) ∧
        ‖fromCentre m₁ m₂ x₁ x₂ x₃‖ + w * t ≤ ‖fromCentre m₁ m₂ (q₁ t) (q₂ t) (q₃ t)‖ := by
  obtain ⟨d1, d2, -⟩ := the_pull_is_small_from_afar hG h₁ h₂ h₃ x₁ x₂ x₃ hr hR
  have not0 : ∀ {x y : V}, ‖fromCentre m₁ m₂ x₁ x₂ x₃‖ - A < ‖y - x‖ → x ≠ y := by
    intro x y h e
    rw [e, sub_self, norm_zero] at h
    linarith
  obtain ⟨q₁, q₂, q₃, v₁, v₂, v₃, start, h⟩ :=
    every_start_has_a_motion hG h₁ h₂ h₃ x₁ x₂ x₃ u₁ u₂ u₃ h12 (not0 d1) (not0 d2)
  obtain ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ := start
  have along : ∀ s : Set ℝ, Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ s → (∀ t ∈ s, q₁ t ≠ q₂ t) →
      (∀ t ∈ s, Icc 0 t ⊆ s ∧ 0 ≤ t) → ∀ t ∈ s, _ := fun s law ap sub t ht =>
    thrown_out hG h₁ h₂ h₃ ⟨fun p h => law.q₁' p ((sub t ht).1 h),
      fun p h => law.q₂' p ((sub t ht).1 h), fun p h => law.q₃' p ((sub t ht).1 h),
      fun p h => law.v₁' p ((sub t ht).1 h), fun p h => law.v₂' p ((sub t ht).1 h),
      fun p h => law.v₃' p ((sub t ht).1 h)⟩
      (fun p hp => ap p ((sub t ht).1 hp)) hr hR hout hw hw2 hK hK0 hKA t ⟨(sub t ht).2, le_rfl⟩
  rcases h with ⟨law, ap⟩ | ⟨T, hT, law, ap, ends, -⟩
  · refine ⟨q₁, q₂, q₃, v₁, v₂, v₃, Ici 0, ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩, law, Or.inl rfl,
      fun t ht => ?_⟩
    obtain ⟨a, b, c, d, -⟩ := along _ law (fun t ht => (ap t ht).1)
      (fun t ht => ⟨fun p hp => hp.1, ht⟩) t ht
    exact ⟨a, b, c, d⟩
  · refine ⟨q₁, q₂, q₃, v₁, v₂, v₃, Ico 0 T, ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩, law,
      Or.inr ⟨T, hT, rfl, only_the_pair_can_end_it hG h₁ h₂ h₃ hT law (fun t ht => (ap t ht).1)
        hr hR hout hw hw2 hK hK0 hKA ends⟩, fun t ht => ?_⟩
    obtain ⟨a, b, c, d, -⟩ := along _ law (fun t ht => (ap t ht).1)
      (fun t ht => ⟨fun p hp => ⟨hp.1, hp.2.trans_lt ht.2⟩, ht.1⟩) t ht
    exact ⟨a, b, c, d⟩

/-- **Flies apart, from the start alone.** With energy above zero, the motion goes on for ever and
the size grows without end, or some two bodies collide. -/
theorem flies_apart_or_collides [CompleteSpace V] {G m₁ m₂ m₃ : ℝ} (hG : 0 < G) (h₁ : 0 < m₁)
    (h₂ : 0 < m₂) (h₃ : 0 < m₃) (x₁ x₂ x₃ u₁ u₂ u₃ : V) (h12 : x₁ ≠ x₂) (h13 : x₁ ≠ x₃)
    (h23 : x₂ ≠ x₃) (hE : 0 < energy G m₁ m₂ m₃ x₁ x₂ x₃ u₁ u₂ u₃) :
    ∃ q₁ q₂ q₃ v₁ v₂ v₃ : ℝ → V,
      (q₁ 0 = x₁ ∧ q₂ 0 = x₂ ∧ q₃ 0 = x₃ ∧ v₁ 0 = u₁ ∧ v₂ 0 = u₂ ∧ v₃ 0 = u₃) ∧
      ((Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ (Ici 0) ∧
          Tendsto (fun t => size m₁ m₂ m₃ (q₁ t) (q₂ t) (q₃ t)) atTop atTop ∧
          ∀ D : ℝ, ∀ᶠ t in atTop, D < ‖q₂ t - q₁ t‖ ∨ D < ‖q₃ t - q₁ t‖ ∨ D < ‖q₃ t - q₂ t‖) ∨
        ∃ T > 0, Newton G m₁ m₂ m₃ q₁ q₂ q₃ v₁ v₂ v₃ (Ico 0 T) ∧
          (Tendsto (fun t => ‖q₂ t - q₁ t‖) (𝓝[<] T) (𝓝 0) ∨
            Tendsto (fun t => ‖q₃ t - q₁ t‖) (𝓝[<] T) (𝓝 0) ∨
            Tendsto (fun t => ‖q₃ t - q₂ t‖) (𝓝[<] T) (𝓝 0))) := by
  obtain ⟨q₁, q₂, q₃, v₁, v₂, v₃, start, h⟩ :=
    every_start_has_a_motion hG h₁ h₂ h₃ x₁ x₂ x₃ u₁ u₂ u₃ h12 h13 h23
  refine ⟨q₁, q₂, q₃, v₁, v₂, v₃, start, ?_⟩
  obtain ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ := start
  rcases h with ⟨law, ap⟩ | ⟨T, hT, law, -, -, hit⟩
  · exact Or.inl ⟨law, flies_apart h₁ h₂ h₃ law ap hE⟩
  · exact Or.inr ⟨T, hT, law, hit⟩
