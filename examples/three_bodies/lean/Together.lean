import Mathlib

/-!
Why three bodies that mirror each other, with little energy, stay together for ever.

Places are in any space `V` with lengths and angles, so in any number of directions. `G` is the
strength of gravity, `m` the mass of each of the equal two, and `m₃` that of the third. The last
part of this file has the whole claim, `stays_together_is_right`. It assumes nothing but what
`longest_reach` in `three_body_fates.chem.py` checks at the start. That the mirror, the energy, and
the spin last, that nothing collides, and that the motion goes on for ever are all proved.
-/

open Set
open scoped NNReal RealInnerProductSpace

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-! ### What is claimed of what -/

/-- The pull of a body of mass `m` at `other`, on each unit of mass at `here` (Newton's law). -/
noncomputable def pull (G m : ℝ) (other here : V) : V :=
  (G * m / ‖other - here‖ ^ 3) • (other - here)

/-- Three bodies that move by Newton's law at all times in `S`. Their places are `x y z` and their
velocities `u v w`. At no time in `S` are two in one place, where the law would say nothing. -/
structure Newton (G m₁ m₂ m₃ : ℝ) (x y z u v w : ℝ → V) (S : Set ℝ) : Prop where
  place₁ : ∀ t ∈ S, HasDerivWithinAt x (u t) S t
  place₂ : ∀ t ∈ S, HasDerivWithinAt y (v t) S t
  place₃ : ∀ t ∈ S, HasDerivWithinAt z (w t) S t
  speed₁ : ∀ t ∈ S, HasDerivWithinAt u (pull G m₂ (y t) (x t) + pull G m₃ (z t) (x t)) S t
  speed₂ : ∀ t ∈ S, HasDerivWithinAt v (pull G m₁ (x t) (y t) + pull G m₃ (z t) (y t)) S t
  speed₃ : ∀ t ∈ S, HasDerivWithinAt w (pull G m₁ (x t) (z t) + pull G m₂ (y t) (z t)) S t
  apart : ∀ t ∈ S, x t ≠ y t ∧ x t ≠ z t ∧ y t ≠ z t

/-- The first two mirror each other, seen from the third. The arrow between the two, and the speed
at which it changes, are at right angles to the arrow from their middle to the third, and to the
speed at which that changes. These are the four equalities that `longest_reach` checks. -/
structure Mirrored (x y z u v w : V) : Prop where
  place_place : ⟪y - x, (2 : ℝ) • z - x - y⟫ = 0
  place_speed : ⟪y - x, (2 : ℝ) • w - u - v⟫ = 0
  speed_place : ⟪v - u, (2 : ℝ) • z - x - y⟫ = 0
  speed_speed : ⟪v - u, (2 : ℝ) • w - u - v⟫ = 0

/-- The energy as seen from the common centre, in the same words as `energy` in the program. -/
noncomputable def energy (G m₁ m₂ m₃ : ℝ) (x y z u v w : V) : ℝ :=
  (m₁ * m₂ * ‖v - u‖ ^ 2 + m₁ * m₃ * ‖w - u‖ ^ 2 + m₂ * m₃ * ‖w - v‖ ^ 2) / (2 * (m₁ + m₂ + m₃))
    - G * m₁ * m₂ / ‖y - x‖ - G * m₁ * m₃ / ‖z - x‖ - G * m₂ * m₃ / ‖z - y‖

/-- The square of the area that two arrows span. The program calls it `_area_squared`. -/
def areaSq (a b : V) : ℝ := ⟪a, a⟫ * ⟪b, b⟫ - ⟪a, b⟫ ^ 2

/-- The square of the spin `c` of the first two about their middle, when both have mass `m`. With
`q` half the arrow between them, `c = 2 m |q × q'|`. -/
noncomputable def spinSq (m : ℝ) (x y u v : V) : ℝ := m ^ 2 * areaSq (y - x) (v - u) / 4

/-- What `longest_reach` checks of a start: the mirror, some spin, and an energy below the floor. -/
structure Accepted (G m m₃ : ℝ) (x y z u v w : V) : Prop where
  mirrored : Mirrored x y z u v w
  turning : spinSq m x y u v ≠ 0
  calm : energy G m m m₃ x y z u v w < -(G ^ 2 * m ^ 5 / (4 * spinSq m x y u v))

/-- The distance that `longest_reach` returns. -/
noncomputable def reach (G m m₃ : ℝ) (x y z u v w : V) : ℝ :=
  2 * G * m * m₃ /
    (-energy G m m m₃ x y z u v w - G ^ 2 * m ^ 5 / (4 * spinSq m x y u v))

/-- How close the equal two can come: `c² / (G m² (m + 4 m₃))`. -/
noncomputable def gap (G m m₃ : ℝ) (x y u v : V) : ℝ :=
  spinSq m x y u v / (G * m ^ 2 * (m + 4 * m₃))

/-- What holds at all times holds at some of them. -/
theorem Newton.mono {G m₁ m₂ m₃ : ℝ} {x y z u v w : ℝ → V} {S R : Set ℝ}
    (h : Newton G m₁ m₂ m₃ x y z u v w S) (hR : R ⊆ S) : Newton G m₁ m₂ m₃ x y z u v w R :=
  ⟨fun t ht => (h.place₁ t (hR ht)).mono hR, fun t ht => (h.place₂ t (hR ht)).mono hR,
   fun t ht => (h.place₃ t (hR ht)).mono hR, fun t ht => (h.speed₁ t (hR ht)).mono hR,
   fun t ht => (h.speed₂ t (hR ht)).mono hR, fun t ht => (h.speed₃ t (hR ht)).mono hR,
   fun t ht => h.apart t (hR ht)⟩

/-! ### Motions under a bounded force that changes slowly -/

/-- Under a force that changes slowly enough (`LipschitzWith`), a start has only one motion. -/
theorem smooth_force_one_motion {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    {A : E → E} {K : ℝ≥0} (hA : LipschitzWith K A) {X U Y W : ℝ → E} {T : ℝ}
    (hX : ∀ t ∈ Icc 0 T, HasDerivWithinAt X (U t) (Icc 0 T) t)
    (hU : ∀ t ∈ Icc 0 T, HasDerivWithinAt U (A (X t)) (Icc 0 T) t)
    (hY : ∀ t ∈ Icc 0 T, HasDerivWithinAt Y (W t) (Icc 0 T) t)
    (hW : ∀ t ∈ Icc 0 T, HasDerivWithinAt W (A (Y t)) (Icc 0 T) t)
    (h0 : X 0 = Y 0) (h1 : U 0 = W 0) : ∀ t ∈ Icc 0 T, X t = Y t ∧ U t = W t := by
  have lip : LipschitzWith (max 1 (K * 1)) (fun p : E × E => (p.2, A p.1)) :=
    LipschitzWith.prod_snd.prodMk (hA.comp LipschitzWith.prod_fst)
  have right : ∀ {F : ℝ → E × E} {D : E × E} {t : ℝ}, t ∈ Ico 0 T →
      HasDerivWithinAt F D (Icc 0 T) t → HasDerivWithinAt F D (Ici t) t := by
    intro F D t ht h
    exact h.mono_of_mem_nhdsWithin
      (Filter.mem_of_superset (Icc_mem_nhdsGE ht.2) (Icc_subset_Icc_left ht.1))
  have key := ODE_solution_unique_of_mem_Icc_right (v := fun _ p => (p.2, A p.1))
    (s := fun _ => univ) (f := fun t => (X t, U t)) (g := fun t => (Y t, W t)) (a := 0) (b := T)
    (fun _ _ => lip.lipschitzOnWith)
    (fun t ht => ((hX t ht).prodMk (hU t ht)).continuousWithinAt)
    (fun t ht => right ht ((hX t (Ico_subset_Icc_self ht)).prodMk (hU t (Ico_subset_Icc_self ht))))
    (fun _ _ => trivial)
    (fun t ht => ((hY t ht).prodMk (hW t ht)).continuousWithinAt)
    (fun t ht => right ht ((hY t (Ico_subset_Icc_self ht)).prodMk (hW t (Ico_subset_Icc_self ht))))
    (fun _ _ => trivial) (by simp [h0, h1])
  intro t ht
  simpa using key ht

/-- Under such a force that is also bounded, every start has a motion, for as long as one likes.
Places are written in a large unit `μ`, so that one step of Picard and Lindelöf reaches `T`. -/
theorem smooth_force_has_motion {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [CompleteSpace E] {A : E → E} {K : ℝ≥0} (hA : LipschitzWith K A) {B : ℝ}
    (hB : ∀ x, ‖A x‖ ≤ B) (X₀ U₀ : E) {T : ℝ} (hT : 0 < T) :
    ∃ X U : ℝ → E, X 0 = X₀ ∧ U 0 = U₀ ∧
      (∀ t ∈ Icc 0 T, HasDerivWithinAt X (U t) (Icc 0 T) t) ∧
      ∀ t ∈ Icc 0 T, HasDerivWithinAt U (A (X t)) (Icc 0 T) t := by
  have B0 : 0 ≤ B := (norm_nonneg _).trans (hB 0)
  set a : ℝ := B * T + 1 with ha
  have a0 : 0 < a := by positivity
  set μ : ℝ := T * (‖U₀‖ + a) / a with hμ
  have μ0 : 0 < μ := by positivity
  let f : ℝ → E × E → E × E := fun _ p => (μ⁻¹ • p.2, A (μ • p.1))
  have lip : LipschitzWith (max (‖μ⁻¹‖₊ * 1) (K * (‖μ‖₊ * 1))) (f 0) :=
    ((lipschitzWith_smul μ⁻¹).comp LipschitzWith.prod_snd).prodMk
      (hA.comp ((lipschitzWith_smul μ).comp LipschitzWith.prod_fst))
  have pl : IsPicardLindelof f (tmin := 0) (tmax := T) ⟨0, by simp [hT.le]⟩ (μ⁻¹ • X₀, U₀)
      ⟨a, a0.le⟩ 0 ⟨a / T, by positivity⟩ (max (‖μ⁻¹‖₊ * 1) (K * (‖μ‖₊ * 1))) := by
    refine ⟨fun t _ => lip.lipschitzOnWith, fun _ _ => continuousOn_const, ?_, ?_⟩
    · intro t _ p hp
      have hp2 : ‖p.2‖ ≤ ‖U₀‖ + a := by
        have h1 : ‖p - (μ⁻¹ • X₀, U₀)‖ ≤ a := by
          rw [← dist_eq_norm]; exact Metric.mem_closedBall.1 hp
        have h2 : ‖p.2 - U₀‖ ≤ a := (norm_snd_le (p - (μ⁻¹ • X₀, U₀))).trans h1
        have := norm_add_le U₀ (p.2 - U₀)
        rw [add_sub_cancel] at this
        linarith
      change ‖(μ⁻¹ • p.2, A (μ • p.1))‖ ≤ a / T
      rw [Prod.norm_mk, max_le_iff]
      constructor
      · rw [norm_smul, norm_inv, Real.norm_of_nonneg μ0.le, inv_mul_le_iff₀ μ0]
        refine hp2.trans (le_of_eq ?_)
        rw [hμ]; field_simp
      · refine (hB _).trans ?_
        rw [le_div_iff₀ hT]; linarith
    · change a / T * max (T - 0) (0 - 0) ≤ a - 0
      rw [sub_zero, sub_zero, max_eq_left hT.le, div_mul_cancel₀ _ hT.ne', sub_zero]
  obtain ⟨α, h0, h⟩ := pl.exists_eq_forall_mem_Icc_hasDerivWithinAt₀
  simp only at h0
  refine ⟨fun t => μ • (α t).1, fun t => (α t).2, ?_, ?_, ?_, ?_⟩
  · simp [h0, smul_smul, μ0.ne']
  · simp [h0]
  · intro t ht
    have := ((ContinuousLinearMap.fst ℝ E E).hasFDerivAt.comp_hasDerivWithinAt t
      (h t ht)).const_smul μ
    have e : μ • (ContinuousLinearMap.fst ℝ E E) (f t (α t)) = (α t).2 := by
      simp [f, smul_smul, μ0.ne']
    rw [e] at this
    exact this
  · intro t ht
    exact (ContinuousLinearMap.snd ℝ E E).hasFDerivAt.comp_hasDerivWithinAt t (h t ht)

/-- The motions over longer and longer times agree, so together they are one that goes on for ever. -/
theorem smooth_force_has_motion_for_ever {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [CompleteSpace E] {A : E → E} {K : ℝ≥0} (hA : LipschitzWith K A) {B : ℝ}
    (hB : ∀ x, ‖A x‖ ≤ B) (X₀ U₀ : E) :
    ∃ X U : ℝ → E, X 0 = X₀ ∧ U 0 = U₀ ∧
      (∀ t ∈ Ici 0, HasDerivWithinAt X (U t) (Ici 0) t) ∧
      ∀ t ∈ Ici 0, HasDerivWithinAt U (A (X t)) (Ici 0) t := by
  choose X U h0 h1 hX hU using fun n : ℕ =>
    smooth_force_has_motion hA hB X₀ U₀ (T := n + 1) (by positivity)
  have same : ∀ {n k : ℕ}, n ≤ k → ∀ t ∈ Icc (0 : ℝ) (n + 1), X k t = X n t ∧ U k t = U n t := by
    intro n k hnk
    have sub : Icc (0 : ℝ) (n + 1) ⊆ Icc (0 : ℝ) (k + 1) :=
      Icc_subset_Icc_right (by have : (n : ℝ) ≤ k := by exact_mod_cast hnk
                               linarith)
    exact smooth_force_one_motion hA (fun t ht => (hX k t (sub ht)).mono sub)
      (fun t ht => (hU k t (sub ht)).mono sub) (hX n) (hU n) (by rw [h0, h0]) (by rw [h1, h1])
  have pick : ∀ {n : ℕ}, ∀ t ∈ Icc (0 : ℝ) (n + 1),
      X ⌊t⌋₊ t = X n t ∧ U ⌊t⌋₊ t = U n t := by
    intro n t ht
    have here : t ∈ Icc (0 : ℝ) (⌊t⌋₊ + 1) := ⟨ht.1, (Nat.lt_floor_add_one t).le⟩
    rcases le_total n ⌊t⌋₊ with h | h
    · exact same h t ht
    · exact ⟨(same h t here).1.symm, (same h t here).2.symm⟩
  have near : ∀ t ∈ Ici (0 : ℝ), Icc (0 : ℝ) (⌊t⌋₊ + 1) ∈ nhdsWithin t (Ici 0) := by
    intro t _
    rw [← Ici_inter_Iic]
    exact Filter.inter_mem self_mem_nhdsWithin
      (mem_nhdsWithin_of_mem_nhds (Iic_mem_nhds (Nat.lt_floor_add_one t)))
  refine ⟨fun t => X ⌊t⌋₊ t, fun t => U ⌊t⌋₊ t, by simp [h0], by simp [h1], ?_, ?_⟩
  · intro t ht
    have here : t ∈ Icc (0 : ℝ) (⌊t⌋₊ + 1) := ⟨ht, (Nat.lt_floor_add_one t).le⟩
    exact ((hX _ t here).congr (fun s hs => (pick s hs).1) rfl).mono_of_mem_nhdsWithin (near t ht)
  · intro t ht
    have here : t ∈ Icc (0 : ℝ) (⌊t⌋₊ + 1) := ⟨ht, (Nat.lt_floor_add_one t).le⟩
    exact ((hU _ t here).congr (fun s hs => (pick s hs).2) rfl).mono_of_mem_nhdsWithin (near t ht)

/-! ### Softened pull -/

/-- Gravity that stops growing at distances below `δ`. It is the true pull further out. -/
noncomputable def softPull (δ c : ℝ) (other here : V) : V :=
  (c / max ‖other - here‖ δ ^ 3) • (other - here)

/-- An arrow over its cube changes by at most `4 / δ³` for each unit that the arrow changes. -/
theorem soft_is_lipschitz {δ : ℝ} (hδ : 0 < δ) (a b : V) :
    ‖(1 / max ‖a‖ δ ^ 3) • a - (1 / max ‖b‖ δ ^ 3) • b‖ ≤ 4 / δ ^ 3 * ‖a - b‖ := by
  set p := max ‖a‖ δ
  set q := max ‖b‖ δ
  have hp : δ ≤ p := le_max_right _ _
  have hq : δ ≤ q := le_max_right _ _
  have hb : ‖b‖ ≤ q := le_max_left _ _
  have p0 : 0 < p := hδ.trans_le hp
  have q0 : 0 < q := hδ.trans_le hq
  have hpq : |q - p| ≤ ‖a - b‖ := by
    have h1 : |p - q| ≤ |‖a‖ - ‖b‖| := abs_max_sub_max_le_abs _ _ _
    rw [abs_sub_comm]; exact h1.trans (abs_norm_sub_norm_le a b)
  have split : (1 / p ^ 3) • a - (1 / q ^ 3) • b
      = (1 / p ^ 3) • (a - b) + (1 / p ^ 3 - 1 / q ^ 3) • b := by
    rw [smul_sub, sub_smul]; abel
  have diff : 1 / p ^ 3 - 1 / q ^ 3
      = (q - p) * (1 / (p * q ^ 3) + 1 / (p ^ 2 * q ^ 2) + 1 / (p ^ 3 * q)) := by
    field_simp; ring
  have s0 : 0 ≤ 1 / (p * q ^ 3) + 1 / (p ^ 2 * q ^ 2) + 1 / (p ^ 3 * q) := by positivity
  rw [split]
  refine (norm_add_le _ _).trans ?_
  rw [norm_smul, norm_smul, diff, Real.norm_eq_abs, Real.norm_eq_abs, abs_mul, abs_of_nonneg s0,
    abs_of_nonneg (by positivity : 0 ≤ 1 / p ^ 3)]
  have h1 : 1 / p ^ 3 ≤ 1 / δ ^ 3 := by gcongr
  have h2 : (1 / (p * q ^ 3) + 1 / (p ^ 2 * q ^ 2) + 1 / (p ^ 3 * q)) * ‖b‖ ≤ 3 / δ ^ 3 := by
    calc _ ≤ (1 / (p * q ^ 3) + 1 / (p ^ 2 * q ^ 2) + 1 / (p ^ 3 * q)) * q := by gcongr
      _ = 1 / (p * q ^ 2) + 1 / (p ^ 2 * q) + 1 / p ^ 3 := by field_simp
      _ ≤ 1 / (δ * δ ^ 2) + 1 / (δ ^ 2 * δ) + 1 / δ ^ 3 := by gcongr
      _ = 3 / δ ^ 3 := by field_simp; norm_num
  calc _ ≤ 1 / δ ^ 3 * ‖a - b‖
        + ‖a - b‖ * ((1 / (p * q ^ 3) + 1 / (p ^ 2 * q ^ 2) + 1 / (p ^ 3 * q)) * ‖b‖) := by
        rw [mul_assoc]; gcongr
    _ ≤ 1 / δ ^ 3 * ‖a - b‖ + ‖a - b‖ * (3 / δ ^ 3) := by gcongr
    _ = _ := by ring

/-- The softened pull changes slowly. -/
theorem softPull_lipschitz {δ : ℝ} (hδ : 0 < δ) (c : ℝ) {E : Type*} [PseudoEMetricSpace E]
    {f g : E → V} {K L : ℝ≥0} (hf : LipschitzWith K f) (hg : LipschitzWith L g) :
    ∃ M : ℝ≥0, LipschitzWith M (fun p => softPull δ c (f p) (g p)) := by
  have base : LipschitzWith (⟨4 / δ ^ 3, by positivity⟩ : ℝ≥0)
      (fun a : V => (1 / max ‖a‖ δ ^ 3) • a) :=
    LipschitzWith.of_dist_le_mul fun a b => by
      rw [dist_eq_norm, dist_eq_norm]; exact soft_is_lipschitz hδ a b
  have e : (fun p => softPull δ c (f p) (g p))
      = (fun x => c • x) ∘ (fun a : V => (1 / max ‖a‖ δ ^ 3) • a) ∘ fun x => f x - g x := by
    funext p; simp [softPull, smul_smul, div_eq_mul_inv]
  rw [e]
  exact ⟨_, (lipschitzWith_smul c).comp (base.comp (hf.sub hg))⟩

/-- The softened pull is bounded. -/
theorem softPull_bound {δ : ℝ} (hδ : 0 < δ) (c : ℝ) (a b : V) :
    ‖softPull δ c a b‖ ≤ |c| / δ ^ 2 := by
  unfold softPull
  set p := max ‖a - b‖ δ
  have hp : δ ≤ p := le_max_right _ _
  have hb : ‖a - b‖ ≤ p := le_max_left _ _
  have p0 : 0 < p := hδ.trans_le hp
  rw [norm_smul, Real.norm_eq_abs, abs_div, abs_of_pos (pow_pos p0 3)]
  calc _ ≤ |c| / p ^ 3 * p := by gcongr
    _ = |c| / p ^ 2 := by field_simp
    _ ≤ _ := by gcongr

/-- The softened pull is the true one at distances from `δ` up. -/
theorem softPull_eq {δ G m : ℝ} {a b : V} (h : δ ≤ ‖a - b‖) :
    softPull δ (G * m) a b = pull G m a b := by
  unfold softPull pull; rw [max_eq_left h]

/-! ### One motion -/

/-- The softened pulls on all three, as one force. It changes slowly, is bounded, and is the true
one while no two are closer than `δ`. -/
theorem soft_gravity (δ : ℝ) (hδ : 0 < δ) (G m₁ m₂ m₃ : ℝ) : ∃ (A : V × V × V → V × V × V)
    (K : ℝ≥0) (B : ℝ), LipschitzWith K A ∧ (∀ p, ‖A p‖ ≤ B) ∧
    ∀ x y z : V, δ ≤ ‖y - x‖ → δ ≤ ‖z - x‖ → δ ≤ ‖z - y‖ → A (x, y, z) =
      (pull G m₂ y x + pull G m₃ z x, pull G m₁ x y + pull G m₃ z y,
        pull G m₁ x z + pull G m₂ y z) := by
  have one : LipschitzWith 1 (fun p : V × V × V => p.1) := LipschitzWith.prod_fst
  have two : LipschitzWith (1 * 1) (fun p : V × V × V => p.2.1) :=
    LipschitzWith.prod_fst.comp LipschitzWith.prod_snd
  have three : LipschitzWith (1 * 1) (fun p : V × V × V => p.2.2) :=
    LipschitzWith.prod_snd.comp LipschitzWith.prod_snd
  obtain ⟨_, a⟩ := softPull_lipschitz hδ (G * m₂) two one
  obtain ⟨_, b⟩ := softPull_lipschitz hδ (G * m₃) three one
  obtain ⟨_, c⟩ := softPull_lipschitz hδ (G * m₁) one two
  obtain ⟨_, d⟩ := softPull_lipschitz hδ (G * m₃) three two
  obtain ⟨_, e⟩ := softPull_lipschitz hδ (G * m₁) one three
  obtain ⟨_, f⟩ := softPull_lipschitz hδ (G * m₂) two three
  refine ⟨_, _, |G * m₁| / δ ^ 2 + |G * m₂| / δ ^ 2 + |G * m₃| / δ ^ 2,
    (a.add b).prodMk ((c.add d).prodMk (e.add f)), ?_, ?_⟩
  · intro p
    have h₁ : 0 ≤ |G * m₁| / δ ^ 2 := by positivity
    have h₂ : 0 ≤ |G * m₂| / δ ^ 2 := by positivity
    have h₃ : 0 ≤ |G * m₃| / δ ^ 2 := by positivity
    simp only [Prod.norm_mk, max_le_iff]
    refine ⟨?_, ?_, ?_⟩ <;> refine (norm_add_le _ _).trans ?_
    · linarith [softPull_bound hδ (G * m₂) p.2.1 p.1, softPull_bound hδ (G * m₃) p.2.2 p.1]
    · linarith [softPull_bound hδ (G * m₁) p.1 p.2.1, softPull_bound hδ (G * m₃) p.2.2 p.2.1]
    · linarith [softPull_bound hδ (G * m₁) p.1 p.2.2, softPull_bound hδ (G * m₂) p.2.1 p.2.2]
  · intro x y z h₁ h₂ h₃
    simp only
    rw [softPull_eq h₁, softPull_eq h₂, softPull_eq h₃, softPull_eq (by rwa [norm_sub_rev]),
      softPull_eq (by rwa [norm_sub_rev]), softPull_eq (by rwa [norm_sub_rev])]

/-- Up to any time that a motion reaches, its distances stay above some `δ`. -/
theorem Newton.room {G m₁ m₂ m₃ T : ℝ} {x y z u v w : ℝ → V} (hT : 0 ≤ T)
    (h : Newton G m₁ m₂ m₃ x y z u v w (Icc 0 T)) : ∃ δ > 0, ∀ t ∈ Icc 0 T,
      δ ≤ ‖y t - x t‖ ∧ δ ≤ ‖z t - x t‖ ∧ δ ≤ ‖z t - y t‖ := by
  have hx : ContinuousOn x (Icc 0 T) := fun t ht => (h.place₁ t ht).continuousWithinAt
  have hy : ContinuousOn y (Icc 0 T) := fun t ht => (h.place₂ t ht).continuousWithinAt
  have hz : ContinuousOn z (Icc 0 T) := fun t ht => (h.place₃ t ht).continuousWithinAt
  obtain ⟨s, hs, least⟩ := isCompact_Icc.exists_isMinOn (nonempty_Icc.2 hT)
    ((hy.sub hx).norm.inf ((hz.sub hx).norm.inf (hz.sub hy).norm))
  refine ⟨min ‖y s - x s‖ (min ‖z s - x s‖ ‖z s - y s‖), ?_, fun t ht => ?_⟩
  rotate_left
  · have := isMinOn_iff.1 least t ht
    exact ⟨this.trans (min_le_left _ _), this.trans ((min_le_right _ _).trans (min_le_left _ _)),
      this.trans ((min_le_right _ _).trans (min_le_right _ _))⟩
  · obtain ⟨a, b, c⟩ := h.apart s hs
    exact lt_min (norm_pos_iff.2 (sub_ne_zero.2 a.symm))
      (lt_min (norm_pos_iff.2 (sub_ne_zero.2 b.symm)) (norm_pos_iff.2 (sub_ne_zero.2 c.symm)))

/-- **A start has only one motion**, for as long as two motions from it both last. -/
theorem Newton.one_motion {G m₁ m₂ m₃ T : ℝ} {x y z u v w x' y' z' u' v' w' : ℝ → V}
    (h : Newton G m₁ m₂ m₃ x y z u v w (Icc 0 T))
    (h' : Newton G m₁ m₂ m₃ x' y' z' u' v' w' (Icc 0 T))
    (hx : x 0 = x' 0) (hy : y 0 = y' 0) (hz : z 0 = z' 0)
    (hu : u 0 = u' 0) (hv : v 0 = v' 0) (hw : w 0 = w' 0) :
    ∀ t ∈ Icc 0 T, (x t = x' t ∧ y t = y' t ∧ z t = z' t) ∧
      (u t = u' t ∧ v t = v' t ∧ w t = w' t) := by
  intro t ht
  have hT : 0 ≤ T := ht.1.trans ht.2
  obtain ⟨δ, dpos, far⟩ := h.room hT
  obtain ⟨δ', dpos', far'⟩ := h'.room hT
  obtain ⟨A, K, B, lip, -, same⟩ := soft_gravity (V := V) (min δ δ') (lt_min dpos dpos') G m₁ m₂ m₃
  have key := smooth_force_one_motion lip
    (X := fun t => (x t, y t, z t)) (U := fun t => (u t, v t, w t))
    (Y := fun t => (x' t, y' t, z' t)) (W := fun t => (u' t, v' t, w' t)) (T := T)
    (fun t ht => (h.place₁ t ht).prodMk ((h.place₂ t ht).prodMk (h.place₃ t ht)))
    (fun t ht => by
      obtain ⟨a, b, c⟩ := far t ht
      rw [same _ _ _ ((min_le_left _ _).trans a) ((min_le_left _ _).trans b)
        ((min_le_left _ _).trans c)]
      exact (h.speed₁ t ht).prodMk ((h.speed₂ t ht).prodMk (h.speed₃ t ht)))
    (fun t ht => (h'.place₁ t ht).prodMk ((h'.place₂ t ht).prodMk (h'.place₃ t ht)))
    (fun t ht => by
      obtain ⟨a, b, c⟩ := far' t ht
      rw [same _ _ _ ((min_le_right _ _).trans a) ((min_le_right _ _).trans b)
        ((min_le_right _ _).trans c)]
      exact (h'.speed₁ t ht).prodMk ((h'.speed₂ t ht).prodMk (h'.speed₃ t ht)))
    (by simp [hx, hy, hz]) (by simp [hu, hv, hw]) t ht
  simpa using key

/-- The same for any stretch of time that begins at 0. -/
theorem a_start_has_one_motion {G m₁ m₂ m₃ : ℝ} {x y z u v w x' y' z' u' v' w' : ℝ → V}
    {S : Set ℝ} (begins : 0 ∈ S) (forward : S ⊆ Ici 0) (unbroken : S.OrdConnected)
    (h : Newton G m₁ m₂ m₃ x y z u v w S) (h' : Newton G m₁ m₂ m₃ x' y' z' u' v' w' S)
    (hx : x 0 = x' 0) (hy : y 0 = y' 0) (hz : z 0 = z' 0)
    (hu : u 0 = u' 0) (hv : v 0 = v' 0) (hw : w 0 = w' 0) :
    ∀ t ∈ S, (x t = x' t ∧ y t = y' t ∧ z t = z' t) ∧ (u t = u' t ∧ v t = v' t ∧ w t = w' t) :=
  fun t ht => (h.mono (unbroken.out begins ht)).one_motion (h'.mono (unbroken.out begins ht))
    hx hy hz hu hv hw t ⟨forward ht, le_rfl⟩

/-! ### The mirror -/

/-- A turn and a shift of both bodies turn the pull. -/
theorem pull_turned (σ : V ≃ₗᵢ[ℝ] V) (G m : ℝ) (o a b : V) :
    pull G m (o + σ (a - o)) (o + σ (b - o)) = σ (pull G m a b) := by
  have e : o + σ (a - o) - (o + σ (b - o)) = σ (a - b) := by
    rw [add_sub_add_left_eq_sub, ← map_sub]; congr 1; abel
  unfold pull
  rw [e, σ.norm_map, map_smul]

/-- Turn a motion about a point that drifts evenly, and swap the two of equal mass. The result obeys
Newton's law too. -/
theorem Newton.turned {G m m₃ : ℝ} {x y z u v w : ℝ → V} {S : Set ℝ}
    (h : Newton G m m m₃ x y z u v w S) (σ : V ≃ₗᵢ[ℝ] V) (p e : V) :
    Newton G m m m₃ (fun t => (p + t • e) + σ (y t - (p + t • e)))
      (fun t => (p + t • e) + σ (x t - (p + t • e))) (fun t => (p + t • e) + σ (z t - (p + t • e)))
      (fun t => e + σ (v t - e)) (fun t => e + σ (u t - e)) (fun t => e + σ (w t - e)) S := by
  have line : ∀ t, HasDerivWithinAt (fun t : ℝ => p + t • e) e S t := fun t => by
    simpa using (((hasDerivAt_id t).smul_const e).const_add p).hasDerivWithinAt
  have place : ∀ {f : ℝ → V} {f' : V} {t : ℝ}, HasDerivWithinAt f f' S t →
      HasDerivWithinAt (fun t => (p + t • e) + σ (f t - (p + t • e))) (e + σ (f' - e)) S t :=
    fun {f f' t} hf => (line t).add
      (σ.toContinuousLinearEquiv.hasFDerivAt.comp_hasDerivWithinAt t (hf.sub (line t)))
  have speed : ∀ {f : ℝ → V} {f' : V} {t : ℝ}, HasDerivWithinAt f f' S t →
      HasDerivWithinAt (fun t => e + σ (f t - e)) (σ f') S t :=
    fun {f f' t} hf => (σ.toContinuousLinearEquiv.hasFDerivAt.comp_hasDerivWithinAt t
      (hf.sub_const e)).const_add e
  have ne : ∀ {a b o : V}, a ≠ b → o + σ (a - o) ≠ o + σ (b - o) := fun {a b o} hab k =>
    hab (sub_left_injective (σ.injective (add_left_cancel k)))
  refine ⟨fun t ht => place (h.place₂ t ht), fun t ht => place (h.place₁ t ht),
    fun t ht => place (h.place₃ t ht), ?_, ?_, ?_, fun t ht => ?_⟩
  · intro t ht
    rw [pull_turned, pull_turned, ← map_add]
    exact speed (h.speed₂ t ht)
  · intro t ht
    rw [pull_turned, pull_turned, ← map_add]
    exact speed (h.speed₁ t ht)
  · intro t ht
    rw [pull_turned, pull_turned, ← map_add, add_comm (pull G m (y t) _)]
    exact speed (h.speed₃ t ht)
  · obtain ⟨a, b, c⟩ := h.apart t ht
    exact ⟨ne a.symm, ne c, ne b⟩

/-- **The mirror stays.** One turn `turn`, the same at all times, swaps the first two and leaves the
third where it is, seen from a point that starts at `centre` and moves evenly, at `drift`. Doing
it twice changes nothing. What it leaves alone is the axis: all that is made from the place and
the speed of the third at the start, seen from the middle of the two. -/
theorem the_mirror_stays {G m m₃ T : ℝ} {x y z u v w : ℝ → V}
    (h : Newton G m m m₃ x y z u v w (Icc 0 T))
    (start : Mirrored (x 0) (y 0) (z 0) (u 0) (v 0) (w 0)) :
    ∃ (turn : V ≃ₗᵢ[ℝ] V) (centre drift : V), (∀ a, turn (turn a) = a) ∧
      (∀ a, turn a = a ↔ a ∈ Submodule.span ℝ
        {(2 : ℝ) • z 0 - x 0 - y 0, (2 : ℝ) • w 0 - u 0 - v 0}) ∧
      ∀ t ∈ Icc 0 T,
        turn (x t - (centre + t • drift)) = y t - (centre + t • drift) ∧
        turn (z t - (centre + t • drift)) = z t - (centre + t • drift) ∧
        turn (u t - drift) = v t - drift ∧ turn (w t - drift) = w t - drift := by
  set r := (2 : ℝ) • z 0 - x 0 - y 0 with hr
  set l := (2 : ℝ) • w 0 - u 0 - v 0 with hl
  set K := Submodule.span ℝ {r, l} with hK
  have : FiniteDimensional ℝ K := FiniteDimensional.span_of_finite ℝ (by simp)
  have rK : r ∈ K := Submodule.subset_span (by simp)
  have lK : l ∈ K := Submodule.subset_span (by simp)
  have out : ∀ a : V, ⟪a, r⟫ = 0 → ⟪a, l⟫ = 0 → K.reflection a = -a := by
    intro a h₁ h₂
    apply Submodule.reflection_mem_subspace_orthogonalComplement_eq_neg
    rw [hK, Submodule.mem_orthogonal]
    intro k hk
    induction hk using Submodule.span_induction with
    | mem k hk =>
      rcases hk with rfl | hk
      · rwa [real_inner_comm]
      · rw [mem_singleton_iff] at hk; rw [hk]; rwa [real_inner_comm]
    | zero => simp
    | add a b _ _ ha hb => rw [inner_add_left, ha, hb, add_zero]
    | smul c a _ ha => rw [inner_smul_left, ha, mul_zero]
  have fixed : ∀ a ∈ K, K.reflection a = a := fun a ha =>
    (Submodule.reflection_eq_self_iff a).2 ha
  set p := (1 / 2 : ℝ) • (x 0 + y 0) with hp
  set e := (1 / 2 : ℝ) • (u 0 + v 0) with he
  have turned := h.turned K.reflection p e
  have xs : K.reflection (x 0 - p) = y 0 - p := by
    have : x 0 - p = (-1 / 2 : ℝ) • (y 0 - x 0) := by rw [hp]; module
    rw [this, map_smul, out _ start.place_place start.place_speed, hp]; module
  have ys : K.reflection (y 0 - p) = x 0 - p := by rw [← xs, Submodule.reflection_reflection]
  have us : K.reflection (u 0 - e) = v 0 - e := by
    have : u 0 - e = (-1 / 2 : ℝ) • (v 0 - u 0) := by rw [he]; module
    rw [this, map_smul, out _ start.speed_place start.speed_speed, he]; module
  have vs : K.reflection (v 0 - e) = u 0 - e := by rw [← us, Submodule.reflection_reflection]
  have zs : K.reflection (z 0 - p) = z 0 - p := by
    have : z 0 - p = (1 / 2 : ℝ) • r := by rw [hp, hr]; module
    rw [this, map_smul, fixed r rK]
  have ws : K.reflection (w 0 - e) = w 0 - e := by
    have : w 0 - e = (1 / 2 : ℝ) • l := by rw [he, hl]; module
    rw [this, map_smul, fixed l lK]
  have same := h.one_motion turned (by simp [ys]) (by simp [xs]) (by simp [zs]) (by simp [vs])
    (by simp [us]) (by simp [ws])
  refine ⟨K.reflection, p, e, Submodule.reflection_reflection K,
    Submodule.reflection_eq_self_iff, fun t ht => ?_⟩
  obtain ⟨⟨-, hy, hz⟩, -, hv, hw⟩ := same t ht
  exact ⟨eq_sub_of_add_eq' hy.symm, eq_sub_of_add_eq' hz.symm, eq_sub_of_add_eq' hv.symm,
    eq_sub_of_add_eq' hw.symm⟩

/-- If such a turn swaps the first two and leaves the third, then they mirror each other. -/
theorem Mirrored.of_turn (turn : V ≃ₗᵢ[ℝ] V) (twice : ∀ a, turn (turn a) = a)
    {x y z u v w c e : V} (hx : turn (x - c) = y - c) (hz : turn (z - c) = z - c)
    (hu : turn (u - e) = v - e) (hw : turn (w - e) = w - e) : Mirrored x y z u v w := by
  have hy : turn (y - c) = x - c := by rw [← hx, twice]
  have hv : turn (v - e) = u - e := by rw [← hu, twice]
  have a : turn (y - x) = -(y - x) := by
    rw [← sub_sub_sub_cancel_right y x c, map_sub, hx, hy]; abel
  have b : turn (v - u) = -(v - u) := by
    rw [← sub_sub_sub_cancel_right v u e, map_sub, hu, hv]; abel
  have r : turn ((2 : ℝ) • z - x - y) = (2 : ℝ) • z - x - y := by
    have : (2 : ℝ) • z - x - y = (2 : ℝ) • (z - c) - (x - c) - (y - c) := by module
    rw [this, map_sub, map_sub, map_smul, hx, hy, hz]; abel
  have l : turn ((2 : ℝ) • w - u - v) = (2 : ℝ) • w - u - v := by
    have : (2 : ℝ) • w - u - v = (2 : ℝ) • (w - e) - (u - e) - (v - e) := by module
    rw [this, map_sub, map_sub, map_smul, hu, hv, hw]; abel
  have zero : ∀ a b : V, turn a = -a → turn b = b → ⟪a, b⟫ = 0 := by
    intro a b ha hb
    have := turn.inner_map_map a b
    rw [ha, hb, inner_neg_left] at this
    linarith
  exact ⟨zero _ _ a r, zero _ _ a l, zero _ _ b r, zero _ _ b l⟩

/-- What `longest_reach` checks of the mirror at the start holds at all later times. -/
theorem Newton.mirrored {G m m₃ T : ℝ} {x y z u v w : ℝ → V}
    (h : Newton G m m m₃ x y z u v w (Icc 0 T))
    (start : Mirrored (x 0) (y 0) (z 0) (u 0) (v 0) (w 0)) :
    ∀ t ∈ Icc 0 T, Mirrored (x t) (y t) (z t) (u t) (v t) (w t) := by
  obtain ⟨turn, c, e, twice, -, ht⟩ := the_mirror_stays h start
  intro t htT
  obtain ⟨hx, hz, hu, hw⟩ := ht t htT
  exact Mirrored.of_turn turn twice hx hz hu hw

/-! ### Energy and spin -/

/-- A number whose rate of change is always 0 stays the same. -/
theorem stays_the_same {f : ℝ → ℝ} {T : ℝ}
    (h : ∀ t ∈ Icc 0 T, HasDerivWithinAt f 0 (Icc 0 T) t) : ∀ t ∈ Icc 0 T, f t = f 0 :=
  constant_of_has_deriv_right_zero (fun t ht => (h t ht).continuousWithinAt) fun t ht =>
    (h t (Ico_subset_Icc_self ht)).mono_of_mem_nhdsWithin
      (Filter.mem_of_superset (Icc_mem_nhdsGE ht.2) (Icc_subset_Icc_left ht.1))

/-- How fast the energy of a pull changes. -/
theorem pull_energy_rate {a : ℝ → V} {a' : V} {S : Set ℝ} {t : ℝ} (c : ℝ) (ne : a t ≠ 0)
    (h : HasDerivWithinAt a a' S t) :
    HasDerivWithinAt (fun t => c / ‖a t‖) (-(c / ‖a t‖ ^ 3 * ⟪a t, a'⟫)) S t := by
  have pos : 0 < ‖a t‖ := norm_pos_iff.2 ne
  have sq := (h.norm_sq).sqrt (pow_pos pos 2).ne'
  simp only [Real.sqrt_sq (norm_nonneg _)] at sq
  refine ((sq.inv pos.ne').const_mul c).congr_deriv ?_
  field_simp

/-- **The energy stays the same**, for any three masses and any start. -/
theorem the_energy_stays {G m₁ m₂ m₃ T : ℝ} {x y z u v w : ℝ → V} (whole : m₁ + m₂ + m₃ ≠ 0)
    (h : Newton G m₁ m₂ m₃ x y z u v w (Icc 0 T)) : ∀ t ∈ Icc 0 T,
      energy G m₁ m₂ m₃ (x t) (y t) (z t) (u t) (v t) (w t)
        = energy G m₁ m₂ m₃ (x 0) (y 0) (z 0) (u 0) (v 0) (w 0) := by
  apply stays_the_same (f := fun t => energy G m₁ m₂ m₃ (x t) (y t) (z t) (u t) (v t) (w t))
  intro t ht
  obtain ⟨n₁, n₂, n₃⟩ := h.apart t ht
  have k₁ := ((h.speed₂ t ht).sub (h.speed₁ t ht)).norm_sq
  have k₂ := ((h.speed₃ t ht).sub (h.speed₁ t ht)).norm_sq
  have k₃ := ((h.speed₃ t ht).sub (h.speed₂ t ht)).norm_sq
  have p₁ := pull_energy_rate (a := fun t => y t - x t) (G * m₁ * m₂) (sub_ne_zero.2 n₁.symm)
    ((h.place₂ t ht).sub (h.place₁ t ht))
  have p₂ := pull_energy_rate (a := fun t => z t - x t) (G * m₁ * m₃) (sub_ne_zero.2 n₂.symm)
    ((h.place₃ t ht).sub (h.place₁ t ht))
  have p₃ := pull_energy_rate (a := fun t => z t - y t) (G * m₂ * m₃) (sub_ne_zero.2 n₃.symm)
    ((h.place₃ t ht).sub (h.place₂ t ht))
  have all := (((((k₁.const_mul (m₁ * m₂)).add (k₂.const_mul (m₁ * m₃))).add
    (k₃.const_mul (m₂ * m₃))).div_const (2 * (m₁ + m₂ + m₃))).sub p₁).sub p₂ |>.sub p₃
  refine all.congr_deriv ?_
  simp only [pull, Pi.sub_apply, norm_sub_rev (x t) (y t), norm_sub_rev (x t) (z t),
    norm_sub_rev (y t) (z t)]
  set a := ‖y t - x t‖ ^ 3
  set b := ‖z t - x t‖ ^ 3
  set c := ‖z t - y t‖ ^ 3
  simp only [inner_sub_left, inner_sub_right, inner_add_right, inner_smul_right,
    real_inner_comm (u t) (x t), real_inner_comm (u t) (y t), real_inner_comm (u t) (z t),
    real_inner_comm (v t) (x t), real_inner_comm (v t) (y t), real_inner_comm (v t) (z t),
    real_inner_comm (w t) (x t), real_inner_comm (w t) (y t), real_inner_comm (w t) (z t)]
  field_simp
  ring

/-- With the mirror, the third is as far from one as from the other, and moves past both as fast. -/
theorem Mirrored.same_distance {x y z u v w : V} (h : Mirrored x y z u v w) :
    ‖z - y‖ = ‖z - x‖ ∧ ‖w - v‖ = ‖w - u‖ := by
  have key : ∀ a r : V, ⟪a, r⟫ = 0 → ‖r - a‖ = ‖r + a‖ := fun a r h => by
    rw [← sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _), norm_sub_sq_real, norm_add_sq_real,
      real_inner_comm, h]; ring
  have half : ∀ a b : V, ‖a‖ = ‖b‖ → ‖(1 / 2 : ℝ) • a‖ = ‖(1 / 2 : ℝ) • b‖ := fun a b h => by
    rw [norm_smul, norm_smul, h]
  constructor
  · convert half _ _ (key _ _ h.place_place) using 2 <;> module
  · convert half _ _ (key _ _ h.speed_speed) using 2 <;> module

/-- **The spin of the mirrored two stays the same.** The pulls of the third on them differ by an
arrow along the line between them, as does their own pull, so `q''` is along `q`. -/
theorem the_spin_stays {G m m₃ T : ℝ} {x y z u v w : ℝ → V}
    (h : Newton G m m m₃ x y z u v w (Icc 0 T))
    (start : Mirrored (x 0) (y 0) (z 0) (u 0) (v 0) (w 0)) : ∀ t ∈ Icc 0 T,
      spinSq m (x t) (y t) (u t) (v t) = spinSq m (x 0) (y 0) (u 0) (v 0) := by
  apply stays_the_same (f := fun t => spinSq m (x t) (y t) (u t) (v t))
  intro t ht
  have ab := (h.place₂ t ht).sub (h.place₁ t ht)
  have bb := (h.speed₂ t ht).sub (h.speed₁ t ht)
  have dist := (Newton.mirrored h start t ht).same_distance.1
  have along : pull G m (x t) (y t) + pull G m₃ (z t) (y t)
      - (pull G m (y t) (x t) + pull G m₃ (z t) (x t))
      = (-(2 * (G * m / ‖y t - x t‖ ^ 3) + G * m₃ / ‖z t - x t‖ ^ 3)) • (y t - x t) := by
    unfold pull
    rw [dist, norm_sub_rev (x t) (y t)]
    module
  rw [along] at bb
  have all := ((((ab.inner ℝ ab).mul (bb.inner ℝ bb)).sub ((ab.inner ℝ bb).pow 2)).const_mul
    (m ^ 2)).div_const 4
  refine all.congr_deriv ?_
  simp only [Pi.sub_apply, real_inner_smul_right, real_inner_smul_left,
    real_inner_comm (y t - x t) (v t - u t)]
  push_cast
  ring
/-- The energy of turning, less the pull between the two, is never below a floor that the spin sets. -/
theorem turning_energy_has_a_floor (G m c x : ℝ) (hm : 0 < m) (hc : c ≠ 0) (hx : 0 < x) :
    -(G ^ 2 * m ^ 5 / (4 * c ^ 2)) ≤ c ^ 2 / (4 * m * x ^ 2) - G * m ^ 2 / (2 * x) := by
  have square : c ^ 2 / (4 * m * x ^ 2) - G * m ^ 2 / (2 * x) + G ^ 2 * m ^ 5 / (4 * c ^ 2)
      = (c ^ 2 - G * m ^ 3 * x) ^ 2 / (4 * m * x ^ 2 * c ^ 2) := by
    field_simp
    ring
  have positive : 0 ≤ (c ^ 2 - G * m ^ 3 * x) ^ 2 / (4 * m * x ^ 2 * c ^ 2) := by positivity
  linarith

/-! ### The bounds -/

/-- The square of an area is not negative (Cauchy and Schwarz). -/
theorem areaSq_nonneg (a b : V) : 0 ≤ areaSq a b := by
  have := real_inner_mul_inner_self_le a b
  unfold areaSq; rw [pow_two]; linarith

/-- An accepted start has some spin. -/
theorem Accepted.spin_pos {G m m₃ : ℝ} {x y z u v w : V} (h : Accepted G m m₃ x y z u v w) :
    0 < spinSq m x y u v :=
  lt_of_le_of_ne (by have := areaSq_nonneg (y - x) (v - u); unfold spinSq; positivity)
    h.turning.symm

/-- The energy is at least that of the turning of the pair, less all the pulls. -/
theorem the_energy_has_a_floor {G m m₃ : ℝ} (hm : 0 < m) (hm₃ : 0 < m₃) {x y z u v w : V}
    (h : Mirrored x y z u v w) (turning : spinSq m x y u v ≠ 0) :
    0 < ‖y - x‖ ∧ ‖y - x‖ ≤ 2 * ‖z - x‖ ∧
      spinSq m x y u v / (m * ‖y - x‖ ^ 2) - G * m ^ 2 / ‖y - x‖ - 2 * G * m * m₃ / ‖z - x‖
        ≤ energy G m m m₃ x y z u v w := by
  have ne : y - x ≠ 0 := by
    intro k; apply turning; simp [spinSq, areaSq, k]
  have pos : 0 < ‖y - x‖ := norm_pos_iff.2 ne
  obtain ⟨hd, hs⟩ := h.same_distance
  refine ⟨pos, ?_, ?_⟩
  · have := norm_sub_le (z - x) (z - y)
    rw [hd, sub_sub_sub_cancel_left] at this
    linarith
  · have cut : spinSq m x y u v / (m * ‖y - x‖ ^ 2) ≤ m * ‖v - u‖ ^ 2 / 4 := by
      rw [div_le_iff₀ (by positivity)]
      unfold spinSq areaSq
      rw [real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq]
      nlinarith [sq_nonneg ⟪y - x, v - u⟫, sq_nonneg m,
        mul_nonneg (sq_nonneg m) (sq_nonneg ⟪y - x, v - u⟫)]
    have wide : ‖v - u‖ ^ 2 ≤ 4 * ‖w - u‖ ^ 2 := by
      have := norm_sub_le (w - u) (w - v)
      rw [hs, sub_sub_sub_cancel_left] at this
      nlinarith [norm_nonneg (v - u)]
    have motion : m * ‖v - u‖ ^ 2 / 4 ≤ (m * m * ‖v - u‖ ^ 2 + m * m₃ * ‖w - u‖ ^ 2
        + m * m₃ * ‖w - v‖ ^ 2) / (2 * (m + m + m₃)) := by
      rw [hs, div_le_div_iff₀ (by norm_num) (by positivity)]
      nlinarith [mul_le_mul_of_nonneg_left wide (mul_pos hm hm₃).le]
    unfold energy
    rw [hd]
    have e₁ : G * m * m / ‖y - x‖ = G * m ^ 2 / ‖y - x‖ := by ring
    have e₂ : G * m * m₃ / ‖z - x‖ + G * m * m₃ / ‖z - x‖ = 2 * G * m * m₃ / ‖z - x‖ := by ring
    linarith

/-- **The third cannot get away.** At any moment at which the three are as `Accepted` says, these
bounds hold. Nothing moves here: this is about one set of places and velocities. -/
theorem Accepted.bounds {G m m₃ : ℝ} (hG : 0 < G) (hm : 0 < m) (hm₃ : 0 < m₃)
    {x y z u v w : V} (h : Accepted G m m₃ x y z u v w) :
    ‖z - x‖ ≤ reach G m m₃ x y z u v w ∧ ‖z - y‖ ≤ reach G m m₃ x y z u v w ∧
      ‖y - x‖ ≤ 2 * reach G m m₃ x y z u v w ∧ 0 < gap G m m₃ x y u v ∧
      gap G m m₃ x y u v ≤ ‖y - x‖ ∧ gap G m m₃ x y u v / 2 ≤ ‖z - x‖ ∧
      gap G m m₃ x y u v / 2 ≤ ‖z - y‖ := by
  obtain ⟨pos, near, low⟩ := the_energy_has_a_floor (G := G) hm hm₃ h.mirrored h.turning
  have calm := h.calm
  have s0 := h.spin_pos
  have hd := h.mirrored.same_distance.1
  unfold reach gap
  set s := spinSq m x y u v
  set E := energy G m m m₃ x y z u v w
  set r := ‖y - x‖
  set d := ‖z - x‖
  have d0 : 0 < d := by linarith
  have room : 0 < -E - G ^ 2 * m ^ 5 / (4 * s) := by linarith
  have far : d ≤ 2 * G * m * m₃ / (-E - G ^ 2 * m ^ 5 / (4 * s)) := by
    have floor := turning_energy_has_a_floor G m (√s) (r / 2) hm (Real.sqrt_pos.2 s0).ne'
      (by positivity)
    rw [Real.sq_sqrt s0.le] at floor
    have e₁ : s / (4 * m * (r / 2) ^ 2) = s / (m * r ^ 2) := by field_simp; norm_num
    have e₂ : G * m ^ 2 / (2 * (r / 2)) = G * m ^ 2 / r := by congr 1; ring
    rw [e₁, e₂] at floor
    rw [le_div_iff₀ room]
    have : -E - G ^ 2 * m ^ 5 / (4 * s) ≤ 2 * G * m * m₃ / d := by linarith
    rw [le_div_iff₀ d0] at this
    linarith
  have close : s / (G * m ^ 2 * (m + 4 * m₃)) ≤ r := by
    have E0 : E < 0 := by
      have : 0 ≤ G ^ 2 * m ^ 5 / (4 * s) := by positivity
      linarith
    have third : 2 * G * m * m₃ / d ≤ 4 * G * m * m₃ / r := by
      rw [div_le_div_iff₀ d0 pos]
      nlinarith [mul_le_mul_of_nonneg_left near (by positivity : 0 ≤ 2 * G * m * m₃)]
    have : s / (m * r ^ 2) ≤ (G * m ^ 2 + 4 * G * m * m₃) / r := by
      rw [add_div]; linarith
    rw [div_le_div_iff₀ (by positivity) pos] at this
    rw [div_le_iff₀ (by positivity)]
    have k : s * r ≤ (r * (G * m ^ 2 * (m + 4 * m₃))) * r := by linarith
    exact le_of_mul_le_mul_right k pos
  rw [hd]
  exact ⟨far, far, by linarith, by positivity, close, by linarith, by linarith⟩

/-- An accepted start is followed by states that are accepted too, with the same bounds. -/
theorem Newton.accepted {G m m₃ T : ℝ} (hm : 0 < m) (hm₃ : 0 < m₃) {x y z u v w : ℝ → V}
    (law : Newton G m m m₃ x y z u v w (Icc 0 T))
    (start : Accepted G m m₃ (x 0) (y 0) (z 0) (u 0) (v 0) (w 0)) : ∀ t ∈ Icc 0 T,
      Accepted G m m₃ (x t) (y t) (z t) (u t) (v t) (w t) ∧
      reach G m m₃ (x t) (y t) (z t) (u t) (v t) (w t)
        = reach G m m₃ (x 0) (y 0) (z 0) (u 0) (v 0) (w 0) ∧
      gap G m m₃ (x t) (y t) (u t) (v t) = gap G m m₃ (x 0) (y 0) (u 0) (v 0) := by
  intro t ht
  have e := the_energy_stays (by positivity) law t ht
  have s := the_spin_stays law start.mirrored t ht
  exact ⟨⟨law.mirrored start.mirrored t ht, by rw [s]; exact start.turning,
    by rw [e, s]; exact start.calm⟩, by unfold reach; rw [e, s], by unfold gap; rw [s]⟩

/-- **Accepted bodies stay together** for as long as they move by Newton's law, in any number of
directions. `S` is any stretch of time that begins at 0. -/
theorem mirrored_bodies_stay_together {G m m₃ : ℝ} (hG : 0 < G) (hm : 0 < m) (hm₃ : 0 < m₃)
    {x y z u v w : ℝ → V} {S : Set ℝ} (begins : 0 ∈ S) (forward : S ⊆ Ici 0)
    (unbroken : S.OrdConnected) (law : Newton G m m m₃ x y z u v w S)
    (start : Accepted G m m₃ (x 0) (y 0) (z 0) (u 0) (v 0) (w 0)) : ∀ t ∈ S,
      ‖z t - x t‖ ≤ reach G m m₃ (x 0) (y 0) (z 0) (u 0) (v 0) (w 0) ∧
      ‖z t - y t‖ ≤ reach G m m₃ (x 0) (y 0) (z 0) (u 0) (v 0) (w 0) ∧
      ‖y t - x t‖ ≤ 2 * reach G m m₃ (x 0) (y 0) (z 0) (u 0) (v 0) (w 0) ∧
      0 < gap G m m₃ (x 0) (y 0) (u 0) (v 0) ∧
      gap G m m₃ (x 0) (y 0) (u 0) (v 0) ≤ ‖y t - x t‖ ∧
      gap G m m₃ (x 0) (y 0) (u 0) (v 0) / 2 ≤ ‖z t - x t‖ ∧
      gap G m m₃ (x 0) (y 0) (u 0) (v 0) / 2 ≤ ‖z t - y t‖ := by
  intro t ht
  obtain ⟨now, same, same'⟩ := (law.mono (unbroken.out begins ht)).accepted hm hm₃ start t
    ⟨forward ht, le_rfl⟩
  have := now.bounds hG hm hm₃
  rwa [same, same'] at this

/-! ### It goes on -/

/-- If staying above `δ` so far always means being above `2 δ` now, then it stays above `2 δ`. -/
theorem never_gets_close {f : ℝ → ℝ} {δ : ℝ} (hδ : 0 < δ) (cont : ContinuousOn f (Ici 0))
    (start : 2 * δ ≤ f 0)
    (step : ∀ t ∈ Ici 0, (∀ s ∈ Icc 0 t, δ ≤ f s) → 2 * δ ≤ f t) : ∀ t ∈ Ici 0, 2 * δ ≤ f t := by
  intro t ht
  by_contra low
  rw [not_le] at low
  have c : ContinuousOn f (Icc 0 t) := cont.mono Icc_subset_Ici_self
  have part : IsCompact (Icc 0 t ∩ f ⁻¹' Iic (3 / 2 * δ)) :=
    isCompact_Icc.of_isClosed_subset (c.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Iic)
      inter_subset_left
  have some : (Icc 0 t ∩ f ⁻¹' Iic (3 / 2 * δ)).Nonempty := by
    by_contra none
    rw [not_nonempty_iff_eq_empty, eq_empty_iff_forall_notMem] at none
    refine absurd (step t ht fun s hs => ?_) (not_le.2 low)
    by_contra k
    exact none s ⟨hs, by rw [mem_preimage, mem_Iic]; linarith⟩
  obtain ⟨s, ⟨hs, below⟩, first⟩ := part.exists_isLeast some
  rw [mem_preimage, mem_Iic] at below
  obtain ⟨r, hr, at_r⟩ := intermediate_value_Icc' hs.1 (c.mono (Icc_subset_Icc_right hs.2))
    (show 3 / 2 * δ ∈ Icc (f s) (f 0) from ⟨below, by linarith⟩)
  have sr : s ≤ r := first ⟨⟨hr.1, hr.2.trans hs.2⟩, by rw [mem_preimage, mem_Iic]; exact at_r.le⟩
  have rs : r = s := le_antisymm hr.2 sr
  subst rs
  have := step r hs.1 fun q hq => by
    by_contra k
    have : r ≤ q := first ⟨⟨hq.1, hq.2.trans hs.2⟩, by rw [mem_preimage, mem_Iic]; linarith⟩
    rw [le_antisymm hq.2 this, at_r] at k
    linarith
  linarith

/-- **The motion goes on for ever.** Nothing comes close, so softened gravity, which surely has a
motion, is all the time the true one. -/
theorem mirrored_bodies_move_for_ever [CompleteSpace V] {G m m₃ : ℝ} (hG : 0 < G) (hm : 0 < m)
    (hm₃ : 0 < m₃) {x₀ y₀ z₀ u₀ v₀ w₀ : V} (start : Accepted G m m₃ x₀ y₀ z₀ u₀ v₀ w₀) :
    ∃ x y z u v w : ℝ → V,
      (x 0 = x₀ ∧ y 0 = y₀ ∧ z 0 = z₀ ∧ u 0 = u₀ ∧ v 0 = v₀ ∧ w 0 = w₀) ∧
      Newton G m m m₃ x y z u v w (Ici 0) := by
  obtain ⟨-, -, -, ρ0, b₁, b₂, b₃⟩ := start.bounds hG hm hm₃
  set ρ := gap G m m₃ x₀ y₀ u₀ v₀ with hρ
  obtain ⟨A, K, B, lip, bound, same⟩ := soft_gravity (V := V) (ρ / 4) (by positivity) G m m m₃
  obtain ⟨X, U, X0, U0, hX, hU⟩ :=
    smooth_force_has_motion_for_ever lip bound (x₀, y₀, z₀) (u₀, v₀, w₀)
  have cX : ContinuousOn X (Ici 0) := fun t ht => (hX t ht).continuousWithinAt
  let f : ℝ → ℝ := fun t =>
    min ‖(X t).2.1 - (X t).1‖ (min ‖(X t).2.2 - (X t).1‖ ‖(X t).2.2 - (X t).2.1‖)
  have newton : ∀ S ⊆ Ici (0 : ℝ), (∀ t ∈ S, ρ / 4 ≤ f t) →
      Newton G m m m₃ (fun t => (X t).1) (fun t => (X t).2.1) (fun t => (X t).2.2)
        (fun t => (U t).1) (fun t => (U t).2.1) (fun t => (U t).2.2) S := by
    intro S hS far
    have d₁ : ∀ {F : ℝ → V × V × V} {D : V × V × V} {t : ℝ}, HasDerivWithinAt F D S t →
        HasDerivWithinAt (fun t => (F t).1) D.1 S t := fun {F D t} h =>
      (ContinuousLinearMap.fst ℝ V (V × V)).hasFDerivAt.comp_hasDerivWithinAt t h
    have d₂ : ∀ {F : ℝ → V × V × V} {D : V × V × V} {t : ℝ}, HasDerivWithinAt F D S t →
        HasDerivWithinAt (fun t => (F t).2) D.2 S t := fun {F D t} h =>
      (ContinuousLinearMap.snd ℝ V (V × V)).hasFDerivAt.comp_hasDerivWithinAt t h
    have e₁ : ∀ {F : ℝ → V × V} {D : V × V} {t : ℝ}, HasDerivWithinAt F D S t →
        HasDerivWithinAt (fun t => (F t).1) D.1 S t := fun {F D t} h =>
      (ContinuousLinearMap.fst ℝ V V).hasFDerivAt.comp_hasDerivWithinAt t h
    have e₂ : ∀ {F : ℝ → V × V} {D : V × V} {t : ℝ}, HasDerivWithinAt F D S t →
        HasDerivWithinAt (fun t => (F t).2) D.2 S t := fun {F D t} h =>
      (ContinuousLinearMap.snd ℝ V V).hasFDerivAt.comp_hasDerivWithinAt t h
    have each : ∀ t ∈ S, ρ / 4 ≤ ‖(X t).2.1 - (X t).1‖ ∧ ρ / 4 ≤ ‖(X t).2.2 - (X t).1‖ ∧
        ρ / 4 ≤ ‖(X t).2.2 - (X t).2.1‖ := fun t ht => by
      simpa only [f, le_min_iff] using far t ht
    have place := fun t (ht : t ∈ S) => (hX t (hS ht)).mono hS
    have speed := fun t (ht : t ∈ S) => by
      have h := (hU t (hS ht)).mono hS
      obtain ⟨a, b, c⟩ := each t ht
      rw [show X t = ((X t).1, (X t).2.1, (X t).2.2) from rfl, same _ _ _ a b c] at h
      exact h
    have apart : ∀ a b : V, ρ / 4 ≤ ‖b - a‖ → a ≠ b := fun a b h k => by
      rw [k, sub_self, norm_zero] at h; linarith
    exact ⟨fun t ht => d₁ (place t ht), fun t ht => e₁ (d₂ (place t ht)),
      fun t ht => e₂ (d₂ (place t ht)), fun t ht => d₁ (speed t ht),
      fun t ht => e₁ (d₂ (speed t ht)), fun t ht => e₂ (d₂ (speed t ht)),
      fun t ht => ⟨apart _ _ (each t ht).1, apart _ _ (each t ht).2.1, apart _ _ (each t ht).2.2⟩⟩
  have cf : ContinuousOn f (Ici 0) :=
    (cX.snd.fst.sub cX.fst).norm.inf
      ((cX.snd.snd.sub cX.fst).norm.inf (cX.snd.snd.sub cX.snd.fst).norm)
  have far := never_gets_close (δ := ρ / 4) (by positivity) cf
    (by simp only [f, X0, le_min_iff]; exact ⟨by linarith, by linarith, by linarith⟩)
    (fun t ht sofar => by
      have := mirrored_bodies_stay_together hG hm hm₃ (left_mem_Icc.2 ht) Icc_subset_Ici_self
        ordConnected_Icc (newton (Icc 0 t) Icc_subset_Ici_self sofar)
        (by simpa only [X0, U0] using start) t (right_mem_Icc.2 ht)
      simp only [X0, U0, ← hρ] at this
      obtain ⟨-, -, -, -, b₁, b₂, b₃⟩ := this
      simp only [f, le_min_iff]
      exact ⟨by linarith, by linarith, by linarith⟩)
  exact ⟨_, _, _, _, _, _, ⟨by rw [X0], by rw [X0], by rw [X0], by rw [U0], by rw [U0],
    by rw [U0]⟩, newton (Ici 0) le_rfl fun t ht => by linarith [far t ht]⟩

/-! ### The whole claim -/

/-- **What "stays together" promises.** Three points in `n` directions of space start with masses
`m`, `m`, `m₃`, and the start is `Accepted`. Then a motion from it that obeys Newton's law goes on
for ever. And every motion from it, for as long as it lasts, keeps the third within `reach` of both
others, the equal two within twice that of each other, and all distances above a fixed size. -/
theorem stays_together_is_right {n : ℕ} {G m m₃ : ℝ} (hG : 0 < G) (hm : 0 < m) (hm₃ : 0 < m₃)
    {x₀ y₀ z₀ u₀ v₀ w₀ : EuclideanSpace ℝ (Fin n)} (start : Accepted G m m₃ x₀ y₀ z₀ u₀ v₀ w₀) :
    (∃ x y z u v w : ℝ → EuclideanSpace ℝ (Fin n),
      (x 0 = x₀ ∧ y 0 = y₀ ∧ z 0 = z₀ ∧ u 0 = u₀ ∧ v 0 = v₀ ∧ w 0 = w₀) ∧
      Newton G m m m₃ x y z u v w (Ici 0)) ∧
    ∀ (x y z u v w : ℝ → EuclideanSpace ℝ (Fin n)) (S : Set ℝ),
      0 ∈ S → S ⊆ Ici 0 → S.OrdConnected →
      (x 0 = x₀ ∧ y 0 = y₀ ∧ z 0 = z₀ ∧ u 0 = u₀ ∧ v 0 = v₀ ∧ w 0 = w₀) →
      Newton G m m m₃ x y z u v w S → ∀ t ∈ S,
        ‖z t - x t‖ ≤ reach G m m₃ x₀ y₀ z₀ u₀ v₀ w₀ ∧
        ‖z t - y t‖ ≤ reach G m m₃ x₀ y₀ z₀ u₀ v₀ w₀ ∧
        ‖y t - x t‖ ≤ 2 * reach G m m₃ x₀ y₀ z₀ u₀ v₀ w₀ ∧
        0 < gap G m m₃ x₀ y₀ u₀ v₀ ∧
        gap G m m₃ x₀ y₀ u₀ v₀ ≤ ‖y t - x t‖ ∧
        gap G m m₃ x₀ y₀ u₀ v₀ / 2 ≤ ‖z t - x t‖ ∧
        gap G m m₃ x₀ y₀ u₀ v₀ / 2 ≤ ‖z t - y t‖ := by
  refine ⟨mirrored_bodies_move_for_ever hG hm hm₃ start, ?_⟩
  rintro x y z u v w S begins forward unbroken ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ law
  exact mirrored_bodies_stay_together hG hm hm₃ begins forward unbroken law start

/-- Such starts exist. This is the one that `three_body_fates` runs, and its numbers: the third
never gets further than 96/65 from the others, and the equal two never closer than 4/5. -/
theorem an_accepted_start :
    let x₀ : EuclideanSpace ℝ (Fin 3) := !₂[1, 0, 0]
    let y₀ : EuclideanSpace ℝ (Fin 3) := !₂[-1, 0, 0]
    let z₀ : EuclideanSpace ℝ (Fin 3) := !₂[0, 0, 0]
    let u₀ : EuclideanSpace ℝ (Fin 3) := !₂[0, 1, 0]
    let v₀ : EuclideanSpace ℝ (Fin 3) := !₂[0, -1, 0]
    let w₀ : EuclideanSpace ℝ (Fin 3) := !₂[0, 0, 1 / 2]
    Accepted 1 1 1 x₀ y₀ z₀ u₀ v₀ w₀ ∧ reach 1 1 1 x₀ y₀ z₀ u₀ v₀ w₀ = 96 / 65 ∧
      gap 1 1 1 x₀ y₀ u₀ v₀ = 4 / 5 := by
  intro x₀ y₀ z₀ u₀ v₀ w₀
  have two : √((-1 - 1 : ℝ) ^ 2) = 2 := by rw [Real.sqrt_eq_iff_mul_self_eq] <;> norm_num
  have s : spinSq 1 x₀ y₀ u₀ v₀ = 4 := by
    simp only [spinSq, areaSq, x₀, y₀, u₀, v₀, PiLp.inner_apply, Fin.sum_univ_three]
    norm_num [Real.inner_apply]
  have E : energy 1 1 1 1 x₀ y₀ z₀ u₀ v₀ w₀ = -17 / 12 := by
    simp [energy, x₀, y₀, z₀, u₀, v₀, w₀, EuclideanSpace.norm_eq, Fin.sum_univ_three, two]
    norm_num [div_pow]
  refine ⟨⟨?_, by rw [s]; norm_num, by rw [s, E]; norm_num⟩, by unfold reach; rw [s, E]; norm_num,
    by unfold gap; rw [s]; norm_num⟩
  constructor <;>
    simp [x₀, y₀, z₀, u₀, v₀, w₀, PiLp.inner_apply, Fin.sum_univ_three]
