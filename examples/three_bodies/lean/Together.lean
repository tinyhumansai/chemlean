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

/-- The first two mirror each other, seen from the third. The arrow between the two, and the
speed at which it changes, are at right angles to the arrow from their middle to the third,
and to the speed at which that changes. These are the four equalities that `longest_reach`
checks. -/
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

/-- The motions over longer and longer times agree, so together they are one that goes on for
ever. -/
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

/-- **The mirror stays.** One turn `turn`, the same at all times, swaps the first two and leaves
the third where it is, seen from a point that starts at `centre` and moves evenly, at
`drift`. Doing it twice changes nothing. What it leaves alone is the axis: all that is made
from the place and the speed of the third at the start, seen from the middle of the two. -/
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
/-- The energy of turning, less the pull between the two, is never below a floor that the spin
sets. -/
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

/-- The square of a spin that is not 0 is above 0. -/
theorem spinSq_pos {m : ℝ} {x y u v : V} (turning : spinSq m x y u v ≠ 0) :
    0 < spinSq m x y u v :=
  lt_of_le_of_ne (by have := areaSq_nonneg (y - x) (v - u); unfold spinSq; positivity)
    turning.symm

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

/-- The energy of turning is at most the energy and all the pulls, and those grow only as 1 over the
distance of the pair. -/
theorem the_energy_is_high_up_close {G m m₃ : ℝ} (hG : 0 < G) (hm : 0 < m) (hm₃ : 0 < m₃)
    {x y z u v w : V} (h : Mirrored x y z u v w) (turning : spinSq m x y u v ≠ 0) :
    0 < ‖y - x‖ ∧ ‖y - x‖ ≤ 2 * ‖z - x‖ ∧ spinSq m x y u v / (m * ‖y - x‖ ^ 2)
      ≤ energy G m m m₃ x y z u v w + G * m * (m + 4 * m₃) / ‖y - x‖ := by
  obtain ⟨pos, near, low⟩ := the_energy_has_a_floor (G := G) hm hm₃ h turning
  refine ⟨pos, near, ?_⟩
  have third : 2 * G * m * m₃ / ‖z - x‖ ≤ 4 * G * m * m₃ / ‖y - x‖ := by
    rw [div_le_div_iff₀ (by linarith) pos]
    nlinarith [mul_le_mul_of_nonneg_left near (by positivity : 0 ≤ 2 * G * m * m₃)]
  have : G * m * (m + 4 * m₃) / ‖y - x‖ = G * m ^ 2 / ‖y - x‖ + 4 * G * m * m₃ / ‖y - x‖ := by ring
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
  have s0 := spinSq_pos h.turning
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

/-- If no motion from a start ever brings two closer than `ρ`, then there is one that goes on for
ever. Softened gravity surely has a motion, and it is the true one, as nothing comes close. -/
theorem a_motion_goes_on [CompleteSpace V] {G m₁ m₂ m₃ ρ : ℝ} (ρ0 : 0 < ρ)
    {x₀ y₀ z₀ u₀ v₀ w₀ : V}
    (start : ρ ≤ ‖y₀ - x₀‖ ∧ ρ ≤ ‖z₀ - x₀‖ ∧ ρ ≤ ‖z₀ - y₀‖)
    (never : ∀ (x y z u v w : ℝ → V) (T : ℝ), 0 ≤ T →
      (x 0 = x₀ ∧ y 0 = y₀ ∧ z 0 = z₀ ∧ u 0 = u₀ ∧ v 0 = v₀ ∧ w 0 = w₀) →
      Newton G m₁ m₂ m₃ x y z u v w (Icc 0 T) →
      ρ ≤ ‖y T - x T‖ ∧ ρ ≤ ‖z T - x T‖ ∧ ρ ≤ ‖z T - y T‖) :
    ∃ x y z u v w : ℝ → V,
      (x 0 = x₀ ∧ y 0 = y₀ ∧ z 0 = z₀ ∧ u 0 = u₀ ∧ v 0 = v₀ ∧ w 0 = w₀) ∧
      Newton G m₁ m₂ m₃ x y z u v w (Ici 0) := by
  obtain ⟨A, K, B, lip, bound, same⟩ := soft_gravity (V := V) (ρ / 2) (by positivity) G m₁ m₂ m₃
  obtain ⟨X, U, X0, U0, hX, hU⟩ :=
    smooth_force_has_motion_for_ever lip bound (x₀, y₀, z₀) (u₀, v₀, w₀)
  have cX : ContinuousOn X (Ici 0) := fun t ht => (hX t ht).continuousWithinAt
  let f : ℝ → ℝ := fun t =>
    min ‖(X t).2.1 - (X t).1‖ (min ‖(X t).2.2 - (X t).1‖ ‖(X t).2.2 - (X t).2.1‖)
  have newton : ∀ S ⊆ Ici (0 : ℝ), (∀ t ∈ S, ρ / 2 ≤ f t) →
      Newton G m₁ m₂ m₃ (fun t => (X t).1) (fun t => (X t).2.1) (fun t => (X t).2.2)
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
    have each : ∀ t ∈ S, ρ / 2 ≤ ‖(X t).2.1 - (X t).1‖ ∧ ρ / 2 ≤ ‖(X t).2.2 - (X t).1‖ ∧
        ρ / 2 ≤ ‖(X t).2.2 - (X t).2.1‖ := fun t ht => by
      simpa only [f, le_min_iff] using far t ht
    have place := fun t (ht : t ∈ S) => (hX t (hS ht)).mono hS
    have speed := fun t (ht : t ∈ S) => by
      have h := (hU t (hS ht)).mono hS
      obtain ⟨a, b, c⟩ := each t ht
      rw [show X t = ((X t).1, (X t).2.1, (X t).2.2) from rfl, same _ _ _ a b c] at h
      exact h
    have apart : ∀ a b : V, ρ / 2 ≤ ‖b - a‖ → a ≠ b := fun a b h k => by
      rw [k, sub_self, norm_zero] at h; linarith
    exact ⟨fun t ht => d₁ (place t ht), fun t ht => e₁ (d₂ (place t ht)),
      fun t ht => e₂ (d₂ (place t ht)), fun t ht => d₁ (speed t ht),
      fun t ht => e₁ (d₂ (speed t ht)), fun t ht => e₂ (d₂ (speed t ht)),
      fun t ht => ⟨apart _ _ (each t ht).1, apart _ _ (each t ht).2.1, apart _ _ (each t ht).2.2⟩⟩
  have cf : ContinuousOn f (Ici 0) :=
    (cX.snd.fst.sub cX.fst).norm.inf
      ((cX.snd.snd.sub cX.fst).norm.inf (cX.snd.snd.sub cX.snd.fst).norm)
  have far := never_gets_close (δ := ρ / 2) (by positivity) cf
    (by rw [mul_div_cancel₀ _ two_ne_zero]; simpa only [f, X0, le_min_iff] using start)
    (fun t ht sofar => by
      have := never _ _ _ _ _ _ t ht (by simp [X0, U0])
        (newton (Icc 0 t) Icc_subset_Ici_self sofar)
      rw [mul_div_cancel₀ _ two_ne_zero]
      simpa only [f, le_min_iff] using this)
  exact ⟨_, _, _, _, _, _, ⟨by rw [X0], by rw [X0], by rw [X0], by rw [U0], by rw [U0],
    by rw [U0]⟩, newton (Ici 0) le_rfl fun t ht => by linarith [far t ht]⟩

/-- With the mirror, one least distance does for all motions of the same spin with energies up to
`B`. -/
theorem mirrored_bodies_keep_apart {G m m₃ s : ℝ} (hG : 0 < G) (hm : 0 < m) (hm₃ : 0 < m₃)
    (s0 : 0 < s) (B : ℝ) : ∃ ρ > 0, ∀ x y z u v w : V, Mirrored x y z u v w →
      spinSq m x y u v = s → energy G m m m₃ x y z u v w ≤ B →
      ρ ≤ ‖y - x‖ ∧ ρ ≤ ‖z - x‖ ∧ ρ ≤ ‖z - y‖ := by
  set P := G * m * (m + 4 * m₃) with hP
  have P0 : 0 < P := by positivity
  set ρ := min 1 (s / (m * (|B| + P))) with hρ
  have ρ0 : 0 < ρ := lt_min one_pos (by positivity)
  refine ⟨ρ / 2, half_pos ρ0, fun x y z u v w h hs hE => ?_⟩
  obtain ⟨pos, near, low⟩ := the_energy_is_high_up_close hG hm hm₃ h (hs ▸ s0.ne')
  rw [hs, ← hP] at low
  have far : ρ ≤ ‖y - x‖ := by
    rcases le_total 1 ‖y - x‖ with big | small
    · exact (min_le_left _ _).trans big
    · refine (min_le_right _ _).trans ?_
      have low' : s / (m * ‖y - x‖ ^ 2) ≤ |B| + P / ‖y - x‖ :=
        low.trans (by linarith [le_abs_self B])
      rw [div_le_iff₀ (by positivity)] at low' ⊢
      have e : (|B| + P / ‖y - x‖) * (m * ‖y - x‖ ^ 2)
          = m * (|B| * ‖y - x‖ + P) * ‖y - x‖ := by field_simp
      rw [e] at low'
      have : |B| * ‖y - x‖ ≤ |B| := mul_le_of_le_one_right (abs_nonneg B) small
      nlinarith [mul_le_mul_of_nonneg_left this (mul_pos hm pos).le]
  rw [h.same_distance.1]
  exact ⟨by linarith, by linarith, by linarith⟩

/-- **With the mirror and some spin nothing collides, whatever the energy**, and the motion goes
on for ever. -/
theorem mirrored_bodies_move_for_ever [CompleteSpace V] {G m m₃ : ℝ} (hG : 0 < G) (hm : 0 < m)
    (hm₃ : 0 < m₃) {x₀ y₀ z₀ u₀ v₀ w₀ : V} (mirror : Mirrored x₀ y₀ z₀ u₀ v₀ w₀)
    (turning : spinSq m x₀ y₀ u₀ v₀ ≠ 0) :
    ∃ x y z u v w : ℝ → V,
      (x 0 = x₀ ∧ y 0 = y₀ ∧ z 0 = z₀ ∧ u 0 = u₀ ∧ v 0 = v₀ ∧ w 0 = w₀) ∧
      Newton G m m m₃ x y z u v w (Ici 0) := by
  set E := energy G m m m₃ x₀ y₀ z₀ u₀ v₀ w₀ with hE
  obtain ⟨ρ, ρ0, key⟩ := mirrored_bodies_keep_apart (V := V) hG hm hm₃ (spinSq_pos turning) |E|
  refine a_motion_goes_on ρ0 (key _ _ _ _ _ _ mirror rfl (le_abs_self E)) ?_
  rintro x y z u v w T hT ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩ law
  have end_ : T ∈ Icc 0 T := ⟨hT, le_rfl⟩
  exact key _ _ _ _ _ _ (law.mirrored mirror T end_) (the_spin_stays law mirror T end_)
    ((the_energy_stays (by positivity) law T end_).trans_le (le_abs_self E))

/-- **With an energy below 0 the equal two never part**, even where `Accepted` fails. Only the third
can leave. -/
theorem a_mirrored_pair_never_parts {G m m₃ : ℝ} (hG : 0 < G) (hm : 0 < m) (hm₃ : 0 < m₃)
    {x y z u v w : ℝ → V} {S : Set ℝ} (begins : 0 ∈ S) (forward : S ⊆ Ici 0)
    (unbroken : S.OrdConnected) (law : Newton G m m m₃ x y z u v w S)
    (mirror : Mirrored (x 0) (y 0) (z 0) (u 0) (v 0) (w 0))
    (turning : spinSq m (x 0) (y 0) (u 0) (v 0) ≠ 0)
    (bound : energy G m m m₃ (x 0) (y 0) (z 0) (u 0) (v 0) (w 0) < 0) : ∀ t ∈ S,
      gap G m m₃ (x 0) (y 0) (u 0) (v 0) ≤ ‖y t - x t‖ ∧
      ‖y t - x t‖ ≤ G * m * (m + 4 * m₃) /
        -energy G m m m₃ (x 0) (y 0) (z 0) (u 0) (v 0) (w 0) := by
  intro t ht
  have law' := law.mono (unbroken.out begins ht)
  have end_ : t ∈ Icc 0 t := ⟨forward ht, le_rfl⟩
  have s := the_spin_stays law' mirror t end_
  obtain ⟨pos, near, low⟩ := the_energy_is_high_up_close hG hm hm₃ (law'.mirrored mirror t end_)
    (by rw [s]; exact turning)
  rw [s, the_energy_stays (by positivity) law' t end_] at low
  have s0 : 0 < spinSq m (x 0) (y 0) (u 0) (v 0) := spinSq_pos turning
  constructor
  · unfold gap
    have : spinSq m (x 0) (y 0) (u 0) (v 0) / (m * ‖y t - x t‖ ^ 2)
        ≤ G * m * (m + 4 * m₃) / ‖y t - x t‖ := by linarith
    rw [div_le_div_iff₀ (by positivity) pos] at this
    rw [div_le_iff₀ (by positivity)]
    refine le_of_mul_le_mul_right ?_ pos
    linarith
  · have : 0 < spinSq m (x 0) (y 0) (u 0) (v 0) / (m * ‖y t - x t‖ ^ 2) := by positivity
    rw [le_div_iff₀ (by linarith), ← le_div_iff₀' pos]
    linarith

/-- **A third that rests in the middle of the two stays there** (Euler's motion), for every energy
below 0. So the three stay together, though `Accepted` can fail. -/
theorem a_third_at_rest_in_the_middle_stays {G m m₃ : ℝ} (hG : 0 < G) (hm : 0 < m)
    (hm₃ : 0 < m₃) {x y z u v w : ℝ → V} {S : Set ℝ} (begins : 0 ∈ S) (forward : S ⊆ Ici 0)
    (unbroken : S.OrdConnected) (law : Newton G m m m₃ x y z u v w S)
    (middle : (2 : ℝ) • z 0 - x 0 - y 0 = 0) (rest : (2 : ℝ) • w 0 - u 0 - v 0 = 0)
    (turning : spinSq m (x 0) (y 0) (u 0) (v 0) ≠ 0)
    (bound : energy G m m m₃ (x 0) (y 0) (z 0) (u 0) (v 0) (w 0) < 0) : ∀ t ∈ S,
      (2 : ℝ) • z t - x t - y t = 0 ∧
      ‖z t - x t‖ = ‖y t - x t‖ / 2 ∧ ‖z t - y t‖ = ‖y t - x t‖ / 2 ∧
      gap G m m₃ (x 0) (y 0) (u 0) (v 0) ≤ ‖y t - x t‖ ∧
      ‖y t - x t‖ ≤ G * m * (m + 4 * m₃) /
        -energy G m m m₃ (x 0) (y 0) (z 0) (u 0) (v 0) (w 0) := by
  intro t ht
  have mirror : Mirrored (x 0) (y 0) (z 0) (u 0) (v 0) (w 0) := by
    constructor <;> simp [middle, rest]
  obtain ⟨low, high⟩ := a_mirrored_pair_never_parts hG hm hm₃ begins forward unbroken law mirror
    turning bound t ht
  have law' := law.mono (unbroken.out begins ht)
  obtain ⟨turn, c, e, twice, axis, kept⟩ := the_mirror_stays law' mirror
  obtain ⟨hx, hz, -, -⟩ := kept t ⟨forward ht, le_rfl⟩
  have zero : ∀ a, turn a = a → a = 0 := fun a ha => by
    have := (axis a).1 ha
    simpa [middle, rest] using this
  have hy : turn (y t - (c + t • e)) = x t - (c + t • e) := by rw [← hx, twice]
  have mid : (2 : ℝ) • z t - x t - y t = 0 := by
    apply zero
    have : (2 : ℝ) • z t - x t - y t = (2 : ℝ) • (z t - (c + t • e)) - (x t - (c + t • e))
        - (y t - (c + t • e)) := by module
    rw [this, map_sub, map_sub, map_smul, hx, hy, hz]; abel
  have half : z t - x t = (1 / 2 : ℝ) • (y t - x t) := by
    have : z t - x t = (1 / 2 : ℝ) • ((2 : ℝ) • z t - x t - y t) + (1 / 2 : ℝ) • (y t - x t) := by
      module
    rw [this, mid, smul_zero, zero_add]
  have d : ‖z t - x t‖ = ‖y t - x t‖ / 2 := by
    rw [half, norm_smul, Real.norm_of_nonneg (by norm_num)]; ring
  exact ⟨mid, d, by rw [(law'.mirrored mirror t ⟨forward ht, le_rfl⟩).same_distance.1, d],
    low, high⟩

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
  refine ⟨mirrored_bodies_move_for_ever hG hm hm₃ start.mirrored start.turning, ?_⟩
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

/-! ### Motions that repeat -/

/-- Turn a motion, and let it all drift evenly. The result obeys Newton's law too. -/
theorem Newton.moved {G m₁ m₂ m₃ : ℝ} {x y z u v w : ℝ → V} {S : Set ℝ}
    (h : Newton G m₁ m₂ m₃ x y z u v w S) (σ : V ≃ₗᵢ[ℝ] V) (p e : V) :
    Newton G m₁ m₂ m₃ (fun t => (p + t • e) + σ (x t)) (fun t => (p + t • e) + σ (y t))
      (fun t => (p + t • e) + σ (z t)) (fun t => e + σ (u t)) (fun t => e + σ (v t))
      (fun t => e + σ (w t)) S := by
  have line : ∀ t, HasDerivWithinAt (fun t : ℝ => p + t • e) e S t := fun t => by
    simpa using (((hasDerivAt_id t).smul_const e).const_add p).hasDerivWithinAt
  have place : ∀ {f : ℝ → V} {f' : V} {t : ℝ}, HasDerivWithinAt f f' S t →
      HasDerivWithinAt (fun t => (p + t • e) + σ (f t)) (e + σ f') S t :=
    fun {f f' t} hf => (line t).add
      (σ.toContinuousLinearEquiv.hasFDerivAt.comp_hasDerivWithinAt t hf)
  have speed : ∀ {f : ℝ → V} {f' : V} {t : ℝ}, HasDerivWithinAt f f' S t →
      HasDerivWithinAt (fun t => e + σ (f t)) (σ f') S t :=
    fun {f f' t} hf =>
      (σ.toContinuousLinearEquiv.hasFDerivAt.comp_hasDerivWithinAt t hf).const_add e
  have turn : ∀ (m : ℝ) (o a b : V), pull G m (o + σ a) (o + σ b) = σ (pull G m a b) :=
    fun m o a b => by
      unfold pull
      rw [add_sub_add_left_eq_sub, ← map_sub, σ.norm_map, map_smul]
  have ne : ∀ {a b o : V}, a ≠ b → o + σ a ≠ o + σ b := fun {a b o} hab k =>
    hab (σ.injective (add_left_cancel k))
  refine ⟨fun t ht => place (h.place₁ t ht), fun t ht => place (h.place₂ t ht),
    fun t ht => place (h.place₃ t ht), ?_, ?_, ?_, fun t ht => ?_⟩
  · intro t ht
    rw [turn, turn, ← map_add]
    exact speed (h.speed₁ t ht)
  · intro t ht
    rw [turn, turn, ← map_add]
    exact speed (h.speed₂ t ht)
  · intro t ht
    rw [turn, turn, ← map_add]
    exact speed (h.speed₃ t ht)
  · obtain ⟨a, b, c⟩ := h.apart t ht
    exact ⟨ne a, ne b, ne c⟩

/-- A motion seen from a later time on. -/
theorem Newton.later {G m₁ m₂ m₃ T : ℝ} {x y z u v w : ℝ → V} {S R : Set ℝ}
    (h : Newton G m₁ m₂ m₃ x y z u v w S) (sub : ∀ t ∈ R, T + t ∈ S) :
    Newton G m₁ m₂ m₃ (fun t => x (T + t)) (fun t => y (T + t)) (fun t => z (T + t))
      (fun t => u (T + t)) (fun t => v (T + t)) (fun t => w (T + t)) R := by
  have go : ∀ {f : ℝ → V} {f' : V} {t : ℝ}, HasDerivWithinAt f f' S (T + t) →
      HasDerivWithinAt (fun t => f (T + t)) f' R t := fun {f f' t} hf => by
    have := hf.scomp t ((hasDerivAt_id t).const_add T).hasDerivWithinAt (t' := S)
      (fun s hs => sub s hs)
    simpa [Function.comp_def] using this
  exact ⟨fun t ht => go (h.place₁ _ (sub t ht)), fun t ht => go (h.place₂ _ (sub t ht)),
    fun t ht => go (h.place₃ _ (sub t ht)), fun t ht => go (h.speed₁ _ (sub t ht)),
    fun t ht => go (h.speed₂ _ (sub t ht)), fun t ht => go (h.speed₃ _ (sub t ht)),
    fun t ht => h.apart _ (sub t ht)⟩

/-- A motion run backwards obeys Newton's law too. -/
theorem Newton.backwards {G m₁ m₂ m₃ T : ℝ} {x y z u v w : ℝ → V}
    (h : Newton G m₁ m₂ m₃ x y z u v w (Icc 0 T)) :
    Newton G m₁ m₂ m₃ (fun t => x (T - t)) (fun t => y (T - t)) (fun t => z (T - t))
      (fun t => -u (T - t)) (fun t => -v (T - t)) (fun t => -w (T - t)) (Icc 0 T) := by
  have sub : ∀ t ∈ Icc 0 T, T - t ∈ Icc 0 T := fun t ht => ⟨by linarith [ht.2], by linarith [ht.1]⟩
  have go : ∀ {f : ℝ → V} {f' : V} {t : ℝ}, HasDerivWithinAt f f' (Icc 0 T) (T - t) →
      HasDerivWithinAt (fun t => f (T - t)) (-f') (Icc 0 T) t := fun {f f' t} hf => by
    have := hf.scomp t ((hasDerivAt_id t).const_sub T).hasDerivWithinAt (t' := Icc 0 T)
      (fun s hs => sub s hs)
    simpa [Function.comp_def] using this
  have go' : ∀ {f : ℝ → V} {f' : V} {t : ℝ}, HasDerivWithinAt f f' (Icc 0 T) (T - t) →
      HasDerivWithinAt (fun t => -f (T - t)) f' (Icc 0 T) t := fun {f f' t} hf => by
    exact (go hf).neg.congr_deriv (neg_neg _)
  exact ⟨fun t ht => go (h.place₁ _ (sub t ht)), fun t ht => go (h.place₂ _ (sub t ht)),
    fun t ht => go (h.place₃ _ (sub t ht)), fun t ht => go' (h.speed₁ _ (sub t ht)),
    fun t ht => go' (h.speed₂ _ (sub t ht)), fun t ht => go' (h.speed₃ _ (sub t ht)),
    fun t ht => h.apart _ (sub t ht)⟩

/-- If two motions start alike up to a turn and a drift, then they stay alike. -/
theorem same_shape_same_motion {G m₁ m₂ m₃ : ℝ} {x y z u v w x' y' z' u' v' w' : ℝ → V}
    {S : Set ℝ} (begins : 0 ∈ S) (forward : S ⊆ Ici 0) (unbroken : S.OrdConnected)
    (h : Newton G m₁ m₂ m₃ x y z u v w S) (h' : Newton G m₁ m₂ m₃ x' y' z' u' v' w' S)
    (σ : V ≃ₗᵢ[ℝ] V) (hy : y' 0 - x' 0 = σ (y 0 - x 0)) (hz : z' 0 - x' 0 = σ (z 0 - x 0))
    (hv : v' 0 - u' 0 = σ (v 0 - u 0)) (hw : w' 0 - u' 0 = σ (w 0 - u 0)) : ∀ t ∈ S,
      y' t - x' t = σ (y t - x t) ∧ z' t - x' t = σ (z t - x t) ∧
      v' t - u' t = σ (v t - u t) ∧ w' t - u' t = σ (w t - u t) := by
  have one : ∀ {a b a' b' : V}, b' - a' = σ (b - a) → b' = a' - σ a + σ b := fun {a b a' b'} k => by
    rw [map_sub] at k; rw [← sub_add_cancel b' a', k]; abel
  have key := a_start_has_one_motion begins forward unbroken h'
    (h.moved σ (x' 0 - σ (x 0)) (u' 0 - σ (u 0)))
    (by simp) (by simpa using one hy) (by simpa using one hz) (by simp) (one hv) (one hw)
  intro t ht
  obtain ⟨⟨a, b, c⟩, d, e, f⟩ := key t ht
  simp only [map_sub]
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [a, b]; abel
  · rw [a, c]; abel
  · rw [d, e]; abel
  · rw [d, f]; abel

/-- **A motion that repeats itself stays together.** If at some time `T` the three are placed and
move as at the start, up to a turn and a drift, then no distance is ever one that was not
seen by `T`. -/
theorem a_motion_that_repeats_stays {G m₁ m₂ m₃ T : ℝ} (hT : 0 < T) {x y z u v w : ℝ → V}
    (law : Newton G m₁ m₂ m₃ x y z u v w (Ici 0)) (σ : V ≃ₗᵢ[ℝ] V)
    (hy : y T - x T = σ (y 0 - x 0)) (hz : z T - x T = σ (z 0 - x 0))
    (hv : v T - u T = σ (v 0 - u 0)) (hw : w T - u T = σ (w 0 - u 0)) :
    ∀ t ∈ Ici 0, ∃ s ∈ Icc 0 T, ‖y t - x t‖ = ‖y s - x s‖ ∧ ‖z t - x t‖ = ‖z s - x s‖ ∧
      ‖z t - y t‖ = ‖z s - y s‖ := by
  have again := same_shape_same_motion (mem_Ici.2 le_rfl) le_rfl ordConnected_Ici law
    (law.later (T := T) (R := Ici 0) fun t ht => add_nonneg hT.le ht) σ
    (by simpa using hy) (by simpa using hz) (by simpa using hv) (by simpa using hw)
  have step : ∀ t ∈ Ici (0 : ℝ), ‖y (T + t) - x (T + t)‖ = ‖y t - x t‖ ∧
      ‖z (T + t) - x (T + t)‖ = ‖z t - x t‖ ∧ ‖z (T + t) - y (T + t)‖ = ‖z t - y t‖ := by
    intro t ht
    obtain ⟨a, b, -, -⟩ := again t ht
    have c : z (T + t) - y (T + t) = σ (z t - y t) := by
      rw [← sub_sub_sub_cancel_right _ _ (x (T + t)), a, b, ← map_sub, sub_sub_sub_cancel_right]
    exact ⟨by rw [a, σ.norm_map], by rw [b, σ.norm_map], by rw [c, σ.norm_map]⟩
  have many : ∀ n : ℕ, ∀ t ∈ Icc (0 : ℝ) (n * T + T), ∃ s ∈ Icc 0 T, ‖y t - x t‖ = ‖y s - x s‖ ∧
      ‖z t - x t‖ = ‖z s - x s‖ ∧ ‖z t - y t‖ = ‖z s - y s‖ := by
    intro n
    induction n with
    | zero => intro t ht; exact ⟨t, by simpa using ht, rfl, rfl, rfl⟩
    | succ n ih =>
      intro t ht
      rcases le_total t T with small | big
      · exact ⟨t, ⟨ht.1, small⟩, rfl, rfl, rfl⟩
      · obtain ⟨s, hs, a, b, c⟩ := ih (t - T)
          ⟨by linarith, by have := ht.2; push_cast at this; linarith⟩
        obtain ⟨a', b', c'⟩ := step (t - T) (sub_nonneg.2 big)
        rw [add_sub_cancel] at a' b' c'
        exact ⟨s, hs, a'.trans a, b'.trans b, c'.trans c⟩
  intro t ht
  obtain ⟨n, hn⟩ := exists_nat_ge (t / T)
  rw [div_le_iff₀ hT] at hn
  exact many n t ⟨ht, by linarith⟩

/-- **One quarter of a swing is enough.** The third starts in the middle of the mirrored two,
when they move straight across the line between them. At `τ` they do so again, at the very
moment at which the third rests above them. Then the motion repeats after `4 τ`, up to a
turn, and its distances after `2 τ`. -/
theorem a_swing_that_comes_to_rest_stays {G m m₃ τ : ℝ} (hτ : 0 < τ) {x y z u v w : ℝ → V}
    (law : Newton G m m m₃ x y z u v w (Ici 0))
    (mirror : Mirrored (x 0) (y 0) (z 0) (u 0) (v 0) (w 0))
    (across : ⟪y 0 - x 0, v 0 - u 0⟫ = 0) (middle : (2 : ℝ) • z 0 - x 0 - y 0 = 0)
    (across' : ⟪y τ - x τ, v τ - u τ⟫ = 0) (rest : (2 : ℝ) • w τ - u τ - v τ = 0) :
    ∀ t ∈ Ici 0, ∃ s ∈ Icc 0 (2 * τ), ‖y t - x t‖ = ‖y s - x s‖ ∧ ‖z t - x t‖ = ‖z s - x s‖ ∧
      ‖z t - y t‖ = ‖z s - y s‖ := by
  have τm : τ ∈ Icc 0 τ := ⟨hτ.le, le_rfl⟩
  have law' := law.mono (R := Icc 0 τ) Icc_subset_Ici_self
  have now := law'.mirrored mirror τ τm
  -- The half of the two that comes after the rest is the half before it, run backwards.
  have thirds : ∀ a b c : V, c - a = (1 / 2 : ℝ) • ((2 : ℝ) • c - a - b) + (1 / 2 : ℝ) • (b - a) :=
    fun a b c => by module
  set σ := (ℝ ∙ (v τ - u τ))ᗮ.reflection with hσ
  have keep : ∀ a : V, ⟪v τ - u τ, a⟫ = 0 → σ a = a := fun a ha =>
    (Submodule.reflection_eq_self_iff a).2 (Submodule.mem_orthogonal_singleton_iff_inner_right.2 ha)
  have flip : σ (v τ - u τ) = -(v τ - u τ) :=
    Submodule.reflection_orthogonalComplement_singleton_eq_neg _
  have s₁ : σ (y τ - x τ) = y τ - x τ := keep _ (by rw [real_inner_comm]; exact across')
  have back := same_shape_same_motion (left_mem_Icc.2 hτ.le) Icc_subset_Ici_self ordConnected_Icc
    law'.backwards (law.later (T := τ) (R := Icc 0 τ) fun t ht => add_nonneg hτ.le ht.1) σ
    (by simpa using s₁.symm)
    (by simp only [add_zero, sub_zero]
        rw [thirds (x τ) (y τ) (z τ), map_add, map_smul, map_smul, s₁, keep _ now.speed_place])
    (by simp only [add_zero, sub_zero]
        rw [neg_sub_neg, ← neg_sub (v τ) (u τ), map_neg, flip, neg_neg])
    (by simp only [add_zero, sub_zero]
        rw [neg_sub_neg, ← neg_sub (w τ) (u τ), thirds (u τ) (v τ) (w τ), rest, smul_zero, zero_add,
          map_neg, map_smul, flip, smul_neg, neg_neg])
  obtain ⟨b₁, b₂, b₃, b₄⟩ := back τ τm
  simp only [sub_self, ← two_mul] at b₁ b₂ b₃ b₄
  -- At the start, running backwards is the same as a turn.
  set κ := (ℝ ∙ (y 0 - x 0)).reflection with hκ
  have k₁ : κ (y 0 - x 0) = y 0 - x 0 := Submodule.reflection_mem_subspace_eq_self
    (Submodule.mem_span_singleton_self _)
  have neg : ∀ a : V, ⟪y 0 - x 0, a⟫ = 0 → κ a = -a := fun a ha =>
    Submodule.reflection_mem_subspace_orthogonalComplement_eq_neg
      (Submodule.mem_orthogonal_singleton_iff_inner_right.2 ha)
  refine a_motion_that_repeats_stays (by positivity) law (κ.trans σ) ?_ ?_ ?_ ?_
  · rw [b₁]; simp [k₁]
  · rw [b₂, thirds (x 0) (y 0) (z 0), middle, smul_zero, zero_add]; simp [k₁]
  · rw [b₃, neg_sub_neg, LinearIsometryEquiv.trans_apply, neg _ across, neg_sub]
  · rw [b₄, neg_sub_neg, LinearIsometryEquiv.trans_apply, neg, neg_sub]
    rw [thirds (u 0) (v 0) (w 0), inner_add_right, real_inner_smul_right, real_inner_smul_right,
      mirror.place_speed, across]
    simp

/-- **A row that comes back stays together**, for any three masses. All three are on one line at the
start, and move straight across it. At `τ` they do so again. Then the motion repeats after `2 τ`,
up to a turn. Seen with time running backwards each such moment looks like its own mirror image. -/
theorem a_row_that_comes_back_stays {G m₁ m₂ m₃ τ : ℝ} (hτ : 0 < τ) {x y z u v w : ℝ → V}
    (law : Newton G m₁ m₂ m₃ x y z u v w (Ici 0)) {k k' : ℝ}
    (row : z 0 - x 0 = k • (y 0 - x 0)) (across : ⟪y 0 - x 0, v 0 - u 0⟫ = 0)
    (across' : ⟪y 0 - x 0, w 0 - u 0⟫ = 0)
    (row' : z τ - x τ = k' • (y τ - x τ)) (then_ : ⟪y τ - x τ, v τ - u τ⟫ = 0)
    (then' : ⟪y τ - x τ, w τ - u τ⟫ = 0) :
    ∀ t ∈ Ici 0, ∃ s ∈ Icc 0 (2 * τ), ‖y t - x t‖ = ‖y s - x s‖ ∧ ‖z t - x t‖ = ‖z s - x s‖ ∧
      ‖z t - y t‖ = ‖z s - y s‖ := by
  have law' := law.mono (R := Icc 0 τ) Icc_subset_Ici_self
  have keep : ∀ a : V, (ℝ ∙ a).reflection a = a := fun a =>
    Submodule.reflection_mem_subspace_eq_self (Submodule.mem_span_singleton_self _)
  have flip : ∀ a b : V, ⟪a, b⟫ = 0 → (ℝ ∙ a).reflection b = -b := fun a b h =>
    Submodule.reflection_mem_subspace_orthogonalComplement_eq_neg
      (Submodule.mem_orthogonal_singleton_iff_inner_right.2 h)
  set σ := (ℝ ∙ (y τ - x τ)).reflection with hσ
  have back := same_shape_same_motion (left_mem_Icc.2 hτ.le) Icc_subset_Ici_self ordConnected_Icc
    law'.backwards (law.later (T := τ) (R := Icc 0 τ) fun t ht => add_nonneg hτ.le ht.1) σ
    (by simp only [add_zero, sub_zero]; exact (keep _).symm)
    (by simp only [add_zero, sub_zero]; rw [row', map_smul, keep])
    (by simp only [add_zero, sub_zero]
        rw [neg_sub_neg, ← neg_sub (v τ) (u τ), map_neg, flip _ _ then_, neg_neg])
    (by simp only [add_zero, sub_zero]
        rw [neg_sub_neg, ← neg_sub (w τ) (u τ), map_neg, flip _ _ then', neg_neg])
  obtain ⟨b₁, b₂, b₃, b₄⟩ := back τ ⟨hτ.le, le_rfl⟩
  simp only [sub_self, ← two_mul] at b₁ b₂ b₃ b₄
  set κ := (ℝ ∙ (y 0 - x 0)).reflection with hκ
  refine a_motion_that_repeats_stays (by positivity) law (κ.trans σ) ?_ ?_ ?_ ?_
  · rw [b₁, LinearIsometryEquiv.trans_apply, keep]
  · rw [b₂, LinearIsometryEquiv.trans_apply, row, map_smul κ, keep]
  · rw [b₃, neg_sub_neg, LinearIsometryEquiv.trans_apply, flip _ _ across, neg_sub]
  · rw [b₄, neg_sub_neg, LinearIsometryEquiv.trans_apply, flip _ _ across', neg_sub]

/-! ### Some swing comes to rest at the right moment -/

/-- Two numbers `f` and `q` change with `s` and `t`. If `f` falls through 0 once for each `s`,
and there `q` goes from below 0 to above 0 as `s` goes from `a` to `b`, then both are 0 at
once somewhere. -/
theorem two_zeros_at_once {a b t₁ t₂ : ℝ} (hab : a ≤ b) (ht : t₁ ≤ t₂) {f q : ℝ → ℝ → ℝ}
    (cf : ∀ t ∈ Icc t₁ t₂, ContinuousOn (fun s => f s t) (Icc a b))
    (cf' : ∀ s ∈ Icc a b, ContinuousOn (f s) (Icc t₁ t₂))
    (cq : ContinuousOn (fun p : ℝ × ℝ => q p.1 p.2) (Icc a b ×ˢ Icc t₁ t₂))
    (falls : ∀ s ∈ Icc a b, StrictAntiOn (f s) (Icc t₁ t₂))
    (above : ∀ s ∈ Icc a b, 0 < f s t₁) (below : ∀ s ∈ Icc a b, f s t₂ < 0)
    (first : ∀ t ∈ Icc t₁ t₂, f a t = 0 → q a t ≤ 0)
    (last : ∀ t ∈ Icc t₁ t₂, f b t = 0 → 0 ≤ q b t) :
    ∃ s ∈ Icc a b, ∃ t ∈ Icc t₁ t₂, f s t = 0 ∧ q s t = 0 := by
  have zero : ∀ s : ℝ, ∃ t, s ∈ Icc a b → t ∈ Icc t₁ t₂ ∧ f s t = 0 := by
    intro s
    by_cases hs : s ∈ Icc a b
    · obtain ⟨t, h, h'⟩ := intermediate_value_Icc' ht (cf' s hs)
        (show (0 : ℝ) ∈ Icc (f s t₂) (f s t₁) from ⟨(below s hs).le, (above s hs).le⟩)
      exact ⟨t, fun _ => ⟨h, h'⟩⟩
    · exact ⟨0, fun h => absurd h hs⟩
  choose τ hτ using zero
  have cτ : ContinuousOn τ (Icc a b) := by
    intro s hs
    obtain ⟨⟨l, r⟩, z⟩ := hτ s hs
    rw [ContinuousWithinAt, tendsto_order]
    constructor
    · intro c hc
      rcases lt_or_ge c t₁ with low | high
      · filter_upwards [self_mem_nhdsWithin] with s' hs'
        exact low.trans_le (hτ s' hs').1.1
      · have cm : c ∈ Icc t₁ t₂ := ⟨high, (hc.trans_le r).le⟩
        have pos : 0 < f s c := by rw [← z]; exact falls s hs cm ⟨l, r⟩ hc
        filter_upwards [self_mem_nhdsWithin, (cf c cm s hs).eventually (lt_mem_nhds pos)]
          with s' hs' h
        by_contra k
        rw [not_lt] at k
        have := (falls s' hs').antitoneOn (hτ s' hs').1 cm k
        rw [(hτ s' hs').2] at this
        linarith
    · intro c hc
      rcases lt_or_ge t₂ c with low | high
      · filter_upwards [self_mem_nhdsWithin] with s' hs'
        exact (hτ s' hs').1.2.trans_lt low
      · have cm : c ∈ Icc t₁ t₂ := ⟨(l.trans_lt hc).le, high⟩
        have neg : f s c < 0 := by rw [← z]; exact falls s hs ⟨l, r⟩ cm hc
        filter_upwards [self_mem_nhdsWithin, (cf c cm s hs).eventually (gt_mem_nhds neg)]
          with s' hs' h
        by_contra k
        rw [not_lt] at k
        have := (falls s' hs').antitoneOn cm (hτ s' hs').1 k
        rw [(hτ s' hs').2] at this
        linarith
  have along : ContinuousOn (fun s => q s (τ s)) (Icc a b) :=
    cq.comp (continuousOn_id.prodMk cτ) fun s hs => ⟨hs, (hτ s hs).1⟩
  have am := left_mem_Icc.2 hab
  have bm := right_mem_Icc.2 hab
  obtain ⟨s, hs, h⟩ := intermediate_value_Icc hab along
    (show (0 : ℝ) ∈ Icc (q a (τ a)) (q b (τ b)) from
      ⟨first _ (hτ a am).1 (hτ a am).2, last _ (hτ b bm).1 (hτ b bm).2⟩)
  exact ⟨s, hs, τ s, (hτ s hs).1, (hτ s hs).2, h⟩

/-- While no two are closer than `ρ`, places and velocities depend on the start without jumps. -/
theorem motions_from_near_starts_are_near {G m₁ m₂ m₃ ρ T : ℝ} (ρ0 : 0 < ρ) {I : Set ℝ}
    {x y z u v w : ℝ → ℝ → V} {L : ℝ≥0}
    (law : ∀ s ∈ I, Newton G m₁ m₂ m₃ (x s) (y s) (z s) (u s) (v s) (w s) (Icc 0 T))
    (far : ∀ s ∈ I, ∀ t ∈ Icc 0 T,
      ρ ≤ ‖y s t - x s t‖ ∧ ρ ≤ ‖z s t - x s t‖ ∧ ρ ≤ ‖z s t - y s t‖)
    (near : LipschitzOnWith L (fun s => ((x s 0, y s 0, z s 0), (u s 0, v s 0, w s 0))) I) :
    ContinuousOn (fun p : ℝ × ℝ => ((x p.1 p.2, y p.1 p.2, z p.1 p.2),
      (u p.1 p.2, v p.1 p.2, w p.1 p.2))) (I ×ˢ Icc 0 T) := by
  obtain ⟨A, K, B, lip, -, same⟩ := soft_gravity (V := V) ρ ρ0 G m₁ m₂ m₃
  have field : LipschitzWith (max 1 (K * 1))
      (fun p : (V × V × V) × (V × V × V) => (p.2, A p.1)) :=
    LipschitzWith.prod_snd.prodMk (lip.comp LipschitzWith.prod_fst)
  set k := max 1 (K * 1)
  let Z : ℝ → ℝ → (V × V × V) × (V × V × V) :=
    fun s t => ((x s t, y s t, z s t), (u s t, v s t, w s t))
  have flow : ∀ s ∈ I, ∀ t ∈ Icc 0 T,
      HasDerivWithinAt (Z s) ((Z s t).2, A (Z s t).1) (Icc 0 T) t := by
    intro s hs t ht
    obtain ⟨a, b, c⟩ := far s hs t ht
    have h := law s hs
    change HasDerivWithinAt _ ((u s t, v s t, w s t), A (x s t, y s t, z s t)) _ _
    rw [same _ _ _ a b c]
    exact ((h.place₁ t ht).prodMk ((h.place₂ t ht).prodMk (h.place₃ t ht))).prodMk
      ((h.speed₁ t ht).prodMk ((h.speed₂ t ht).prodMk (h.speed₃ t ht)))
  have cont : ∀ s ∈ I, ContinuousOn (Z s) (Icc 0 T) := fun s hs t ht =>
    (flow s hs t ht).continuousWithinAt
  have right : ∀ s ∈ I, ∀ t ∈ Ico 0 T,
      HasDerivWithinAt (Z s) ((Z s t).2, A (Z s t).1) (Ici t) t := fun s hs t ht =>
    (flow s hs t (Ico_subset_Icc_self ht)).mono_of_mem_nhdsWithin
      (Filter.mem_of_superset (Icc_mem_nhdsGE ht.2) (Icc_subset_Icc_left ht.1))
  refine continuousOn_prod_of_continuousOn_lipschitzOnWith (fun p : ℝ × ℝ => Z p.1 p.2)
    (L * (Real.exp (k * |T|)).toNNReal) (fun s hs => cont s hs) fun t ht => ?_
  refine LipschitzOnWith.of_dist_le_mul fun s hs s' hs' => ?_
  have g := dist_le_of_trajectories_ODE (v := fun _ p => (p.2, A p.1)) (fun _ => field)
    (cont s hs) (right s hs) (cont s' hs') (right s' hs') (near.dist_le_mul s hs s' hs') t ht
  refine g.trans ?_
  rw [NNReal.coe_mul, sub_zero, Real.coe_toNNReal _ (Real.exp_pos _).le]
  have : Real.exp (k * t) ≤ Real.exp (k * |T|) :=
    Real.exp_le_exp.2 (mul_le_mul_of_nonneg_left (ht.2.trans (le_abs_self T)) k.2)
  calc L * dist s s' * Real.exp (k * t) ≤ L * dist s s' * Real.exp (k * |T|) := by gcongr
    _ = L * Real.exp (k * |T|) * dist s s' := by ring

/-- How a motion starts, if the third is thrown at speed `s` along `n` from the middle of a pair. -/
def ThrownAt (x₀ y₀ u₀ v₀ n : V) (s : ℝ) (x y z u v w : ℝ → V) : Prop :=
  x 0 = x₀ ∧ y 0 = y₀ ∧ z 0 = (1 / 2 : ℝ) • (x₀ + y₀) ∧ u 0 = u₀ ∧ v 0 = v₀ ∧
    w 0 = (1 / 2 : ℝ) • (u₀ + v₀) + s • n

/-- **Between a swing that is too slow and one that is too fast there is one that repeats.** The
three conditions are about what happens up to the time `t₂`, so computing with bounds can
check them. The limit on the distance of the two makes their spin outdo the pull. -/
theorem some_swing_comes_to_rest [CompleteSpace V] {G m m₃ : ℝ} (hG : 0 < G) (hm : 0 < m)
    (hm₃ : 0 < m₃) {x₀ y₀ u₀ v₀ n : V} {a b t₁ t₂ : ℝ} (hab : a ≤ b) (h₁ : 0 < t₁) (h₂ : t₁ ≤ t₂)
    (turning : spinSq m x₀ y₀ u₀ v₀ ≠ 0) (across : ⟪y₀ - x₀, v₀ - u₀⟫ = 0) (unit : ‖n‖ = 1)
    (up : ⟪y₀ - x₀, n⟫ = 0) (up' : ⟪v₀ - u₀, n⟫ = 0)
    -- For every speed from `a` to `b` the third is above the two from `t₁` to `t₂`. It climbs at
    -- some time in between, and falls at another.
    (turns : ∀ s ∈ Icc a b, ∀ x y z u v w : ℝ → V, ThrownAt x₀ y₀ u₀ v₀ n s x y z u v w →
      Newton G m m m₃ x y z u v w (Icc 0 t₂) →
      (∃ t ∈ Icc t₁ t₂, 0 < ⟪n, (2 : ℝ) • w t - u t - v t⟫) ∧
      (∃ t ∈ Icc t₁ t₂, ⟪n, (2 : ℝ) • w t - u t - v t⟫ < 0) ∧
      ∀ t ∈ Icc t₁ t₂, 0 < ⟪n, (2 : ℝ) • z t - x t - y t⟫)
    -- At speed `a`, the two still come closer when the third has begun to fall.
    (first : ∀ x y z u v w : ℝ → V, ThrownAt x₀ y₀ u₀ v₀ n a x y z u v w →
      Newton G m m m₃ x y z u v w (Icc 0 t₂) →
      (∀ t ∈ Icc t₁ t₂, ‖y t - x t‖ < 2 * gap G m m₃ x₀ y₀ u₀ v₀) ∧
      ∃ t ∈ Icc t₁ t₂, ⟪n, (2 : ℝ) • w t - u t - v t⟫ ≤ 0 ∧ ⟪y t - x t, v t - u t⟫ ≤ 0)
    -- At speed `b`, the two already part when the third still climbs.
    (last : ∀ x y z u v w : ℝ → V, ThrownAt x₀ y₀ u₀ v₀ n b x y z u v w →
      Newton G m m m₃ x y z u v w (Icc 0 t₂) →
      (∀ t ∈ Icc t₁ t₂, ‖y t - x t‖ < 2 * gap G m m₃ x₀ y₀ u₀ v₀) ∧
      ∃ t ∈ Icc t₁ t₂, 0 ≤ ⟪n, (2 : ℝ) • w t - u t - v t⟫ ∧ 0 ≤ ⟪y t - x t, v t - u t⟫) :
    ∃ s ∈ Icc a b, ∃ x y z u v w : ℝ → V, ThrownAt x₀ y₀ u₀ v₀ n s x y z u v w ∧
      Newton G m m m₃ x y z u v w (Ici 0) ∧
      ∃ D, ∀ t ∈ Ici 0, ‖y t - x t‖ ≤ D ∧ ‖z t - x t‖ ≤ D ∧ ‖z t - y t‖ ≤ D := by
  set z₀ : V := (1 / 2 : ℝ) • (x₀ + y₀) with hz₀
  set w₀ : ℝ → V := fun s => (1 / 2 : ℝ) • (u₀ + v₀) + s • n with hw₀
  have middle : (2 : ℝ) • z₀ - x₀ - y₀ = 0 := by rw [hz₀]; module
  have lift : ∀ s, (2 : ℝ) • w₀ s - u₀ - v₀ = (2 * s) • n := fun s => by rw [hw₀]; module
  have mirror : ∀ s, Mirrored x₀ y₀ z₀ u₀ v₀ (w₀ s) := fun s => by
    refine ⟨?_, ?_, ?_, ?_⟩
    · rw [middle, inner_zero_right]
    · rw [lift, real_inner_smul_right, up, mul_zero]
    · rw [middle, inner_zero_right]
    · rw [lift, real_inner_smul_right, up', mul_zero]
  choose x y z u v w start law using fun s =>
    mirrored_bodies_move_for_ever hG hm hm₃ (mirror s) turning
  have T0 : 0 ≤ t₂ := h₁.le.trans h₂
  have law' : ∀ s, Newton G m m m₃ (x s) (y s) (z s) (u s) (v s) (w s) (Icc 0 t₂) := fun s =>
    (law s).mono Icc_subset_Ici_self
  have mir : ∀ s, Mirrored (x s 0) (y s 0) (z s 0) (u s 0) (v s 0) (w s 0) := fun s => by
    obtain ⟨p, q, r, p', q', r'⟩ := start s
    rw [p, q, r, p', q', r']; exact mirror s
  have thrown : ∀ s, ThrownAt x₀ y₀ u₀ v₀ n s (x s) (y s) (z s) (u s) (v s) (w s) := start
  have sub : Icc t₁ t₂ ⊆ Icc 0 t₂ := Icc_subset_Icc_left h₁.le
  -- All these motions keep the same distance `ρ`.
  obtain ⟨B, hB⟩ := isCompact_Icc.exists_bound_of_continuousOn (s := Icc a b)
    (f := fun s => energy G m m m₃ x₀ y₀ z₀ u₀ v₀ (w₀ s)) (by
      unfold energy; rw [hw₀]
      exact Continuous.continuousOn (by fun_prop))
  obtain ⟨ρ, ρ0, apart⟩ := mirrored_bodies_keep_apart (V := V) hG hm hm₃ (spinSq_pos turning) B
  have far : ∀ s ∈ Icc a b, ∀ t ∈ Icc 0 t₂,
      ρ ≤ ‖y s t - x s t‖ ∧ ρ ≤ ‖z s t - x s t‖ ∧ ρ ≤ ‖z s t - y s t‖ := by
    intro s hs t ht
    obtain ⟨p, q, r, p', q', r'⟩ := start s
    refine apart _ _ _ _ _ _ ((law' s).mirrored (mir s) t ht) ?_ ?_
    · rw [the_spin_stays (law' s) (mir s) t ht, p, q, p', q']
    · rw [the_energy_stays (by positivity) (law' s) t ht, p, q, r, p', q', r']
      exact (le_abs_self _).trans (hB s hs)
  have together := motions_from_near_starts_are_near (L := 1) ρ0 (fun s _ => law' s) far (by
    refine LipschitzOnWith.of_dist_le_mul fun s _ s' _ => ?_
    obtain ⟨p, q, r, p', q', r'⟩ := start s
    obtain ⟨g, h, i, g', h', i'⟩ := start s'
    simp only [p, q, r, p', q', r', g, h, i, g', h', i', Prod.dist_eq, dist_self]
    have : dist (w₀ s) (w₀ s') = dist s s' := by
      rw [hw₀, dist_eq_norm, dist_eq_norm, add_sub_add_left_eq_sub, ← sub_smul, norm_smul, unit,
        mul_one]
    rw [this]; simp)
  have box : Icc a b ×ˢ Icc t₁ t₂ ⊆ Icc a b ×ˢ Icc 0 t₂ := prod_mono le_rfl sub
  have X := (together.mono box).fst.fst
  have Y := (together.mono box).fst.snd.fst
  have U := (together.mono box).snd.fst
  have W := (together.mono box).snd.snd.fst
  have W₃ := (together.mono box).snd.snd.snd
  simp only at X Y U W W₃
  have cf : ContinuousOn (fun p : ℝ × ℝ =>
      ⟪n, (2 : ℝ) • w p.1 p.2 - u p.1 p.2 - v p.1 p.2⟫) (Icc a b ×ˢ Icc t₁ t₂) :=
    continuousOn_const.inner (𝕜 := ℝ) (((W₃.const_smul (2 : ℝ)).sub U).sub W)
  have cq : ContinuousOn (fun p : ℝ × ℝ =>
      ⟪y p.1 p.2 - x p.1 p.2, v p.1 p.2 - u p.1 p.2⟫) (Icc a b ×ˢ Icc t₁ t₂) :=
    (Y.sub X).inner (𝕜 := ℝ) (W.sub U)
  have dist : ∀ s, ∀ t ∈ Icc 0 t₂, ‖z s t - y s t‖ = ‖z s t - x s t‖ := fun s t ht =>
    ((law' s).mirrored (mir s) t ht).same_distance.1
  -- The third climbs ever more slowly, as it is above the two.
  have slows : ∀ s ∈ Icc a b, StrictAntiOn
      (fun t => ⟪n, (2 : ℝ) • w s t - u s t - v s t⟫) (Icc t₁ t₂) := by
    intro s hs
    obtain ⟨-, -, high⟩ := turns s hs _ _ _ _ _ _ (thrown s) (law' s)
    have rate : ∀ t ∈ Icc t₁ t₂, HasDerivWithinAt
        (fun t => ⟪n, (2 : ℝ) • w s t - u s t - v s t⟫)
        (-(G * (2 * m + m₃) / ‖z s t - x s t‖ ^ 3) * ⟪n, (2 : ℝ) • z s t - x s t - y s t⟫)
        (Icc t₁ t₂) t := by
      intro t ht
      have l := (law' s).mono sub
      have d := ((((l.speed₃ t ht).const_smul (2 : ℝ)).sub (l.speed₁ t ht)).sub
        (l.speed₂ t ht))
      have e := (hasDerivWithinAt_const t (Icc t₁ t₂) n).inner ℝ d
      refine e.congr_deriv ?_
      rw [inner_zero_left, add_zero, ← real_inner_smul_right]
      congr 1
      unfold pull
      rw [dist s t (sub ht), norm_sub_rev (x s t) (z s t), norm_sub_rev (y s t) (z s t),
        dist s t (sub ht), norm_sub_rev (x s t) (y s t)]
      module
    refine strictAntiOn_of_hasDerivWithinAt_neg (convex_Icc _ _)
      (fun t ht => (rate t ht).continuousWithinAt)
      (fun t ht => (rate t (interior_subset ht)).mono interior_subset) fun t ht => ?_
    have ht' := interior_subset ht
    have d0 : 0 < ‖z s t - x s t‖ := ρ0.trans_le (far s hs t (sub ht')).2.1
    exact mul_neg_of_neg_of_pos (neg_neg_of_pos (by positivity)) (high t ht')
  -- While the two are near each other, the spin drives them apart.
  have grows : ∀ s, (∀ t ∈ Icc t₁ t₂, ‖y s t - x s t‖ < 2 * gap G m m₃ x₀ y₀ u₀ v₀) →
      MonotoneOn (fun t => ⟪y s t - x s t, v s t - u s t⟫) (Icc t₁ t₂) := by
    intro s near
    have rate : ∀ t ∈ Icc t₁ t₂, HasDerivWithinAt
        (fun t => ⟪y s t - x s t, v s t - u s t⟫)
        (‖v s t - u s t‖ ^ 2 - (2 * (G * m / ‖y s t - x s t‖ ^ 3) + G * m₃ / ‖z s t - x s t‖ ^ 3)
          * ‖y s t - x s t‖ ^ 2) (Icc t₁ t₂) t := by
      intro t ht
      have l := (law' s).mono sub
      have e := ((l.place₂ t ht).sub (l.place₁ t ht)).inner ℝ ((l.speed₂ t ht).sub (l.speed₁ t ht))
      refine e.congr_deriv ?_
      have along : pull G m (x s t) (y s t) + pull G m₃ (z s t) (y s t)
          - (pull G m (y s t) (x s t) + pull G m₃ (z s t) (x s t))
          = (-(2 * (G * m / ‖y s t - x s t‖ ^ 3) + G * m₃ / ‖z s t - x s t‖ ^ 3))
            • (y s t - x s t) := by
        unfold pull
        rw [dist s t (sub ht), norm_sub_rev (x s t) (y s t)]
        module
      rw [along, real_inner_smul_right]
      simp only [Pi.sub_apply, real_inner_self_eq_norm_sq]
      ring
    refine monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc _ _)
      (fun t ht => (rate t ht).continuousWithinAt)
      (fun t ht => (rate t (interior_subset ht)).mono interior_subset) fun t ht => ?_
    have ht' := interior_subset ht
    have sp := the_spin_stays (law' s) (mir s) t (sub ht')
    obtain ⟨p, q, -, p', q', -⟩ := start s
    rw [p, q, p', q'] at sp
    obtain ⟨pos, half, -⟩ := the_energy_has_a_floor (G := G) hm hm₃
      ((law' s).mirrored (mir s) t (sub ht')) (by rw [sp]; exact turning)
    have d0 : 0 < ‖z s t - x s t‖ := by linarith
    have nr := near t ht'
    unfold gap at nr
    rw [← sp] at nr
    unfold spinSq areaSq at nr
    rw [real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq] at nr
    set r := ‖y s t - x s t‖
    set d := ‖z s t - x s t‖
    set c := ‖v s t - u s t‖
    set i := ⟪y s t - x s t, v s t - u s t⟫
    have nr' : 2 * G * (m + 4 * m₃) * r < r ^ 2 * c ^ 2 := by
      have e : 2 * (m ^ 2 * (r ^ 2 * c ^ 2 - i ^ 2) / 4 / (G * m ^ 2 * (m + 4 * m₃)))
          = (r ^ 2 * c ^ 2 - i ^ 2) / (2 * (G * (m + 4 * m₃))) := by field_simp; ring
      rw [e, lt_div_iff₀ (by positivity)] at nr
      nlinarith [sq_nonneg i]
    have t₃ : G * m₃ / d ^ 3 * r ^ 2 ≤ 8 * G * m₃ / r := by
      rw [div_mul_eq_mul_div, div_le_div_iff₀ (by positivity) pos]
      have : r ^ 3 ≤ (2 * d) ^ 3 := by gcongr
      nlinarith [mul_le_mul_of_nonneg_left this (mul_pos hG hm₃).le]
    have t₂' : 2 * (G * m / r ^ 3) * r ^ 2 = 2 * G * m / r := by field_simp
    have : (2 * G * m + 8 * G * m₃) / r ≤ c ^ 2 := by
      rw [div_le_iff₀ pos]
      refine le_of_mul_le_mul_right ?_ pos
      nlinarith
    rw [add_div] at this
    rw [add_mul, t₂']
    linarith
  obtain ⟨s, hs, τ, hτ, f0, q0⟩ := two_zeros_at_once hab h₂
    (f := fun s t => ⟪n, (2 : ℝ) • w s t - u s t - v s t⟫)
    (q := fun s t => ⟪y s t - x s t, v s t - u s t⟫)
    (fun t ht => cf.comp (f := fun s => (s, t)) (by fun_prop) fun s hs => ⟨hs, ht⟩)
    (fun s hs => cf.comp (f := fun t => (s, t)) (by fun_prop) fun t ht => ⟨hs, ht⟩)
    cq slows
    (fun s hs => by
      obtain ⟨⟨t, ht, climb⟩, -, -⟩ := turns s hs _ _ _ _ _ _ (thrown s) (law' s)
      exact climb.trans_le ((slows s hs).antitoneOn (left_mem_Icc.2 h₂) ht ht.1))
    (fun s hs => by
      obtain ⟨-, ⟨t, ht, fall⟩, -⟩ := turns s hs _ _ _ _ _ _ (thrown s) (law' s)
      exact ((slows s hs).antitoneOn ht (right_mem_Icc.2 h₂) ht.2).trans_lt fall)
    (by
      intro t ht f0
      obtain ⟨near, t', ht', fall, q'⟩ := first _ _ _ _ _ _ (thrown a) (law' a)
      have : t ≤ t' := by
        by_contra k
        have := slows a (left_mem_Icc.2 hab) ht' ht (not_le.1 k)
        simp only at this f0; linarith
      exact (grows a near ht ht' this).trans q')
    (by
      intro t ht f0
      obtain ⟨near, t', ht', climb, q'⟩ := last _ _ _ _ _ _ (thrown b) (law' b)
      have : t' ≤ t := by
        by_contra k
        have := slows b (right_mem_Icc.2 hab) ht ht' (not_le.1 k)
        simp only at this f0; linarith
      exact q'.trans (grows b near ht' ht this))
  have τ0 : 0 < τ := h₁.trans_le hτ.1
  obtain ⟨p, q, r, p', q', r'⟩ := start s
  -- The third moves only along `n`, so it rests at `τ`.
  have rest : (2 : ℝ) • w s τ - u s τ - v s τ = 0 := by
    obtain ⟨turn, c, e, twice, axis, kept⟩ := the_mirror_stays (law' s) (mir s)
    obtain ⟨-, -, hu, hw⟩ := kept τ (sub hτ)
    have hv : turn (v s τ - e) = u s τ - e := by rw [← hu, twice]
    have fix : turn ((2 : ℝ) • w s τ - u s τ - v s τ) = (2 : ℝ) • w s τ - u s τ - v s τ := by
      have k : (2 : ℝ) • w s τ - u s τ - v s τ
          = (2 : ℝ) • (w s τ - e) - (u s τ - e) - (v s τ - e) := by module
      rw [k, map_sub, map_sub, map_smul, hu, hv, hw]; abel
    have mem := (axis _).1 fix
    rw [p, q, r, p', q', r', middle] at mem
    change _ ∈ Submodule.span ℝ {0, (2 : ℝ) • w₀ s - u₀ - v₀} at mem
    rw [lift, Submodule.span_insert_zero, Submodule.mem_span_singleton] at mem
    obtain ⟨k, hk⟩ := mem
    rw [← hk, smul_smul, real_inner_smul_right, real_inner_self_eq_norm_sq, unit] at f0
    rw [← hk, smul_smul, (by linarith : k * (2 * s) = 0), zero_smul]
  have again := a_swing_that_comes_to_rest_stays τ0 (law s) (mir s)
    (by rw [p, q, p', q']; exact across) (by rw [p, q, r]; exact middle) q0 rest
  refine ⟨s, hs, _, _, _, _, _, _, thrown s, law s, ?_⟩
  have whole : Icc 0 (2 * τ) ⊆ Ici 0 := Icc_subset_Ici_self
  have cx : ContinuousOn (x s) (Icc 0 (2 * τ)) := fun t ht =>
    ((law s).place₁ t (whole ht)).continuousWithinAt.mono whole
  have cy : ContinuousOn (y s) (Icc 0 (2 * τ)) := fun t ht =>
    ((law s).place₂ t (whole ht)).continuousWithinAt.mono whole
  have cz : ContinuousOn (z s) (Icc 0 (2 * τ)) := fun t ht =>
    ((law s).place₃ t (whole ht)).continuousWithinAt.mono whole
  obtain ⟨D₁, hD₁⟩ := isCompact_Icc.exists_bound_of_continuousOn (cy.sub cx)
  obtain ⟨D₂, hD₂⟩ := isCompact_Icc.exists_bound_of_continuousOn (cz.sub cx)
  obtain ⟨D₃, hD₃⟩ := isCompact_Icc.exists_bound_of_continuousOn (cz.sub cy)
  refine ⟨max D₁ (max D₂ D₃), fun t ht => ?_⟩
  obtain ⟨s', hs', e₁, e₂, e₃⟩ := again t ht
  rw [e₁, e₂, e₃]
  exact ⟨(hD₁ s' hs').trans (le_max_left _ _),
    (hD₂ s' hs').trans ((le_max_left _ _).trans (le_max_right _ _)),
    (hD₃ s' hs').trans ((le_max_right _ _).trans (le_max_right _ _))⟩

/-- The pair of the swing that `proof_together.chem.py` follows. Its masses are 1 and 1, it
starts at `(1/2, 0, 0)` and `(-1/2, 0, 0)`, and it moves at `(0, 1/2, 0)` and `(0, -1/2, 0)`.
The third, of mass 1/10, is thrown upwards from the middle at speed `s`. -/
def Swing (s : ℝ) (x y z u v w : ℝ → EuclideanSpace ℝ (Fin 3)) : Prop :=
  x 0 = !₂[1 / 2, 0, 0] ∧ y 0 = !₂[-(1 / 2), 0, 0] ∧ z 0 = !₂[0, 0, 0] ∧
    u 0 = !₂[0, 1 / 2, 0] ∧ v 0 = !₂[0, -(1 / 2), 0] ∧ w 0 = !₂[0, 0, s]

/-- **What `one_lively_swing_stays` uses.** The same for the swing that the program follows, with
its numbers put in. The energy is above the floor, so `Accepted` fails for it. -/
theorem a_lively_swing_stays {a b t₁ t₂ : ℝ} (fast : 2 ≤ a) (hab : a ≤ b) (h₁ : 0 < t₁)
    (h₂ : t₁ ≤ t₂)
    (turns : ∀ s ∈ Icc a b, ∀ x y z u v w : ℝ → EuclideanSpace ℝ (Fin 3), Swing s x y z u v w →
      Newton 1 1 1 (1 / 10) x y z u v w (Icc 0 t₂) →
      (∃ t ∈ Icc t₁ t₂, 0 < 2 * w t 2 - u t 2 - v t 2) ∧
      (∃ t ∈ Icc t₁ t₂, 2 * w t 2 - u t 2 - v t 2 < 0) ∧
      ∀ t ∈ Icc t₁ t₂, 0 < 2 * z t 2 - x t 2 - y t 2)
    (first : ∀ x y z u v w : ℝ → EuclideanSpace ℝ (Fin 3), Swing a x y z u v w →
      Newton 1 1 1 (1 / 10) x y z u v w (Icc 0 t₂) →
      (∀ t ∈ Icc t₁ t₂, ‖y t - x t‖ < 5 / 14) ∧
      ∃ t ∈ Icc t₁ t₂, 2 * w t 2 - u t 2 - v t 2 ≤ 0 ∧ ⟪y t - x t, v t - u t⟫ ≤ 0)
    (last : ∀ x y z u v w : ℝ → EuclideanSpace ℝ (Fin 3), Swing b x y z u v w →
      Newton 1 1 1 (1 / 10) x y z u v w (Icc 0 t₂) →
      (∀ t ∈ Icc t₁ t₂, ‖y t - x t‖ < 5 / 14) ∧
      ∃ t ∈ Icc t₁ t₂, 0 ≤ 2 * w t 2 - u t 2 - v t 2 ∧ 0 ≤ ⟪y t - x t, v t - u t⟫) :
    ∃ s ∈ Icc a b, ∃ x y z u v w : ℝ → EuclideanSpace ℝ (Fin 3), Swing s x y z u v w ∧
      Newton 1 1 1 (1 / 10) x y z u v w (Ici 0) ∧
      -(1 ^ 2 * 1 ^ 5 / (4 * spinSq 1 (x 0) (y 0) (u 0) (v 0)))
        < energy 1 1 1 (1 / 10) (x 0) (y 0) (z 0) (u 0) (v 0) (w 0) ∧
      ∃ D, ∀ t ∈ Ici 0, ‖y t - x t‖ ≤ D ∧ ‖z t - x t‖ ≤ D ∧ ‖z t - y t‖ ≤ D := by
  set x₀ : EuclideanSpace ℝ (Fin 3) := !₂[1 / 2, 0, 0] with hx₀
  set y₀ : EuclideanSpace ℝ (Fin 3) := !₂[-(1 / 2), 0, 0] with hy₀
  set u₀ : EuclideanSpace ℝ (Fin 3) := !₂[0, 1 / 2, 0] with hu₀
  set v₀ : EuclideanSpace ℝ (Fin 3) := !₂[0, -(1 / 2), 0] with hv₀
  set n : EuclideanSpace ℝ (Fin 3) := !₂[0, 0, 1] with hn
  have spin : spinSq 1 x₀ y₀ u₀ v₀ = 1 / 4 := by
    simp only [spinSq, areaSq, x₀, y₀, u₀, v₀, PiLp.inner_apply, Fin.sum_univ_three]
    norm_num [Real.inner_apply]
  have size : 2 * gap 1 1 (1 / 10) x₀ y₀ u₀ v₀ = 5 / 14 := by
    rw [gap, spin]; norm_num
  have up : ∀ a b c : EuclideanSpace ℝ (Fin 3),
      ⟪n, (2 : ℝ) • a - b - c⟫ = 2 * a 2 - b 2 - c 2 := fun a b c => by
    simp [n, PiLp.inner_apply, Fin.sum_univ_three]
  have same : ∀ (s : ℝ) (x y z u v w : ℝ → EuclideanSpace ℝ (Fin 3)),
      ThrownAt x₀ y₀ u₀ v₀ n s x y z u v w ↔ Swing s x y z u v w := by
    intro s x y z u v w
    have e₁ : (1 / 2 : ℝ) • (x₀ + y₀) = !₂[0, 0, 0] := by
      ext i; fin_cases i <;> simp [x₀, y₀]
    have e₂ : (1 / 2 : ℝ) • (u₀ + v₀) + s • n = !₂[0, 0, s] := by
      ext i; fin_cases i <;> simp [u₀, v₀, n]
    unfold ThrownAt Swing
    rw [e₁, e₂]
  obtain ⟨s, hs, x, y, z, u, v, w, start, law, D, hD⟩ :=
    some_swing_comes_to_rest (G := 1) (m := 1) (m₃ := 1 / 10) (x₀ := x₀) (y₀ := y₀) (u₀ := u₀)
      (v₀ := v₀) (n := n) one_pos one_pos (by norm_num) hab h₁ h₂ (by rw [spin]; norm_num)
      (by simp [x₀, y₀, u₀, v₀, PiLp.inner_apply, Fin.sum_univ_three])
      (by simp [n, EuclideanSpace.norm_eq, Fin.sum_univ_three])
      (by simp [x₀, y₀, n, PiLp.inner_apply, Fin.sum_univ_three])
      (by simp [u₀, v₀, n, PiLp.inner_apply, Fin.sum_univ_three])
      (fun s hs x y z u v w start law => by
        simp only [up]; exact turns s hs x y z u v w ((same _ _ _ _ _ _ _).1 start) law)
      (fun x y z u v w start law => by
        simp only [up, size]; exact first x y z u v w ((same _ _ _ _ _ _ _).1 start) law)
      (fun x y z u v w start law => by
        simp only [up, size]; exact last x y z u v w ((same _ _ _ _ _ _ _).1 start) law)
  have start' := (same _ _ _ _ _ _ _).1 start
  refine ⟨s, hs, x, y, z, u, v, w, start', law, ?_, D, hD⟩
  obtain ⟨p, q, r, p', q', r'⟩ := start'
  rw [p, q, r, p', q', r', spin]
  have r₁ : ‖y₀ - x₀‖ = 1 := by
    rw [EuclideanSpace.norm_eq, Real.sqrt_eq_iff_mul_self_eq (by positivity) (by norm_num)]
    norm_num [x₀, y₀, Fin.sum_univ_three]
  have r₂ : ‖!₂[0, 0, 0] - x₀‖ = 1 / 2 := by
    rw [EuclideanSpace.norm_eq, Real.sqrt_eq_iff_mul_self_eq (by positivity) (by norm_num)]
    norm_num [x₀, Fin.sum_univ_three]
  have r₃ : ‖!₂[0, 0, 0] - y₀‖ = 1 / 2 := by
    rw [EuclideanSpace.norm_eq, Real.sqrt_eq_iff_mul_self_eq (by positivity) (by norm_num)]
    norm_num [y₀, Fin.sum_univ_three]
  have s₁ : ‖v₀ - u₀‖ ^ 2 = 1 := by
    rw [EuclideanSpace.norm_sq_eq]; norm_num [u₀, v₀, Fin.sum_univ_three]
  have s₂ : ‖!₂[0, 0, s] - u₀‖ ^ 2 = 1 / 4 + s ^ 2 := by
    rw [EuclideanSpace.norm_sq_eq]; norm_num [u₀, Fin.sum_univ_three]
  have s₃ : ‖!₂[0, 0, s] - v₀‖ ^ 2 = 1 / 4 + s ^ 2 := by
    rw [EuclideanSpace.norm_sq_eq]; norm_num [v₀, Fin.sum_univ_three]
  rw [energy, r₁, r₂, r₃, s₁, s₂, s₃]
  have : (4 : ℝ) ≤ s ^ 2 := by nlinarith [fast.trans hs.1]
  norm_num
  linarith

/-! ### Four directions, with no mirror -/

/-- Four directions of space. -/
abbrev Four := EuclideanSpace ℝ (Fin 4)

/-- How much `b` turns about `a` in the plane of the directions `i` and `j`. -/
def turningIn (a b : Four) (i j : Fin 4) : ℝ := a i * b j - a j * b i

/-- The spin of three bodies about their common centre, in the plane of the directions `i` and
`j`. -/
noncomputable def spinIn (m₁ m₂ m₃ : ℝ) (x y z u v w : Four) (i j : Fin 4) : ℝ :=
  (m₁ * m₂ * turningIn (y - x) (v - u) i j + m₁ * m₃ * turningIn (z - x) (w - u) i j
    + m₂ * m₃ * turningIn (z - y) (w - v) i j) / (m₁ + m₂ + m₃)

/-- The square of the size of a spin in four directions, which has six parts. -/
def sizeSq (L : Fin 4 → Fin 4 → ℝ) : ℝ :=
  L 0 1 ^ 2 + L 0 2 ^ 2 + L 0 3 ^ 2 + L 1 2 ^ 2 + L 1 3 ^ 2 + L 2 3 ^ 2

/-- This is 0 if all the turning is in one plane. Only four directions leave room for more. -/
def twist (L : Fin 4 → Fin 4 → ℝ) : ℝ := L 0 1 * L 2 3 - L 0 2 * L 1 3 + L 0 3 * L 1 2

/-- **The spin stays the same**, part by part, for any three masses. -/
theorem the_spin_stays_in_every_plane {m₁ m₂ m₃ G T : ℝ} {x y z u v w : ℝ → Four}
    (law : Newton G m₁ m₂ m₃ x y z u v w (Icc 0 T)) (i j : Fin 4) : ∀ t ∈ Icc 0 T,
      spinIn m₁ m₂ m₃ (x t) (y t) (z t) (u t) (v t) (w t) i j
        = spinIn m₁ m₂ m₃ (x 0) (y 0) (z 0) (u 0) (v 0) (w 0) i j := by
  apply stays_the_same (f := fun t => spinIn m₁ m₂ m₃ (x t) (y t) (z t) (u t) (v t) (w t) i j)
  intro t ht
  have part : ∀ {f : ℝ → Four} {f' : Four} (k : Fin 4), HasDerivWithinAt f f' (Icc 0 T) t →
      HasDerivWithinAt (fun t => f t k) (f' k) (Icc 0 T) t := fun k hf =>
    (EuclideanSpace.proj (𝕜 := ℝ) k).hasFDerivAt.comp_hasDerivWithinAt t hf
  have area : ∀ {a b : ℝ → Four} {a' b' : Four}, HasDerivWithinAt a a' (Icc 0 T) t →
      HasDerivWithinAt b b' (Icc 0 T) t → HasDerivWithinAt (fun t => turningIn (a t) (b t) i j)
        (a' i * b t j + a t i * b' j - (a' j * b t i + a t j * b' i)) (Icc 0 T) t :=
    fun ha hb => ((part i ha).mul (part j hb)).sub ((part j ha).mul (part i hb))
  have a₁ := area ((law.place₂ t ht).sub (law.place₁ t ht))
    ((law.speed₂ t ht).sub (law.speed₁ t ht))
  have a₂ := area ((law.place₃ t ht).sub (law.place₁ t ht))
    ((law.speed₃ t ht).sub (law.speed₁ t ht))
  have a₃ := area ((law.place₃ t ht).sub (law.place₂ t ht))
    ((law.speed₃ t ht).sub (law.speed₂ t ht))
  refine ((((a₁.const_mul (m₁ * m₂)).add (a₂.const_mul (m₁ * m₃))).add
    (a₃.const_mul (m₂ * m₃))).div_const (m₁ + m₂ + m₃)).congr_deriv ?_
  simp only [pull, Pi.sub_apply, PiLp.sub_apply, PiLp.add_apply, PiLp.smul_apply, smul_eq_mul,
    norm_sub_rev (x t) (y t), norm_sub_rev (x t) (z t), norm_sub_rev (y t) (z t)]
  ring

/-- The square of an area, from its parts in the six planes. -/
theorem areaSq_is_sizeSq (a b : Four) : areaSq a b = sizeSq (turningIn a b) := by
  simp only [areaSq, sizeSq, turningIn, PiLp.inner_apply, Fin.sum_univ_four, Real.inner_apply]
  ring

/-- **No body can carry all the spin away** if its twist is not 0. The spin is that of the pair
about its centre, and that of the third about the pair. Each is in one plane, so neither has
a twist alone. -/
theorem a_pair_has_to_spin {m₁ m₂ m₃ : ℝ} (h₁ : 0 < m₁) (h₂ : 0 < m₂) (h₃ : 0 < m₃)
    (x y z u v w : Four) :
    twist (spinIn m₁ m₂ m₃ x y z u v w) ^ 2 ≤ sizeSq (spinIn m₁ m₂ m₃ x y z u v w)
      * ((m₁ * m₂ / (m₁ + m₂)) ^ 2 * areaSq (y - x) (v - u)) := by
  set n := m₁ * m₂ / (m₁ + m₂) with hn
  set k := m₃ * (m₁ + m₂) / (m₁ + m₂ + m₃) with hk
  set A := turningIn (y - x) (v - u) with hA
  set p : Four := z - (1 / (m₁ + m₂)) • (m₁ • x + m₂ • y) with hp
  set q : Four := w - (1 / (m₁ + m₂)) • (m₁ • u + m₂ • v) with hq
  set B := turningIn p q with hB
  set L := spinIn m₁ m₂ m₃ x y z u v w with hL
  have split : ∀ i j, L i j = n * A i j + k * B i j := by
    intro i j
    simp only [hL, hA, hB, hp, hq, hn, hk, spinIn, turningIn, PiLp.sub_apply, PiLp.add_apply,
      PiLp.smul_apply, smul_eq_mul]
    field_simp
    ring
  have flat : ∀ a b : Four, twist (turningIn a b) = 0 := fun a b => by
    simp only [twist, turningIn]; ring
  have tA : A 0 1 * A 2 3 - A 0 2 * A 1 3 + A 0 3 * A 1 2 = 0 := flat _ _
  have tB : B 0 1 * B 2 3 - B 0 2 * B 1 3 + B 0 3 * B 1 2 = 0 := flat _ _
  have mixed : twist L = n * (L 0 1 * A 2 3 + L 2 3 * A 0 1 - L 0 2 * A 1 3 - L 1 3 * A 0 2
      + L 0 3 * A 1 2 + L 1 2 * A 0 3) := by
    simp only [twist, split]
    linear_combination k ^ 2 * tB - n ^ 2 * tA
  rw [mixed, areaSq_is_sizeSq, ← hA]
  have cs := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ
    ![L 0 1, L 2 3, -L 0 2, -L 1 3, L 0 3, L 1 2] ![A 2 3, A 0 1, A 1 3, A 0 2, A 1 2, A 0 3]
  simp only [Fin.sum_univ_six, Matrix.cons_val] at cs
  have n2 := sq_nonneg n
  rw [mul_pow]
  unfold sizeSq
  calc _ ≤ n ^ 2 * _ := mul_le_mul_of_nonneg_left (le_trans (le_of_eq (by ring)) cs) n2
    _ = _ := by ring

/-- The energy is at least that of two of the bodies about their centre, less the pulls of the
third. -/
theorem the_energy_is_at_least_that_of_a_pair {G m₁ m₂ m₃ : ℝ} (h₁ : 0 < m₁) (h₂ : 0 < m₂)
    (h₃ : 0 < m₃) (x y z u v w : V) (apart : y ≠ x) :
    (m₁ * m₂ / (m₁ + m₂)) ^ 2 * areaSq (y - x) (v - u) / (2 * (m₁ * m₂ / (m₁ + m₂)) * ‖y - x‖ ^ 2)
      - G * m₁ * m₂ / ‖y - x‖ - G * m₁ * m₃ / ‖z - x‖ - G * m₂ * m₃ / ‖z - y‖
      ≤ energy G m₁ m₂ m₃ x y z u v w := by
  have pos : 0 < ‖y - x‖ := norm_pos_iff.2 (sub_ne_zero.2 apart)
  have tri : ‖v - u‖ ≤ ‖w - u‖ + ‖w - v‖ := by
    have := norm_sub_le (w - u) (w - v)
    rwa [sub_sub_sub_cancel_left] at this
  have area : areaSq (y - x) (v - u) ≤ ‖y - x‖ ^ 2 * ‖v - u‖ ^ 2 := by
    unfold areaSq
    rw [real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq]
    linarith [sq_nonneg ⟪y - x, v - u⟫]
  have cut : (m₁ * m₂ / (m₁ + m₂)) ^ 2 * areaSq (y - x) (v - u)
      / (2 * (m₁ * m₂ / (m₁ + m₂)) * ‖y - x‖ ^ 2) ≤ m₁ * m₂ / (2 * (m₁ + m₂)) * ‖v - u‖ ^ 2 := by
    rw [div_le_iff₀ (by positivity)]
    calc _ ≤ (m₁ * m₂ / (m₁ + m₂)) ^ 2 * (‖y - x‖ ^ 2 * ‖v - u‖ ^ 2) := by gcongr
      _ = _ := by field_simp
  have motion : m₁ * m₂ / (2 * (m₁ + m₂)) * ‖v - u‖ ^ 2 ≤ (m₁ * m₂ * ‖v - u‖ ^ 2
      + m₁ * m₃ * ‖w - u‖ ^ 2 + m₂ * m₃ * ‖w - v‖ ^ 2) / (2 * (m₁ + m₂ + m₃)) := by
    have sq : ‖v - u‖ ^ 2 ≤ (‖w - u‖ + ‖w - v‖) ^ 2 := by gcongr
    have two : m₁ * m₂ * ‖v - u‖ ^ 2
        ≤ (m₁ + m₂) * (m₁ * ‖w - u‖ ^ 2 + m₂ * ‖w - v‖ ^ 2) := by
      nlinarith [sq_nonneg (m₁ * ‖w - u‖ - m₂ * ‖w - v‖),
        mul_le_mul_of_nonneg_left sq (mul_pos h₁ h₂).le]
    rw [div_mul_eq_mul_div, div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith [mul_le_mul_of_nonneg_left two h₃.le]
  unfold energy
  linarith

/-- The square of the least spin that every pair has at all times. -/
noncomputable def leastSpinSq (m₁ m₂ m₃ : ℝ) (x y z u v w : Four) : ℝ :=
  twist (spinIn m₁ m₂ m₃ x y z u v w) ^ 2 / sizeSq (spinIn m₁ m₂ m₃ x y z u v w)

/-- How far the energy `E` is below the least that a pair with masses `m₁ m₂` and spin `√s` can
have. -/
noncomputable def spare (G m₁ m₂ E s : ℝ) : ℝ := -E - G ^ 2 * (m₁ * m₂) ^ 3 / (2 * (m₁ + m₂) * s)

/-- If there is room below that floor, then the third is near one of the pair. -/
theorem one_is_near {G m₁ m₂ m₃ s E : ℝ} (hG : 0 < G) (h₁ : 0 < m₁) (h₂ : 0 < m₂) (h₃ : 0 < m₃)
    (s0 : 0 < s) (x y z u v w : V) (apart : x ≠ y ∧ x ≠ z ∧ y ≠ z)
    (spin : s ≤ (m₁ * m₂ / (m₁ + m₂)) ^ 2 * areaSq (y - x) (v - u))
    (hE : energy G m₁ m₂ m₃ x y z u v w = E) (room : 0 < spare G m₁ m₂ E s) :
    ‖z - x‖ ≤ G * m₃ * (m₁ + m₂) / spare G m₁ m₂ E s ∨
      ‖z - y‖ ≤ G * m₃ * (m₁ + m₂) / spare G m₁ m₂ E s := by
  have r0 : 0 < ‖y - x‖ := norm_pos_iff.2 (sub_ne_zero.2 apart.1.symm)
  have a0 : 0 < ‖z - x‖ := norm_pos_iff.2 (sub_ne_zero.2 apart.2.1.symm)
  have b0 : 0 < ‖z - y‖ := norm_pos_iff.2 (sub_ne_zero.2 apart.2.2.symm)
  have low := the_energy_is_at_least_that_of_a_pair (G := G) h₁ h₂ h₃ x y z u v w apart.1.symm
  rw [hE] at low
  set r := ‖y - x‖
  set n := m₁ * m₂ / (m₁ + m₂) with hn
  have n0 : 0 < n := by positivity
  have cut : s / (2 * n * r ^ 2) ≤ n ^ 2 * areaSq (y - x) (v - u) / (2 * n * r ^ 2) := by gcongr
  have floor : -(G ^ 2 * (m₁ * m₂) ^ 3 / (2 * (m₁ + m₂) * s))
      ≤ s / (2 * n * r ^ 2) - G * m₁ * m₂ / r := by
    have square : s / (2 * n * r ^ 2) - G * m₁ * m₂ / r
        + G ^ 2 * (m₁ * m₂) ^ 3 / (2 * (m₁ + m₂) * s)
        = (s - G * (m₁ * m₂) * n * r) ^ 2 / (2 * n * r ^ 2 * s) := by
      rw [hn]; field_simp; ring
    have : 0 ≤ (s - G * (m₁ * m₂) * n * r) ^ 2 / (2 * n * r ^ 2 * s) := by positivity
    linarith
  have pulls : spare G m₁ m₂ E s ≤ G * m₁ * m₃ / ‖z - x‖ + G * m₂ * m₃ / ‖z - y‖ := by
    unfold spare; linarith
  by_contra far
  rw [not_or, not_le, not_le, div_lt_iff₀ room, div_lt_iff₀ room] at far
  set g := spare G m₁ m₂ E s
  have p₁ : G * m₁ * m₃ / ‖z - x‖ < m₁ / (m₁ + m₂) * g := by
    rw [div_lt_iff₀ a0]
    calc G * m₁ * m₃ = m₁ / (m₁ + m₂) * (G * m₃ * (m₁ + m₂)) := by field_simp
      _ < m₁ / (m₁ + m₂) * (‖z - x‖ * g) := mul_lt_mul_of_pos_left far.1 (by positivity)
      _ = _ := by ring
  have p₂ : G * m₂ * m₃ / ‖z - y‖ < m₂ / (m₁ + m₂) * g := by
    rw [div_lt_iff₀ b0]
    calc G * m₂ * m₃ = m₂ / (m₁ + m₂) * (G * m₃ * (m₁ + m₂)) := by field_simp
      _ < m₂ / (m₁ + m₂) * (‖z - y‖ * g) := mul_lt_mul_of_pos_left far.2 (by positivity)
      _ = _ := by ring
  have all : m₁ / (m₁ + m₂) * g + m₂ / (m₁ + m₂) * g = g := by field_simp
  linarith

/-- The two that are nearest are not closer than the spin allows. -/
theorem none_is_too_near {G m₁ m₂ m₃ s E : ℝ} (hG : 0 < G) (h₁ : 0 < m₁) (h₂ : 0 < m₂)
    (h₃ : 0 < m₃) (s0 : 0 < s) (x y z u v w : V) (apart : x ≠ y ∧ x ≠ z ∧ y ≠ z)
    (spin : s ≤ (m₁ * m₂ / (m₁ + m₂)) ^ 2 * areaSq (y - x) (v - u))
    (hE : energy G m₁ m₂ m₃ x y z u v w = E) (E0 : E < 0)
    (least : ‖y - x‖ ≤ ‖z - x‖ ∧ ‖y - x‖ ≤ ‖z - y‖) :
    s / (2 * (m₁ + m₂ + m₃) * (G * (m₁ * m₂ + m₁ * m₃ + m₂ * m₃))) ≤ ‖y - x‖ := by
  have r0 : 0 < ‖y - x‖ := norm_pos_iff.2 (sub_ne_zero.2 apart.1.symm)
  have low := the_energy_is_at_least_that_of_a_pair (G := G) h₁ h₂ h₃ x y z u v w apart.1.symm
  rw [hE] at low
  have p₁ : G * m₁ * m₃ / ‖z - x‖ ≤ G * m₁ * m₃ / ‖y - x‖ := by gcongr; exact least.1
  have p₂ : G * m₂ * m₃ / ‖z - y‖ ≤ G * m₂ * m₃ / ‖y - x‖ := by gcongr; exact least.2
  set r := ‖y - x‖
  set n := m₁ * m₂ / (m₁ + m₂) with hn
  have n0 : 0 < n := by positivity
  have small : n ≤ m₁ + m₂ + m₃ := by
    rw [hn, div_le_iff₀ (by positivity)]; nlinarith [mul_pos h₁ h₂, mul_pos h₁ h₃, mul_pos h₂ h₃]
  have cut : s / (2 * (m₁ + m₂ + m₃) * r ^ 2)
      ≤ n ^ 2 * areaSq (y - x) (v - u) / (2 * n * r ^ 2) :=
    div_le_div₀ (s0.le.trans spin) spin (by positivity) (by gcongr)
  have sum : G * m₁ * m₂ / r + G * m₁ * m₃ / r + G * m₂ * m₃ / r
      = G * (m₁ * m₂ + m₁ * m₃ + m₂ * m₃) / r := by ring
  have : s / (2 * (m₁ + m₂ + m₃) * r ^ 2) ≤ G * (m₁ * m₂ + m₁ * m₃ + m₂ * m₃) / r := by linarith
  rw [div_le_div_iff₀ (by positivity) r0] at this
  rw [div_le_iff₀ (by positivity)]
  refine le_of_mul_le_mul_right ?_ r0
  linarith

/-- What is checked of a start in four directions: the spin has a twist, and for each pair the
energy is below the least that the pair can have. -/
structure Held (G m₁ m₂ m₃ : ℝ) (x y z u v w : Four) : Prop where
  twisted : twist (spinIn m₁ m₂ m₃ x y z u v w) ≠ 0
  calm₃ : 0 < spare G m₁ m₂ (energy G m₁ m₂ m₃ x y z u v w) (leastSpinSq m₁ m₂ m₃ x y z u v w)
  calm₂ : 0 < spare G m₁ m₃ (energy G m₁ m₂ m₃ x y z u v w) (leastSpinSq m₁ m₂ m₃ x y z u v w)
  calm₁ : 0 < spare G m₂ m₃ (energy G m₁ m₂ m₃ x y z u v w) (leastSpinSq m₁ m₂ m₃ x y z u v w)

/-- Both bounds, for all three pairs, at any one moment. -/
theorem held_bounds {G m₁ m₂ m₃ s E : ℝ} (hG : 0 < G) (h₁ : 0 < m₁) (h₂ : 0 < m₂) (h₃ : 0 < m₃)
    {x y z u v w : Four} (twisted : twist (spinIn m₁ m₂ m₃ x y z u v w) ≠ 0)
    (hs : leastSpinSq m₁ m₂ m₃ x y z u v w = s) (hE : energy G m₁ m₂ m₃ x y z u v w = E)
    (calm₃ : 0 < spare G m₁ m₂ E s) (calm₂ : 0 < spare G m₁ m₃ E s)
    (calm₁ : 0 < spare G m₂ m₃ E s) (apart : x ≠ y ∧ x ≠ z ∧ y ≠ z) :
    (‖y - x‖ ≤ G * m₁ * (m₂ + m₃) / spare G m₂ m₃ E s + G * m₂ * (m₁ + m₃) / spare G m₁ m₃ E s ∧
      ‖z - x‖ ≤ G * m₁ * (m₂ + m₃) / spare G m₂ m₃ E s + G * m₃ * (m₁ + m₂) / spare G m₁ m₂ E s ∧
      ‖z - y‖ ≤ G * m₂ * (m₁ + m₃) / spare G m₁ m₃ E s + G * m₃ * (m₁ + m₂) / spare G m₁ m₂ E s) ∧
    0 < s / (2 * (m₁ + m₂ + m₃) * (G * (m₁ * m₂ + m₁ * m₃ + m₂ * m₃))) ∧
    (s / (2 * (m₁ + m₂ + m₃) * (G * (m₁ * m₂ + m₁ * m₃ + m₂ * m₃))) ≤ ‖y - x‖ ∧
      s / (2 * (m₁ + m₂ + m₃) * (G * (m₁ * m₂ + m₁ * m₃ + m₂ * m₃))) ≤ ‖z - x‖ ∧
      s / (2 * (m₁ + m₂ + m₃) * (G * (m₁ * m₂ + m₁ * m₃ + m₂ * m₃))) ≤ ‖z - y‖) := by
  have size0 : 0 < sizeSq (spinIn m₁ m₂ m₃ x y z u v w) := by
    refine lt_of_le_of_ne (by unfold sizeSq; positivity) fun k => twisted ?_
    have := a_pair_has_to_spin h₁ h₂ h₃ x y z u v w
    rw [← k, zero_mul] at this
    exact pow_eq_zero_iff two_ne_zero |>.1 (le_antisymm this (sq_nonneg _))
  have s0 : 0 < s := by rw [← hs]; unfold leastSpinSq; positivity
  have spin : ∀ {n₁ n₂ n₃ : ℝ} {a b c d e f : Four}, 0 < n₁ → 0 < n₂ → 0 < n₃ →
      spinIn n₁ n₂ n₃ a b c d e f = spinIn m₁ m₂ m₃ x y z u v w →
      s ≤ (n₁ * n₂ / (n₁ + n₂)) ^ 2 * areaSq (b - a) (e - d) := by
    intro n₁ n₂ n₃ a b c d e f p₁ p₂ p₃ same
    rw [← hs, leastSpinSq, div_le_iff₀ size0, ← same]
    linarith [a_pair_has_to_spin p₁ p₂ p₃ a b c d e f]
  have S₃ := spin h₁ h₂ h₃ (a := x) (b := y) (c := z) (d := u) (e := v) (f := w) rfl
  have S₂ := spin h₁ h₃ h₂ (a := x) (b := z) (c := y) (d := u) (e := w) (f := v) (by
    funext i j
    simp only [spinIn, turningIn, PiLp.sub_apply, add_right_comm m₁ m₃ m₂]
    ring)
  have S₁ := spin h₂ h₃ h₁ (a := y) (b := z) (c := x) (d := v) (e := w) (f := u) (by
    funext i j
    simp only [spinIn, turningIn, PiLp.sub_apply, (by ring : m₂ + m₃ + m₁ = m₁ + m₂ + m₃)]
    ring)
  have E₂ : energy G m₁ m₃ m₂ x z y u w v = E := by
    rw [← hE]; unfold energy
    rw [norm_sub_rev v w, norm_sub_rev y z, add_right_comm m₁ m₃ m₂]; ring
  have E₁ : energy G m₂ m₃ m₁ y z x v w u = E := by
    rw [← hE]; unfold energy
    rw [norm_sub_rev u v, norm_sub_rev u w, norm_sub_rev x y, norm_sub_rev x z,
      (by ring : m₂ + m₃ + m₁ = m₁ + m₂ + m₃)]; ring
  obtain ⟨xy, xz, yz⟩ := apart
  have N₃ := one_is_near hG h₁ h₂ h₃ s0 x y z u v w ⟨xy, xz, yz⟩ S₃ hE calm₃
  have N₂ := one_is_near hG h₁ h₃ h₂ s0 x z y u w v ⟨xz, xy, yz.symm⟩ S₂ E₂ calm₂
  have N₁ := one_is_near hG h₂ h₃ h₁ s0 y z x v w u ⟨yz, xy.symm, xz.symm⟩ S₁ E₁ calm₁
  rw [norm_sub_rev y z] at N₂
  rw [norm_sub_rev x y, norm_sub_rev x z] at N₁
  have D₃ : 0 < G * m₃ * (m₁ + m₂) / spare G m₁ m₂ E s := by positivity
  have D₂ : 0 < G * m₂ * (m₁ + m₃) / spare G m₁ m₃ E s := by positivity
  have D₁ : 0 < G * m₁ * (m₂ + m₃) / spare G m₂ m₃ E s := by positivity
  have t₁ : ‖y - x‖ ≤ ‖z - x‖ + ‖z - y‖ := by
    have := norm_sub_le (z - x) (z - y); rwa [sub_sub_sub_cancel_left] at this
  have t₂ : ‖z - x‖ ≤ ‖z - y‖ + ‖y - x‖ := norm_sub_le_norm_sub_add_norm_sub z y x
  have t₃ : ‖z - y‖ ≤ ‖z - x‖ + ‖y - x‖ := by
    have := norm_sub_le (z - x) (y - x); rwa [sub_sub_sub_cancel_right] at this
  have E0 : E < 0 := by
    have : 0 ≤ G ^ 2 * (m₁ * m₂) ^ 3 / (2 * (m₁ + m₂) * s) := by positivity
    unfold spare at calm₃; linarith
  refine ⟨⟨?_, ?_, ?_⟩, by positivity, ?_⟩
  · rcases N₁ with a | a <;> rcases N₂ with b | b <;> linarith
  · rcases N₁ with a | a <;> rcases N₃ with b | b <;> linarith
  · rcases N₂ with a | a <;> rcases N₃ with b | b <;> linarith
  · have C₃ := none_is_too_near hG h₁ h₂ h₃ s0 x y z u v w ⟨xy, xz, yz⟩ S₃ hE E0
    have C₂ := none_is_too_near hG h₁ h₃ h₂ s0 x z y u w v ⟨xz, xy, yz.symm⟩ S₂ E₂ E0
    have C₁ := none_is_too_near hG h₂ h₃ h₁ s0 y z x v w u ⟨yz, xy.symm, xz.symm⟩ S₁ E₁ E0
    rw [norm_sub_rev y z, add_right_comm m₁ m₃ m₂,
      (by ring : m₁ * m₃ + m₁ * m₂ + m₃ * m₂ = m₁ * m₂ + m₁ * m₃ + m₂ * m₃)] at C₂
    rw [norm_sub_rev x y, norm_sub_rev x z, (by ring : m₂ + m₃ + m₁ = m₁ + m₂ + m₃),
      (by ring : m₂ * m₃ + m₂ * m₁ + m₃ * m₁ = m₁ * m₂ + m₁ * m₃ + m₂ * m₃)] at C₁
    rcases le_total ‖y - x‖ ‖z - x‖ with a | a <;> rcases le_total ‖y - x‖ ‖z - y‖ with b | b <;>
      rcases le_total ‖z - x‖ ‖z - y‖ with c | c
    · have := C₃ ⟨a, b⟩; exact ⟨this, this.trans a, this.trans b⟩
    · have := C₃ ⟨a, b⟩; exact ⟨this, this.trans a, this.trans b⟩
    · have := C₁ ⟨b, b.trans a⟩; exact ⟨this.trans b, this.trans (b.trans a), this⟩
    · have := C₁ ⟨b, c⟩; exact ⟨this.trans b, this.trans c, this⟩
    · have := C₂ ⟨a, c⟩; exact ⟨this.trans a, this, this.trans c⟩
    · have := C₂ ⟨a, a.trans b⟩; exact ⟨this.trans a, this, this.trans (a.trans b)⟩
    · have := C₂ ⟨a, c⟩; exact ⟨this.trans a, this, this.trans c⟩
    · have := C₁ ⟨b, c⟩; exact ⟨this.trans b, this.trans c, this⟩

/-- **Held bodies stay together for ever**, with no mirror and any masses. A motion that goes on for
ever exists, and on every motion from this start all distances stay between `ρ` and `D`. -/
theorem held_bodies_stay_together {G m₁ m₂ m₃ : ℝ} (hG : 0 < G) (h₁ : 0 < m₁) (h₂ : 0 < m₂)
    (h₃ : 0 < m₃) {x₀ y₀ z₀ u₀ v₀ w₀ : Four} (start : Held G m₁ m₂ m₃ x₀ y₀ z₀ u₀ v₀ w₀)
    (apart : x₀ ≠ y₀ ∧ x₀ ≠ z₀ ∧ y₀ ≠ z₀) :
    ∃ ρ > 0, ∃ D, (∃ x y z u v w : ℝ → Four,
      (x 0 = x₀ ∧ y 0 = y₀ ∧ z 0 = z₀ ∧ u 0 = u₀ ∧ v 0 = v₀ ∧ w 0 = w₀) ∧
      Newton G m₁ m₂ m₃ x y z u v w (Ici 0)) ∧
    ∀ (x y z u v w : ℝ → Four) (S : Set ℝ), 0 ∈ S → S ⊆ Ici 0 → S.OrdConnected →
      (x 0 = x₀ ∧ y 0 = y₀ ∧ z 0 = z₀ ∧ u 0 = u₀ ∧ v 0 = v₀ ∧ w 0 = w₀) →
      Newton G m₁ m₂ m₃ x y z u v w S → ∀ t ∈ S,
        (ρ ≤ ‖y t - x t‖ ∧ ρ ≤ ‖z t - x t‖ ∧ ρ ≤ ‖z t - y t‖) ∧
        (‖y t - x t‖ ≤ D ∧ ‖z t - x t‖ ≤ D ∧ ‖z t - y t‖ ≤ D) := by
  set E := energy G m₁ m₂ m₃ x₀ y₀ z₀ u₀ v₀ w₀ with hE
  set s := leastSpinSq m₁ m₂ m₃ x₀ y₀ z₀ u₀ v₀ w₀ with hs
  obtain ⟨-, ρ0, close⟩ :=
    held_bounds hG h₁ h₂ h₃ start.twisted hs.symm hE.symm start.calm₃ start.calm₂ start.calm₁ apart
  set ρ := s / (2 * (m₁ + m₂ + m₃) * (G * (m₁ * m₂ + m₁ * m₃ + m₂ * m₃)))
  set D₁ := G * m₁ * (m₂ + m₃) / spare G m₂ m₃ E s with hD₁
  set D₂ := G * m₂ * (m₁ + m₃) / spare G m₁ m₃ E s with hD₂
  set D₃ := G * m₃ * (m₁ + m₂) / spare G m₁ m₂ E s with hD₃
  have all : ∀ (x y z u v w : ℝ → Four) (S : Set ℝ), 0 ∈ S → S ⊆ Ici 0 → S.OrdConnected →
      (x 0 = x₀ ∧ y 0 = y₀ ∧ z 0 = z₀ ∧ u 0 = u₀ ∧ v 0 = v₀ ∧ w 0 = w₀) →
      Newton G m₁ m₂ m₃ x y z u v w S → ∀ t ∈ S,
        (‖y t - x t‖ ≤ D₁ + D₂ ∧ ‖z t - x t‖ ≤ D₁ + D₃ ∧ ‖z t - y t‖ ≤ D₂ + D₃) ∧ 0 < ρ ∧
        (ρ ≤ ‖y t - x t‖ ∧ ρ ≤ ‖z t - x t‖ ∧ ρ ≤ ‖z t - y t‖) := by
    rintro x y z u v w S begins forward unbroken ⟨a, b, c, d, e, f⟩ law t ht
    have law' := law.mono (unbroken.out begins ht)
    have end_ : t ∈ Icc 0 t := ⟨forward ht, le_rfl⟩
    have L : spinIn m₁ m₂ m₃ (x t) (y t) (z t) (u t) (v t) (w t)
        = spinIn m₁ m₂ m₃ x₀ y₀ z₀ u₀ v₀ w₀ := by
      funext i j
      rw [the_spin_stays_in_every_plane law' i j t end_, a, b, c, d, e, f]
    have En := the_energy_stays (by positivity) law' t end_
    rw [a, b, c, d, e, f] at En
    exact held_bounds hG h₁ h₂ h₃ (by rw [L]; exact start.twisted)
      (show _ = s by rw [hs]; unfold leastSpinSq; rw [L]) En start.calm₃ start.calm₂ start.calm₁
      (law.apart t ht)
  refine ⟨ρ, ρ0, D₁ + D₂ + D₃, ?_, ?_⟩
  · refine a_motion_goes_on ρ0 close fun x y z u v w T hT at_start law => ?_
    exact (all x y z u v w (Icc 0 T) (left_mem_Icc.2 hT) Icc_subset_Ici_self ordConnected_Icc
      at_start law T (right_mem_Icc.2 hT)).2.2
  · intro x y z u v w S begins forward unbroken at_start law t ht
    obtain ⟨⟨a, b, c⟩, -, near⟩ := all x y z u v w S begins forward unbroken at_start law t ht
    have c₃ : 0 < spare G m₁ m₂ E s := start.calm₃
    have c₂ : 0 < spare G m₁ m₃ E s := start.calm₂
    have c₁ : 0 < spare G m₂ m₃ E s := start.calm₁
    have P₃ : 0 < D₃ := by positivity
    have P₂ : 0 < D₂ := by positivity
    have P₁ : 0 < D₁ := by positivity
    exact ⟨near, by linarith, by linarith, by linarith⟩

/-- Such a start, with three different masses: 1, 9/10, and 11/10. -/
theorem one_start_with_no_mirror_stays :
    let x₀ : Four := !₂[1, 0, 0, 0]
    let y₀ : Four := !₂[-1, 0, 0, 0]
    let z₀ : Four := !₂[0, 0, 4 / 3, 0]
    let u₀ : Four := !₂[0, 3 / 4, 0, 0]
    let v₀ : Four := !₂[0, -(3 / 4), 0, 0]
    let w₀ : Four := !₂[1 / 10, 0, 0, 1]
    ∃ ρ > 0, ∃ D, (∃ x y z u v w : ℝ → Four,
      (x 0 = x₀ ∧ y 0 = y₀ ∧ z 0 = z₀ ∧ u 0 = u₀ ∧ v 0 = v₀ ∧ w 0 = w₀) ∧
      Newton 1 1 (9 / 10) (11 / 10) x y z u v w (Ici 0)) ∧
    ∀ (x y z u v w : ℝ → Four) (S : Set ℝ), 0 ∈ S → S ⊆ Ici 0 → S.OrdConnected →
      (x 0 = x₀ ∧ y 0 = y₀ ∧ z 0 = z₀ ∧ u 0 = u₀ ∧ v 0 = v₀ ∧ w 0 = w₀) →
      Newton 1 1 (9 / 10) (11 / 10) x y z u v w S → ∀ t ∈ S,
        (ρ ≤ ‖y t - x t‖ ∧ ρ ≤ ‖z t - x t‖ ∧ ρ ≤ ‖z t - y t‖) ∧
        (‖y t - x t‖ ≤ D ∧ ‖z t - x t‖ ≤ D ∧ ‖z t - y t‖ ≤ D) := by
  intro x₀ y₀ z₀ u₀ v₀ w₀
  have r₁ : ‖y₀ - x₀‖ = 2 := by
    rw [EuclideanSpace.norm_eq, Real.sqrt_eq_iff_mul_self_eq (by positivity) (by norm_num)]
    norm_num [x₀, y₀, Fin.sum_univ_four]
  have r₂ : ‖z₀ - x₀‖ = 5 / 3 := by
    rw [EuclideanSpace.norm_eq, Real.sqrt_eq_iff_mul_self_eq (by positivity) (by norm_num)]
    norm_num [x₀, z₀, Fin.sum_univ_four]
  have r₃ : ‖z₀ - y₀‖ = 5 / 3 := by
    rw [EuclideanSpace.norm_eq, Real.sqrt_eq_iff_mul_self_eq (by positivity) (by norm_num)]
    norm_num [y₀, z₀, Fin.sum_univ_four]
  have s₁ : ‖v₀ - u₀‖ ^ 2 = 9 / 4 := by
    rw [EuclideanSpace.norm_sq_eq]; norm_num [u₀, v₀, Fin.sum_univ_four]
  have s₂ : ‖w₀ - u₀‖ ^ 2 = 629 / 400 := by
    rw [EuclideanSpace.norm_sq_eq]; norm_num [u₀, w₀, Fin.sum_univ_four]
  have s₃ : ‖w₀ - v₀‖ ^ 2 = 629 / 400 := by
    rw [EuclideanSpace.norm_sq_eq]; norm_num [v₀, w₀, Fin.sum_univ_four]
  have E : energy 1 1 (9 / 10) (11 / 10) x₀ y₀ z₀ u₀ v₀ w₀ = -196499 / 240000 := by
    rw [energy, r₁, r₂, r₃, s₁, s₂, s₃]; norm_num
  have tw : twist (spinIn 1 (9 / 10) (11 / 10) x₀ y₀ z₀ u₀ v₀ w₀) = 33 / 25 := by
    norm_num [twist, spinIn, turningIn, x₀, y₀, z₀, u₀, v₀, w₀, Matrix.cons_val]
  have si : sizeSq (spinIn 1 (9 / 10) (11 / 10) x₀ y₀ z₀ u₀ v₀ w₀) = 938841209 / 324000000 := by
    norm_num [sizeSq, spinIn, turningIn, x₀, y₀, z₀, u₀, v₀, w₀, Matrix.cons_val]
  have ne : ∀ {a b : Four} {r : ℝ}, ‖b - a‖ = r → 0 < r → a ≠ b := fun {a b r} h k e => by
    rw [e, sub_self, norm_zero] at h; linarith
  refine held_bodies_stay_together one_pos one_pos (by norm_num) (by norm_num)
    ⟨by rw [tw]; norm_num, ?_, ?_, ?_⟩
    ⟨ne r₁ (by norm_num), ne r₂ (by norm_num), ne r₃ (by norm_num)⟩ <;>
  · rw [spare, leastSpinSq, tw, si, E]; norm_num
