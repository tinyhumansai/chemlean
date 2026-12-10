import Mathlib

/-!
Two steps towards fencing in livelier mirrored motions, for `proof_together.chem.py`.

A motion with the mirror is known from where it is each time that the two equal bodies are nearest.
Two numbers say that: the height of the third and its speed. So the motion jumps about in a plane.
If a closed curve in that plane is carried to itself, then nothing inside can get out. The curve has
to turn by a share of a full turn that is far from every fraction. One such share is checked here.
-/

open Set Metric

/-- What a set `C` fences in: the points off it that cannot go far without crossing it. -/
def inside {E : Type*} [PseudoMetricSpace E] (C : Set E) : Set E :=
  {p | p ∈ Cᶜ ∧ Bornology.IsBounded (connectedComponentIn Cᶜ p)}

/-- In two or more directions, all that is far out hangs together. -/
theorem far_out_is_connected {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (two : 1 < Module.rank ℝ E) {R : ℝ} (hR : 0 ≤ R) : IsPreconnected {x : E | R < ‖x‖} := by
  have e : {x : E | R < ‖x‖} = (fun p : ℝ × E => p.1 • p.2) '' (Ioi R ×ˢ sphere (0 : E) 1) := by
    ext x
    constructor
    · intro hx
      have pos : 0 < ‖x‖ := hR.trans_lt hx
      refine ⟨(‖x‖, ‖x‖⁻¹ • x), ⟨hx, ?_⟩, ?_⟩
      · rw [mem_sphere_zero_iff_norm, norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ pos.ne']
      · simp [smul_smul, pos.ne']
    · rintro ⟨⟨r, u⟩, ⟨hr, hu⟩, rfl⟩
      rw [mem_sphere_zero_iff_norm] at hu
      have : 0 < r := hR.trans_lt hr
      simpa [norm_smul, hu, abs_of_pos this] using hr
  rw [e]
  exact (isPreconnected_Ioi.prod (isPreconnected_sphere two 0 1)).image _ (by fun_prop)

/-- A fence of finite size holds in only a region of finite size. -/
theorem inside_is_bounded {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (two : 1 < Module.rank ℝ E) {C : Set E} {R : ℝ} (hR : 0 ≤ R) (hC : ∀ x ∈ C, ‖x‖ ≤ R) :
    ∀ x ∈ inside C, ‖x‖ ≤ R := by
  rintro x ⟨hx, bounded⟩
  by_contra far
  rw [not_le] at far
  have all : {y : E | R < ‖y‖} ⊆ connectedComponentIn Cᶜ x :=
    (far_out_is_connected two hR).subset_connectedComponentIn far fun y hy hyC =>
      (hC y hyC).not_gt hy
  obtain ⟨B, hB⟩ := isBounded_iff_forall_norm_le.1 bounded
  have pos : 0 < ‖x‖ := hR.trans_lt far
  have big := hB (((|B| + 1) / ‖x‖ + 1) • x) (all (by
    rw [mem_ofPred_eq, norm_smul, Real.norm_of_nonneg (by positivity), add_mul,
      div_mul_cancel₀ _ pos.ne']
    linarith [abs_nonneg B]))
  rw [norm_smul, Real.norm_of_nonneg (by positivity), add_mul, div_mul_cancel₀ _ pos.ne'] at big
  linarith [le_abs_self B]

/-- **A closed fence that is carried to itself is never crossed.** `P` carries points of a plane, or
of any space with two or more directions, one to one, and without jumps either way, on an open
region that holds the fence `C` and all inside. If `P` carries `C` onto itself, then a point inside
is carried to points inside for ever, so it never gets further out than `C` does. -/
theorem a_fence_holds {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [FiniteDimensional ℝ E] (two : 1 < Module.rank ℝ E) (P : OpenPartialHomeomorph E E)
    {C : Set E} {R : ℝ} (hR : 0 ≤ R) (closed : IsClosed C) (size : ∀ x ∈ C, ‖x‖ ≤ R)
    (covered : C ∪ inside C ⊆ P.source) (carried : P '' C = C) {p : E} (hp : p ∈ inside C) :
    ∀ n : ℕ, P^[n] p ∈ inside C ∧ ‖P^[n] p‖ ≤ R := by
  have bound := inside_is_bounded two hR size
  have off : IsOpen Cᶜ := closed.isOpen_compl
  -- What is inside is open, as is what is outside.
  have same : ∀ x ∈ Cᶜ, ∀ y ∈ connectedComponentIn Cᶜ x,
      connectedComponentIn Cᶜ y = connectedComponentIn Cᶜ x := fun x _ y hy =>
    (connectedComponentIn_eq hy).symm
  have inner : IsOpen (inside C) := by
    rw [isOpen_iff_forall_mem_open]
    rintro x ⟨hx, hb⟩
    refine ⟨connectedComponentIn Cᶜ x, fun y hy => ⟨connectedComponentIn_subset _ _ hy, ?_⟩,
      off.connectedComponentIn, mem_connectedComponentIn hx⟩
    rw [same x hx y hy]; exact hb
  have outer : IsOpen (C ∪ inside C)ᶜ := by
    rw [isOpen_iff_forall_mem_open]
    intro x hx
    rw [mem_compl_iff, mem_union, not_or] at hx
    refine ⟨connectedComponentIn Cᶜ x, fun y hy hy' => ?_, off.connectedComponentIn,
      mem_connectedComponentIn hx.1⟩
    rcases hy' with h | h
    · exact connectedComponentIn_subset _ _ hy h
    · exact hx.2 ⟨hx.1, by rw [← same x hx.1 y hy]; exact h.2⟩
  have whole : IsCompact (C ∪ inside C) := by
    refine Metric.isCompact_of_isClosed_isBounded (isOpen_compl_iff.1 outer)
      (isBounded_iff_forall_norm_le.2 ⟨R, ?_⟩)
    rintro x (h | h)
    · exact size x h
    · exact bound x h
  have moved : IsCompact (P '' (C ∪ inside C)) := whole.image_of_continuousOn
    (P.continuousOn.mono covered)
  have opened : IsOpen (P '' inside C) :=
    P.isOpen_image_of_subset_source inner (subset_union_right.trans covered)
  have apart : ∀ x ∈ inside C, P x ∉ C := by
    intro x hx h
    rw [← carried] at h
    obtain ⟨y, hy, e⟩ := h
    have := P.injOn (covered (.inl hy)) (covered (.inr hx)) e
    exact hx.1 (this ▸ hy)
  have step : ∀ x ∈ inside C, P x ∈ inside C := by
    intro x hx
    refine ⟨apart x hx, moved.isBounded.subset fun y hy => ?_⟩
    -- The region that `P x` is in cannot be cut by the edge of what `P` makes of the inside.
    by_contra out
    have cover : connectedComponentIn Cᶜ (P x) ⊆ P '' inside C ∪ (P '' (C ∪ inside C))ᶜ := by
      intro q hq
      by_cases h : q ∈ P '' (C ∪ inside C)
      · rw [image_union, carried] at h
        exact .inl (h.resolve_left (connectedComponentIn_subset _ _ hq))
      · exact .inr h
    obtain ⟨q, -, ⟨r, hr, e⟩, hq⟩ := isPreconnected_connectedComponentIn (P '' inside C)
      (P '' (C ∪ inside C))ᶜ opened moved.isClosed.isOpen_compl cover
      ⟨P x, mem_connectedComponentIn (apart x hx), mem_image_of_mem _ hx⟩ ⟨y, hy, out⟩
    exact hq ⟨r, .inr hr, e⟩
  intro n
  have : P^[n] p ∈ inside C := by
    induction n with
    | zero => exact hp
    | succ n ih => rw [Function.iterate_succ_apply']; exact step _ ih
  exact ⟨this, bound _ this⟩

/-- **A share of a turn that is far from every fraction.** For `w = (405 - √5) / 1390`, which is
about 0.28976, `k` turns by `w` miss a whole number of turns by at least `1 / (6 k)`, for every `k`
from 1 up. -/
theorem the_share_is_far_from_fractions (k : ℕ) (hk : 1 ≤ k) (l : ℤ) :
    1 / (6 * k : ℝ) ≤ |k * ((405 - √5) / 1390) - l| := by
  have sq : √5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have lo : 2.236 < √5 := by rw [Real.lt_sqrt] <;> norm_num
  have hi : √5 < 2.2361 := by rw [Real.sqrt_lt'] <;> norm_num
  have k0 : (1 : ℝ) ≤ k := by exact_mod_cast hk
  by_contra near
  rw [not_le] at near
  rcases Nat.lt_or_ge k 6 with small | big
  · rw [abs_lt] at near
    obtain ⟨n₁, n₂⟩ := near
    interval_cases k <;> norm_num at n₁ n₂ <;> rcases le_or_gt l 0 with h | h
    · have : (l : ℝ) ≤ 0 := by exact_mod_cast h
      linarith
    · have : (1 : ℝ) ≤ l := by exact_mod_cast h
      linarith
    · have : (l : ℝ) ≤ 0 := by exact_mod_cast h
      linarith
    · have : (1 : ℝ) ≤ l := by exact_mod_cast h
      linarith
    · have : (l : ℝ) ≤ 0 := by exact_mod_cast h
      linarith
    · have : (1 : ℝ) ≤ l := by exact_mod_cast h
      linarith
    · have : (l : ℝ) ≤ 0 := by exact_mod_cast h
      linarith
    · rcases le_or_gt l 1 with h' | h'
      · have : (l : ℝ) ≤ 1 := by exact_mod_cast h'
        linarith
      · have : (2 : ℝ) ≤ l := by exact_mod_cast h'
        linarith
    · have : (l : ℝ) ≤ 0 := by exact_mod_cast h
      linarith
    · rcases le_or_gt l 1 with h' | h'
      · have : (l : ℝ) ≤ 1 := by exact_mod_cast h'
        linarith
      · have : (2 : ℝ) ≤ l := by exact_mod_cast h'
        linarith
  · have k6 : (6 : ℝ) ≤ k := by exact_mod_cast big
    set X : ℝ := 405 * k - 1390 * l - √5 * k with hX
    have e : k * ((405 - √5) / 1390) - l = X / 1390 := by rw [hX]; ring
    rw [e, abs_div, abs_of_pos (by norm_num : (0 : ℝ) < 1390), div_lt_div_iff₀ (by norm_num)
      (by positivity), one_mul] at near
    -- The product with the other root is a whole number times 2780, and it is not 0.
    have whole : X * (X + 2 * √5 * k)
        = 2780 * ((59 * k ^ 2 - 405 * k * l + 695 * l ^ 2 : ℤ) : ℝ) := by
      push_cast
      rw [hX]
      linear_combination (-(k : ℝ) ^ 2) * sq
    have not0 : (59 * k ^ 2 - 405 * k * l + 695 * l ^ 2 : ℤ) ≠ 0 := by
      intro h
      rw [h, Int.cast_zero, mul_zero] at whole
      have irr : Irrational √5 := by
        simpa using Nat.Prime.irrational_sqrt (show Nat.Prime 5 by norm_num)
      rcases mul_eq_zero.1 whole with h | h
      · refine irr ⟨(405 * k - 1390 * l) / k, ?_⟩
        push_cast
        rw [div_eq_iff (by positivity)]; linarith
      · refine irr ⟨-(405 * k - 1390 * l) / k, ?_⟩
        push_cast
        rw [div_eq_iff (by positivity)]; linarith
    have one : (1 : ℝ) ≤ |((59 * k ^ 2 - 405 * k * l + 695 * l ^ 2 : ℤ) : ℝ)| := by
      exact_mod_cast Int.one_le_abs not0
    have large : 2780 ≤ |X| * |X + 2 * √5 * k| := by
      rw [← abs_mul, whole, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 2780)]
      linarith
    have other : |X + 2 * √5 * k| ≤ |X| + 2 * √5 * k :=
      (abs_add_le _ _).trans (by rw [abs_of_pos (by positivity : 0 < 2 * √5 * (k : ℝ))])
    have x0 := abs_nonneg X
    have xk : |X| * k < 232 := by linarith
    have x39 : |X| < 39 := by nlinarith
    have a : |X| * |X + 2 * √5 * k| ≤ |X| * (|X| + 2 * √5 * k) :=
      mul_le_mul_of_nonneg_left other x0
    nlinarith [mul_nonneg x0 (by linarith : (0 : ℝ) ≤ k)]
