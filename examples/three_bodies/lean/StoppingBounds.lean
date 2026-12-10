import Mathlib

/-!
A strict inequality that holds for the true motion is also found by a program that knows the motion
only within bounds, if the bounds are tight enough. This is Lemma 3 of
`notes/2-every-escape-is-found.md`.
-/

open Filter Topology

/-- A formula in some inputs, made of sums, products, one over a number, and roots. -/
inductive Formula (ν : Type*)
  | input (i : ν)
  | exact (c : ℝ)
  | neg (a : Formula ν)
  | add (a b : Formula ν)
  | mul (a b : Formula ν)
  | inv (a : Formula ν)
  | root (a : Formula ν)

variable {ν : Type*}

/-- What the formula is for exact inputs. -/
noncomputable def Formula.value (x : ν → ℝ) : Formula ν → ℝ
  | .input i => x i
  | .exact c => c
  | .neg a => -a.value x
  | .add a b => a.value x + b.value x
  | .mul a b => a.value x * b.value x
  | .inv a => (a.value x)⁻¹
  | .root a => Real.sqrt (a.value x)

/-- It never divides by 0, and takes roots only of numbers above 0. -/
def Formula.Sound (x : ν → ℝ) : Formula ν → Prop
  | .input _ => True
  | .exact _ => True
  | .neg a => a.Sound x
  | .add a b => a.Sound x ∧ b.Sound x
  | .mul a b => a.Sound x ∧ b.Sound x
  | .inv a => a.Sound x ∧ a.value x ≠ 0
  | .root a => a.Sound x ∧ 0 < a.value x

/-- `m ± e` is `F ± D` after rounding to a share `u`. -/
def Rounded (u F D m e : ℝ) : Prop :=
  |m - F| ≤ u * (|F| + D) ∧ 0 ≤ e ∧ e ≤ D + u * (|F| + D)

/-- The program can work out `m ± e` for the formula from the bounds `(b i).1 ± (b i).2` on its
inputs, if it rounds to a share `u`. The bounds are those of `balls.py`. It refuses to divide by a
bound that holds 0, and to take the root of one that reaches below 0. -/
inductive Worked (u : ℝ) (b : ν → ℝ × ℝ) : Formula ν → ℝ → ℝ → Prop
  | input (i : ν) : Worked u b (.input i) (b i).1 (b i).2
  | exact (c m e : ℝ) : Rounded u c 0 m e → Worked u b (.exact c) m e
  | neg {a x dx} : Worked u b a x dx → Worked u b (.neg a) (-x) dx
  | add {a a' x dx y dy m e} : Worked u b a x dx → Worked u b a' y dy →
      Rounded u (x + y) (dx + dy) m e → Worked u b (.add a a') m e
  | mul {a a' x dx y dy m e} : Worked u b a x dx → Worked u b a' y dy →
      Rounded u (x * y) (|x| * dy + (|y| + dy) * dx) m e → Worked u b (.mul a a') m e
  | inv {a x dx m e} : Worked u b a x dx → dx < |x| →
      Rounded u x⁻¹ (dx / (|x| * (|x| - dx))) m e → Worked u b (.inv a) m e
  | root {a x dx m e} : Worked u b a x dx → dx ≤ x → 0 < x →
      Rounded u (Real.sqrt x) (dx / Real.sqrt x) m e → Worked u b (.root a) m e

/-- The bounds on the inputs are within `δ` of `x`, and so narrow. -/
def Tight (δ : ℝ) (x : ν → ℝ) (b : ν → ℝ × ℝ) : Prop :=
  ∀ i, |(b i).1 - x i| < δ ∧ 0 ≤ (b i).2 ∧ (b i).2 < δ

lemma Tight.wider {δ δ' : ℝ} {x : ν → ℝ} {b : ν → ℝ × ℝ} (h : Tight δ x b) (w : δ ≤ δ') :
    Tight δ' x b :=
  fun i => ⟨(h i).1.trans_le w, (h i).2.1, (h i).2.2.trans_le w⟩

lemma settle {F D : ℝ × ℝ × ℝ × ℝ → ℝ} {x y : ℝ} (hF : ContinuousAt F (x, 0, y, 0))
    (hD : ContinuousAt D (x, 0, y, 0)) (D0 : D (x, 0, y, 0) = 0) {ε : ℝ} (hε : 0 < ε) :
    ∃ η > 0, ∀ x' dx y' dy u, |x' - x| < η → 0 ≤ dx → dx < η → |y' - y| < η → 0 ≤ dy → dy < η →
      0 ≤ u → u < η → ∀ m e, Rounded u (F (x', dx, y', dy)) (D (x', dx, y', dy)) m e →
        |m - F (x, 0, y, 0)| < ε ∧ 0 ≤ e ∧ e < ε := by
  have hu : ContinuousAt (fun p : ℝ × ℝ × ℝ × ℝ × ℝ =>
      |F p.2 - F (x, 0, y, 0)| + |D p.2| + p.1 * (|F p.2| + D p.2)) (0, x, 0, y, 0) := by
    have s : ContinuousAt (fun p : ℝ × ℝ × ℝ × ℝ × ℝ => p.2) (0, x, 0, y, 0) :=
      continuous_snd.continuousAt
    have f := ContinuousAt.comp (f := fun p : ℝ × ℝ × ℝ × ℝ × ℝ => p.2)
      (x := (0, x, 0, y, 0)) hF s
    have d := ContinuousAt.comp (f := fun p : ℝ × ℝ × ℝ × ℝ × ℝ => p.2)
      (x := (0, x, 0, y, 0)) hD s
    exact ((f.sub continuousAt_const).abs.add d.abs).add
      (continuous_fst.continuousAt.mul (f.abs.add d))
  obtain ⟨η, η0, h⟩ := Metric.continuousAt_iff.1 hu ε hε
  refine ⟨η, η0, fun x' dx y' dy u hx d0 hdx hy e0 hdy u0 hu m e hr => ?_⟩
  have := h (x := (u, x', dx, y', dy)) (by
    simp only [Prod.dist_eq, Real.dist_eq, max_lt_iff, sub_zero]
    exact ⟨by rwa [abs_of_nonneg u0], hx, by rwa [abs_of_nonneg d0], hy, by rwa [abs_of_nonneg e0]⟩)
  simp only [D0, sub_self, abs_zero, zero_mul, add_zero, Real.dist_eq, sub_zero] at this
  obtain ⟨r1, r2, r3⟩ := hr
  have a := (le_abs_self _).trans_lt this
  have b := abs_sub_le m (F (x', dx, y', dy)) (F (x, 0, y, 0))
  have c := le_abs_self (D (x', dx, y', dy))
  have c' := abs_nonneg (D (x', dx, y', dy))
  have c'' := abs_nonneg (F (x', dx, y', dy) - F (x, 0, y, 0))
  exact ⟨by linarith, r2, by linarith⟩

lemma rounds_itself (u F D : ℝ) (hu : 0 ≤ u) (hD : 0 ≤ D) : Rounded u F D F D := by
  have : 0 ≤ u * (|F| + D) := by positivity
  exact ⟨by simpa using this, hD, by linarith⟩

/-- Tight enough bounds on the inputs give bounds on the formula as tight as we like. -/
lemma tight_in_tight_out (x : ν → ℝ) (a : Formula ν) (ok : a.Sound x) :
    ∀ ε > 0, ∃ δ > 0, ∀ u b, 0 ≤ u → u < δ → Tight δ x b →
      (∃ m e, Worked u b a m e) ∧
        ∀ m e, Worked u b a m e → |m - a.value x| < ε ∧ 0 ≤ e ∧ e < ε := by
  induction a with
  | input i =>
    intro ε hε
    refine ⟨ε, hε, fun u b _ _ hb => ⟨⟨_, _, .input i⟩, fun m e h => ?_⟩⟩
    cases h; exact hb i
  | exact c =>
    intro ε hε
    obtain ⟨η, η0, h⟩ := settle (F := fun _ => c) (D := fun _ => 0) (x := 0) (y := 0)
      continuousAt_const continuousAt_const rfl hε
    refine ⟨η, η0, fun u b u0 hu _ => ⟨⟨_, _, .exact c c 0 (rounds_itself u c 0 u0 le_rfl)⟩,
      fun m e w => ?_⟩⟩
    cases w with
    | exact _ _ _ r => exact h 0 0 0 0 u (by simpa) le_rfl η0 (by simpa) le_rfl η0 u0 hu m e r
  | neg a ih =>
    intro ε hε
    obtain ⟨δ, δ0, h⟩ := ih ok ε hε
    refine ⟨δ, δ0, fun u b u0 hu hb => ⟨?_, fun m e w => ?_⟩⟩
    · obtain ⟨m, e, w⟩ := (h u b u0 hu hb).1
      exact ⟨_, _, .neg w⟩
    · cases w with
      | neg w =>
        have := (h u b u0 hu hb).2 _ _ w
        refine ⟨?_, this.2⟩
        rw [Formula.value, ← abs_neg]; convert this.1 using 2; ring
  | add a a' ih ih' =>
    intro ε hε
    obtain ⟨η, η0, h⟩ := settle (F := fun p => p.1 + p.2.2.1) (D := fun p => p.2.1 + p.2.2.2)
      (x := a.value x) (y := a'.value x) (by fun_prop) (by fun_prop) (by simp) hε
    obtain ⟨δ, δ0, i⟩ := ih ok.1 η η0
    obtain ⟨δ', δ0', i'⟩ := ih' ok.2 η η0
    refine ⟨min η (min δ δ'), by positivity, fun u b u0 hu hb => ?_⟩
    simp only [lt_min_iff] at hu
    have j := i u b u0 hu.2.1 (hb.wider ((min_le_right _ _).trans (min_le_left _ _)))
    have j' := i' u b u0 hu.2.2 (hb.wider ((min_le_right _ _).trans (min_le_right _ _)))
    constructor
    · obtain ⟨m, e, w⟩ := j.1
      obtain ⟨m', e', w'⟩ := j'.1
      exact ⟨_, _, .add w w' (rounds_itself _ _ _ u0
        (add_nonneg (j.2 _ _ w).2.1 (j'.2 _ _ w').2.1))⟩
    · intro m e w
      cases w with
      | add w w' r =>
        have k := j.2 _ _ w
        have k' := j'.2 _ _ w'
        exact h _ _ _ _ u k.1 k.2.1 k.2.2 k'.1 k'.2.1 k'.2.2 u0 hu.1 m e r
  | mul a a' ih ih' =>
    intro ε hε
    obtain ⟨η, η0, h⟩ := settle (F := fun p => p.1 * p.2.2.1)
      (D := fun p => |p.1| * p.2.2.2 + (|p.2.2.1| + p.2.2.2) * p.2.1)
      (x := a.value x) (y := a'.value x) (by fun_prop) (by fun_prop) (by simp) hε
    obtain ⟨δ, δ0, i⟩ := ih ok.1 η η0
    obtain ⟨δ', δ0', i'⟩ := ih' ok.2 η η0
    refine ⟨min η (min δ δ'), by positivity, fun u b u0 hu hb => ?_⟩
    simp only [lt_min_iff] at hu
    have j := i u b u0 hu.2.1 (hb.wider ((min_le_right _ _).trans (min_le_left _ _)))
    have j' := i' u b u0 hu.2.2 (hb.wider ((min_le_right _ _).trans (min_le_right _ _)))
    constructor
    · obtain ⟨m, e, w⟩ := j.1
      obtain ⟨m', e', w'⟩ := j'.1
      have := (j.2 _ _ w).2.1
      have := (j'.2 _ _ w').2.1
      exact ⟨_, _, .mul w w' (rounds_itself _ _ _ u0 (by positivity))⟩
    · intro m e w
      cases w with
      | mul w w' r =>
        have k := j.2 _ _ w
        have k' := j'.2 _ _ w'
        exact h _ _ _ _ u k.1 k.2.1 k.2.2 k'.1 k'.2.1 k'.2.2 u0 hu.1 m e r
  | inv a ih =>
    intro ε hε
    have x0 : 0 < |a.value x| := abs_pos.2 ok.2
    have below : ContinuousAt (fun p : ℝ × ℝ × ℝ × ℝ => |p.1| * (|p.1| - p.2.1))
        (a.value x, 0, 0, 0) := by fun_prop
    obtain ⟨η, η0, h⟩ := settle (F := fun p => p.1⁻¹)
      (D := fun p => p.2.1 / (|p.1| * (|p.1| - p.2.1)))
      (x := a.value x) (y := 0) (continuousAt_fst.inv₀ ok.2)
      ((by fun_prop : ContinuousAt (fun p : ℝ × ℝ × ℝ × ℝ => p.2.1) _).div below
        (by simpa using ok.2)) (by simp) hε
    obtain ⟨δ, δ0, i⟩ := ih ok.1 (min η (|a.value x| / 2)) (by positivity)
    refine ⟨min η δ, by positivity, fun u b u0 hu hb => ?_⟩
    simp only [lt_min_iff] at hu
    have j := i u b u0 hu.2 (hb.wider (min_le_right _ _))
    constructor
    · obtain ⟨m, e, w⟩ := j.1
      have k := j.2 _ _ w
      simp only [lt_min_iff] at k
      have : |a.value x| - |m| ≤ |m - a.value x| := by
        rw [abs_sub_comm]; exact abs_sub_abs_le_abs_sub _ _
      have wide : e < |m| := by linarith [k.1.2, k.2.2.2]
      have e0 := k.2.1
      have : 0 ≤ |m| - e := by linarith
      exact ⟨_, _, .inv w wide (rounds_itself _ _ _ u0 (by positivity))⟩
    · intro m e w
      cases w with
      | inv w _ r =>
        have k := j.2 _ _ w
        simp only [lt_min_iff] at k
        exact h _ _ 0 0 u k.1.1 k.2.1 k.2.2.1 (by simpa) le_rfl η0 u0 hu.1 m e r
  | root a ih =>
    intro ε hε
    have x0 := ok.2
    obtain ⟨η, η0, h⟩ := settle (F := fun p => Real.sqrt p.1)
      (D := fun p => p.2.1 / Real.sqrt p.1)
      (x := a.value x) (y := 0) (by fun_prop)
      (ContinuousAt.div (by fun_prop) (by fun_prop) (Real.sqrt_pos.2 x0).ne') (by simp) hε
    obtain ⟨δ, δ0, i⟩ := ih ok.1 (min η (a.value x / 2)) (by positivity)
    refine ⟨min η δ, by positivity, fun u b u0 hu hb => ?_⟩
    simp only [lt_min_iff] at hu
    have j := i u b u0 hu.2 (hb.wider (min_le_right _ _))
    constructor
    · obtain ⟨m, e, w⟩ := j.1
      have k := j.2 _ _ w
      simp only [lt_min_iff] at k
      have := (abs_lt.1 k.1.2).1
      have e0 := k.2.1
      exact ⟨_, _, .root w (by linarith [k.2.2.2]) (by linarith)
        (rounds_itself _ _ _ u0 (by positivity))⟩
    · intro m e w
      cases w with
      | root w _ _ r =>
        have k := j.2 _ _ w
        simp only [lt_min_iff] at k
        exact h _ _ 0 0 u k.1.1 k.2.1 k.2.2.1 (by simpa) le_rfl η0 u0 hu.1 m e r

/-- If a formula of the true motion is above 0 all through a closed stretch of time, then it is also
surely above 0 when it is worked out from bounds, if they are tight enough and little is rounded.
One tightness serves for the whole stretch, and the program refuses none of them. -/
theorem a_strict_test_passes_on_tight_bounds [Finite ν] (x : ℝ → ν → ℝ) (T T₁ : ℝ)
    (moves : ContinuousOn x (Set.Icc T T₁)) (a : Formula ν)
    (ok : ∀ t ∈ Set.Icc T T₁, a.Sound (x t)) (holds : ∀ t ∈ Set.Icc T T₁, 0 < a.value (x t)) :
    ∃ δ > 0, ∀ t ∈ Set.Icc T T₁, ∀ u b, 0 ≤ u → u < δ → Tight δ (x t) b →
      (∃ m e, Worked u b a m e) ∧ ∀ m e, Worked u b a m e → 0 < m - e := by
  have := Fintype.ofFinite ν
  have each : ∀ t ∈ Set.Icc T T₁, ∃ δ > 0, ∀ᶠ s in 𝓝[Set.Icc T T₁] t, ∀ u b, 0 ≤ u → u < δ →
      Tight δ (x s) b → (∃ m e, Worked u b a m e) ∧ ∀ m e, Worked u b a m e → 0 < m - e := by
    intro t ht
    obtain ⟨δ, δ0, h⟩ := tight_in_tight_out (x t) a (ok t ht) (a.value (x t) / 2)
      (by linarith [holds t ht])
    refine ⟨δ / 2, by positivity, ?_⟩
    filter_upwards [Metric.tendsto_nhds.1 (moves t ht) (δ / 2) (by positivity)]
      with s hs u b u0 hu hb
    have near : Tight δ (x t) b := fun i => by
      have c := (dist_le_pi_dist (x s) (x t) i).trans_lt hs
      rw [Real.dist_eq] at c
      have := abs_sub_le (b i).1 (x s i) (x t i)
      exact ⟨by linarith [(hb i).1], (hb i).2.1, by linarith [(hb i).2.2]⟩
    obtain ⟨k, l⟩ := h u b u0 (by linarith) near
    refine ⟨k, fun m e w => ?_⟩
    have := l m e w
    linarith [(abs_lt.1 this.1).1, this.2.2]
  refine isCompact_Icc.induction_on (p := fun s => ∃ δ > 0, ∀ t ∈ s, ∀ u b, 0 ≤ u → u < δ →
      Tight δ (x t) b → (∃ m e, Worked u b a m e) ∧ ∀ m e, Worked u b a m e → 0 < m - e)
    ⟨1, one_pos, by simp⟩ ?_ ?_ ?_
  · rintro s s' sub ⟨δ, δ0, h⟩
    exact ⟨δ, δ0, fun t ht => h t (sub ht)⟩
  · rintro s s' ⟨δ, δ0, h⟩ ⟨δ', δ0', h'⟩
    refine ⟨min δ δ', by positivity, fun t ht u b u0 hu hb => ?_⟩
    rw [lt_min_iff] at hu
    rcases ht with ht | ht
    · exact h t ht u b u0 hu.1 (hb.wider (min_le_left _ _))
    · exact h' t ht u b u0 hu.2 (hb.wider (min_le_right _ _))
  · intro t ht
    obtain ⟨δ, δ0, h⟩ := each t ht
    exact ⟨_, h, δ, δ0, fun s hs => hs⟩
