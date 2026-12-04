/-
# The pilot weight: deterministic core of the fifth remark after Theorem 1 — paper theory.tex,
remark "The pilot weight", second paragraph ("Convergence of the weight is more than the proof
uses"), and the selection argument of the proof of Proposition 1.2 (appendix-proofs.tex) to which
it refers.  Unit U16 (third run, 2026-12-04).

Setting (deterministic: one fixed sample).  `E` is a real normed space holding the moment vectors
(the paper's `ℝ^K` with the Euclidean norm; no inner product is needed, because the weight enters
only through its two-sided bounds).  The weight is a function `w : E → ℝ`, to be read as the
quadratic form `w v = v' Ω̂⁻¹ v`, with
  `a * ‖v‖^2 ≤ w v ≤ b * ‖v‖^2` for all `v`,
where `a` stands for `1/λ_max(Ω̂)` and `b` for `1/λ_min(Ω̂)`.  THE WEIGHT IS STATED AS A QUADRATIC
FORM WITH THESE BOUNDS, not as a symmetric matrix with eigenvalue bounds: the passage from
`λ_min`, `λ_max` to the two inequalities (the Rayleigh quotient) is not formalized here.  Neither
linearity nor homogeneity of `w` is used.  `n : ℝ` is the sample size, `g0 : E` the sample moment
at the true function, `g : Θ → E` the sample moment map `θ ↦ ĝ(s,θ)` of a tree, `Θ` its
parameter set (a type; take a subtype for a subset).

What is proved (numbering of the unit's plan):
1. `true_tree_bound`: `Jstar ≤ n * w g0` gives `Jstar ≤ b * (n * ‖g0‖^2)`.
2. `wrong_tree_bound` (every `θ`), `wrong_tree_bound_of_eq` (`Js = n * w (g θ)` for some `θ`),
   `wrong_tree_bound_iInf` (`Js = ⨅ θ, n * w (g θ)`, `Θ` nonempty): `a * (n * δ) ≤ Js` when
   `δ ≤ ‖g θ‖^2` for every `θ`.
3. `selection_wrong`, `selection_over` (from the bounds of 1 and 2) and `selection_wrong_assembled`,
   `selection_over_assembled` (from the primitive hypotheses): the wrong tree, and the
   over-parameterized true tree, lose on the penalized criterion.
4. `descent_bound`: a first step with `‖g θhat‖^2 ≤ ‖g0‖^2` and any second step with
   `w (g θtilde) ≤ w (g θhat)` give `n * w (g θtilde) ≤ b * (n * ‖g0‖^2)`.
   `descent_bound_weighted` is the same when the first step minimizes a WEIGHTED criterion `w1`
   (the paper's 2SLS first step, `w1 v = v' Ŵ v`, `a1 ‖v‖^2 ≤ w1 v ≤ b1 ‖v‖^2`): the bound is then
   `b * (b1 / a1) * (n * ‖g0‖^2)`, with the condition number `b1 / a1` of the first-step weight.
5. `finite_grid`: if the weight is one of finitely many forms `w j`, `j ∈ s`, each with bounds
   `a j`, `b j` and `0 < a j`, then the form chosen by an arbitrary index `jhat ∈ s` has the bounds
   `min_j a j > 0` and `max_j b j`.
6. `consistency_step`: `‖g_sel‖^2 ≤ (b * (n * ‖g0‖^2) + pen_star) / (a * n)` for the selected
   candidate.

Hypotheses of the Lean statements beyond, or different from, the plan's six items:
* Signs are asked only where used: `0 ≤ n` in items 1, 2, 4 (`0 < n` in item 6), `0 ≤ a` in item 2
  (`0 < a` in items 5, 6), `0 ≤ b` in item 4.  `0 ≤ b` follows from `0 < a ≤ b`, and also from the
  two bounds at any `v ≠ 0`; `a ≤ b` itself is never used.
* Item 6 takes `Jstar ≤ n * w g0` (the hypothesis of item 1) in addition to the three hypotheses
  the plan lists; without a bound on `Jstar` the conclusion is false.
* Item 4, `descent_bound`, takes `‖g θhat‖^2 ≤ ‖g0‖^2` as a hypothesis, as the plan does.  This is
  what an UNWEIGHTED first step delivers.  The paper's first step minimizes `ĝ'Ŵĝ` with the 2SLS
  weight, for which the hypothesis that the minimization delivers is `w1 (g θhat) ≤ w1 g0`;
  `descent_bound_weighted` covers that case, with the extra factor `b1 / a1`.
* Item 2, infimum form: `[Nonempty Θ]` (over an empty set Lean's real infimum is `0`).
No conclusion is weakened.  Not formalized: every probabilistic statement of the remark (that the
bounds hold with `a`, `b` bounded away from `0` and `∞` with probability tending to one, the
convergence of the fixed-dimension sieve pilot, `n‖ĝ(f₀)‖² = O_p(1)`, and the uniform law that
gives `δ > 0` for a wrong tree).  There is no `sorry`.
-/
import Mathlib

noncomputable section

namespace SymbolicIV.PilotWeight

variable {E : Type*} [NormedAddCommGroup E] {Θ : Type*}

/-! ## 1. The true tree -/

/-- Item 1.  If the true tree's statistic is at most the weighted criterion at the true constants,
`Jstar ≤ n * w g0`, then `Jstar ≤ b * (n * ‖g0‖^2)` (the paper's
`J_n(s*) ≤ ‖√n ĝ(f₀)‖² / λ_min(Ω̂)`). -/
theorem true_tree_bound (w : E → ℝ) (b n : ℝ) (hn : 0 ≤ n)
    (hw_hi : ∀ v, w v ≤ b * ‖v‖ ^ 2)
    (g0 : E) (Jstar : ℝ) (hstar : Jstar ≤ n * w g0) :
    Jstar ≤ b * (n * ‖g0‖ ^ 2) := by
  have h := mul_le_mul_of_nonneg_left (hw_hi g0) hn
  calc Jstar ≤ n * w g0 := hstar
    _ ≤ n * (b * ‖g0‖ ^ 2) := h
    _ = b * (n * ‖g0‖ ^ 2) := by ring

/-! ## 2. A wrong tree -/

/-- Item 2, "for every `θ`" form: `a * (n * δ) ≤ n * w (g θ)` when `δ ≤ ‖g θ‖^2` on the parameter
set (the paper's `J_n(s) ≥ n min_θ ‖ĝ(s,θ)‖² / λ_max(Ω̂)`). -/
theorem wrong_tree_bound (w : E → ℝ) (a n : ℝ) (ha : 0 ≤ a) (hn : 0 ≤ n)
    (hw_lo : ∀ v, a * ‖v‖ ^ 2 ≤ w v)
    (g : Θ → E) (δ : ℝ) (hδ : ∀ θ, δ ≤ ‖g θ‖ ^ 2) (θ : Θ) :
    a * (n * δ) ≤ n * w (g θ) := by
  have h1 : a * δ ≤ a * ‖g θ‖ ^ 2 := mul_le_mul_of_nonneg_left (hδ θ) ha
  have h2 : n * (a * δ) ≤ n * w (g θ) :=
    mul_le_mul_of_nonneg_left (h1.trans (hw_lo (g θ))) hn
  calc a * (n * δ) = n * (a * δ) := by ring
    _ ≤ n * w (g θ) := h2

/-- Item 2 with the statistic attained at some `θ`: `Js = n * w (g θ)`. -/
theorem wrong_tree_bound_of_eq (w : E → ℝ) (a n : ℝ) (ha : 0 ≤ a) (hn : 0 ≤ n)
    (hw_lo : ∀ v, a * ‖v‖ ^ 2 ≤ w v)
    (g : Θ → E) (δ : ℝ) (hδ : ∀ θ, δ ≤ ‖g θ‖ ^ 2)
    (Js : ℝ) (hJs : ∃ θ, Js = n * w (g θ)) :
    a * (n * δ) ≤ Js := by
  obtain ⟨θ, rfl⟩ := hJs
  exact wrong_tree_bound w a n ha hn hw_lo g δ hδ θ

/-- Item 2, infimum form: `Js = ⨅ θ, n * w (g θ)` over a nonempty parameter set. -/
theorem wrong_tree_bound_iInf [Nonempty Θ] (w : E → ℝ) (a n : ℝ) (ha : 0 ≤ a) (hn : 0 ≤ n)
    (hw_lo : ∀ v, a * ‖v‖ ^ 2 ≤ w v)
    (g : Θ → E) (δ : ℝ) (hδ : ∀ θ, δ ≤ ‖g θ‖ ^ 2) :
    a * (n * δ) ≤ ⨅ θ, n * w (g θ) :=
  le_ciInf fun θ => wrong_tree_bound w a n ha hn hw_lo g δ hδ θ

/-! ## 3. Selection -/

/-- Item 3, wrong tree, from the bounds of items 1 and 2: if
`a * (n * δ) + pen_s > b * (n * ‖g0‖^2) + pen_star`, the wrong tree loses. -/
theorem selection_wrong (a b n δ : ℝ) (g0 : E) (Js Jstar pen_s pen_star : ℝ)
    (hstar : Jstar ≤ b * (n * ‖g0‖ ^ 2)) (hs : a * (n * δ) ≤ Js)
    (hsep : a * (n * δ) + pen_s > b * (n * ‖g0‖ ^ 2) + pen_star) :
    Js + pen_s > Jstar + pen_star := by
  linarith

/-- Item 3, over-parameterized true tree: if `Js ≥ 0` and
`pen_s - pen_star > b * (n * ‖g0‖^2)`, it loses on the penalty. -/
theorem selection_over (b n : ℝ) (g0 : E) (Js Jstar pen_s pen_star : ℝ)
    (hstar : Jstar ≤ b * (n * ‖g0‖ ^ 2)) (hJs : 0 ≤ Js)
    (hpen : pen_s - pen_star > b * (n * ‖g0‖ ^ 2)) :
    Js + pen_s > Jstar + pen_star := by
  linarith

/-- Items 1–3 assembled for a wrong tree: weight bounds, `Jstar ≤ n * w g0`,
`Js = n * w (g θ)` for some `θ`, `δ ≤ ‖g θ‖^2` for every `θ`, and the separation condition give
`Js + pen_s > Jstar + pen_star`. -/
theorem selection_wrong_assembled (w : E → ℝ) (a b n : ℝ) (ha : 0 ≤ a) (hn : 0 ≤ n)
    (hw_lo : ∀ v, a * ‖v‖ ^ 2 ≤ w v) (hw_hi : ∀ v, w v ≤ b * ‖v‖ ^ 2)
    (g0 : E) (g : Θ → E) (δ : ℝ) (hδ : ∀ θ, δ ≤ ‖g θ‖ ^ 2)
    (Js Jstar pen_s pen_star : ℝ)
    (hstar : Jstar ≤ n * w g0) (hJs : ∃ θ, Js = n * w (g θ))
    (hsep : a * (n * δ) + pen_s > b * (n * ‖g0‖ ^ 2) + pen_star) :
    Js + pen_s > Jstar + pen_star :=
  selection_wrong a b n δ g0 Js Jstar pen_s pen_star
    (true_tree_bound w b n hn hw_hi g0 Jstar hstar)
    (wrong_tree_bound_of_eq w a n ha hn hw_lo g δ hδ Js hJs) hsep

/-- Items 1 and 3 assembled for an over-parameterized true tree. -/
theorem selection_over_assembled (w : E → ℝ) (b n : ℝ) (hn : 0 ≤ n)
    (hw_hi : ∀ v, w v ≤ b * ‖v‖ ^ 2)
    (g0 : E) (Js Jstar pen_s pen_star : ℝ)
    (hstar : Jstar ≤ n * w g0) (hJs : 0 ≤ Js)
    (hpen : pen_s - pen_star > b * (n * ‖g0‖ ^ 2)) :
    Js + pen_s > Jstar + pen_star :=
  selection_over b n g0 Js Jstar pen_s pen_star
    (true_tree_bound w b n hn hw_hi g0 Jstar hstar) hJs hpen

/-! ## 4. Descent in place of exact minimization -/

/-- Item 4.  A first step `θhat` with `‖g θhat‖^2 ≤ ‖g0‖^2` (it minimizes the unweighted criterion
and the true constants are feasible) and any second step `θtilde` whose weighted criterion is no
larger than at `θhat` satisfy the bound of item 1. -/
theorem descent_bound (w : E → ℝ) (b n : ℝ) (hb : 0 ≤ b) (hn : 0 ≤ n)
    (hw_hi : ∀ v, w v ≤ b * ‖v‖ ^ 2)
    (g0 : E) (g : Θ → E) (θhat θtilde : Θ)
    (hfirst : ‖g θhat‖ ^ 2 ≤ ‖g0‖ ^ 2) (hdesc : w (g θtilde) ≤ w (g θhat)) :
    n * w (g θtilde) ≤ b * (n * ‖g0‖ ^ 2) := by
  have h1 : w (g θtilde) ≤ b * ‖g0‖ ^ 2 :=
    hdesc.trans ((hw_hi (g θhat)).trans (mul_le_mul_of_nonneg_left hfirst hb))
  calc n * w (g θtilde) ≤ n * (b * ‖g0‖ ^ 2) := mul_le_mul_of_nonneg_left h1 hn
    _ = b * (n * ‖g0‖ ^ 2) := by ring

/-- Item 4 for a weighted first step (the paper's 2SLS first step).  If `θhat` satisfies
`w1 (g θhat) ≤ w1 g0` for a first-step form with `a1 ‖v‖^2 ≤ w1 v ≤ b1 ‖v‖^2`, `0 < a1`, then
`‖g θhat‖^2 ≤ (b1 / a1) ‖g0‖^2`, and the bound of item 1 holds with the extra factor `b1 / a1`. -/
theorem descent_bound_weighted (w w1 : E → ℝ) (b a1 b1 n : ℝ) (hb : 0 ≤ b) (hn : 0 ≤ n)
    (ha1 : 0 < a1)
    (hw_hi : ∀ v, w v ≤ b * ‖v‖ ^ 2)
    (hw1_lo : ∀ v, a1 * ‖v‖ ^ 2 ≤ w1 v) (hw1_hi : ∀ v, w1 v ≤ b1 * ‖v‖ ^ 2)
    (g0 : E) (g : Θ → E) (θhat θtilde : Θ)
    (hfirst : w1 (g θhat) ≤ w1 g0) (hdesc : w (g θtilde) ≤ w (g θhat)) :
    n * w (g θtilde) ≤ b * (b1 / a1) * (n * ‖g0‖ ^ 2) := by
  have h0 : ‖g θhat‖ ^ 2 ≤ (b1 / a1) * ‖g0‖ ^ 2 := by
    rw [div_mul_eq_mul_div, le_div_iff₀ ha1]
    linarith [hw1_lo (g θhat), hw1_hi g0]
  have h1 : w (g θtilde) ≤ b * ((b1 / a1) * ‖g0‖ ^ 2) :=
    hdesc.trans ((hw_hi (g θhat)).trans (mul_le_mul_of_nonneg_left h0 hb))
  calc n * w (g θtilde) ≤ n * (b * ((b1 / a1) * ‖g0‖ ^ 2)) := mul_le_mul_of_nonneg_left h1 hn
    _ = b * (b1 / a1) * (n * ‖g0‖ ^ 2) := by ring

/-! ## 5. A weight chosen from a finite grid -/

/-- Item 5.  If each of finitely many forms `w j`, `j ∈ s`, satisfies
`a j * ‖v‖^2 ≤ w j v ≤ b j * ‖v‖^2` with `0 < a j`, then the form chosen by an arbitrary
(data-dependent) index `jhat ∈ s` satisfies the bounds with `min_j a j > 0` and `max_j b j`. -/
theorem finite_grid {ι : Type*} (s : Finset ι) (hs : s.Nonempty)
    (w : ι → E → ℝ) (a b : ι → ℝ)
    (ha : ∀ j ∈ s, 0 < a j)
    (hw_lo : ∀ j ∈ s, ∀ v, a j * ‖v‖ ^ 2 ≤ w j v)
    (hw_hi : ∀ j ∈ s, ∀ v, w j v ≤ b j * ‖v‖ ^ 2)
    (jhat : ι) (hj : jhat ∈ s) :
    0 < s.inf' hs a ∧
      (∀ v, s.inf' hs a * ‖v‖ ^ 2 ≤ w jhat v) ∧
      (∀ v, w jhat v ≤ s.sup' hs b * ‖v‖ ^ 2) := by
  refine ⟨(Finset.lt_inf'_iff hs).mpr ha, fun v => ?_, fun v => ?_⟩
  · exact (mul_le_mul_of_nonneg_right (Finset.inf'_le a hj) (sq_nonneg ‖v‖)).trans
      (hw_lo jhat hj v)
  · exact (hw_hi jhat hj v).trans
      (mul_le_mul_of_nonneg_right (Finset.le_sup' b hj) (sq_nonneg ‖v‖))

/-! ## 6. The consistency step -/

/-- Item 6.  If the selected candidate has `J_sel + pen_sel ≤ Jstar + pen_star`, `pen_sel ≥ 0`
and `J_sel = n * w g_sel`, and `Jstar ≤ n * w g0`, then
`‖g_sel‖^2 ≤ (b * (n * ‖g0‖^2) + pen_star) / (a * n)`. -/
theorem consistency_step (w : E → ℝ) (a b n : ℝ) (ha : 0 < a) (hn : 0 < n)
    (hw_lo : ∀ v, a * ‖v‖ ^ 2 ≤ w v) (hw_hi : ∀ v, w v ≤ b * ‖v‖ ^ 2)
    (g0 gsel : E) (Jsel Jstar pen_sel pen_star : ℝ)
    (hstar : Jstar ≤ n * w g0)
    (hsel : Jsel + pen_sel ≤ Jstar + pen_star) (hpen : 0 ≤ pen_sel)
    (hJ : Jsel = n * w gsel) :
    ‖gsel‖ ^ 2 ≤ (b * (n * ‖g0‖ ^ 2) + pen_star) / (a * n) := by
  have h1 := true_tree_bound w b n hn.le hw_hi g0 Jstar hstar
  have h2 : n * (a * ‖gsel‖ ^ 2) ≤ n * w gsel :=
    mul_le_mul_of_nonneg_left (hw_lo gsel) hn.le
  rw [le_div_iff₀ (mul_pos ha hn)]
  have h3 : ‖gsel‖ ^ 2 * (a * n) = n * (a * ‖gsel‖ ^ 2) := by ring
  linarith

end SymbolicIV.PilotWeight

end

#print axioms SymbolicIV.PilotWeight.true_tree_bound
#print axioms SymbolicIV.PilotWeight.wrong_tree_bound
#print axioms SymbolicIV.PilotWeight.wrong_tree_bound_of_eq
#print axioms SymbolicIV.PilotWeight.wrong_tree_bound_iInf
#print axioms SymbolicIV.PilotWeight.selection_wrong
#print axioms SymbolicIV.PilotWeight.selection_over
#print axioms SymbolicIV.PilotWeight.selection_wrong_assembled
#print axioms SymbolicIV.PilotWeight.selection_over_assembled
#print axioms SymbolicIV.PilotWeight.descent_bound
#print axioms SymbolicIV.PilotWeight.descent_bound_weighted
#print axioms SymbolicIV.PilotWeight.finite_grid
#print axioms SymbolicIV.PilotWeight.consistency_step
