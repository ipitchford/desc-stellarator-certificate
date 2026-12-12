import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.LinearAlgebra.LinearIndependent.Defs
import Mathlib.Tactic.Linarith

/-! The reduced axis relation and the energy estimate, after the geometric calculation. -/
namespace Continuum
open Set

theorem axis_zero {v : Fin 4 → Fin 4 → ℝ} {a : Fin 4 → ℝ} {Q : ℝ}
    (hi : LinearIndependent ℝ v) (h : ∑ i, a i • v i = 0)
    (ha : a 3 = Q ^ 2) : Q = 0 := by
  have h3 := Fintype.linearIndependent_iff.mp hi a h 3
  rw [ha] at h3
  exact sq_eq_zero_iff.mp h3

theorem vanishing {v : Fin 4 → Fin 4 → ℝ} {a : Fin 4 → ℝ}
    {E q d : ℝ → ℝ} {b c : ℝ} (_hb : 0 < b)
    (hi : LinearIndependent ℝ v) (h : ∑ i, a i • v i = 0)
    (ha : a 3 = (q 0)^2) (hinit : E 0 = (q 0)^2)
    (hc : ContinuousOn E (Icc 0 b))
    (hd : ∀ x ∈ Ioo 0 b, DifferentiableAt ℝ E x ∧ deriv E x ≤ c * E x)
    (hl : ∀ x ∈ Ioc 0 b, ((q x)^2 + x * (d x)^2) / 2 ≤ E x) :
    q 0 = 0 ∧ ∀ s ∈ Ioc 0 b, q s = 0 ∧ d s = 0 ∧
      ∀ P D : Fin 3 → ℝ, q s • P + d s • D = 0 := by
  have h0 := axis_zero hi h ha
  refine ⟨h0, ?_⟩
  intro s hs
  let F (x : ℝ) := Real.exp ((-c)*x) * E x
  let G (x : ℝ) := Real.exp ((-c)*x) * ((-c)*1) * E x + Real.exp ((-c)*x) * deriv E x
  have he : Continuous (fun x : ℝ => Real.exp ((-c)*x)) :=
    Real.continuous_exp.comp (continuous_const.mul continuous_id)
  have hfc : ContinuousOn F (Icc 0 s) := (he.continuousOn.mul hc).mono
    (Icc_subset_Icc le_rfl hs.2)
  have hfg (x : ℝ) (hx : x ∈ Ioo 0 s) : HasDerivAt F (G x) x :=
    (((hasDerivAt_id' x).const_mul (-c)).exp).mul
      (hd x ⟨hx.1, hx.2.trans_le hs.2⟩).1.hasDerivAt
  obtain ⟨x,hx,heq⟩ := exists_hasDerivAt_eq_slope F G hs.1 hfc hfg
  have hneg : G x ≤ 0 := by
    unfold G
    linarith only [mul_le_mul_of_nonneg_left (hd x ⟨hx.1, hx.2.trans_le hs.2⟩).2
      (Real.exp_pos ((-c)*x)).le]
  rw [heq] at hneg
  have hn := (div_le_iff₀ (sub_pos.mpr hs.1)).mp hneg
  have hz : F 0 = 0 := by simp [F,hinit,h0]
  rw [hz,sub_zero,zero_mul] at hn
  have hEs : E s ≤ 0 := by
    by_contra! hpos
    exact (not_lt_of_ge hn) (mul_pos (Real.exp_pos _) hpos)
  have hlow := hl s hs
  have hq : q s = 0 := by nlinarith [mul_nonneg hs.1.le (sq_nonneg (d s))]
  have hD : d s = 0 := by
    by_contra hne
    nlinarith [mul_pos hs.1 (sq_pos_of_ne_zero hne), sq_nonneg (q s)]
  exact ⟨hq,hD,fun P D => by rw [hq,hD,zero_smul,zero_smul,add_zero]⟩

#print axioms axis_zero
#print axioms vanishing
end Continuum
