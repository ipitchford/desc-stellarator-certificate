import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Three-component pointwise field error

All norms are Euclidean. J is the positive weight at the point under
consideration and j is a common lower bound. The component estimates
and the weighted flux correction are inputs from the error analysis.
-/

noncomputable section
namespace Continuum
open Real

abbrev Vector3 := EuclideanSpace ℝ (Fin 3)

/-- Combine componentwise estimates in a common orthonormal frame
before removing the Jacobian weight. -/
theorem weighted_components (B Bstar : Vector3) (A : Fin 3 → ℝ) (J : ℝ)
    (hJ : 0 ≤ J) (hA : ∀ i, |J*(B i-Bstar i)| ≤ A i) :
    J * ‖B-Bstar‖ ≤ √(∑ i, A i ^ 2) := by
  have hs : 0 ≤ ∑ i, A i ^ 2 := Finset.sum_nonneg fun i _ => sq_nonneg _
  have hn : ‖J • (B-Bstar)‖ ≤ √(∑ i, A i ^ 2) := by
    apply (Real.le_sqrt (norm_nonneg _) hs).mpr
    rw [EuclideanSpace.real_norm_sq_eq]
    apply Finset.sum_le_sum
    intro i _
    simpa only [PiLp.smul_apply, PiLp.sub_apply, smul_eq_mul, sq_abs] using
      pow_le_pow_left₀ (abs_nonneg _) (hA i) 2
  rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg hJ] at hn
  exact hn

/-- Error for a corrected field Btilde. F bounds the correction
after multiplication by J. It may be zero. -/
theorem field_error (Btilde B Bstar : Vector3) (A : Fin 3 → ℝ) (J j F : ℝ)
    (hj : 0 < j) (hJ : j ≤ J) (hA : ∀ i, |J*(B i-Bstar i)| ≤ A i)
    (hc : J * ‖Btilde-B‖ ≤ F) :
    ‖Btilde-Bstar‖ ≤ (√(∑ i, A i ^ 2) + F) / j := by
  have hj₀ := hj.le.trans hJ
  have ht := norm_add_le (Btilde-B) (B-Bstar)
  rw [sub_add_sub_cancel] at ht
  apply (le_div_iff₀ hj).mpr
  rw [mul_comm]
  calc
    _ ≤ J * ‖Btilde-Bstar‖ := mul_le_mul_of_nonneg_right hJ (norm_nonneg _)
    _ ≤ J * (‖Btilde-B‖ + ‖B-Bstar‖) := mul_le_mul_of_nonneg_left ht hj₀
    _ ≤ _ := by
      rw [mul_add, add_comm]
      exact add_le_add (weighted_components B Bstar A J hj₀ hA) hc

/-- A looser alternative using a plain sum of the three error budgets. -/
theorem field_error_sum (Btilde B Bstar : Vector3) (A : Fin 3 → ℝ) (J j F : ℝ)
    (hj : 0 < j) (hJ : j ≤ J) (hA : ∀ i, |J*(B i-Bstar i)| ≤ A i)
    (hc : J * ‖Btilde-B‖ ≤ F) :
    ‖Btilde-Bstar‖ ≤ (A 0 + A 1 + A 2 + F) / j := by
  have ha (i) : 0 ≤ A i := (abs_nonneg _).trans (hA i)
  apply (field_error Btilde B Bstar A J j F hj hJ hA hc).trans
  apply div_le_div_of_nonneg_right _ hj.le
  apply add_le_add_left
  rw [Real.sqrt_le_iff, Fin.sum_univ_three]
  exact ⟨add_nonneg (add_nonneg (ha 0) (ha 1)) (ha 2), by
    nlinarith only [mul_nonneg (ha 0) (ha 1), mul_nonneg (ha 0) (ha 2),
      mul_nonneg (ha 1) (ha 2)]⟩

/-- A multiplicative flux correction with relative error τ and a
bound L on the weighted magnitude of B. -/
theorem field_error_scaled (B Bstar : Vector3) (A : Fin 3 → ℝ) (J j s τ L : ℝ)
    (hj : 0 < j) (hJ : j ≤ J) (hA : ∀ i, |J*(B i-Bstar i)| ≤ A i)
    (hs : |s-1| ≤ τ) (hL : J * ‖B‖ ≤ L) :
    ‖s • B-Bstar‖ ≤ (√(∑ i, A i ^ 2) + τ*L) / j := by
  apply field_error (s • B) B Bstar A J j (τ*L) hj hJ hA
  have he : s • B - B = (s-1) • B := by rw [sub_smul, one_smul]
  rw [he, norm_smul, Real.norm_eq_abs, mul_left_comm]
  exact mul_le_mul hs hL (mul_nonneg (hj.le.trans hJ) (norm_nonneg _)) ((abs_nonneg _).trans hs)

/-- An additive change of flux along a known vector. Here Δ includes
any rescalings needed to write the J-weighted correction as Δ • V. -/
theorem field_error_flux (Btilde B Bstar V : Vector3) (A : Fin 3 → ℝ) (J j Δ τ L : ℝ)
    (hj : 0 < j) (hJ : j ≤ J) (hA : ∀ i, |J*(B i-Bstar i)| ≤ A i)
    (hF : J • (Btilde-B) = Δ • V) (hΔ : |Δ| ≤ τ) (hV : ‖V‖ ≤ L) :
    ‖Btilde-Bstar‖ ≤ (√(∑ i, A i ^ 2) + τ*L) / j := by
  apply field_error Btilde B Bstar A J j (τ*L) hj hJ hA
  have he := congrArg (fun x : Vector3 => ‖x‖) hF
  change ‖J • (Btilde-B)‖ = ‖Δ • V‖ at he
  rw [norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs,
    abs_of_nonneg (hj.le.trans hJ)] at he
  rw [he]
  exact mul_le_mul hΔ hV (norm_nonneg _) ((abs_nonneg _).trans hΔ)

#print axioms weighted_components
#print axioms field_error
#print axioms field_error_sum
#print axioms field_error_scaled
#print axioms field_error_flux
end Continuum
end
