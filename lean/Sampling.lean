import Mathlib.Analysis.Calculus.LocalExtr.Rolle
import Mathlib.Analysis.Calculus.ContDiff.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Algebra.Order.Round
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Continuum estimates from samples of a real function

The polynomial enters via a supplied second derivative bound. The Taylor
estimate, location of the critical point, sampling and scalar accounting
are proved below. In particular, f need not be differentiable.
-/
noncomputable section
namespace Continuum
open Real

/-- A stationary point distinct from the first endpoint, in either order. -/
private theorem rolle_other {g g' : ℝ → ℝ} {x y : ℝ}
    (hd : ∀ t, HasDerivAt g (g' t) t) (hne : x ≠ y) (he : g x = g y) :
    ∃ c, c ≠ x ∧ g' c = 0 := by
  have hc : Continuous g := continuous_iff_continuousAt.mpr fun t => (hd t).continuousAt
  rcases lt_or_gt_of_ne hne with h|h
  · obtain ⟨c, hmem, hz⟩ := exists_hasDerivAt_eq_zero (f':=g') h hc.continuousOn he
      (fun t _ => hd t)
    exact ⟨c, hmem.1.ne', hz⟩
  · obtain ⟨c, hmem, hz⟩ := exists_hasDerivAt_eq_zero (f':=g') h hc.continuousOn he.symm
      (fun t _ => hd t)
    exact ⟨c, hmem.2.ne, hz⟩

/-- A maximum of the absolute value is a maximum or minimum of P. -/
theorem critical_of_abs_max {P : ℝ → ℝ} {x : ℝ}
    (h : ∀ t, |P t| ≤ |P x|) : deriv P x = 0 := by
  rcases le_total 0 (P x) with hs|hs
  · have hmax : IsLocalMax P x := Filter.Eventually.of_forall fun t =>
      (le_abs_self (P t)).trans ((h t).trans_eq (abs_of_nonneg hs))
    exact hmax.deriv_eq_zero
  · have hmin : IsLocalMin P x := Filter.Eventually.of_forall fun t => by
      have ht := (neg_le_abs (P t)).trans ((h t).trans_eq (abs_of_nonpos hs))
      exact neg_le_neg_iff.mp ht
    exact hmin.deriv_eq_zero

/-- The second-order remainder at a critical point, via two applications
of Rolle's theorem to P minus a quadratic matching the endpoint values. -/
theorem quadratic_drop {P : ℝ → ℝ} {x K : ℝ}
    (h₁ : Differentiable ℝ P) (h₂ : Differentiable ℝ (deriv P))
    (hc : deriv P x = 0) (hb : ∀ t, |deriv (deriv P) t| ≤ K) (y : ℝ) :
    |P y - P x| ≤ K * (y-x)^2 / 2 := by
  by_cases he : x = y
  · simp [he]
  have hne : y - x ≠ 0 := sub_ne_zero.mpr (Ne.symm he)
  let l := (P y - P x) / (y-x)^2
  have hl : l * (y-x)^2 = P y - P x := div_mul_cancel₀ _ (pow_ne_zero 2 hne)
  let g (t : ℝ) := P t - l * (t-x)^2
  let g' (t : ℝ) := deriv P t - (2*l) * (t-x)
  have hd (t : ℝ) : HasDerivAt g (g' t) t := by
    have hd₀ := ((h₁ t).hasDerivAt).sub ((((hasDerivAt_id' t).sub_const x).pow 2).const_mul l)
    have heq : g' t = deriv P t - l * (↑(2:ℕ) * (t - x) ^ ((2:ℕ) - 1) * 1) := by
      unfold g'
      norm_num
      ring
    rw [heq]
    exact hd₀
  have hd' (t : ℝ) : HasDerivAt g' (deriv (deriv P) t - 2*l) t := by
    have h := ((h₂ t).hasDerivAt).sub (((hasDerivAt_id' t).sub_const x).const_mul (2*l))
    rw [mul_one] at h
    exact h
  have heq : g x = g y := by
    unfold g
    rw [hl]
    ring
  obtain ⟨c, hcx, hz⟩ := rolle_other hd he heq
  have heq' : g' x = g' c := by rw [hz]; simp [g', hc]
  obtain ⟨z, _, hz'⟩ := rolle_other (g':=fun t => deriv (deriv P) t - 2*l) hd' hcx.symm heq'
  have hl' : 2 * |l| ≤ K := by
    have h := hb z
    rw [sub_eq_zero.mp hz', abs_mul, abs_of_pos (by norm_num : (0:ℝ)<2)] at h
    exact h
  rw [← hl, abs_mul, abs_of_nonneg (sq_nonneg (y-x))]
  linarith [mul_le_mul_of_nonneg_right hl' (sq_nonneg (y-x))]

/-- Scalar rearrangement used in the conservative sampling estimate. -/
theorem sampling_algebra {M G T β : ℝ} (hβ : β < 1)
    (h : M ≤ G + 2*T + β*(M+T)) :
    M ≤ (G + 2*T + β*T)/(1-β) := by
  apply (le_div_iff₀ (sub_pos.mpr hβ)).mpr
  linarith

/-- A grid need only furnish a nearby point with a certified sample
bound for each real angle. This permits arbitrary grid shifts. -/
def samples (f : ℝ → ℝ) (G δ : ℝ) : Prop :=
  ∀ x : ℝ, ∃ y : ℝ, |y-x| ≤ δ ∧ |f y| ≤ G

/-- Bound P at its own absolute maximum, using the sample and the tail.
Here K bounds the absolute second derivative everywhere. -/
theorem maximum_estimate {P f : ℝ → ℝ} {x G T δ K : ℝ}
    (h₁ : Differentiable ℝ P) (h₂ : Differentiable ℝ (deriv P))
    (hx : ∀ t, |P t| ≤ |P x|) (hb : ∀ t, |deriv (deriv P) t| ≤ K)
    (ht : ∀ t, |f t-P t| ≤ T) (hs : samples f G δ) :
    |P x| ≤ G + T + K*δ^2/2 := by
  obtain ⟨y, hy, hg⟩ := hs x
  have hk : 0 ≤ K := (abs_nonneg _).trans (hb x)
  have hsq : (y-x)^2 ≤ δ^2 := by
    simpa only [sq_abs] using pow_le_pow_left₀ (abs_nonneg _) hy 2
  have hdrop := quadratic_drop h₁ h₂ (critical_of_abs_max hx) hb y
  have hdiff := abs_sub_abs_le_abs_sub (P x) (P y)
  rw [abs_sub_comm] at hdiff
  have htail := abs_sub_abs_le_abs_sub (P y) (f y)
  rw [abs_sub_comm] at htail
  linarith [ht y, mul_le_mul_of_nonneg_left hsq hk]

/-- M is an attained absolute maximum of f. Only P is differentiated.
The curvature estimate at scale M+T is an explicit hypothesis. -/
theorem sampling {P f : ℝ → ℝ} {d δ T M G β : ℝ}
    (h₁ : Differentiable ℝ P) (h₂ : Differentiable ℝ (deriv P))
    (hx : ∃ x, ∀ t, |P t| ≤ |P x|) (hm : ∃ t, |f t| = M)
    (hb : ∀ t, |deriv (deriv P) t| ≤ d^2 * (M+T))
    (ht : ∀ t, |f t-P t| ≤ T) (hs : samples f G δ)
    (he : β = d^2*δ^2/2) (hβ : β < 1) :
    M ≤ (G + 2*T + β*T)/(1-β) := by
  obtain ⟨x, hx⟩ := hx
  obtain ⟨t, hm⟩ := hm
  have h := maximum_estimate h₁ h₂ hx hb ht hs
  apply sampling_algebra hβ
  rw [he]
  linarith [ht t, hx t, abs_sub_abs_le_abs_sub (f t) (P t)]

/-- Full Bernstein input at an arbitrary uniform scale for the particular
function P. Only this estimate is assumed about its frequency support. -/
def Bernstein (P : ℝ → ℝ) (d : ℝ) : Prop :=
  ∀ A : ℝ, 0 ≤ A → (∀ t, |P t| ≤ A) → ∀ t, |deriv (deriv P) t| ≤ d^2*A

/-- Using the Bernstein bound at max |P| instead yields the minus sign
in the numerator. No attainment assumption on f is required. -/
theorem sampling_sharp {P f : ℝ → ℝ} {d δ T G β : ℝ}
    (h₁ : Differentiable ℝ P) (h₂ : Differentiable ℝ (deriv P))
    (hx : ∃ x, ∀ t, |P t| ≤ |P x|) (hb : Bernstein P d)
    (ht : ∀ t, |f t-P t| ≤ T) (hs : samples f G δ)
    (he : β = d^2*δ^2/2) (hβ : β < 1) (t : ℝ) :
    |f t| ≤ (G + 2*T - β*T)/(1-β) := by
  obtain ⟨x, hx⟩ := hx
  have h := maximum_estimate h₁ h₂ hx (hb _ (abs_nonneg _) hx) ht hs
  have hf : |f t| ≤ |P x| + T := by
    linarith [ht t, hx t, abs_sub_abs_le_abs_sub (f t) (P t)]
  apply (le_div_iff₀ (sub_pos.mpr hβ)).mpr
  have hmul := mul_le_mul_of_nonneg_right hf (sub_nonneg.mpr hβ.le)
  rw [he] at hmul ⊢
  linarith

/-- Continuous periodic functions attain their absolute maxima on ℝ. -/
theorem periodic_max {P : ℝ → ℝ} {p : ℝ} (hperiod : Function.Periodic P p)
    (hp : 0 < p) (hcont : Continuous P) : ∃ x, ∀ t, |P t| ≤ |P x| := by
  obtain ⟨_, ⟨x, rfl⟩, hx⟩ := (hperiod.compact_of_continuous hp.ne' hcont).exists_isMaxOn
    (Set.range_nonempty P) (continuous_abs.continuousOn)
  exact ⟨x, fun t => hx (Set.mem_range_self t)⟩

/-- Convert N certified values on one period to a bound at some
sample within half a grid spacing of each real argument. -/
theorem equispaced {f : ℝ → ℝ} {N : ℕ} {step offset G : ℝ}
    (hN : 0 < N) (hstep : 0 < step)
    (hperiod : Function.Periodic f ((N : ℝ)*step))
    (hgrid : ∀ i : ℕ, i < N → |f (offset + (i : ℝ)*step)| ≤ G) :
    samples f G (step/2) := by
  intro x
  let m := round ((x-offset)/step)
  refine ⟨offset + (m : ℝ)*step, ?_, ?_⟩
  · rw [abs_sub_comm]
    have heq : x - (offset + (m : ℝ)*step) = ((x-offset)/step - m)*step := by
      field_simp
      ring
    rw [heq, abs_mul, abs_of_pos hstep]
    linarith [mul_le_mul_of_nonneg_right (abs_sub_round ((x-offset)/step)) hstep.le]
  · have hNi : 0 < (N : ℤ) := by exact_mod_cast hN
    let j := (m % (N : ℤ)).toNat
    have hj : (j : ℤ) = m % (N : ℤ) := Int.toNat_of_nonneg (Int.emod_nonneg _ hNi.ne')
    have hlt : j < N := by
      have h : (j : ℤ) < (N : ℤ) := hj ▸ Int.emod_lt_of_pos m hNi
      exact_mod_cast h
    have hmod : (j : ℤ) + (N : ℤ)*(m / (N : ℤ)) = m := by
      rw [hj, Int.emod_add_mul_ediv]
    have hm : (j : ℝ) + (N : ℝ)*((m / (N : ℤ) : ℤ) : ℝ) = m := by exact_mod_cast hmod
    have hpt : offset + (m : ℝ)*step =
        (offset + (j : ℝ)*step) + ((m / (N : ℤ) : ℤ) : ℝ)*((N : ℝ)*step) := by
      linear_combination -step*hm
    rw [hpt, hperiod.int_mul (m / (N : ℤ))]
    exact hgrid j hlt

/-- A real trigonometric polynomial with frequencies 0 through d. -/
def trig (d : ℕ) (a b : ℕ → ℝ) (x : ℝ) : ℝ :=
  ∑ k ∈ Finset.range (d+1), (a k * cos (k*x) + b k * sin (k*x))

theorem trig_periodic (d : ℕ) (a b : ℕ → ℝ) :
    Function.Periodic (trig d a b) (2*π) := by
  intro t
  unfold trig
  apply Finset.sum_congr rfl
  intro k _
  rw [mul_add, Real.cos_add_nat_mul_two_pi, Real.sin_add_nat_mul_two_pi]

theorem trig_smooth (d : ℕ) (a b : ℕ → ℝ) :
    ContDiff ℝ 2 (trig d a b) := by
  unfold trig
  apply ContDiff.sum
  intro k _
  have hk : ContDiff ℝ 2 (fun x : ℝ => (k : ℝ)*x) := contDiff_const.mul contDiff_id
  exact (contDiff_const.mul hk.cos).add (contDiff_const.mul hk.sin)

/-- Angular sampling on an offset grid of N equally spaced points.
The assumptions supplied by the application are the Bernstein bound
for P, the uniform tail estimate and the finite set of sample bounds. -/
theorem trig_grid {f : ℝ → ℝ} (d N : ℕ) (a b : ℕ → ℝ) (offset T G β : ℝ)
    (hN : 0 < N) (hperiod : Function.Periodic f (2*π))
    (hb : Bernstein (trig d a b) d)
    (ht : ∀ t, |f t - trig d a b t| ≤ T)
    (hgrid : ∀ i : ℕ, i < N → |f (offset + (i : ℝ)*(2*π/N))| ≤ G)
    (he : β = (d : ℝ)^2*(π/N)^2/2) (hβ : β < 1) (t : ℝ) :
    |f t| ≤ (G + 2*T - β*T)/(1-β) := by
  have hn : 0 < (N : ℝ) := by exact_mod_cast hN
  have hpp : 0 < 2*π := mul_pos two_pos Real.pi_pos
  have hper : Function.Periodic f ((N:ℝ)*(2*π/N)) := by
    rw [mul_div_cancel₀ _ hn.ne']
    exact hperiod
  have hs := equispaced hN (div_pos hpp hn) hper hgrid
  rw [show (2*π/(N:ℝ))/2 = π/N by ring] at hs
  have hc := trig_smooth d a b
  exact sampling_sharp (hc.differentiable (by norm_num))
    hc.differentiable_deriv_two (periodic_max (trig_periodic d a b) hpp hc.continuous)
    hb ht hs he hβ t

#print axioms critical_of_abs_max
#print axioms quadratic_drop
#print axioms sampling_algebra
#print axioms maximum_estimate
#print axioms sampling
#print axioms sampling_sharp
#print axioms periodic_max
#print axioms equispaced
#print axioms trig_periodic
#print axioms trig_smooth
#print axioms trig_grid
end Continuum
end
