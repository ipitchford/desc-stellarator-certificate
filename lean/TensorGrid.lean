import Sampling

/-!
# Sampling a function on a Cartesian product of three grids

Each coordinate slice of the approximant has a point of maximum
absolute value. The error T is paid only twice, once on the grid
and once at the point under consideration.
-/

noncomputable section
namespace Continuum

/-- One step of the iterated one-dimensional bound. The polynomial and
its tail may depend on the other coordinates held fixed during this step. -/
theorem sampling_step {P f : ℝ → ℝ} {d δ T G β : ℝ}
    (h₁ : Differentiable ℝ P) (h₂ : Differentiable ℝ (deriv P))
    (hx : ∃ x, ∀ t, |P t| ≤ |P x|) (hb : Bernstein P d)
    (ht : ∀ t, |f t-P t| ≤ T) (hs : samples f G δ)
    (he : β = d^2*δ^2/2) (hβ : β < 1) (t : ℝ) :
    |f t| ≤ (G + 2*T)/(1-β) := by
  have hT := (abs_nonneg _).trans (ht t)
  have hb₀ : 0 ≤ β := by rw [he]; positivity
  apply (sampling_sharp h₁ h₂ hx hb ht hs he hβ t).trans
  exact div_le_div_of_nonneg_right (sub_le_self _ (mul_nonneg hb₀ hT)) (sub_nonneg.mpr hβ.le)

#print axioms sampling_step

def net (S : Set ℝ) (δ : ℝ) : Prop :=
  ∀ x : ℝ, ∃ y ∈ S, |y-x| ≤ δ

def sliceBound (P : ℝ → ℝ) (K : ℝ) : Prop :=
  Differentiable ℝ P ∧ Differentiable ℝ (deriv P) ∧
  (∃ x, ∀ t, |P t| ≤ |P x|) ∧ (∀ t, |deriv (deriv P) t| ≤ K)

theorem slice_sampling {P : ℝ → ℝ} {X : Set ℝ} {G K δ : ℝ}
    (hs : sliceBound P K) (hx : net X δ) (hg : ∀ x ∈ X, |P x| ≤ G) (t : ℝ) :
    |P t| ≤ G + K*δ^2/2 := by
  obtain ⟨h₁, h₂, ⟨x, hm⟩, hb⟩ := hs
  have hsample : samples P G δ := by
    intro u
    obtain ⟨y, hy, hud⟩ := hx u
    exact ⟨y, hud, hg y hy⟩
  have hd : ∀ z : ℝ, |P z-P z| ≤ 0 := by intro z; simp
  have hu := maximum_estimate h₁ h₂ hm hb hd hsample
  rw [add_zero] at hu
  exact (hm t).trans hu

/-- Add the three curvature losses, with independent grid distances.
For periodic coordinates use the periodic lift of each finite grid. -/
theorem tensor_sampling {P f : ℝ → ℝ → ℝ → ℝ} {X Y Z : Set ℝ}
    {d₁ d₂ d₃ δ₁ δ₂ δ₃ M G T β : ℝ}
    (hx : net X δ₁) (hy : net Y δ₂) (hz : net Z δ₃)
    (hp₁ : ∀ y z, sliceBound (fun t => P t y z) (d₁^2*(M+T)))
    (hp₂ : ∀ x z, sliceBound (fun t => P x t z) (d₂^2*(M+T)))
    (hp₃ : ∀ x y, sliceBound (fun t => P x y t) (d₃^2*(M+T)))
    (hm : ∃ x y z, |f x y z| = M)
    (ht : ∀ x y z, |f x y z - P x y z| ≤ T)
    (hg : ∀ x ∈ X, ∀ y ∈ Y, ∀ z ∈ Z, |f x y z| ≤ G)
    (he : β = (d₁^2*δ₁^2 + d₂^2*δ₂^2 + d₃^2*δ₃^2)/2) (hβ : β < 1) :
    M ≤ (G + 2*T + β*T)/(1-β) := by
  obtain ⟨x, y, z, hm⟩ := hm
  have hgrid (u) (hu : u ∈ X) (v) (hv : v ∈ Y) (w) (hw : w ∈ Z) :
      |P u v w| ≤ G + T := by
    have hh := abs_sub_abs_le_abs_sub (P u v w) (f u v w)
    rw [abs_sub_comm] at hh
    linarith only [hh, hg u hu v hv w hw, ht u v w]
  have h₃ (u) (hu : u ∈ X) (v) (hv : v ∈ Y) :=
    slice_sampling (hp₃ u v) hz (hgrid u hu v hv) z
  have h₂ (u) (hu : u ∈ X) :=
    slice_sampling (hp₂ u z) hy (h₃ u hu) y
  have h₁ := slice_sampling (hp₁ y z) hx h₂ x
  apply sampling_algebra hβ
  rw [he]
  linarith only [h₁, hm, ht x y z, abs_sub_abs_le_abs_sub (f x y z) (P x y z)]

#print axioms slice_sampling
#print axioms tensor_sampling
end Continuum
end
