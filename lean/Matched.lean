import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.Calculus.ContDiff.Defs
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-!
# Transfer to a matched equilibrium

The exact equilibrium and estimates for matched values are inputs. No
claim about the reading or interpretation of a binary data file is made.
-/
noncomputable section
open scoped ContDiff
namespace Continuum.Matched

abbrev V := EuclideanSpace ℝ (Fin 3)
abbrev Label := ℝ × ℝ × ℝ
def radiusSq (q : Label) := q.1^2 + q.2.1^2
def labels : Set Label := {q | radiusSq q ≤ 1}

/-- Labels are Cartesian disk coordinates and a lifted toroidal angle. -/
def sameLabel (q r : Label) :=
  q.1 = r.1 ∧ q.2.1 = r.2.1 ∧
  Real.cos q.2.2 = Real.cos r.2.2 ∧ Real.sin q.2.2 = Real.sin r.2.2

structure Data where
  X : Label → V
  B : Label → V
  p : Label → ℝ

structure Reference where
  X : Label → V
  B : V → V
  p : V → ℝ
  ψ : V → ℝ
  law : ℝ → ℝ

def values (R : Reference) : Data :=
  ⟨R.X, R.B ∘ R.X, R.p ∘ R.X⟩

def e (i : Fin 3) : V := EuclideanSpace.single i 1

/-- Cartesian curl. Indices are cyclic in Fin 3. -/
def curl (B : V → V) (x : V) (i : Fin 3) : ℝ :=
  fderiv ℝ B x (e (i+1)) (i+2) - fderiv ℝ B x (e (i+2)) (i+1)

/-- Physical units, with μ multiplying the pressure gradient.
The flux label ψ is the squared disk radius in the reference chart.
The regular outer level is the wall, so first-integral tangency also
imposes the wall condition. -/
def exactMHS (μ : ℝ) (R : Reference) : Prop :=
  0 < μ ∧ (∀ q ∈ labels, ∀ r ∈ labels, R.X q = R.X r ↔ sameLabel q r) ∧
  frontier (R.X '' labels) = R.X '' {q | radiusSq q = 1} ∧
  (∀ t ∈ Set.Icc (0 : ℝ) 1, ContDiffAt ℝ ∞ R.law t) ∧
  ∀ q ∈ labels,
    let x := R.X q
    ContDiffAt ℝ ∞ R.X q ∧ Function.Injective (fderiv ℝ R.X q) ∧
    ContDiffAt ℝ ∞ R.B x ∧ ContDiffAt ℝ ∞ R.p x ∧ ContDiffAt ℝ ∞ R.ψ x ∧
    R.B x ≠ 0 ∧ R.ψ x = radiusSq q ∧ R.p x = R.law (R.ψ x) ∧
    (fderiv ℝ R.ψ x = 0 ↔ radiusSq q = 0) ∧ fderiv ℝ R.ψ x (R.B x) = 0 ∧
    (∑ i : Fin 3, fderiv ℝ R.B x (e i) i) = 0 ∧
    ∀ i : Fin 3, curl R.B x (i+1) * R.B x (i+2) - curl R.B x (i+2) * R.B x (i+1)
      = μ * fderiv ℝ R.p x (e i)

/-- Uniform errors on the full disk times circle, including its centre. -/
def withinErrors (D E : Data) (x b p : ℝ) : Prop :=
  ∀ q ∈ labels, dist (D.X q) (E.X q) ≤ x ∧ dist (D.B q) (E.B q) ≤ b ∧
    dist (D.p q) (E.p q) ≤ p

theorem combine {D E F : Data} {x b p x' b' p' : ℝ}
    (h : withinErrors D E x b p) (k : withinErrors E F x' b' p') :
    withinErrors D F (x+x') (b+b') (p+p') := by
  intro q hq
  obtain ⟨hx,hb,hp⟩ := h q hq
  obtain ⟨hx',hb',hp'⟩ := k q hq
  exact ⟨(dist_triangle _ _ _).trans (add_le_add hx hx'),
    (dist_triangle _ _ _).trans (add_le_add hb hb'),
    (dist_triangle _ _ _).trans (add_le_add hp hp')⟩

/-- Existence with strict target tolerances in metres, tesla and pascals.
The auxiliary predicate may record further properties of the same
reference, for example its identity with a specified analytic solution. -/
theorem nearby_with_budget (μ : ℝ) (extra : Reference → Prop) (actual nominal : Data)
    (x b p dx db dp : ℝ)
    (href : ∃ R, exactMHS μ R ∧ extra R ∧ withinErrors nominal (values R) x b p)
    (hdata : withinErrors actual nominal dx db dp)
    (hx : dx+x < 0.000065) (hb : db+b < 0.00018) (hp : dp+p < 0.00001) :
    ∃ R, exactMHS μ R ∧ extra R ∧ ∀ q ∈ labels,
      dist (actual.X q) (R.X q) < 0.000065 ∧
      dist (actual.B q) (R.B (R.X q)) < 0.00018 ∧
      dist (actual.p q) (R.p (R.X q)) < 0.00001 := by
  obtain ⟨R, hR, hmore, hnom⟩ := href
  refine ⟨R, hR, hmore, ?_⟩
  intro q hq
  obtain ⟨a,b₀,c⟩ := combine hdata hnom q hq
  exact ⟨a.trans_lt hx, b₀.trans_lt hb, c.trans_lt hp⟩

#print axioms combine
/-- Nominal estimates have the displayed strict tolerances. Perturbations
of the input add to those tolerances on the same matched labels. -/
theorem nearby_exact (μ : ℝ) (extra : Reference → Prop) (actual nominal : Data)
    (dx db dp : ℝ)
    (href : ∃ R, exactMHS μ R ∧ extra R ∧ ∀ q ∈ labels,
      dist (nominal.X q) (R.X q) < 0.000065 ∧
      dist (nominal.B q) (R.B (R.X q)) < 0.00018 ∧
      dist (nominal.p q) (R.p (R.X q)) < 0.00001)
    (hdata : withinErrors actual nominal dx db dp) :
    ∃ R, exactMHS μ R ∧ extra R ∧ ∀ q ∈ labels,
      dist (actual.X q) (R.X q) < dx + 0.000065 ∧
      dist (actual.B q) (R.B (R.X q)) < db + 0.00018 ∧
      dist (actual.p q) (R.p (R.X q)) < dp + 0.00001 := by
  obtain ⟨R, hR, hmore, hnom⟩ := href
  refine ⟨R, hR, hmore, ?_⟩
  intro q hq
  obtain ⟨a,b,c⟩ := hnom q hq
  obtain ⟨x,y,z⟩ := hdata q hq
  exact ⟨(dist_triangle _ _ _).trans_lt (add_lt_add_of_le_of_lt x a),
    (dist_triangle _ _ _).trans_lt (add_lt_add_of_le_of_lt y b),
    (dist_triangle _ _ _).trans_lt (add_lt_add_of_le_of_lt z c)⟩

#print axioms nearby_with_budget
#print axioms nearby_exact
end Continuum.Matched
end
