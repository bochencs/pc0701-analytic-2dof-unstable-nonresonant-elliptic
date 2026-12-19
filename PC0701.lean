import Mathlib.Analysis.Normed.Group.Basic
import Mathlib.Topology.MetricSpace.Contracting
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Algebraic and quantitative lemmas for the realization of a suspended disk germ.
The analytic construction, convergence of the changes of variables and existence
of the input dynamics are addressed separately in the manuscript.
-/

namespace PolarSuspension

/-- On the discarded cone the time homological operator gains a full derivative. -/
theorem divisor_bound {α k n t : ℝ}
    (small : |α| ≤ 1 / 32) (deg : |k| ≤ n) (high : n < 8 * |t|) :
    0 < |t + α * k| ∧ n + |t| ≤ 12 * |t + α * k| := by
  have h := mul_le_mul small deg (abs_nonneg k) (by norm_num : (0:ℝ) ≤ 1/32)
  rw [← abs_mul] at h
  have ht : |t| ≤ |t + α * k| + |α * k| := by
    simpa using abs_sub (t + α * k) (α * k)
  constructor <;> linarith [abs_nonneg k]

/-- The estimates on the projected linear equation absorb the entire perturbation. -/
theorem linear_estimate {s e b v : ℝ}
    (inv : s ≤ 12 * (e + b)) (pert : b ≤ s / 24)
    (full : v ≤ e + b) :
    s ≤ 24 * e ∧ v ≤ 2 * e := by
  constructor <;> linarith

/-- Solvability of the projected equation between the two normed spaces.
Take E to be the projected space with the derivative weight, F without it,
D the diagonal homological operator, A its inverse, and B the projected
perturbation bracket. The right hand side y is the negative projected error. -/
theorem projected_equation {E F : Type*}
    [NormedAddCommGroup E] [CompleteSpace E] [NormedAddCommGroup F]
    (D : E → F) (A : F → E) (B : E → F)
    (left : Function.LeftInverse A D) (right : Function.RightInverse A D)
    (az : A 0 = 0) (bz : B 0 = 0)
    (inv : ∀ x z, ‖A x - A z‖ ≤ 12 * ‖x - z‖)
    (pert : ∀ x z, ‖B x - B z‖ ≤ ‖x - z‖ / 24) (y : F) :
    ∃ S, D S + B S = y ∧ ‖S‖ ≤ 24 * ‖y‖ ∧ ∀ T, D T + B T = y → T = S := by
  let f : E → E := fun x => A (y - B x)
  have contract : ContractingWith (1/2) f := by
    refine ⟨by norm_num, LipschitzWith.of_dist_le_mul ?_⟩
    intro x z
    rw [dist_eq_norm, dist_eq_norm]
    apply le_trans (inv _ _)
    rw [sub_sub_sub_cancel_left, norm_sub_rev (B z)]
    norm_num
    linarith [pert x z]
  let S := contract.fixedPoint f
  have fix : A (y - B S) = S := contract.fixedPoint_isFixedPt
  have original : D S = y - B S := by
    exact (congrArg D fix).symm.trans (right _)
  refine ⟨S, sub_eq_iff_eq_add.mp original.symm |>.symm, ?_, ?_⟩
  · have h := inv (y - B S) 0
    rw [az, sub_zero, sub_zero, fix] at h
    have bound := pert S 0
    rw [bz, sub_zero, sub_zero] at bound
    linarith [norm_sub_le y (B S)]
  · intro T ht
    apply contract.fixedPoint_unique
    change A (y - B T) = T
    rw [← ht, add_sub_cancel_right]
    exact left _

/-- A uniform bound that pays for all subsequent changes of the spatial norm. -/
theorem newton_invariant (ρ u : ℕ → ℝ)
    (initial : ρ 0 ≤ 1 / 4800) (size : u 0 ≤ 1 / 96)
    (positive : ∀ j, 0 ≤ ρ j)
    (step : ∀ j, u j ≤ 1 / 48 → ρ j ≤ 1 / 4800 →
      ρ (j+1) ≤ 1200 * (ρ j)^2 ∧ u (j+1) ≤ u j + 6 * ρ j) :
    ∀ j, ρ j ≤ (1 / 4800) * (1 / 4 : ℝ)^j ∧ u j + 8 * ρ j ≤ 1 / 48 := by
  intro j
  induction j with
  | zero =>
    rw [pow_zero, mul_one]
    exact ⟨initial, by linarith⟩
  | succ j ih =>
    have low : ρ j ≤ 1 / 4800 := by
      have h : (1 / 4 : ℝ)^j ≤ 1 := pow_le_one₀ (by norm_num) (by norm_num)
      linarith [ih.1]
    obtain ⟨h, h'⟩ := step j (by linarith [ih.2, positive j]) low
    have quarter : ρ (j+1) ≤ ρ j / 4 := by
      nlinarith [mul_le_mul_of_nonneg_left low (positive j)]
    rw [pow_succ]
    constructor <;> linarith [ih.1, ih.2]

/-- Every retained mode admits nonnegative integral exponents on both planes.
Here p,q are the original holomorphic and antiholomorphic powers and t is
the time harmonic, with 2m the quotient angle harmonic. A,B,C,D are the four Cartesian complex powers. -/
theorem lift_exponents (p q : ℕ) (m t : ℤ) (order : 4 ≤ p + q)
    (symm : (p : ℤ) - q = 8 * m) (cone : 8 * |t| ≤ (p : ℤ) + q) :
    ∃ A B C D : ℕ, A + B + C + D + 2 = p + q ∧
      (A : ℤ) - B = 2 * m ∧ (C : ℤ) - D = 2 * t ∧
      (C : ℤ) + D = 2 * |t| ∧ 2 * (C + D) ≤ p + q := by
  let N : ℤ := (p : ℤ) - 4 * m - 1 - |t|
  refine ⟨(N + m).toNat, (N - m).toNat, (|t| + t).toNat, (|t| - t).toNat, ?_⟩
  dsimp [N]
  rcases le_total 0 t with h | h
  · rw [abs_of_nonneg h] at *
    omega
  · rw [abs_of_nonpos h] at *
    omega

/-- Substitution on the energy graph, with angular factors X,Y and
radial variables r,s. The expression on the left is the Cartesian
monomial divided by a power of the positive graph factor w. -/
theorem graph_monomial {G : Type*} [CommGroup G] (r s w X Y : G)
    (A B C D n j : ℕ) (total : A+B+C+D=n) (even : C+D=2*j)
    (graph : s^2 = w * r^2) :
    (r*X)^A * (r*X⁻¹)^B * (s*Y)^C * (s*Y⁻¹)^D / w^j =
    r^n * X^A * (X⁻¹)^B * Y^C * (Y⁻¹)^D := by
  have hs : s^C * s^D = w^j * (r^C * r^D) := by
    rw [← pow_add, ← pow_add, even, pow_mul, graph, mul_pow, pow_mul]
  rw [div_eq_iff_eq_mul, ← total, pow_add, pow_add, pow_add]
  simp only [mul_pow]
  calc
    _ = (s^C * s^D) * (r^A * r^B * X^A * (X⁻¹)^B * Y^C * (Y⁻¹)^D) := by ac_rfl
    _ = _ := by rw [hs]; ac_rfl

/-- The pullback of the reduced Hamiltonian gives time scaling by two,
with the reciprocal angular and action factors cancelling. -/
theorem reduced_vector {Kθ KJ Ks v Hθ HI Hs : ℝ}
    (hv : 0 < v) (angular : Hθ = v * (2 * Kθ / 4))
    (action : HI = v * (2 * 4 * KJ)) (clock : Hs = v * (2 * 2 * Ks)) :
    4 * (-Hθ) / (2*v) = -Kθ ∧ HI / (4 * (2*v)) = KJ ∧
    -Hs + 2 * (Kθ * (HI/4) + KJ * (4 * -Hθ) + Ks * (2*v)) = 0 := by
  rw [angular, action, clock]
  refine ⟨?_, ?_, ?_⟩ <;> field_simp; ring

/-- No integer resonance is introduced by the covering. -/
theorem nonresonant (α : ℝ)
    (irr : ∀ a b : ℤ, (a : ℝ) * α + b = 0 → a = 0 ∧ b = 0)
    (p q : ℤ) (eq : (p : ℝ) * (8*α) + q = 0) : p = 0 ∧ q = 0 := by
  have h := irr (8*p) q (by push_cast; linarith)
  omega

/-- Segment data give an exit radius independent of the initial tolerance.
The segment arguments are initial and final squared norms and elapsed time. -/
theorem escape_transfer (hit : ℝ → ℝ → Prop) (segment : ℝ → ℝ → ℝ → Prop)
    {η c : ℝ} (radius : 0 < η) (small : 0 < c)
    (escape : ∀ ε : ℝ, 0 < ε → ∃ J s, 0 < J ∧ J < ε ∧ 0 < s ∧ hit J s)
    (lift : ∀ J s, 0 < J → J < η → 0 < s → hit J s →
      ∃ I I' t : ℝ, 0 ≤ I ∧ I ≤ 2 * c * (J/4) ∧ 0 ≤ I' ∧
        s/4 ≤ t ∧ t ≤ s ∧ segment (2*(J/4+I)) (2*(η/4+I')) t) :
    ∃ R : ℝ, 0 < R ∧ ∀ ε : ℝ, 0 < ε →
      ∃ x y t, 0 < x ∧ x < ε ∧ x < R ∧ R < y ∧ 0 < t ∧ segment x y t := by
  refine ⟨η/4, by positivity, ?_⟩
  intro ε hε
  have denom : 0 < 1 + 2*c := by positivity
  have lim : 0 < min η (min ε (η/4) / (1+2*c)) := by positivity
  obtain ⟨J, s, hJ, h, hs, hj⟩ := escape _ lim
  obtain ⟨hη, hδ⟩ := lt_min_iff.mp h
  obtain ⟨hε', hR⟩ := lt_min_iff.mp ((lt_div_iff₀ denom).mp hδ)
  obtain ⟨I, I', t, hI, bound, hI', ht, _, path⟩ := lift J s hJ hη hs hj
  refine ⟨_, _, _, ?_, ?_, ?_, ?_, ?_, path⟩ <;> linarith

#print axioms divisor_bound
#print axioms projected_equation
#print axioms linear_estimate
#print axioms newton_invariant
#print axioms lift_exponents
#print axioms graph_monomial
#print axioms reduced_vector
#print axioms nonresonant
#print axioms escape_transfer

end PolarSuspension
