# PC-701: An Unstable Nonresonant Elliptic Equilibrium in an Analytic Two-Degree Hamiltonian

This repository provides a complete mathematical resolution of **PC-701** (*An unstable nonresonant elliptic equilibrium in an analytic two-degree Hamiltonian*, Fayad JAMS 2023 §2.1 / AIM Problem 566), accompanied by a Lean 4.35.0 formalization of supporting quantitative/algebraic lemmas and a standalone Python verifier.

## Main Result

**Theorem.** There exists an irrational frequency parameter $-1/32 < \alpha < 0$ and a **real-analytic autonomous Hamiltonian** defined on a neighborhood of the origin in canonical phase space $\mathbb{R}^4$,
$$H(q_1, p_1, q_2, p_2) = I_2 + 8\alpha I_1 h(q_1, p_1, q_2, p_2), \qquad I_j = \frac{q_j^2 + p_j^2}{2}, \quad h = 1 + O(\|x\|^2),$$
such that:
1. the origin is an elliptic equilibrium with quadratic part $\frac{8\alpha}{2}(q_1^2 + p_1^2) + \frac{1}{2}(q_2^2 + p_2^2)$ and **nonresonant frequencies** $(8\alpha, 1)$ ($k_1 (8\alpha) + k_2 \ne 0$ for every nonzero integer pair $(k_1, k_2)$), and
2. the origin is **Lyapunov unstable in positive time**: there exists a fixed ball $B(0, \sqrt{\eta/4})$ inside the analyticity domain of $H$ that is exited in finite positive time by trajectories on $H = 0$ starting arbitrarily close to the origin.

The construction selects the irrational $\alpha$ by nested intervals; no assertion is made for a prescribed arithmetic class of frequencies.

### Proof Architecture (`PROOF.md`)

1. **Order-8 equivariant complex-structure deformation & unstable analytic disk map (`PROOF.md` §§1–2):** Adapts Berger's complex-structure deformation (`arXiv:2402.15303`, §§5–6) via Runge polynomial approximation, exact shears, and generating-function annulus gluings commuting with the order-8 rotation $R_{1/8}$ (using rational denominators divisible by $8$), applying Newlander–Nirenberg and the real slice involution to obtain a simultaneous real-analytic area form and unstable real-analytic area-preserving disk map with irrational rotation number $\alpha \in (-1/32, 0)$ and retained finite positive orbit segments.
2. **Equivariant analytic periodic Hamiltonian suspension (`PROOF.md` §3):** Applies Grauert's real-analytic embedding theorem, averaged equivariant analytic metric, fiberwise geodesic coordinates, and radial area correction to obtain a $2\pi$-periodic, order-8 equivariant, real-analytic Hamiltonian $K(z, s) = \alpha J + O(|z|^4)$ whose return germ is analytically symplectically conjugate to the unstable disk map.
3. **Projected analytic normalization (`PROOF.md` §4, `PC0701.lean`):** Eliminates all time harmonics in the discarded cone $8|\ell| > n$ via a convergent Newton iteration using the full linearized projected homological equation (Neumann inversion handling feedback into discarded modes) and the full derivative gain $n + |\ell| \le 12 |\ell + \alpha k|$ (`PolarSuspension.divisor_bound`, `projected_equation`, `linear_estimate`, `newton_invariant`).
4. **Angular quotient, double clock, both-axis analyticity, & fixed-ball forward escape (`PROOF.md` §§5–6, `PC0701.lean`):** Passes to the angular quotient $\theta_1 = 4\phi$ and double clock $s = 2\theta_2$; every retained mode $8|\ell| \le n$ with $8 \mid (a - b)$ lifts to a genuine Cartesian polynomial monomial of degree $n - 2$ with nonnegative integer exponents (`PolarSuspension.lift_exponents`, `graph_monomial`). The scalar analytic implicit function theorem constructs $h = 1 + O(\|x\|^2)$ analytically across **both** oscillator axes $I_1 = 0$ and $I_2 = 0$, matching the reduced dynamics in both directions (`PolarSuspension.reduced_vector`) with positive clock speed $\dot\theta_2 \in (1/2, 2)$, transferring the disk excursions to finite positive-time exits from a single fixed ball $B(0, \sqrt{\eta/4})$ (`PolarSuspension.nonresonant`, `escape_transfer`).

## Verification Scope

> **Checker note:** PC-701 has a registered Lean statement (`Challenge.lean`, theorem `unstable_nonresonant_elliptic_equilibrium`). This submission does **not** prove that registered Lean theorem; `PC0701.lean` formalizes nine supporting quantitative, algebraic, and reduction lemmas (`divisor_bound`, `projected_equation`, `linear_estimate`, `newton_invariant`, `lift_exponents`, `graph_monomial`, `reduced_vector`, `nonresonant`, and `escape_transfer`). The complete mathematical proof resides in `PROOF.md`.

## Repository Contents

- `PROOF.md` — Complete self-contained mathematical proof (§§1–6).
- `PC0701.lean` — Lean 4.35.0 / Mathlib formalization of 9 supporting lemmas (zero `sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only).
- `verify_pc0701.py` — Pure Python 3 standard-library verifier checking shear/commutator bounds, Newton constants, 44,319 retained modes, 308,356 discarded-mode divisor bounds, and 81 exact rational energy-graph comparisons.
- `check_lean.sh`, `lakefile.toml`, `lean-toolchain`, `lake-manifest.json` — Reproducible Lean 4.35.0 build configuration.
- `outputs/verification_output.txt` — Recorded verification transcript.
- `trace/session_trace.jsonl` & `AI_TRAJECTORY.md` — Redacted chronological UTC session trajectory.
- `SHA256SUMS.txt` — SHA-256 manifest of repository artifacts.

## Offline Reproduction

```sh
sh check_lean.sh
python3 -I -B verify_pc0701.py
shasum -a 256 -c SHA256SUMS.txt
```
