# Independent AI re-derivation (separate session): renormalisation-group running

*These checks were made by separate AI sessions that had not seen the original work. They are not peer review. Section references in this file refer to the note's numbering at the time; see CHANGELOG.md for the current numbering.*

Referee scripts (not in repo): /tmp/referee_rg/{common,c1,c1b,c3,c4,c4b,c5,c6}.py. The angles are extracted with a separately written routine, and ε_τ is computed independently. The repo's `run_m`/`eps` and `angles` are not reused.

## Verdict

The method is correct. The coefficient, sign, direction of integration, basis and conjugation are all right, and Table 5 reproduces exactly for all nine cases. The main conclusion stands: in the MSSM at large tan β, sin²θ₁₂ rises towards low energy and constrains tan β case by case.

Three things need fixing. (a) The stated tan β = 50 / GUT shift range is wrong at the lower end. (b) The "±20 %" systematic is understated and is not symmetric. (c) The neutrino-Yukawa argument is right in its conclusion but gives the wrong reason, and it can be made much stronger. Minor wording fixes are listed at the end.

## 1. Formula, coefficient, sign, direction

- The RGE is 16π² dκ/dt = C[(Y_e†Y_e)ᵀκ + κ(Y_e†Y_e)] + ακ, with t = ln μ and C = −3/2 (SM), +1 (MSSM). This matches hep-ph/0305273 Eq. 3 (and hep-ph/0108005, which corrected the old SM value of +1/2). With Y_e diagonal, κ_ij(μ) = κ_ij(Λ) exp[−C(y_i²+y_j²)Δt/16π²], where Δt = ln(Λ/μ) > 0. The code's J = diag(1,1,e^{−ε}) applied as J m J does exactly this. **Correct.**
- Direction: in the MSSM, ε > 0 suppresses the τ row and column at low scale, so θ₁₂ increases going down. This agrees with Eq. 8 (θ̇₁₂ ∝ −C).
- Comparison with the analytic result.
  - Eq. 8 alone, with m₁ = 0 (so the enhancement factor m₂²/Δm²₂₁ = 1), gives Δs²₁₂ = (ε/2) sin²2θ₁₂ s²₂₃.
  - The numerical shift differs from this leading term by a factor 0.47–1.49 across the cases: I 1.17, II 1.49, III 1.45, IV 1.06, V 0.78, VI 0.90, VII 0.47, VIII 1.34, IX 0.49.
  - The difference is entirely the O(θ₁₃) term, which Eq. 8 drops. For m₁ = 0 it is ≈ −ε s₁₂c₁₂ s₁₃ sin2θ₂₃ cos δ (m₃+m₂)/(m₃−m₂). It is not suppressed, because (m₃+m₂)/(m₃−m₂) ≈ 1.4, and its sign follows −cos δ. That is why VII (δ = 332°) and IX (357°) shift least, and II, III and VIII (δ ≈ 180–215°) shift most.
  - I verified this with exact first-order perturbation theory, δm = −ε(Pm + mP) with P = diag(0,0,1), including all θ₁₃ terms. It agrees with the numerical shift to 0.1 % in all nine cases (for example, II: 0.3066 vs 0.3064 ×10⁻³ at ε = 10⁻³).
  - So the numbers are right, and the note should not claim agreement with Eq. 8 alone.

## 2. Conjugation and basis

- `basis()` returns conj = True for all nine cases. J is real and diagonal, so (JmJ)* = J m* J and conjugation commutes with the running.
- `angles()` diagonalises m m† = U D² U† (m = U D Uᵀ) with rows = flavour, so row/column index 2 is τ.
- The permutation chosen by the angle match is a consistent function of the paper's (L, P) labels in every case:
  - L = 3: P = 231 → (1,0,2); 321 → (1,2,0); 312 → (2,1,0).
  - L = 3′: P = 321 → (2,0,1); 231 → (2,1,0).
- μ↔τ is not ambiguous: swapping them would flip s²₂₃ → 1−s²₂₃ and δ → δ+180°, which the matching rejects.
- **Correct.**

## 3. Numerical inputs and running y_τ

- **Inputs.**
  - y_τ^SM(M_Z) = √2 m_τ(M_Z)/v = 0.0100. After SM running to 1 TeV it is 0.0102, so tan β = 50 gives y_τ = 0.510, not 0.500. That alone is +4 % in ε.
  - y_τ^MSSM = y_τ^SM/cos β = y_τ^SM √(1+tan²β) is right at tree level. M_SUSY = 1 TeV is a reasonable choice.
- **Coupled one-loop running.** I ran g₁, g₂, g₃, y_t, y_b and y_τ (SM from M_Z to 1 TeV, then MSSM) with no SUSY threshold corrections. The ratio is ε_run/ε_note:

| tan β | Λ = 10¹¹ | Λ = 2×10¹⁶ | y_τ(1 TeV) → y_τ(Λ_GUT) |
|---|---|---|---|
| 10 | 0.86 | 0.76 | 0.102 → 0.071 |
| 30 | 0.93 | 0.84 | 0.306 → 0.235 |
| 50 | 1.11 | 1.12 (ε = 0.054 vs 0.0485) | 0.510 → 0.520 |
| 60 | – | 1.58 (ε = 0.110 vs 0.070) | 0.612 → 0.925 |

  - The bias is downward at small and moderate tan β, upward at tan β ≳ 45, and large near 60, where y_b and y_τ head towards non-perturbative values.
- **tan β-enhanced thresholds.** These are relevant at large tan β.
  - Δ_τ = ±0.05 changes ε by ∓10 %.
  - Δ_b feeds into y_τ through the 3y_b² term. At tan β = 50 and Λ = GUT: Δ_b = +0.5 / +0.3 / 0 / −0.15 gives ε = 0.047 / 0.0485 / 0.054 / 0.063, and Δ_b = −0.3 hits a Landau pole.
  - So the realistic band at tan β = 50 is about −10 % to +40 % around the note's value, not ±20 %.
- **Running Table 5 with the running y_τ** (Δ_b = Δ_τ = 0) shifts the edges by a few units of tan β:

| Case | Λ = 10¹¹ (1σ / 2σ) | Λ = 2×10¹⁶ (1σ / 2σ) |
|---|---|---|
| I | ≥30 / any | 25–51 / ≤56 |
| II | ≤38 / ≤52 | ≤32 / ≤43 |
| III | ≤39 / ≤52 | ≤32 / ≤44 |
| IV | ≤50 / any | ≤41 / ≤52 |
| V | ≥37 / any | 31–56 / any |
| VI | ≤49 / any | ≤41 / ≤51 |
| VII | ≤59 / any | ≤50 / any |
| VIII | ≤35 / ≤50 | ≤29 / ≤41 |
| IX | ≤57 / any | ≤48 / ≤59 |

## 4. Above the seesaw scale, and neutrino Yukawas

- **Same y_τ coefficient.** Above the thresholds the y_τ term enters m_ν = Y_νᵀM⁻¹Y_ν through 16π² dY_ν ⊃ C Y_ν Y_e†Y_e, with the same C = +1 in the MSSM. Using it up to 2×10¹⁶ is fine at leading order.
- **Size of |Y_ν|.** I computed h from `h_matrix` (v = 174) for cases I, II, IV, V and VIII:
  - M_atm = M_sol = 10¹¹: max|h_ij| ≈ 0.009–0.010.
  - 10¹²: ≈ 0.030.
  - 3×10¹²: ≈ 0.054.
  - The largest eigenvalue of hh† is ≤ 2×10⁻³ (≤ 6×10⁻³ at 3×10¹²), so ε_ν = λ_max ln(2×10¹⁶/M)/16π² ≤ 1.4×10⁻⁴ (≤ 3.5×10⁻⁴).
  - The note's bounds (|Y_ν| ≲ 0.1, ≲ 10⁻³ in the exponent) hold, with room to spare.
- **A stronger structural point.** Every Y_ν term has the form Xᵀm + mX with X = Y_ν†Y_ν = h*hᵀ (or h₁*h₁ᵀ between thresholds). Each heavy-neutrino column h_i satisfies h_iᵀn = 0, where n is the massless eigenvector, so these terms annihilate n. Y_ν running therefore leaves the m₁ = 0 column of U_PMNS unchanged at one loop.
  - Numerical check: with X normalised to unit norm and an exaggerated ε = 0.0485, Δs²₁₂ ≤ 2×10⁻⁴ (via s₁₃ only) and m₁ stays ≲ 10⁻⁶ meV. With the real ε_ν the shift is ~10⁻⁶.
  - (Using the wrong conjugate, X = hh†, gives spurious shifts of 0.005–0.02, so the convention matters if anyone extends the code.)
  - So the neutrino-Yukawa effects really are negligible for s²₁₂. The τ-Yukawa term is the only one that moves the first column.

## 5. Refit argument

- At low scale m = JmJ, so the null vector is J⁻¹n. It is independent of η, r and m_a, and |U_e1|² is fixed by the alignment and ε. For II, for example, it goes from 0.6797 to 0.6645 at ε = 0.0485.
- s²₁₂ = 1 − |U_e1|²/c²₁₃ can then move only through s²₁₃.
- I scanned η ∈ [0,2] and r ∈ [0.02,3], keeping s²₁₃ in [0.0204, 0.0239] (about 3σ) and Δm²₂₁/Δm²₃₁ within 0.0296 ± 0.0025. The total s²₁₂ spread is 0.0023–0.0025 in every case:
  - I: 0.2939–0.2962
  - II: 0.3036–0.3061
  - V: 0.2937–0.2962
  - VIII: 0.3045–0.3068
  - At ε = 0.0485 the whole band moves rigidly; for II it becomes 0.3192–0.3216.
- **The claim is confirmed.** The residual freedom is about ±0.0012, though, which is comparable to the tan β = 30 / 10¹¹ shifts (0.001–0.003). The note should say "cannot undo, except within ±0.001 via s₁₃".

## 6. Table 5

- Reproduced exactly for all nine cases, using independent angle extraction and ε.
- The other quoted numbers check out: shifts at tan β = 30 / 10¹¹ are 0.0010–0.0034; Δs²₂₃ ≤ 0.032; |Δδ| ≤ 1.83°.
- The tan β = 50 / 2×10¹⁶ shifts are 0.0049 (VII), 0.0054 (IX), 0.0083 (V), 0.0102–0.0103 (IV, VI), 0.0119 (I), 0.0153 (II), 0.0157 (III) and 0.0162 (VIII). **The lower end is 0.005, not 0.008.**
- The maximum shift for MSSM tan β = 10 is 0.00064 (VIII, GUT). For the SM it is ≤ 1×10⁻⁵.

## 7. JUNO final precision

JUNO Collaboration, arXiv:2204.13249 (Chin. Phys. C 46, 123001), Table 6, projects σ(sin²θ₁₂) = ±0.0058 (1.9 %) after 100 days, ±0.0016 (0.5 %) after 6 years and ±0.0010 (0.3 %) after 20 years. **"Well under 1 %" is correct.** I suggest quoting ±0.0016 (6 yr) with this citation.

(Side note: 0.3036 ± 0.0064 is not the published 59-day value, 0.3092 ± 0.0087 from arXiv:2511.14593. The note attributes it to the July 2026 207-day talk, which I did not check.)

## Required corrections (exact)

1. In Section 4d Results, replace "up to +0.008 to +0.016 at tan β = 50 (Λ = GUT)" with "up to +0.005 to +0.016 at tan β = 50 (Λ = GUT); the spread between cases follows cos δ through the O(θ₁₃) term, smallest for VII and IX, largest for II, III and VIII".
2. Replace "shifts in sin²θ₁₂ are below 0.0006" with "shifts in sin²θ₁₂ are at most 0.0006 (SM: below 10⁻⁵)".
3. Replace the Limitations sentence "One loop, with y_τ held constant: we estimate ±20% on the shifts at large tan β. tan β-enhanced threshold corrections to y_τ at M_SUSY can add to this." with:

   "One loop, with y_τ held constant. Coupled one-loop running of y_τ changes ε_τ by −25 % to −7 % for tan β ≤ 30, by +12 % at tan β = 50, and by +60 % at tan β = 60 (Λ = GUT). This moves the Table 5 edges by up to ≈ 4–6 units of tan β. tan β-enhanced thresholds (Δ_b, Δ_τ) give a further −10 % to +40 % at tan β = 50. Entries near tan β ≳ 50 are therefore indicative only."
4. Replace the neutrino-Yukawa bullet with:

   "Neutrino-Yukawa effects between the heavy-neutrino thresholds and Λ: at the viable points |Y_ν| ≲ 0.03 (M ≤ 10¹² GeV), giving ≲ 10⁻⁴ in the exponent. Moreover these terms have the form Xᵀm + mX with X = Y_ν†Y_ν, which annihilates the massless eigenvector, so they cannot move the first PMNS column. Their effect on sin²θ₁₂ is ~10⁻⁶."
5. In the Results, add after "cannot undo the shift": "(η and r can still move sin²θ₁₂ by about ±0.001 via sin²θ₁₃ within its 3σ range)".
6. Optional: say the analytic cross-check needs the O(θ₁₃) terms (factor 0.5–1.5 vs Antusch et al. Eq. 8 alone for these m₁ = 0 cases), and that y_τ(1 TeV) = 0.0102.
