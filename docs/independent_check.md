# Independent AI re-derivation (separate session): leptogenesis in A5 cases II, III, VII, VIII and IX

*These checks were made by separate AI sessions that had not seen the original work. They are not peer review. Section references in this file refer to the note's numbering at the time; see CHANGELOG.md for the current numbering.*

Working directory: check/. Scripts: model.py, reps.py, vecs.py, phys.py, obs.py, fitperm.py, uly.py, a5h.py, ls_bench.py, grid.py, scan.py (output in scan.json), analyse.py and cmp.py.
I did my own reproduction first, then compared it with the scripts in code/.

## 1. Reconstruction (independent)

**Inputs from the paper (arXiv HTML)**
- The Y_atm and Y_sol fixed-point vectors.
- U_ℓ for γ_ℓ = ST: the exact form of Eq. 5.12 for L ~ 3, and the numerical form of Eq. 5.13 for L ~ 3′.
- P_ℓ for each case.
- Eq. 3.14, U_νᵀ M_ν U_ν = diag, and Eq. 3.15, U_PMNS = Q† P_ℓ† U_ℓ† U_ν.
- The best-fit values (m_a, m_s/m_a, η) from Table 5.

**Independent group-theory checks**
- I rebuilt ρ(S) and ρ(T) for the A5 3 and 3′ representations, with ρ(T) = diag(1, ω, ω⁴) and diag(1, ω², ω³).
- Acting with the stated modular words on Y(τ_S) and Y(τ_ST) reproduces every vector quoted for II, III, VII and VIII.
- The printed U_ℓ (Eq. 5.12) exactly diagonalises ρ(ST).

**One point the paper leaves implicit: the A5 singlet contraction**
- The singlet contraction is L₁Y₁ + L₂Y₃ + L₃Y₂, so the effective Dirac column is C·Y, where C swaps entries 2 and 3.
- With C, the physical (Weyl) convention and the paper's own P_ℓ, I reproduce Table 5 exactly for all five cases: sin²θ₁₂, θ₁₃, θ₂₃, δ, β, m₂ and m₃.

| Case | sin²θ₁₂ | sin²θ₁₃ | sin²θ₂₃ | δ/π | β/π |
|---|---|---|---|---|---|
| II | .3048 | .0223 | .4854 | 1.0191 (1.019) | .3179 (.318) |
| III | .3045 | .0223 | .5121 | 1.1546 (1.155) | 1.8955 (1.895) |
| VII | .3045 | .0223 | .4875 | 1.8447 (1.844) | .104 (.104) |
| VIII | .3057 | .0224 | .5758 | 1.1981 (1.197) | 1.4587 (1.460) |
| IX | .3046 | .0222 | .5143 (.514) | 1.9808 (1.981) | 1.6827 (1.683) |

Paper values are in brackets. m₂ and m₃ match to better than 0.1%.

## 2. δ and sign conventions

**Paper convention.** The paper uses superpotential (Weyl) Yukawas, L·Y·N^c, together with Uᵀ M U = diag. That gives the physical PDG δ.

**ULYSSES convention**
- ULYSSES uses ℓ̄ h H̃ N, with m = −v² h M⁻¹ hᵀ = U d Uᵀ. This follows from its Casas–Ibarra form h = (i/v) U √m Rᵀ √M.
- Going from Weyl to 4-component spinors gives h = Y_Weyl*.
- I checked this numerically. With conjugation, the δ from the ULYSSES-convention m equals the paper's δ: 183.4°, 207.8°, 332.1°, 215.6° and 356.5°. Without conjugation it comes out as 360° − δ.
- **CONFIRMED:** the Yukawa must be conjugated before it goes into ULYSSES.

**Sign of EtaB**
- I used the Littlest Seesaw benchmark in King et al. 2018's LR convention: columns (0,1,1) and (1,3,1), with η = +2π/3.
- ULYSSES reproduces δ = −86.7° and gives EtaB = +3.5×10⁻¹⁰ for M_atm = 10¹¹ and M_sol = 10¹³ GeV. All four solver/initial-condition variants agree.
- Flipping to η = −2π/3 gives δ = +86.7° and EtaB = −3.5×10⁻¹⁰.
- This matches King et al.'s statement that M_atm ≪ M_sol with η > 0 and δ ≈ −87° gives a positive baryon asymmetry.
- The code structure agrees: ULYSSES's ε = −ε_Covi, and normfact = +0.013, so positive EtaB means baryons.
- Caveat: a single benchmark is a consistency check of the sign convention, not a proof. (An earlier version of this file wrongly said the benchmark paper and ULYSSES share authors; they do not.)

**Note on the code (one real bug, now fixed).** My first δ-extraction helper wrongly conjugated U. I caught it by round-tripping ULYSSES's own U(): δ = −87° came back as +87°. Every number above uses the corrected helper.

## 3. ULYSSES results

Settings: ULYSSES 3.x, M3 = 10¹⁸ with a zero third column, v = 174 GeV.

Three variants:
- 2DME with zero initial N abundance (the ULYSSES default)
- 2DME with thermal initial N abundance
- 2BE2F with zero initial abundance

Notation:
- R = M_sol/M_atm.
- M1 is the lighter heavy neutrino mass.
- "min M1" is the smallest M1 at which η_B ≥ 6.1×10⁻¹⁰ with the correct sign. It is interpolated on a {1, 3, 10, 30, 100}×10¹⁰ GeV grid.

**Requested grid** (EtaB in units of 10⁻¹⁰, quoted as 2DME-zero / 2DME-thermal / 2BE2F)

| Case | M1 = 1e11 | M1 = 3e11 | M1 = 1e12 |
|---|---|---|---|
| II, R = 2 | −0.36 / −1.5 / +1.3 | +1.8 / −3.7 / +3.8 | +10.4 / −8.4 / +12.8 |
| II, R = 5 | +0.56 / −0.35 / +1.1 | +2.6 / −0.08 / +3.2 | +9.2 / +1.8 / +10.6 |
| II, R = 0.3 | +6.7 / +8.9 / +5.3 | +15 / +21 / +16 | +33 / +45 / +53 |
| III, R = 2 | +0.53 / +1.1 / +1.2 | −0.37 / +4.1 / +3.7 | −7.3 / +10.6 / +12.4 |
| III, R = 5 | +0.95 / +1.05 / +1.1 | +2.2 / +2.8 / +3.4 | +5.9 / +6.9 / +11.2 |
| III, R = 0.3 | −27 / −26 / −33 | −59 / −60 / −99 | −102 / −106 / −330 |
| VII, R = 2 | −2.5 / +1.2 / −1.35 | −6.0 / +1.1 / −4.0 | −10.5 / −0.3 / −13.5 |
| VII, R = 5 | −3.1 / +0.9 / −1.25 | −6.5 / −0.4 / −3.8 | −14 / −5.8 / −12.5 |
| VII, R = 0.3 | +15 / +15 / +23 | +37 / +36 / +68 | +68 / +67 / +228 |
| VIII, R = 2 | −1.2 / −1.5 / −1.9 | +0.3 / −5.8 / −5.7 | +8.8 / −15 / −19 |
| VIII, R = 5 | −1.9 / −1.4 / −1.6 | −5.0 / −3.3 / −4.9 | −16 / −10 / −16 |
| VIII, R = 0.3 | +11.7 / +11.7 / +14.2 | +27 / +28 / +43 | +47 / +51 / +142 |
| IX, R = 2 | +0.46 / −4.2 / −1.6 | +2.4 / −10 / −4.8 | +3.7 / −20 / −16 |
| IX, R = 5 | +0.58 / −3.1 / −1.3 | −1.15 / −6.4 / −4.0 | −8.9 / −14 / −13 |
| IX, R = 0.3 | −4.8 / −4.4 / −2.1 | −15 / −13 / −6.2 | −41 / −36 / −21 |

The full R scan (R = 0.1–20) is in scan.json. Run `python analyse.py` to tabulate it.

### Verdicts

**Case II: wide range of ratios, M1 down to about 1.1×10¹¹ GeV. PLAUSIBLE.**
- With M_sol < M_atm (R = 0.1–0.5) it works in every variant. The minimum M1 is 0.9–1.1×10¹¹ (2DME-zero and 2BE2F) and 6–7×10¹⁰ (2DME-thermal). The 1.1×10¹¹ figure is therefore confirmed.
- With M_sol > M_atm it needs M1 ≳ 2.3×10¹¹ (R ≥ 10) up to 4–8×10¹¹ (R = 1.5–5). For R = 1.5–5 the sign also flips with thermal initial abundance in 2DME, giving −1.5 to −8.4 at R = 2.
- R ≈ 0.7 has the wrong sign in 2BE2F.
- So the "wide range" holds only under vanishing initial abundance. The team's claim that II is "robust whichever method" is overstated.

**Case III: only for M_sol ≳ 5 M_atm. PLAUSIBLE.**
- M_sol < M_atm gives the wrong sign in every variant, robustly (−9 to −330 ×10⁻¹⁰). Confirmed.
- With M_sol > M_atm, 2BE2F and 2DME-thermal already work from R = 1.5, with M1 ≈ 4–8×10¹¹.
- Only 2DME-zero needs R ≳ 5–10. At R = 5 it reaches just 5.9×10⁻¹⁰ at M1 = 10¹²; at R ≥ 10 it works from M1 ≈ 1.8×10¹¹.
- So the R ≳ 5 threshold is specific to that solver and initial condition, not a sharp physical cut.

**Cases VII and VIII: work for M_sol < M_atm, from about 3×10¹⁰ GeV. CONFIRMED for VII, essentially CONFIRMED for VIII.**
- VII minimum M1: 2.2–3.6×10¹⁰ for R = 0.1–0.3, consistent across all solvers (2BE2F gives 2.4×10¹⁰).
- VIII minimum M1: 2.1×10¹⁰ only at R = 0.1 in 2DME-zero. It is typically 4–5×10¹⁰ (2BE2F 4.3×10¹⁰), so "≈3×10¹⁰" is slightly optimistic for VIII.
- For M_sol > M_atm both cases have the wrong sign below 10¹² GeV in nearly every variant.

**Case IX: fragile. CONFIRMED, and generous.**
- The correct sign appears only near R ≈ 0.7: M1 ≳ 1.8×10¹¹ (2DME-thermal) and 3×10¹¹ (2BE2F). 2DME-zero tops out at 1.7×10⁻¹⁰ there.
- Otherwise it gives the right sign only in isolated 2DME-zero points (R = 1.5, M1 ≳ 5×10¹¹) or above 10¹² GeV.
- Low-energy δ = 356.6° is nearly CP-conserving.

**No orthogonal Dirac columns, |cos| 0.63–0.74. CONFIRMED.**
- |cos| = 0.627 for II, III, VII and IX, and 0.736 for VIII. This is basis-independent.

**δ convention: conjugate the Yukawa for ULYSSES. CONFIRMED** (see section 2).

## 4. Comparison with the team's scripts (code/)

**Yukawas: equivalent.**
- a5_lepto.py builds B = P·U_ℓ† without the A5 Clebsch–Gordan swap. It then fits the permutation and conjugation to the paper's angles and δ.
- Its ULYSSES Yukawa is nonetheless equivalent to mine: h†h agrees, and the per-flavour CP invariants Im[h*_{α1} h_{α2} (h†h)₁₂] agree flavour by flavour to about 0.2%, which is the rounding of U_ℓ.
- The "P-label mismatch" in the write-up is really the missing CG contraction, not a labelling issue. It is harmless numerically.

**Scans: consistent.** Where our grids overlap (M1 ≤ 10¹²) the results agree, including II's minimum of about 1.1×10¹¹ and the VII/VIII lower bounds.

**Extra 2DME "viable" windows in the team's table**
- III at x = 0.33–0.67, VII at x = 1.5–5, VIII at x = 1.5–3, and IX at x = 0.01–0.1 and 1.5–5.
- These come from M1 ≳ 3×10¹²–10¹³ GeV in the unflavoured regime. There 2DME flips sign relative to 2BE2F, and 2BE2F is no longer applicable.
- I reproduced them; for example, III at R = 0.33 gives +13 at M1 = 10¹³.
- They are real outputs, but they should not be quoted as low-scale viability.

**Gaps in the team's write-up**
- (a) It never varies the initial N abundance. Thermal initial abundance flips II's M_sol > M_atm branch for R = 1.5–5. That undermines both "II robust whichever method" and the "balanced hill works for II at R ≈ 1.6–2.5 in both treatments" claim, since 2DME-thermal gives −3.7×10⁻¹⁰ at M1 = 3×10¹¹ and R = 2.
- (b) Its criterion η_B ≥ obs counts gross overproduction as viable. That is acceptable only because a sign-preserving crossing exists at lower M.

## Summary

The reconstruction is right. With the A5 contraction (L₂Y₃ + L₃Y₂), the paper's U_ℓ and P_ℓ reproduce Table 5 exactly, so the paper's δ is the physical PDG δ. ULYSSES needs the conjugated Yukawa (confirmed), and positive EtaB means matter (confirmed on the Littlest Seesaw benchmark).

The team's Yukawas are equivalent to mine and its numbers below 10¹² GeV agree. Verdicts:
- **Columns not orthogonal: CONFIRMED.** |cos| = 0.627 and 0.736.
- **VII: CONFIRMED.** Needs M_sol < M_atm, from 2.2–3.6×10¹⁰ GeV.
- **VIII: essentially CONFIRMED.** Needs M_sol < M_atm, from 4–5×10¹⁰ GeV (2×10¹⁰ only at R = 0.1).
- **IX fragile: CONFIRMED.** It works only near R ≈ 0.7.
- **II: PLAUSIBLE.** M1 ≈ 1×10¹¹ works only for M_sol < M_atm. The M_sol > M_atm branch needs ≳ 4–8×10¹¹ and flips sign with thermal initial N abundance at R = 1.5–5.
- **III: PLAUSIBLE.** M_sol > M_atm is required (robust). The "≳ 5" threshold holds only for 2DME with zero initial abundance; the other solvers work from R = 1.5.

The headline "all five give the right sign" holds only in a narrow window for IX and depends on initial conditions for II at R > 1.
