# Independent AI re-derivation (separate session): A5 cases I, IV, V and VI

*These checks were made by separate AI sessions that had not seen the original work. They are not peer review. Section references in this file refer to the note's numbering at the time; see CHANGELOG.md for the current numbering.*

Independent check of `code/a5_cases_extra.py`, `a5_extra_check.py`, `a5_scan_extra.py`, `a5_extra_analyse.py`, `a5_extra_1f.py` and `data/a5_extra_scan_*.json`. My own scripts are in `/tmp/referee_extra/` (not part of the repo): `a5grp.py`, `rep_check.py`, `orbit.py`, `forms2.py` (modular forms), `recon.py`, `hcmp.py`, `drive.py`, `cmpgrid.py`, `highM.py`, `numstab.py` and `thresh.py`. ULYSSES 3.0.2 is used throughout. Where 2BE2F is used, the `uls_fix` patch is applied, and `drive.py` asserts that it is.

## Verdict

- **Reconstruction: CONFIRMED and unique.** This includes the guessed third component for case I, which I derived independently from the A5 modular forms themselves.
- **V and VI (x < 1, robust): CONFIRMED.** They sit in the two-flavour regime, where all three treatments are valid.
- **I and IV (x > 1 only): sign pattern CONFIRMED, but the claims are overstated.** Their windows lie at 2×10¹¹–3×10¹² GeV, in the τ-transition and one-flavour region. There the treatments differ by factors of 2–5, and at x = 1.5 they even disagree on the sign.
  - The "ROBUST from 1.8×10¹²" label rests on 2BE2F, which is outside its range of validity at that mass.
  - In the one-flavour treatment (2BE1F), IV at x ≥ 10 needs 3.2×10¹² GeV. That is above the 3×10¹² cut-off used in the analysis.
- **No x < 1 window for I or IV below 3×10¹² GeV: CONFIRMED.** All 2DME-zero, 2DME-thermal and 2BE2F grid points with x < 1 in 3×10¹⁰–3×10¹² GeV have the wrong sign.
- **Σmν ≈ 58.9 meV: CONFIRMED.** I get 58.84, 58.96, 58.88 and 58.96 meV.

## 1. Reconstruction

**Group theory.** I rebuilt ρ(S) and ρ(T) for the 3 and 3′ representations, with ρ(T) = diag(1, ω, ω⁴) and diag(1, ω², ω³).
- The 3′ S-matrix is fixed up to basis signs. The sign choice for which Y′(i) = (1, −0.558, −0.316) satisfies ρ(S)Y = −Y is the same one for which the paper's U_ℓ(3′) diagonalises ρ(ST) (off-diagonal elements < 10⁻³). U_ℓ(3) also diagonalises ρ(ST), to 4×10⁻⁴.
- I generated the 60-element images of each representation. Every quoted vector is an A5 image of the correct fixed-point vector (weight 2 at the i-orbit, weight 4 at the ω-orbit), to within the quoted rounding (≤ 4×10⁻⁴). This holds for I Y_atm, I Y_sol, IV Y_atm, IV Y_sol, V Y_atm, V Y_sol, VI Y_atm and VI Y_sol.
- Note on V Y_sol: its magnitudes (0.585, 0.855) coincide with the T-images of the 3′ form. It is nonetheless also a genuine weight-4 image in the 3 representation, so there is no inconsistency with L ~ 3.

**The A5 weight-2 triplet forms are computable in closed form.** I built them from logarithmic derivatives of Siegel functions, D_a(τ) = (2πi)⁻¹ d log g_a/dτ with a ∈ (Z/5)². These satisfy D_a(γτ) = (cτ+d)² D_{aγ}(τ); I checked this to 10⁻¹⁶. I then projected them onto the 3 and 3′ representations with the paper's ρ, as Σ_g ρ(g)⁻¹ v D_{a·g}. Three different seeds (a, v) give identical vectors.

| Form | Value at τ = i | Paper |
|---|---|---|
| Y₃⁽²⁾(i) | (1, 2.1401, 0.1481) | (1, 2.140, 0.148) |
| Y₃′⁽²⁾(i) | (1, −0.5583, −0.3157) | (1, −0.558, −0.316) |

I then evaluated the forms at the τ values the cases use:
- **Case VI.** Y₃′⁽²⁾(4+i) = (1, 0.5583e^{πi/5}, 0.3157e^{−πi/5}), as in the paper.
- **Case I.** Y₃⁽²⁾(7/10 + i/10) = (1, y, y), with y = (−3+11i)/(13√2) to 10⁻⁹. The modular forms therefore confirm that the third component equals the second.
- **The equality is structural.** τ_atm = γ(i) with γ = [[1,2],[1,3]], and ρ(γ) maps the whole two-dimensional weight-2 eigenspace at τ = i (ρ(S)Y = −Y) onto vectors with Y₂ = Y₃.
- Weight-4 alignments at the ω-orbit and at the i-orbit are fixed by symmetry alone, since the relevant eigenvalue is non-degenerate. I computed them directly; for example, I's Y_sol = (1, 0.2392, −2.0904).

**Alternatives for case I's third component all fail.** I tried conj(y), −y, −conj(y), iy, |y|, y·e^{±2πi/5} and 1/y. With the best of all 12 choices of P and C, the score is ≥ 2×10³, against 0.07 for (1, y, y).

**Independent construction with the paper's own P_ℓ.** I built the model directly from the paper's ingredients rather than fitting a permutation:
- the A5 singlet contraction C (which swaps entries 2 and 3);
- the Weyl convention Uᵀ m U = diag;
- U_PMNS = P_ℓᵀ U_ℓ† U_ν.

**Table R1. My predictions with the paper's own P_ℓ (paper values in brackets).**

| Case | sin²θ₁₂ | sin²θ₁₃ | sin²θ₂₃ | δ/π | m₂, m₃ (meV) | m_ββ (meV) |
|---|---|---|---|---|---|---|
| I | .2950 (.295) | .02226 (.02221) | .4855 (.486) | 1.3817 (1.381) | 8.547, 50.29 (8.577, 50.323) | 3.584 (3.591) |
| IV | .3032 (.303) | .02222 (.02231) | .4563 (.456) | 1.4387 (1.438) | 8.587, 50.37 | 3.643 (3.642) |
| V | .2947 (.295) | .02247 (.02238) | .5126 (.512) | 1.6160 (1.616) | 8.601, 50.28 | 3.608 (3.606) |
| VI | .3032 (.303) | .02222 (.02232) | .5437 (.544) | 1.5613 (1.562) | 8.587, 50.37 | 3.643 (3.641) |

- **Uniqueness.** The paper's P_ℓ with C is the best of the 12 P/C combinations in every case, with score ≈ 0.1. The runner-up scores ≥ 10⁴; it is the μ↔τ partner, with s23 → 1 − s23 and δ → δ − π.
- **Case I masses.** m₂ is 0.35% low. This is consistent with r = 0.090 being quoted to two significant figures.

**Convention.** The team's `basis()` fits the permutation and conjugation freely. I compared its ULYSSES Yukawa with mine, built as h = (W_ℓᵀ C D_Weyl)*:
- h†h agrees to 10⁻¹⁵.
- The per-flavour CP invariants Im[h*_{α1} h_{α2} (h†h)₁₂] agree for all four cases. conj = True in every case, the same as in v1.
- The fitted permutation maps P_ℓ to the same permutation as in v1 for (3, 231), (3, 321) and (3′, 321). For (3′, 231) there is no v1 precedent, but the invariants match.

**Structural observation.** IV and VI are exact CP-and-μ↔τ mirrors: their flavour invariants are [a, b, c] and [−a, −c, −b]. I and V are approximate mirrors: [−0.038, −0.009, 1] and [0.041, −1, −0.009]. This is why I and IV prefer x > 1 while V and VI prefer x < 1. It is a useful consistency check and worth stating.

## 2. Independent re-run

My own driver (`drive.py`) builds its own Yukawa matrix, does its own mass ordering, and uses its own ULYSSES calls. I compared it with the stored grid on 108 points (V at x = 1/10, VI at x = 1/3, and I and IV at x = 10, every second mass, all three setups):
- the maximum relative difference is 2×10⁻³;
- there are no sign disagreements.

The 2DME results are numerically stable: zsteps 1000 → 4000 and zmin 10⁻³ → 10⁻⁴ change them by less than 10⁻³.

**Table R2. Interpolated thresholds: lighter-N mass (GeV) at which η_B reaches 6.1×10⁻¹⁰ with the right sign** (25-point log grid).

| Case, x | 2DME zero | 2DME thermal | 2BE2F | 2BE1F |
|---|---|---|---|---|
| V, 1/10 | 3.7e10 | 5.8e10 | 5.4e10 | 1.1e11 |
| V, 1/2 | 1.2e11 | 2.1e11 | 6.0e10 | 1.0e11 |
| VI, 1/3 | 7.1e10 | 7.1e10 | 5.3e10 | 1.4e11 |
| VI, 2/3 | 1.1e11 | 1.1e11 | 8.9e10 | 1.5e11 |
| I, 1.5 | none: wrong sign at ≥ 10¹² (−1.8e-8) | 9.9e10 | 7.7e11 | 1.25e12 |
| I, 10 | 3.5e11 | 2.1e11 | 1.0e12 | 1.9e12 |
| I, 30 | 4.8e11 | 3.9e11 | 1.0e12 | 1.9e12 |
| IV, 1.5 | 7.5e11 (flips to wrong sign by 10¹³) | none: wrong sign at all masses | 1.05e12 | 2.0e12 |
| IV, 10 | 4.7e11 | 1.8e12 | 1.5e12 | 3.2e12 |
| IV, 30 | 8.4e11 | 1.05e12 | 1.5e12 | 3.2e12 |

- **V and VI.** The claimed "robust from ≈ 5–6×10¹⁰" is right for x ≲ 1/5. The robust minimum rises with x: V at x = 1/2 needs about 2×10¹¹, and VI at x = 2/3 about 1.1×10¹¹. The team's grid values are grid-limited and slightly conservative.
- **V at x = 1/1.5.** It has the wrong sign in 2DME-thermal, so V's robust range does end at x ≈ 1/2. Confirmed.
- **I and IV.** The signs and the team's grid minima (5.6×10¹¹ for 2DME-zero, 1.8×10¹² for 2BE2F) are reproduced.
- **The team's one-flavour statements** are slightly optimistic:
  - I needs 1.25–1.9×10¹² GeV, consistent with the claim.
  - IV needs 2.0×10¹² only at x = 1.5, and 3.2×10¹² for x ≥ 10, which is above 3×10¹².

## 3. Regime validity and proportionality

**2BE2F at 1–2×10¹² GeV is not meaningful.**
- The τ Yukawa comes into equilibrium at about 5×10¹¹–10¹² GeV. The note itself excludes two-flavour results above about 10¹².
- 2BE2F η_B is exactly proportional to M₁, so its "1.8×10¹²" is just a linear extrapolation of a regime that no longer applies.
- **The analysis script's "ROBUST (all three) from 1.8e+12" for I and IV at x = 10–30 must not be quoted as robust.**

**2DME is the only treatment here that interpolates across regimes**, through the τ and μ Yukawa damping terms. But in this region it is sensitive to the initial N abundance:
- IV at x = 10: 2DME-zero and 2DME-thermal differ by ×3.7 at 5.6×10¹¹ GeV.
- I and IV at x = 10: they differ by ×4–16 at 3×10¹²–10¹⁴ GeV.
- The N₁ washout is strong in every flavour (K_τ ≈ 22–25, K_τ⊥ ≈ 19–28), so this sensitivity probably comes from N₂ (K_sol ≈ 12, with K_sol,τ = 0.2 for IV) and from flavour projection.

**2DME does not reduce to 2BE1F at 10¹³–10¹⁴ GeV.**
- At x = 10 it is larger by a factor of 1.0–16, depending on the initial abundance.
- At x = 1.5 it has the **opposite sign**: I at 10¹⁴ gives 2DME −9.7×10⁻⁸ against 2BE1F +4.9×10⁻⁸, and IV at 10¹³ gives −3.2×10⁻⁹ against +3.0×10⁻⁹.
- 2BE1F sums the flavours and ignores the N₂ lepton-direction projection, which the density matrix keeps.
- So "2BE1F gives the right sign with η ∝ M" is a statement about 2BE1F only. It is not robust for x ≲ 3.

**Proportionate wording for I and IV** would be:
- the right sign requires M_sol > M_atm;
- at x ≳ 10 every treatment agrees on the sign;
- the required lighter-N mass is 2×10¹¹–2×10¹² (I) or 5×10¹¹–3×10¹² GeV (IV), in the flavour-transition or one-flavour region, with a treatment spread of ×5–7;
- IV is marginal with respect to the 3×10¹² cut-off.

**Non-robust x > 1 windows not mentioned in the claims.** These are the same kind of initial-condition sensitivity that v1 flagged for case II.
- V at x = 1.5–5: right sign only in 2DME-thermal, from about 10¹¹; wrong sign in 2DME-zero and 2BE2F.
- VI at x = 1.5–3: right sign only in 2DME-zero, from 5.6×10¹¹; wrong sign in thermal and 2BE2F.
- IV at x = 1.5–5: 2DME-thermal has the wrong sign everywhere.
- I at x = 1.5–5: 2DME-zero has the wrong sign above 10¹² GeV. "I has a thermal-start window from 10¹¹" is true, at x = 1.5 (9.9×10¹⁰), but only for that initial condition.

## 4. Other checks

- **eps_ee fix.** `etab2BE2F.EtaB_2BE2F.RHS` looks up `fast_RHS` as a module global at call time, so the `uls_fix` replacement is active. I asserted `m2.fast_RHS is uls_fix.fixed_RHS` in my driver. The 2DME and 2BE1F solvers do not use the patched function.
- **Sign conventions.** These are the same as v1: the conjugated Weyl Yukawa, and positive EtaB means baryons. I did not re-derive the v1 Littlest Seesaw benchmark.
- **x ≈ 1.** The grid excludes |x − 1| < 0.33, so the non-resonant ULYSSES equations are adequate. Nothing is claimed near degeneracy.
- **x = 1000 (and 1/1000).** With ULYSSES's z_min = 10⁻³ (z = M₁/T), the heavier N starts at z₂ = 1, so its production is truncated. This is harmless for the conclusions, but worth a footnote.
- **U_ℓ(3) precision.** `a5_cases.Ul['3']` is the three-digit numeric form; the exact Eq. 5.12 form exists in `check/model.py`. The effect is below 0.1% on the masses.

## Required corrections

1. Remove or qualify the "ROBUST from 1.8×10¹²" label for I and IV. 2BE2F is outside its range of validity there. Quote the treatment spread instead: I needs 2×10¹¹ (2DME-thermal) to 1.9×10¹² (2BE1F) at x ≳ 10, and IV needs 5×10¹¹ to 3.2×10¹².
2. Correct the IV one-flavour statement from "~2–3×10¹²" to "2.0×10¹² at x = 1.5 (where 2DME disagrees on the sign) and 3.2×10¹² for x ≥ 10". State that IV is not viable in a consistent one-flavour treatment below the 3×10¹² cut-off.
3. Qualify "2BE1F gives the right sign with η ∝ M". 2DME does not reproduce 2BE1F at 10¹³–10¹⁴ GeV, and at x = 1.5 it has the opposite sign for I and IV.
4. List the initial-condition-dependent x > 1 windows (V at 1.5–5 thermal-only, VI at 1.5–3 zero-only, and I and IV at x = 1.5) as non-robust, in the same way as for II in v1.
5. State the robust minimum masses for V and VI as functions of x: about 5–6×10¹⁰ for x ≤ 1/5, rising to about 2×10¹¹ for V at x = 1/2 and 1.1×10¹¹ for VI at x = 2/3.
6. Document the justification for case I's third component. ρ(γ), with γ = [[1,2],[1,3]], forces Y₂ = Y₃ at τ = 7/10 + i/10, and the modular forms give (1, y, y) with y = (−3+11i)/(13√2) exactly. Also note the IV↔VI (exact) and I↔V (approximate) CP mirror structure.
