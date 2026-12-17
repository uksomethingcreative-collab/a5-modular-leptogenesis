# Leptogenesis in the A5 modular fixed-point Littlest Seesaw models

Josh Butler (independent researcher, Stafford, UK). Version 1.6, 17 December 2026. See AI_USE.md for how AI tools were used.

## 1. Motivation

Two-right-handed-neutrino (2RHN) "Littlest Seesaw" models predict the whole lepton mixing matrix from three real parameters. The best-known class, CSD(n) with n ≈ 3 (TM1 mixing), predicts sin²θ₁₂ ≈ 0.318. JUNO's 207-day result gives sin²θ₁₂ = 0.3036 ± 0.0064 [[JUNO, July 2026]](https://indico.ihep.ac.cn/event/28557/contributions/223670/attachments/104658/141298/JUNO_reactor_oscillation_chenzhiyuan.pdf), which puts TM1 about 2.3σ away.

Shang, Lu, Ding and King [[arXiv:2601.09598; JHEP 06 (2026) 036]](https://arxiv.org/abs/2601.09598) scanned minimal modular fixed-point 2RHN models and found viable cases based on S4′ and A5. The A5 cases II, III, VII, VIII and IX predict sin²θ₁₂ ≈ 0.305, in good agreement with the new JUNO value. Cases I, IV, V and VI (0.295–0.303) are added in v1.2 (Section 4c). That paper fits the oscillation data. It does not discuss leptogenesis (we checked the full text through the conclusions), and leaves only the GUT embedding as future work. We test leptogenesis here.

**Related work.** Leptogenesis in Littlest Seesaw models has been studied by King and collaborators. Björkeroth, de Anda, de Medeiros Varzielas and King estimated it for minimal predictive seesaw models with CSD(n) Yukawa structures, where a relative phase links leptogenesis to the PMNS matrix [[arXiv:1505.05504]](https://arxiv.org/abs/1505.05504). King, Molina Sedgwick and Rowley fitted the high-energy Littlest Seesaw parameters to low-energy data plus leptogenesis, including renormalisation-group running [[arXiv:1808.01005, JHEP 10 (2018) 184]](https://arxiv.org/abs/1808.01005). This note applies the same kind of analysis to the new A5 modular fixed-point cases, using flavoured density-matrix and Boltzmann equations from ULYSSES [[Granelli et al., arXiv:2007.09150]](https://arxiv.org/abs/2007.09150), [[arXiv:2301.05722]](https://arxiv.org/abs/2301.05722). What is new is the application to these cases and the results in Sections 4–4e, not the method.

## 2. Method

**Reconstruction.** For each case we take, from the paper:
- the Dirac columns at the fixed points τ_atm and τ_sol (first entry normalised to 1);
- the charged-lepton mixing U_ℓ at τ_ST;
- the Table 5 best fit (m_a, r, η).

We form m_ν = m_a (Y_atm Y_atmᵀ + r e^{iη} Y_sol Y_solᵀ) and reproduce the paper's sin²θ₁₂, sin²θ₁₃, sin²θ₂₃, δ, m₂, m₃ and m_ββ to three significant figures (Table 1).

**Leptogenesis.** We use ULYSSES 3.0.2 with a manually specified Yukawa matrix (rows e, μ, τ; columns N₁, N₂; N₃ decoupled), in two treatments:
- **2DME:** two decaying neutrinos, density matrix with flavour coherence;
- **2BE2F:** Boltzmann, two flavours.

The two heavy masses M_atm and M_sol are free. We scan M_atm = 10^9.5–10^13.75 GeV and x = M_sol/M_atm = 10⁻³–10³, requiring η_B = 6.1×10⁻¹⁰ with η_B > 0 at the paper's δ.

**Convention.** The paper's δ corresponds to the complex conjugate of ULYSSES's convention, so the conjugated Yukawa matrix is used. This step decides the sign of the asymmetry, and is under independent check.

## 3. Results

**Table 1. Reconstruction (paper values in brackets).**

| Case | sin²θ₁₂ | sin²θ₂₃ | δ | m₂, m₃ (meV) | m_ββ (meV) | \|cos\| between columns |
|---|---|---|---|---|---|---|
| II | 0.3047 (0.305) | 0.485 (0.485) | 183.4° (183.4°) | 8.59, 50.28 | 3.21 (3.213) | 0.627 |
| III | 0.3044 (0.305) | 0.512 (0.512) | 207.9° (207.9°) | 8.57, 50.29 | 3.51 (3.521) | 0.627 |
| VII | 0.3044 (0.305) | 0.487 (0.487) | 332.0° (331.9°) | 8.59, 50.29 | 3.51 (3.521) | 0.627 |
| VIII | 0.3055 (0.305) | 0.575 (0.575) | 215.6° (215.5°) | 8.56, 50.37 | 3.60 (3.602) | 0.736 |
| IX | 0.3045 (0.305) | 0.514 (0.514) | 356.5° (356.6°) | 8.59, 50.29 | 3.20 (3.215) | 0.627 |

None of the cases has orthogonal Dirac columns, so the CP asymmetries do not vanish identically. Orthogonal columns, as in tri-bimaximal 2RHN models, give zero.

**Table 2. Leptogenesis.** Requirement: η_B ≈ 6.1×10⁻¹⁰ with the correct sign. x = M_sol/M_atm. M₁ is the lighter heavy neutrino. "Robust" means the result holds in all three ULYSSES variants: 2DME with zero initial N abundance, 2DME with thermal initial abundance, and 2BE2F. Values are cross-checked by an independent reproduction (docs/independent_check.md). From v1.1 all 2BE2F numbers use a fix for a bug in ULYSSES 3.0.2 (Section 6); only the case IX row changed.

| Case | Required ordering | Smallest M₁ that works | Notes |
|---|---|---|---|
| II | robust only for 1/5 ≲ x ≲ 1/2 (corrected in v1.6), and for x ≳ 10 | ≈ 2×10¹¹ GeV (x = 1/5–1/3); ≈ 10¹² GeV (x ≳ 10) | For x ≲ 1/10, 2DME from zero initial abundance gives the wrong sign; v1.0's "x < 1 robust" relied on the pre-fix 2BE2F. For 1.5 ≲ x ≲ 5 the sign depends on the treatment. |
| III | x > 1 is required; robust only for x ≳ 5 (corrected in v1.6) | ≈ 1–2×10¹² GeV | x < 1 gives the wrong sign in every variant. For 1.5 ≲ x ≲ 3 it is viable in some treatments only. |
| VII | x < 1 | 2.2–3.6×10¹⁰ GeV | Wrong sign for x > 1 below 10¹² GeV. |
| VIII | x < 1 | ≈ 4–5×10¹⁰ GeV (2×10¹⁰ only at x = 0.1) | Wrong sign for x > 1 below 10¹² GeV. |
| IX | x ≈ 0.7–0.8, **only with thermal initial abundance** | ≈ 1–2×10¹¹ GeV (2DME, thermal start) | With zero initial abundance it never reaches 6.1×10⁻¹⁰ (peak ≈ 3×10⁻¹⁰, wrong sign above ≈ 3×10¹¹). Corrected 2BE2F gives no window at x = 0.7 below 10¹² GeV. Wrong sign almost everywhere else. Its δ ≈ 357° is close to CP-conserving. (Corrected in v1.1.) |

Windows that appear only for M₁ ≳ 3×10¹² GeV are not counted here. The two-flavour treatments are not valid that high.

**Other checks.**
- **DESI:** all cases have m₁ = 0 and Σmν = 58.9 meV, inside the DESI DR2+Lyα+CMB bound of 59.2 meV (95%, ΛCDM) [[arXiv:2607.27410]](https://arxiv.org/abs/2607.27410).
- **δ:** all five values lie inside the T2K+NOvA 3σ range for normal ordering.

## 4. Conclusions

The A5 modular fixed-point models that fit JUNO's 2026 data can also explain the baryon asymmetry through thermal leptogenesis. Leptogenesis also predicts which of the two right-handed neutrinos is lighter, and that differs from case to case:

- **Case II** works robustly when the "solar" right-handed neutrino is moderately lighter (1/5 ≲ x ≲ 1/2), with M₁ ≈ 2×10¹¹ GeV, or when it is much heavier (x ≳ 10) at ≈ 10¹² GeV (corrected in v1.6).
- **Cases VII and VIII** also need x < 1, down to M₁ of a few ×10¹⁰ GeV.
- **Case III** needs the opposite ordering, robustly only for x ≳ 5, at M₁ ≈ 1–2×10¹² GeV (corrected in v1.6).
- **Case IX** is the weakest. It works only near x ≈ 0.7–0.8 and only if the heavy neutrinos start in thermal equilibrium; from a zero initial abundance it falls short. (v1.0 described it as viable in a narrow window. That relied partly on the ULYSSES bug described in Section 6.)

These ordering requirements are a new constraint on model building. They also show that leptogenesis in these models can be sensitive to the initial abundance of the heavy neutrinos when x is between about 1.5 and 5.

## 4b. Supersymmetric re-run (v1.1)

The source models are supersymmetric, so we repeated the Boltzmann analysis with the main MSSM modifications. The patch is in `susy/susy_uls.py`, on top of ULYSSES 2BE2F/2BE3F (the only solvers it covers; `run()` refuses others in SUSY mode). An independent referee check is in docs/independent_check_susy.md.

- **CP asymmetry.** The MSSM loop function f(y) = √y[2/(1−y) − ln((1+y)/y)] replaces the SM one, and the lepton-number-conserving self-energy term doubles.
- **Couplings and masses.** h = m_D/v_u with v_u = 174 sin β GeV, and g* = 228.75. The equilibrium neutrino mass is m*_MSSM = 1.46×10⁻³ sin²β eV: ULYSSES's SM default (1.0×10⁻³ eV) scaled by √(228.75/106.75).
- **Sneutrinos.** Their decays and inverse decays double both the source and the washout (m* halved). This needs the total washout K₁ ≫ 1. Here K₁ ≈ 16–25 for the x < 1 cases and 44–62 for case III. Some individual flavours are only weakly washed out (K₁α ≈ 0.3–1.1), and these often dominate the final asymmetry, which the Boltzmann equations handle.
- **Conversion.** a_sph = 8/23, with g* dilution.
- **Flavour regime.** Two-flavour for (1+tan²β)10⁹ < M₁ < (1+tan²β)10¹² GeV, three-flavour below, applied as a sharp switch.

**Validation.**
- With SM settings the patched CP asymmetries reproduce ULYSSES exactly, and an independent Covi-form implementation agrees to all digits.
- The MSSM/SM loop ratio tends to 2 in the hierarchical limit.
- On the hierarchical CSD(3) benchmark, η_MSSM/η_SM = 1.26. An analytic estimate gives 1.21–1.29.

**Table 3. Smallest lighter-N mass (GeV) giving η_B ≥ 6.1×10⁻¹⁰ with the correct sign** (zero initial abundance; 2BE2F/2BE3F with the Section 6 fix). Because η_B ∝ M₁ at fixed x within one flavour regime, minima are solved from the grid M₁ ∈ {1, 3, 10, 30, 100}×10¹⁰ GeV rather than read off it. "3F" marks a value that exists only because the three-flavour equations apply there. A dash means none up to 10¹² GeV.

| Case, x = M_sol/M_atm | SM (2BE2F) | MSSM, tan β = 5 | MSSM, tan β = 30 |
|---|---|---|---|
| II, x = 0.1–0.3 | 1.1×10¹¹ | 6–7×10¹⁰ | 3×10¹⁰ (3F) |
| II, x = 0.5 | 2.6×10¹¹ | 1.4×10¹¹ | 5×10¹⁰ (3F) |
| II, x = 0.7 | – | – | 7×10¹⁰ (3F only; SM 3F also works) |
| II, x = 2–5 | 5.5–6.5×10¹¹ | 4.4–5.3×10¹¹ | ≈ 10¹² (at the 2F/3F switch) |
| III, x < 1 | – | – | – |
| III, x = 1.5–10 | 4.3–5.9×10¹¹ | 3.5–4.7×10¹¹ | 5.6–7.4×10¹¹ (3F), else ≈ 10¹² |
| VII, x = 0.1–0.3 | 3×10¹⁰ | 1.1–1.4×10¹⁰ (3F) | 1.1–1.5×10¹⁰ (3F) |
| VII, x = 0.5–0.7 | 4–6×10¹⁰ | 3–4.4×10¹⁰ | 2.6–4.8×10¹⁰ |
| VII, x > 1 | – | – | – |
| VIII, x = 0.1 | 3.4×10¹⁰ | 7×10⁹ (3F) | 8×10⁹ (3F) |
| VIII, x = 0.3–0.7 | 3.4–4.2×10¹⁰ | 1.1–2.3×10¹⁰ (3F) | 1.2–2.3×10¹⁰ (3F) |
| VIII, x > 1 | – | – | – |
| IX, any x | – | – | – |

**Result.** Supersymmetry leaves the qualitative picture unchanged.
- **Orderings.** II, VII and VIII still want M_sol < M_atm, and III still needs M_sol > M_atm. In Boltzmann equations from a zero initial abundance, IX has no window in either SM or MSSM (see Table 2 for its thermal-start window).
- **Size of the SUSY effect.** Compared like for like (same flavour regime), supersymmetry lowers the minimum M₁ by only about 1.1–2. The larger drops in Table 3 (up to about 5×, e.g. VIII 3.4×10¹⁰ → 7×10⁹) come from moving into the three-flavour regime, not from supersymmetry itself. For III, tan β = 30 is slightly worse than the SM.
- **Gravitino tension.** The MSSM minima (≈ 7×10⁹ to 5×10¹¹ GeV) remain above the usual reheating bound T_RH ≲ 10⁹–10¹⁰ GeV for a 0.1–1 TeV gravitino. The lowest values exist only through the three-flavour switch.

**Limitations.**
- This is an approximate MSSM treatment: decays and inverse decays only, no scatterings, no MSSM spectator A-matrix.
- The largest systematic is the size of the sneutrino washout enhancement. Plausible alternatives to the factor 2 used here (from 4/3 to 4) move η_B by ×0.45 to ×1.6, comparable to the whole SUSY effect.
- The sharp 2F/3F switch makes entries near (1+tan²β)10⁹ GeV unreliable; the real transition is spread over about an order of magnitude in temperature.

## 4c. Further A5 cases I, IV, V and VI (v1.2)

The paper's scan found fourteen viable A5 cases (I–XIV). Versions 1.0–1.1 covered the five with sin²θ₁₂ ≈ 0.305. Four more are compatible with JUNO's 0.3036 ± 0.0064:
- I and V: 0.295;
- IV and VI: 0.303.

Case I has the lowest χ² of all fourteen, 1.889. Of the rest, X and XIII (0.269) are excluded by JUNO, and XI, XII and XIV (≈ 0.33) are strongly disfavoured.

**Reconstruction** (`code/a5_cases_extra.py`, checked by `code/a5_extra_check.py`). The alignments and best fits are taken from the paper (Sec. 5.1.1, Tables 5–6). All four reproduce the paper's masses, angles and δ, with a fit score ≈ 0.1, using the same basis, conjugation and δ-sign convention as v1.0.

Case I's Y_atm was partly illegible in our copy. The referee evaluated the A5 weight-2 modular forms directly. At τ = 7/10 + i/10, the stabiliser γ = [[1,2],[1,3]] forces components 2 and 3 to be equal. The forms give exactly (1, y, y) with y = (−3+11i)/(13√2), which is the reading we used, and every alternative fails the fit badly. The direct evaluation also reproduces the case IV and V alignments at τ = i.

**Scan** (`code/a5_scan_extra.py`, data in `data/a5_extra_scan_*.json`):
- grid and solvers as in v1.0: 2DME from zero initial abundance, 2DME from thermal abundance, and 2BE2F with the Section 6 fix;
- a one-flavour check (2BE1F, `code/a5_extra_1f.py`) for the high-mass windows.

**Table 4. Leptogenesis in cases I, IV, V, VI.** x = M_sol/M_atm; M₁ is the lighter heavy neutrino.

| Case (χ²) | Required ordering | Smallest M₁ that works | Notes |
|---|---|---|---|
| V (9.3) | x < 1, robust in all three treatments | ≈ 6×10¹⁰ GeV for x ≤ 1/5, rising to ≈ 2×10¹¹ at x = 1/2 | Its x > 1 window (1.5–5) appears only with thermal initial abundance, so it is not robust. |
| VI (13.8) | x < 1, robust in all three | ≈ 6×10¹⁰ GeV for x ≤ 1/5, rising to ≈ 1.1×10¹¹ at x = 2/3 | Its x > 1 window (1.5–3) appears only in 2DME from zero, so it is not robust. |
| I (1.9) | x > 1 only | Between ≈ 2×10¹¹ (2DME, thermal start) and ≈ 1.9×10¹² GeV (one-flavour, x ≳ 10) | High scale. The treatments disagree in size, and at x = 1.5 also in sign, so it is not robust there. |
| IV (3.6) | x > 1 only | Between ≈ 5×10¹¹ (2DME) and 3.2×10¹² GeV (one-flavour, x ≥ 10) | In a consistent one-flavour treatment it is not viable below our 3×10¹² GeV cut-off. Marginal. |

No case has an x < 1 window for I or IV below 3×10¹² GeV. All four have m₁ = 0 and Σmν ≈ 58.9 meV, inside the DESI bound.

**Structure.** IV and VI are exact CP-and-μ↔τ mirror images of each other: their flavour invariants are [a, b, c] and [−a, −c, −b]. I and V are approximate mirrors. This explains why each pair prefers opposite orderings, and it is a useful consistency check.

**Interpretation.** The two cases that fit the oscillation data best, I and IV, are the ones that make matter only at the highest scale (≳ 10¹² GeV), where the different treatments disagree most. In the supersymmetric versions they would also be under the strongest gravitino pressure. Cases V and VI behave like II, VII and VIII: robust for M_sol < M_atm from about 10¹¹ GeV.

**Overall, across the nine JUNO-compatible A5 cases (I–IX).**
- **Robust from a zero initial abundance at M₁ ≲ 10¹¹ GeV:** V, VI, VII and VIII, all with M_sol < M_atm. II is robust only for 1/5 ≲ x ≲ 1/2, from ≈ 2×10¹¹ GeV.
- **Needing M_sol > M_atm:** III (x ≳ 5, ≈ 1–2×10¹² GeV), and I and IV (≳ 10¹² GeV, marginal).
- **Thermal initial abundance only:** IX.

An independent check of these four cases is in docs/independent_check_extra.md.

## 4d. Renormalisation-group running of the predictions (v1.3)

The paper compares its predictions directly with low-energy data. If the modular structure is imposed at a high scale Λ, the effective neutrino mass operator runs down to the electroweak scale. At one loop, in the charged-lepton-diagonal basis, only y_τ matters: κ_ij(low) = κ_ij(Λ) · exp[−C(y_i² + y_j²)Δt/16π²], with C = −3/2 in the SM and +1 in the MSSM (Antusch et al., hep-ph/0108005, hep-ph/0305273). We apply this to each case's mass matrix in the same basis used for the leptogenesis runs (`running/rg_running.py`, `running/tanb_limits.py`; outputs stored alongside).

**Setup.**
- MSSM y_τ = 0.0100 √(1+tan²β), held constant, with M_SUSY = 1 TeV. Table 5 below uses the referee's coupled one-loop running of y_τ (with y_τ(1 TeV) = 0.0102 √(1+tan²β)) instead. The constant-y_τ version is in `running/tanb_limits_output.txt`; its edges differ by up to about 6 units of tan β.
- Λ = 10¹¹ GeV (the seesaw scale), or 2×10¹⁶ GeV (an upper bound for structure imposed at the GUT scale).

**Results.**
- **SM, and MSSM with tan β ≲ 10:** shifts in sin²θ₁₂ are at most 0.0006 (SM: below 10⁻⁵), well under JUNO's 0.0064, so negligible.
- **MSSM at large tan β:** sin²θ₁₂ increases towards low energy. The shift ranges from +0.001 to +0.003 at tan β = 30 (Λ = 10¹¹), up to +0.005 to +0.016 at tan β = 50 (Λ = GUT). The spread between cases follows cos δ through the O(θ₁₃) term: it is smallest for VII and IX and largest for II, III and VIII. sin²θ₂₃ rises by up to 0.03; δ moves by less than 2°. Because each case's sin²θ₁₂ is fixed by its alignment (its first PMNS column), refitting η, r and m_a cannot undo the shift (η and r can still move sin²θ₁₂ by about ±0.001 through sin²θ₁₃ within its 3σ range).

**Table 5. tan β range keeping low-scale sin²θ₁₂ within JUNO's 1σ / 2σ** (0.3036 ± 0.0064).

| Case | sin²θ₁₂ (no running) | Λ = 10¹¹ GeV | Λ = 2×10¹⁶ GeV |
|---|---|---|---|
| I | 0.2950 | ≥ 30 / any | 25–51 / ≤ 56 |
| II | 0.3047 | ≤ 38 / ≤ 52 | ≤ 32 / ≤ 43 |
| III | 0.3044 | ≤ 39 / ≤ 52 | ≤ 32 / ≤ 44 |
| IV | 0.3032 | ≤ 50 / any | ≤ 41 / ≤ 52 |
| V | 0.2947 | ≥ 37 / any | 31–56 / any |
| VI | 0.3032 | ≤ 49 / any | ≤ 41 / ≤ 51 |
| VII | 0.3044 | ≤ 59 / any | ≤ 50 / any |
| VIII | 0.3055 | ≤ 35 / ≤ 50 | ≤ 29 / ≤ 41 |
| IX | 0.3045 | ≤ 57 / any | ≤ 48 / ≤ 59 |

("any" means over 2 ≤ tan β ≤ 60. Coupled one-loop running of y_τ, no SUSY threshold corrections, independently reproduced in docs/independent_check_running.md.)

**Interpretation.**
- In the supersymmetric versions, JUNO's sin²θ₁₂ already correlates with tan β case by case. The 0.305 group (II, III, VIII) prefers tan β ≲ 30 at 1σ if the structure is set at the GUT scale. Cases I and V sit below JUNO's central value and are pulled towards it by large tan β.
- JUNO's final precision on sin²θ₁₂ is expected to be about ±0.0016 (0.5%) after 6 years and ±0.0010 after 20 (arXiv:2204.13249). At that point this becomes a sharp, case-by-case constraint on tan β, which collider searches probe independently.

**Limitations.**
- One loop. Coupled one-loop running of y_τ changes ε_τ, relative to holding y_τ constant, by −25% to −7% for tan β ≤ 30, by +12% at tan β = 50, and by +60% at tan β = 60 (Λ = GUT). tan β-enhanced thresholds (Δ_b, Δ_τ) add a further −10% to +40% at tan β = 50. Entries near tan β ≳ 50 are therefore indicative only.
- Neutrino-Yukawa effects between the heavy-neutrino thresholds and Λ: at the viable points |Y_ν| ≲ 0.03 (M ≤ 10¹² GeV), giving ≲ 10⁻⁴ in the exponent. These terms have the form Xᵀm + mX with X = Y_ν†Y_ν, which annihilates the massless eigenvector, so they cannot move the first PMNS column. Their effect on sin²θ₁₂ is about 10⁻⁶.
- The analytic cross-check (Antusch et al.) needs the O(θ₁₃) terms; the leading θ₁₂ formula alone is off by a factor 0.5–1.5 for these m₁ = 0 cases. Exact first-order perturbation theory matches our numerical shifts to 0.1%.
- The GUT-scale numbers assume no other new physics between the seesaw and GUT scales.

## 4e. Which experiment tests which case (v1.3)

The predictions are the paper's best fits (Table 5 of the source), shown with our leptogenesis status. Supersymmetric running at large tan β shifts sin²θ₂₃ by up to +0.03 and δ by less than 2° (Section 4d).

| Case | δ (°) | sin²θ₂₃ (octant) | m_ββ (meV) | Leptogenesis (this work) |
|---|---|---|---|---|
| II | 183 | 0.485 (lower) | 3.2 | robust only for 1/5 ≲ x ≲ 1/2, ~2×10¹¹ GeV |
| VIII | 216 | 0.575 (upper) | 3.6 | robust, M_sol < M_atm, few ×10¹⁰ |
| III | 208 | 0.512 (≈ maximal) | 3.5 | M_sol > M_atm (x ≳ 5), ~1–2×10¹² |
| I | 249 | 0.485 (lower) | 3.6 | M_sol > M_atm, ≳ 10¹² (marginal) |
| IV | 259 | 0.456 (lower) | 3.6 | M_sol > M_atm, ≳ 10¹² (marginal) |
| VI | 281 | 0.544 (upper) | 3.6 | robust, M_sol < M_atm, ~6×10¹⁰ |
| V | 291 | 0.513 (≈ maximal) | 3.6 | robust, M_sol < M_atm, ~6×10¹⁰ |
| VII | 332 | 0.487 (lower) | 3.5 | robust, M_sol < M_atm, few ×10¹⁰ |
| IX | 357 | 0.514 (≈ maximal) | 3.2 | thermal initial abundance only |

**Tests.**
- **δ (DUNE, Hyper-Kamiokande; data from the late 2020s).** The projected precision is about 6° near CP conservation and about 20° near maximal CP violation (Hyper-K, arXiv:2505.15019), and 5–15° for DUNE.
  - Separated at that level: II (183°), the III/VIII pair (208–216°), the I/IV pair (249–259°), the V/VI pair (281–291°), VII (332°) and IX (357°).
  - Within each pair, sin²θ₂₃ separates the members: VIII is upper octant and III maximal; IV is 0.456 and I is 0.485; VI is 0.544 and V is 0.513.
  - In principle, DUNE and Hyper-K together could single out one case.
- **sin²θ₁₂ (JUNO).** It already disfavours the S4′ cases and A5 X–XIV. JUNO's final precision, combined with Section 4d, constrains tan β case by case in supersymmetric versions.
- **Σmν (cosmology).** All cases have m₁ = 0 and Σmν ≈ 58.9 meV, the minimum allowed for normal ordering. DESI DR2 + CMB already gives < 59.2 meV (95%, ΛCDM). Forecasts reach σ(Σmν) ≈ 15 meV (Planck+DESI) down to about 7 meV (Stage-4 CMB with future galaxy surveys; arXiv:2412.04959). A cosmological detection near 59 meV would support these models. A robust bound below about 58 meV would exclude them, together with all normal-ordering spectra, and would point to a problem in the cosmological model instead.
- **Neutrinoless double-beta decay.** m_ββ ≈ 2–4 meV is far below next-generation reach (LEGEND-1000, nEXO: ~10–20 meV), so these experiments do not test the models. A positive signal in the next generation would rule them all out.

## 4f. Resonant leptogenesis at low scale (v1.4)

The hierarchical results need M₁ ≳ 10¹⁰–10¹² GeV, which in the supersymmetric versions conflicts with the gravitino bound on reheating. The standard way out is to make the two heavy neutrinos nearly degenerate, so the CP asymmetry is resonantly enhanced.

**Setup.**
- Scan: lighter mass M ∈ {10³, 10⁴, 10⁶, 10⁸} GeV, splitting d = (M_heavy − M_light)/M_light from 10⁻¹² to 10⁻⁴, both orderings (`code/a5_resonant.py`, `code/a5_resonant_window.py`, `data/a5_resonant.json`).
- Solvers: ULYSSES 2RESmix (Pilaftsis–Underwood ε_mix, no spectators) and 2RESsp. 2RESsp uses ε_mix + ε_osc (the CP asymmetry of the 2RES solver, which ULYSSES's `__init__` flags as buggy without giving a reason) plus low-temperature spectator factors. It is therefore not independent of 2RES, and we treat it as an upper variant. 2RESmix is our reference. An independent referee solver (decays and inverse decays, three flavours, PU ε) reproduces 2RESmix to within 8%, and 2RESsp to within 5% once ε_osc and spectators are added (docs/independent_check_resonant.md).
- Same Yukawa construction and sign convention as Sections 2–4.

**Results.** Each ordering gives a single sign at every one of its 20 scan points, and the two solvers agree on the sign at every point. This is expected by construction: with the regulated ε, every flavoured asymmetry is proportional to sign(ΔM) times a coupling combination that depends on neither M nor d, and the washout parameters do not depend on M. Swapping the ordering simply reverses the sign of η_B. The two solvers differ in magnitude by up to 1.7×, almost entirely from the ε_osc term in 2RESsp (×2 for d ≫ Γ/M), partly offset by its spectator factors (×≈0.8). This gives a clean rule for each case:

| Ordering that makes matter | Cases | Agrees with the hierarchical result? |
|---|---|---|
| M_sol < M_atm | II, V, VI, VII, VIII | yes, all five (for II only partly; see below) |
| M_atm < M_sol | I, III, IV | yes |
| M_atm < M_sol | IX | no: its fragile hierarchical window (x ≈ 0.7–0.8, thermal start only) has the opposite ordering |

So for eight of the nine cases, the required ordering is the same in the hierarchical regime (M₁ ~ 10¹⁰–10¹² GeV) and the resonant regime (M down to ~TeV). For I and III–VIII, the same coupling combination sets the sign in both regimes, so the ordering is a property of the model. For II the agreement is partly coincidental: its resonant sign is set by the electron flavour, which is resolved only below ~10⁹ GeV. In a two-flavour or one-flavour treatment, the resonant sign of II and IX reverses.

**How the sign is set.** Summed over flavours, the resonant asymmetry is proportional to Im[(h†h)₁₂²] multiplied by the sign of the mass splitting.
- For I and III–VIII, this total sets the sign of η_B directly.
- For II and IX, the total has the opposite sign. The result is driven by the electron flavour. Its CP asymmetry is only about 20% of the total, and of opposite sign, but it is about 8× less washed out (K_e ≈ 3 vs K_μ, K_τ ≈ 25). The electron then wins by a factor of about 2.2 at the end. This survives spectators, ε_osc, thermal initial abundance and a factor of 2 either way in all washout rates. It fails if the washout is 4× weaker, in any two-flavour or one-flavour treatment, and in about 10% of small (1–2%) perturbations of the model inputs, where ε_e changes sign. The II and IX results are therefore the least robust in this section.

**How degenerate the masses must be.** All nine cases reach η_B ≥ 6.1×10⁻¹⁰ in both solvers down to M ≈ 10³ GeV, for:
- d ≲ 10⁻⁹ (III, VII: ≲ 3×10⁻¹⁰) at M = 10³ GeV;
- d ≲ 10⁻⁸ at 10⁴ GeV;
- d ≲ 10⁻⁶ at 10⁶ GeV.

The upper limit on d grows in proportion to M. In this treatment ε ∝ (Γ/M)/d and the washout does not depend on M, so the results depend only on d/(Γ/M). The decay widths are Γ/M ≈ 2×10⁻¹⁴–7×10⁻¹¹ for M = 10³–10⁶ GeV (≈ 2–7×10⁻⁹ at 10⁸ GeV). The quoted upper limits lie at d/(Γ/M) ~ 10⁴–10⁵, where the regulated asymmetry is reliable. We did not find a lower edge of the window. η_B peaks at d ≈ 0.25 Γ/M and falls only linearly below it, so the lower edge lies at d ≪ Γ/M, where the classical treatment does not apply (different regulators differ there by about 2×). Such a degeneracy needs a reason: in these modular models the two heavy-neutrino masses come from separate singlet mass terms, so a degenerate pair would need an extra symmetry or a coincidence. We do not provide one.

**Limitations.**
- Classical Boltzmann equations with a regulated resonant CP asymmetry. Flavour coherence and N₁–N₂ oscillation effects at d ≲ Γ/M are not captured; a density-matrix treatment would be needed there.
- The scan points with d < Γ/M (d = 10⁻¹² at 10⁶ GeV; d = 10⁻¹² and 10⁻¹⁰ at 10⁸ GeV) lie outside the regime where the classical treatment is valid. They are kept only to show that the sign does not change.
- Non-supersymmetric. In the MSSM the sneutrinos would roughly double both source and washout, as in Section 4b.
- At M ~ TeV, sphaleron decoupling near 130 GeV matters. ULYSSES integrates to z = 1000 and converts with a fixed factor of 28/79, ignoring sphaleron freeze-out. Stopping at z = M/131.7 GeV changes η_B at M = 10³ GeV by ×0.93 (II, IX) to ×1.28 (III, VII), without changing any sign. Effects that are also not included at TeV: the broken-phase conversion factor (12/37), ΔL = 1 scatterings, and thermal masses. The 10³ GeV limits on d should be read as accurate to a factor of about 2. The 2RESsp spectator factors assume all SM Yukawa interactions are in equilibrium, which is not true at the upper end of the scanned masses.

## 4g. Radiative resonant leptogenesis: where the degeneracy could come from (v1.5)

Section 4f needs the two heavy neutrinos degenerate to about 10⁻⁹–10⁻⁶ but does not say why. A standard possibility is "radiative resonant leptogenesis". A symmetry makes the masses exactly equal at a high scale, and one-loop running splits them on the way down (Branco, González Felipe, Joaquim, Nobre, hep-ph/0507092, and references therein). Here we test that scenario conditionally for each case. The running, not us, decides which mass eigenstate is lighter, so the sign of η_B becomes an output.

**Setup** (`radiative/radiative_resonant.py`, `radiative/tanb_window.py`; outputs stored).
- M_atm = M_sol = M₀ exactly at Λ = 2×10¹⁶ GeV, with M₀ = 10⁴ or 10⁶ GeV.
- One-loop running (Antusch et al., hep-ph/0203233):
  - 16π² dM/dt = c_M[(h†h)*M + M(h†h)], with c_M = 1 (SM) or 2 (MSSM);
  - 16π² dh/dt = C y_τ² P_τ h, with C = −3/2 (SM) or +1 (MSSM), plus flavour-blind terms that only rescale h. The h h†h term was checked to change η_B by < 10⁻⁴.
- Boundary value: h(Λ) equals the case's Yukawa matrix, so the A5 structure holds at Λ and the low-scale sin²θ₁₂ shifts as in Table 5. Imposing the fit at M₀ instead changes η_B by ≤ 2% at tan β ≤ 30 and ≤ 6% at tan β = 50, with no sign change.
- At M₀ we diagonalise the splitting δ = M − M₀·1 directly (not M itself, to avoid round-off), rotate h into the mass basis, and compute η_B with ULYSSES 2RESmix (as in Section 4f).
- Cross-check: a direct ODE integration of h and δ, and an independent referee implementation with full coupled one-loop running (docs/independent_check_radiative.md), agree in sign for every case. The leading-order result is accurate to −22% / −15% / +8% at tan β = 10 / 30 / 50.

**Results.**
- **Splitting.** The running gives d ≈ 6–7 Γ/M in the SM, and 11–15 Γ/M in the MSSM when measured in SM-width units. In units of the MSSM width, which includes the sneutrino and Higgsino channels, that is ≈ 6–7.5. This lies inside the resonant window and depends on M₀ only logarithmically, because both the splitting and the width scale as |h|².
- **Which state is lighter.** The running makes the state that is mostly "atm" (81–99%) the lighter one.
- **Where the CP effect comes from.** It comes entirely from y_τ. With y_τ = 0, η_B ≈ 10⁻¹⁶, and both the flavour-summed and the per-flavour asymmetries vanish. η_B ∝ y_τ².
- **SM.** η_B has the opposite sign to the MSSM in every case (C < 0), and |η_B| ≤ 7.4×10⁻¹¹ (VIII), independent of M₀ and Λ. That is 8× below the observed value (4× with ε_osc), so this scenario fails in the SM.
- **MSSM.** The sign is fixed for each case, independent of tan β and M₀. Minimum tan β values use the referee's coupled one-loop running of the gauge, top, bottom and τ Yukawas, which lowers η_B by 22% at tan β = 10 compared with constant y_τ:

| Case | Sign | Minimum tan β | JUNO + running window (Table 5, Λ = GUT, 1σ) | Combined |
|---|---|---|---|---|
| VIII | + | ≈ 6 | ≤ 29 | 6–29 |
| VII | + | ≈ 9 | ≤ 50 | 9–50 |
| V | + | ≈ 9 | 31–56 | 31–56 |
| III | + | ≈ 10 | ≤ 32 | 10–32 |
| I | + | ≈ 13 | 25–51 | 25–51 |
| IV | + (fragile: flips in 20% of ±2% input perturbations) | ≈ 26 | ≤ 41 | 26–41 |
| VI | − | wrong sign at every tan β | — | excluded in this scenario |
| II, IX | − (electron-flavour driven; + in a one-flavour treatment or with 4× weaker washout) | wrong sign in the three-flavour treatment | — | disfavoured, not robustly excluded |

**Interpretation.** Suppose the supersymmetric versions get their degeneracy from a symmetry at the GUT scale that is broken only by the Yukawas. Then:
- the splitting needs no tuning;
- the mechanism works at M₀ ~ 10⁴–10⁶ GeV, below the gravitino bounds;
- it gives a sign for each case.

Six cases (I, III, IV, V, VII, VIII) produce matter within tan β windows compatible with JUNO; IV only marginally. VI produces antimatter. II and IX produce antimatter only through the same electron-flavour effect as in Section 4f, so their exclusion is no firmer than that. Whether such a symmetry can coexist with the A5 modular alignments is examined in Section 4h. Until it is built, this is a conditional scenario, not a self-contained prediction.

**Limitations.**
- The degeneracy at Λ is assumed (see Section 4h).
- Thermal mass corrections, ~(h†h)T²/16M, are about 20% of the running splitting at T ~ M and aligned with Re(h†h)(M₀). They change the CP-odd misalignment at the O(20–50%) level and are not included.
- At M₀ ~ 10⁴ GeV, soft-SUSY-breaking ("soft") leptogenesis could compete.
- The Boltzmann equations are non-supersymmetric (Section 4b), which matters at O(1) for η_B but not for the signs.
- The MSSM is run all the way down to M₀, with no SUSY threshold.
- The classical resonant treatment carries the caveats of Section 4f.

## 4h. Can the modular framework itself make the two masses degenerate? (v1.5)

We checked whether any lepton assignment used by the source paper allows a symmetry to force M_atm = M_sol.

**What the framework fixes.**
- It uses one modular group with three moduli (τ_ℓ, τ_atm, τ_sol).
- The heavy-neutrino masses enter as ½M_atm N_atm N_atm + ½M_sol N_sol N_sol. The N_atm–N_sol cross term is excluded by the weight and representation assignments, so the heavy mass matrix is diagonal.
- In every A5 assignment (the paper's Eqs. 5.11a–d), both heavy neutrinos are trivial singlets but have different modular weights, 0 and 2.
- The S4′ assignments (1′, 4)/(1, 0) and (1, 2)/(1̂′, 3), and their listed alternatives, also all have unequal weights.
- The weights must differ: with a common L, the atmospheric and solar alignments are modular forms of different weight (2 and 4), and that difference is what makes them different vectors.

**Consequences.**
1. **The two masses are independent parameters.** The weight-0 neutrino has a constant mass term. The weight-2 neutrino's mass term has weight 4, so it needs the weight-4 singlet modular form of level 5 (that space contains one singlet) evaluated at a modulus. So M_atm is a free constant, and M_sol is a free constant times a modular-form value.
2. **No symmetry can relate them.** The two fields transform differently under the modular group (different weights), so no additional symmetry that commutes with it can exchange them.
3. **The cross term is forbidden.** It would need a weight-2 singlet modular form, and level-5 weight-2 forms decompose as 3 ⊕ 3′ ⊕ 5, with no singlet. This is consistent with the diagonal mass matrix.

**Conclusion.** Within the source paper's framework, exact degeneracy cannot be enforced by symmetry; it would be a coincidence between two unrelated parameters. So Sections 4f–4g need physics beyond these models. Two directions look possible, but we have not constructed either:
- (a) assignments in which both heavy neutrinos have equal weight and representation. Both alignments would then be forms of the same weight. None of the paper's viable cases has this, and whether such assignments fit the data is open.
- (b) the multiple-modular-symmetry realisation, which the paper mentions as an alternative. A symmetry exchanging the atmospheric and solar sectors could then tie weight-0 masses together, broken only through the moduli values in the Yukawas. That is exactly the boundary condition assumed in Section 4g.

This is a model-building question for specialists. (Section 4h is a structural argument from the assignments the source paper states and from the known decomposition of level-5 modular forms; unlike Sections 4–4g, it has no separate referee report.)

## 5. Caveats

- **Supersymmetry.** It is treated approximately (Section 4b), with a washout-normalisation systematic of ×0.45–1.6 on η_B. A full MSSM treatment with scatterings, spectators and a smooth flavour transition has not been done, and the gravitino constraint on reheating is not resolved.
- Inputs are the paper's three-digit values.
- Conventions were checked independently. The Yukawa must be complex-conjugated for ULYSSES, and η_B > 0 means baryons (checked against the Littlest Seesaw benchmark, which shares authors with ULYSSES). An implicit A5 singlet contraction, L₁Y₁ + L₂Y₃ + L₃Y₂, swaps entries 2 and 3 of the columns. It is numerically harmless here.
- The leptogenesis scans count η_B ≥ 6.1×10⁻¹⁰ as viable, assuming M₁ can be lowered to avoid overproduction.
- ULYSSES's non-resonant equations are unreliable where the two heavy neutrinos are nearly degenerate (|x − 1| ≲ 0.1).
- No spectator or thermal corrections beyond ULYSSES's defaults are included. Renormalisation-group running of the light-neutrino parameters is estimated in Section 4d (one loop, τ-Yukawa only).
- We did not run leptogenesis for the S4′ cases. JUNO already disfavours them: cases A and B predict sin²θ₁₂ = 0.318 (2.2σ), and C and D predict 0.333 (4.6σ). The A5 cases X–XIV are excluded or strongly disfavoured by JUNO (Section 4c) and were not run.

## 6. Correction: ULYSSES 3.0.2 two-flavour bug (v1.1)

The v1.1 referee found that ULYSSES 3.0.2's `EtaB_2BE2F` (`fast_RHS` in `etab2BE2F.py`) leaves ε_ee out of the source term of the τ⊥ (e+μ) equation, while its washout correctly includes the e flavour. ULYSSES's own one-heavy-neutrino version (`etab1BE2F.py`) sums them (`epsbb = epsee+epsmm`). The 2DME and 2BE3F solvers are not affected. We confirmed the bug by reading the source.

`code/uls_fix.py` restores ε_ee + ε_μμ and is applied to every 2BE2F run from v1.1 on. Effects:
- **Case IX** loses its 2BE2F window, and a 2DME re-check shows it works only from a thermal initial abundance (Table 2 corrected).
- **Cases II, III, VII and VIII:** the v1.0 conclusions stand. The fix moves individual values by up to about 30% and strengthens II at x < 1 and VIII.

The v1.0 independent check used the same ULYSSES version, so it could not catch this. We plan to report the bug to the ULYSSES authors.

## 7. Pre-flight checks (v1.6)

Before sharing the results we ran four further checks (`preflight/`).

**7.1 Rephasing invariance** (`preflight/rephasing.py`). Physical results must not change under random rephasing of the lepton doublets or sign flips of the heavy neutrinos. We checked five cases with 2DME (zero and thermal start), 2BE2F, 2BE3F and 2RESmix: η_B changes by at most 1×10⁻⁵ (relative), which is the ODE tolerance.

**7.2 Benchmark against King, Molina Sedgwick and Rowley** [[arXiv:1808.01005]](https://arxiv.org/abs/1808.01005) (`preflight/king2018.py`, `preflight/king2018_analytic.py`). We used their published Littlest Seesaw Yukawas and heavy masses (Table 2, cases A1, D1, A2, D2; SM).
- **Signs and low-energy phases are reproduced.** δ is −85° (A) and −92° (D), against their −87° and −93°, and η_B > 0.
- **Magnitudes are not.** ULYSSES gives Y_B ≈ 0.24×10⁻¹⁰ in all four cases (2BE2F and 2DME agree), against their published 0.86×10⁻¹⁰.
- **The textbook formula agrees with ULYSSES, not with the published values.** Applying a standard analytic two-flavour recipe to the same inputs (one-loop ε_α, K_α with m* = 1.08×10⁻³ eV, the Blanchet–Di Bari efficiency fit, Y_B = (12/37) Y_N^eq Σ ε_α κ_α) gives 0.25–0.27×10⁻¹⁰.
- **So the difference is a constant factor of ≈ 3.4,** the same in all four cases, between the published values and both ULYSSES and the textbook recipe. That points to a normalisation difference rather than physics. Their RG running (which we omit) changes η_B by only a few per cent in our estimate.
- **We have not identified the cause.**
- **What it means for this note.** If their normalisation were the appropriate one, every minimum mass quoted here would be ≈ 3× lower. Signs, orderings and the case-by-case pattern would be unchanged.

**7.3 Fit-region robustness** (`preflight/fit_region.py`). Each case's three parameters (m_a, r, η) were sampled around the best fit, keeping points with Δχ² ≤ 9 against JUNO sin²θ₁₂, sin²θ₁₃, Δm²₂₁ (JUNO), Δm²₃₁ (NuFIT 6.0) and with sin²θ₂₃ in its 3σ range (19–24 points per case). At each case's benchmark (an ordering and mass where its conclusion holds), all nine cases keep their sign and η_B ≥ 6.1×10⁻¹⁰ at every sampled point. The radiative-resonant MSSM sign (Section 4g, tan β = 30) is kept at every point except for IV (95%).

**7.4 Corrected windows** (`preflight/robust_windows.py`). Re-deriving the "robust" windows of the v1.0 cases with all three treatments, using the corrected 2BE2F, narrowed II and III (Table 2 and Section 4 updated):
- **II:** robust only for 1/5 ≲ x ≲ 1/2, and for x ≳ 10.
- **III:** robust only for x ≳ 5.
- **VII and VIII:** confirmed robust for all x < 1.
- **IX:** confirmed to have no robust window.

