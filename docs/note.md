# Leptogenesis in the A5 modular fixed-point Littlest Seesaw models

Josh Butler (independent researcher, Stafford, UK). Version 1.7, 17 December 2026. See AI_USE.md for how AI tools were used; the version history is in CHANGELOG.md.

## Abstract

Shang, Lu, Ding and King [arXiv:2601.09598] found 14 viable A5 modular fixed-point models with two right-handed neutrinos. Nine of them (cases I–IX) are compatible with JUNO's preliminary 2026 sin²θ₁₂. That paper does not consider leptogenesis. We compute thermal leptogenesis for these nine cases with the flavoured density-matrix and Boltzmann solvers of ULYSSES.

**Main results (non-supersymmetric treatment).**
- Eight of the nine cases can produce the observed baryon asymmetry from a vanishing initial heavy-neutrino abundance.
- Each requires a specific ordering of its two heavy neutrinos:
  - M_sol < M_atm for V, VI, VII and VIII (robust, from M₁ ≈ 3–6×10¹⁰ GeV), and for II (only for 1/5 ≲ M_sol/M_atm ≲ 1/2, from ≈ 2×10¹¹ GeV);
  - M_atm < M_sol for I, III and IV, at M₁ ≳ 10¹² GeV, where the result depends on the treatment.
- IX works only with a thermal initial abundance.
- The two cases that fit the oscillation data best (I and IV) are among the hardest to make work.
- Because CP conjugation flips both δ and the baryon asymmetry, each ordering statement is tied to the sign of sin δ predicted by the case.

**Supersymmetry.** The source models are supersymmetric, so these scales are in tension with gravitino bounds. We estimate supersymmetric effects and renormalisation-group running. At large tan β, the running links JUNO's sin²θ₁₂ to tan β case by case. We also outline low-scale resonant options, and show that the source paper's modular assignments cannot themselves supply the heavy-neutrino degeneracy those options need.

**Validation.** All results are reproducible from the accompanying code. A bug found in ULYSSES 3.0.2 is documented, has been reported upstream (acknowledged by the ULYSSES team, fix planned), and is corrected in all runs here.

**Headline table.** x = M_sol/M_atm; M₁ is the lighter heavy neutrino.

| Case | sin²θ₁₂ | δ | Required ordering | M₁ (GeV) | Status |
|---|---|---|---|---|---|
| V | 0.295 | 291° | M_sol < M_atm | ≈ 6×10¹⁰ | robust |
| VI | 0.303 | 281° | M_sol < M_atm | ≈ 6×10¹⁰ | robust |
| VII | 0.305 | 332° | M_sol < M_atm | ≈ 3×10¹⁰–10¹¹ | robust |
| VIII | 0.305 | 216° | M_sol < M_atm | ≈ 10¹¹ | robust |
| II | 0.305 | 183° | 1/5 ≲ x ≲ 1/2 | ≈ 2×10¹¹ | robust in a narrow window |
| III | 0.305 | 208° | M_atm < M_sol (x ≳ 5) | ≈ 1–2×10¹² | high scale, treatment-dependent |
| I | 0.295 | 249° | M_atm < M_sol (x ≳ 10) | ≈ 0.6–2×10¹² | high scale, treatment-dependent (best fit, χ² = 1.9) |
| IV | 0.303 | 259° | M_atm < M_sol (x ≳ 10) | ≈ 2–3×10¹² | marginal |
| IX | 0.305 | 357° | x ≈ 0.7–0.8 | ≈ 1–2×10¹¹ | thermal initial abundance only |

"Robust" means η_B ≥ 6.1×10⁻¹⁰ with the correct sign in 2DME from zero and from thermal initial abundance and in 2BE2F, at M₁ well below 10¹² GeV. Above ~10¹² GeV, the two-flavour treatment is outside its range of validity, so results there are labelled treatment-dependent.

## 1. Motivation

Two-right-handed-neutrino (2RHN) "Littlest Seesaw" models predict the whole lepton mixing matrix from three real parameters. The best-known class, CSD(n) with n ≈ 3 (TM1 mixing), predicts sin²θ₁₂ ≈ 0.318. JUNO's preliminary 207-day result (conference presentation, July 2026) gives sin²θ₁₂ = 0.3036 ± 0.0064 [[JUNO, July 2026]](https://indico.ihep.ac.cn/event/28557/contributions/223670/attachments/104658/141298/JUNO_reactor_oscillation_chenzhiyuan.pdf), which puts TM1 about 2.3σ away.

Shang, Lu, Ding and King [[arXiv:2601.09598; JHEP 06 (2026) 036]](https://arxiv.org/abs/2601.09598) scanned minimal modular fixed-point 2RHN models and found viable cases based on S4′ and A5. The A5 cases II, III, VII, VIII and IX predict sin²θ₁₂ ≈ 0.305, in good agreement with the new JUNO value. Cases I, IV, V and VI predict 0.295–0.303 and are also included. That paper fits the oscillation data. It does not address leptogenesis, which we compute here.

**Related work.** Leptogenesis in Littlest Seesaw models has been studied by King and collaborators. Björkeroth, de Anda, de Medeiros Varzielas and King estimated it for minimal predictive seesaw models with CSD(n) Yukawa structures, where a relative phase links leptogenesis to the PMNS matrix [[arXiv:1505.05504]](https://arxiv.org/abs/1505.05504). King, Molina Sedgwick and Rowley fitted the high-energy Littlest Seesaw parameters to low-energy data plus leptogenesis, including renormalisation-group running [[arXiv:1808.01005, JHEP 10 (2018) 184]](https://arxiv.org/abs/1808.01005). This note applies the same kind of analysis to the new A5 modular fixed-point cases, using flavoured density-matrix and Boltzmann equations from ULYSSES [[Granelli et al., arXiv:2007.09150]](https://arxiv.org/abs/2007.09150), [[arXiv:2301.05722]](https://arxiv.org/abs/2301.05722), the same tool (2DME, with 2RES as a cross-check) used by King, Leontaris, Marsili and Zhou for flipped SU(5) [[arXiv:2407.02701]](https://arxiv.org/abs/2407.02701). Leptogenesis has also been studied in other modular-symmetry models. Wang and Zhou considered a modular S4 minimal seesaw with resonant leptogenesis, where modular symmetry makes the two right-handed neutrinos degenerate [[arXiv:1910.09473]](https://arxiv.org/abs/1910.09473). Others have studied S3 modular models with two right-handed neutrinos [[arXiv:2402.18547]](https://arxiv.org/abs/2402.18547), an A5′ inverse seesaw with TeV-scale resonant leptogenesis [[arXiv:2603.19104]](https://arxiv.org/abs/2603.19104), TeV-scale resonant leptogenesis from a quasi-Dirac pair in the linear seesaw [[arXiv:2611.28224]](https://arxiv.org/abs/2611.28224), and a non-holomorphic A4 type-III seesaw at fixed points [[arXiv:2604.04585]](https://arxiv.org/abs/2604.04585). The Littlest Modular Seesaw [[arXiv:2211.00654]](https://arxiv.org/abs/2211.00654) did not address leptogenesis. We found no previous leptogenesis study of the arXiv:2601.09598 cases. What is new here is the application to these cases and the results that follow, not the method.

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

**Convention.** The paper's δ corresponds to the complex conjugate of ULYSSES's convention, so the conjugated Yukawa matrix is used. This step decides the sign of the asymmetry.

**How the basis and the sign are fixed.** For each case, `basis()` in `code/a5_lepto.py` picks the charged-lepton permutation and the overall complex conjugation by reproducing the source paper's predicted sin²θ₁₂, sin²θ₁₃, sin²θ₂₃ and δ. For L ~ 3, the chosen permutations equal the paper's P_ℓ composed with a fixed μ↔τ swap, which comes from the implicit singlet contraction noted in Section 10. The conjugation choice is the same for all cases. Case VIII (L ~ 3′) needs a different fixed swap, of e↔μ type, which we have not traced to the source's conventions. The resulting convention reproduces the sign of a known benchmark (Section 9.3).

**The ordering is tied to the sign of sin δ.** Complex-conjugating all Yukawa couplings leaves every oscillation observable unchanged except δ → −δ, and flips the sign of η_B. So each statement of the form "case X needs ordering Y" holds for the δ the case predicts. At the CP-conjugate point (360° − δ) the opposite ordering would be required. For II (δ = 183°) and IX (357°), the conjugate point lies within a few degrees, and current data cannot tell them apart, so their ordering is not fixed by present data. For the other cases, a measurement of the sign of sin δ (DUNE, Hyper-K) fixes which ordering leptogenesis needs.

## 3. Results: cases II, III, VII, VIII and IX

**Table 1. Reconstruction (paper values in brackets).**

| Case | sin²θ₁₂ | sin²θ₂₃ | δ | m₂, m₃ (meV) | m_ββ (meV) | \|cos\| between columns |
|---|---|---|---|---|---|---|
| II | 0.3047 (0.305) | 0.485 (0.485) | 183.4° (183.4°) | 8.59, 50.28 | 3.21 (3.213) | 0.627 |
| III | 0.3044 (0.305) | 0.512 (0.512) | 207.9° (207.9°) | 8.57, 50.29 | 3.51 (3.521) | 0.627 |
| VII | 0.3044 (0.305) | 0.487 (0.487) | 332.0° (331.9°) | 8.59, 50.29 | 3.51 (3.521) | 0.627 |
| VIII | 0.3055 (0.305) | 0.575 (0.575) | 215.6° (215.5°) | 8.56, 50.37 | 3.60 (3.602) | 0.736 |
| IX | 0.3045 (0.305) | 0.514 (0.514) | 356.5° (356.6°) | 8.59, 50.29 | 3.20 (3.215) | 0.627 |

None of the cases has orthogonal Dirac columns, so the CP asymmetries do not vanish identically. Orthogonal columns, as in tri-bimaximal 2RHN models, give zero.

**Table 2. Leptogenesis.** Requirement: η_B ≈ 6.1×10⁻¹⁰ with the correct sign. x = M_sol/M_atm. M₁ is the lighter heavy neutrino. "Robust" means the result holds in all three ULYSSES variants: 2DME with zero initial N abundance, 2DME with thermal initial abundance, and 2BE2F. Values are cross-checked by an independent AI re-derivation (docs/independent_check.md). All 2BE2F numbers use our fix for a bug in ULYSSES 3.0.2 (Section 9.1). Above ~10¹² GeV, 2BE2F is outside its range of validity, so windows that rely on it there are labelled "high scale, treatment-dependent".

| Case | Required ordering | Smallest M₁ that works | Notes |
|---|---|---|---|
| II | robust only for 1/5 ≲ x ≲ 1/2, and for x ≳ 10 | ≈ 2×10¹¹ GeV (x = 1/5–1/3); ≈ 10¹² GeV (x ≳ 10) | For x ≲ 1/10, 2DME from zero initial abundance gives the wrong sign; For 1.5 ≲ x ≲ 5 the sign depends on the treatment. |
| III | x > 1 is required; robust only for x ≳ 5 | ≈ 1–2×10¹² GeV | x < 1 gives the wrong sign in every variant. For 1.5 ≲ x ≲ 3 it is viable in some treatments only. |
| VII | x < 1 | 2.2–3.6×10¹⁰ GeV | Wrong sign for x > 1 below 10¹² GeV. |
| VIII | x < 1 | ≈ 4–5×10¹⁰ GeV (2×10¹⁰ only at x = 0.1) | Wrong sign for x > 1 below 10¹² GeV. |
| IX | x ≈ 0.7–0.8, **only with thermal initial abundance** | ≈ 1–2×10¹¹ GeV (2DME, thermal start) | With zero initial abundance it never reaches 6.1×10⁻¹⁰ (peak ≈ 3×10⁻¹⁰, wrong sign above ≈ 3×10¹¹). Corrected 2BE2F gives no window at x = 0.7 below 10¹² GeV. Wrong sign almost everywhere else. Its δ ≈ 357° is close to CP-conserving. |

Windows that appear only for M₁ ≳ 3×10¹² GeV are not counted here. The two-flavour treatments are not valid that high.

**Other checks.**
- **DESI:** all cases have m₁ = 0 and Σmν = 58.9 meV, the minimum for normal ordering. This is just inside the DESI DR2 BAO + Lyα full-shape + CMB bound of 59.2 meV (95%, ΛCDM) [[arXiv:2607.27410]](https://arxiv.org/abs/2607.27410, Eq. 33). The same paper finds < 56.5 meV without Lyα full shape, which is below the normal-ordering minimum (58.98 ± 0.30 meV; arXiv:2507.12401). That is a tension for all normal-ordering spectra in ΛCDM, not specifically for these models. It is relaxed in w₀w_a dark energy (< 0.128–0.166 eV).
- **δ:** all five values lie inside the T2K+NOvA 3σ range for normal ordering.

### 3.1 Cases I, IV, V and VI

The paper's scan found fourteen viable A5 cases (I–XIV). Besides the five above (sin²θ₁₂ ≈ 0.305), four more are compatible with JUNO's 0.3036 ± 0.0064:
- I and V: 0.295;
- IV and VI: 0.303.

Case I has the lowest χ² of all fourteen, 1.889. Of the rest, X and XIII (0.269) are excluded by JUNO, and XI, XII and XIV (≈ 0.33) are strongly disfavoured.

**Reconstruction** (`code/a5_cases_extra.py`, checked by `code/a5_extra_check.py`). The alignments and best fits are taken from the paper (Sec. 5.1.1, Tables 5–6). All four reproduce the paper's masses, angles and δ, with a fit score ≈ 0.1, using the same basis, conjugation and δ-sign convention as the other cases.

Case I's Y_atm was partly illegible in our copy. The referee evaluated the A5 weight-2 modular forms directly. At τ = 7/10 + i/10, the stabiliser γ = [[1,2],[1,3]] forces components 2 and 3 to be equal. The forms give exactly (1, y, y) with y = (−3+11i)/(13√2), which is the reading we used, and every alternative fails the fit badly. The direct evaluation also reproduces the case IV and V alignments at τ = i.

**Scan** (`code/a5_scan_extra.py`, data in `data/a5_extra_scan_*.json`):
- grid and solvers as for the other cases: 2DME from zero initial abundance, 2DME from thermal abundance, and 2BE2F with the Section 9.1 fix;
- a one-flavour check (2BE1F, `code/a5_extra_1f.py`) for the high-mass windows.

**Table 4. Leptogenesis in cases I, IV, V, VI.** x = M_sol/M_atm; M₁ is the lighter heavy neutrino.

| Case (χ²) | Required ordering | Smallest M₁ that works | Notes |
|---|---|---|---|
| V (9.3) | x < 1, robust in all three treatments | ≈ 6×10¹⁰ GeV for x ≤ 1/5, rising to ≈ 2×10¹¹ at x = 1/2 | Its x > 1 window (1.5–5) appears only with thermal initial abundance, so it is not robust. |
| VI (13.8) | x < 1, robust in all three | ≈ 6×10¹⁰ GeV for x ≤ 1/5, rising to ≈ 1.1×10¹¹ at x = 2/3 | Its x > 1 window (1.5–3) appears only in 2DME from zero, so it is not robust. |
| I (1.9) | x > 1 only; high scale, treatment-dependent | Between ≈ 2×10¹¹ (2DME, thermal start) and ≈ 1.9×10¹² GeV (one-flavour, x ≳ 10) | The treatments disagree in size, and at x = 1.5 also in sign. |
| IV (3.6) | x > 1 only | Between ≈ 5×10¹¹ (2DME) and 3.2×10¹² GeV (one-flavour, x ≥ 10) | In a consistent one-flavour treatment it is not viable below our 3×10¹² GeV cut-off. Marginal. |

No case has an x < 1 window for I or IV below 3×10¹² GeV. All four have m₁ = 0 and Σmν ≈ 58.9 meV, inside the DESI bound.

**Structure.** IV and VI are exact CP-and-μ↔τ mirror images of each other: their flavour invariants are [a, b, c] and [−a, −c, −b]. I and V are approximate mirrors. This explains why each pair prefers opposite orderings, and it is a useful consistency check.

**Interpretation.** The two cases that fit the oscillation data best, I and IV, are the ones that make matter only at the highest scale (≳ 10¹² GeV), where the different treatments disagree most. In the supersymmetric versions they would also be under the strongest gravitino pressure. Cases V and VI behave like II, VII and VIII: robust for M_sol < M_atm from about 10¹¹ GeV.

**Overall:** see the headline table at the top of this note.

An independent check of these four cases is in docs/independent_check_extra.md.

## 4. Conclusions

- In a non-supersymmetric treatment, eight of the nine JUNO-compatible A5 cases can explain the baryon asymmetry through thermal leptogenesis from a vanishing initial abundance. Each requires a specific heavy-neutrino ordering (headline table). These orderings are a new constraint for model building.
- V, VI, VII and VIII work robustly with M_sol < M_atm. II works only in a narrow window. I, III and IV need M_atm < M_sol at ≳ 10¹² GeV, where the result is treatment-dependent. IX needs a thermal initial abundance.
- The two best-fitting cases (I and IV) are among the hardest.
- Each ordering is tied to the predicted sign of sin δ (Section 2). II and IX lie too close to CP conservation for current data to fix their ordering.
- The source models are supersymmetric. Thermal leptogenesis at M₁ ≈ 10¹⁰–10¹² GeV is then in tension with gravitino bounds unless the gravitino is heavy (≳ 100 TeV) or extra structure is added (Sections 5 and 8). The non-supersymmetric numbers apply directly in non-holomorphic (non-supersymmetric) modular-symmetry realisations.

## 5. Supersymmetric version (approximate)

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

**Table 3. Smallest lighter-N mass (GeV) giving η_B ≥ 6.1×10⁻¹⁰ with the correct sign** (zero initial abundance; 2BE2F/2BE3F with the Section 9.1 fix; this table uses 2BE2F/2BE3F only, so its SM column is not the three-treatment robust window of Table 2). Because η_B ∝ M₁ at fixed x within one flavour regime, minima are solved from the grid M₁ ∈ {1, 3, 10, 30, 100}×10¹⁰ GeV rather than read off it. "3F" marks a value that exists only because the three-flavour equations apply there. A dash means none up to 10¹² GeV.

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

### 5.1 Supersymmetric density-matrix treatment

The Boltzmann treatment above covers only five cases and switches flavour regime sharply. We have now extended our independent density-matrix solver (Section 9.7) to the MSSM (`susy_dme/mssm_dme.py`) and run all nine cases. The new solver:

- **CP asymmetry.** Uses the MSSM loop function, with the lepton-number-conserving term doubled and h = m_D/v_u.
- **Neutrinos and sneutrinos.** Tracks N and Ñ as two species with the same T = 0 asymmetry. Each relaxes at Γ_N = 2Γ_SM(v_u) and each washes out the combined lepton-plus-slepton asymmetry with W(m̃/m*). Superequilibrium and equal Maxwell–Boltzmann degrees of freedom mean the doubled rate meets a halved chemical potential.
- **Constants.** m* = 1.58×10⁻³ eV (g* = 228.75), a_sph = 8/23 with g* dilution.
- **Flavour decoherence.** τ and μ decoherence rates are scaled by (1 + tan²β), so the flavour transitions move with tan β smoothly instead of through a sharp switch.

**Validation** (`susy_dme/validate_output.txt`). With supersymmetry off, the solver equals the validated SM solver to 10⁻⁹. Its MSSM asymmetries match the separately written ULYSSES patch of Section 5 to all printed digits, and ε_MSSM/ε_SM → 2.0001 in the hierarchical limit.

**Table 3b. Smallest lighter-N mass (GeV) for η_B = 6.12×10⁻¹⁰ from zero initial abundance, MSSM density matrix** (source-paper parameters; `susy_dme/scan_output.txt`). The SM column uses the same solver with supersymmetry off (`susy_dme/sm_compare_output.txt`). "Thermal" says whether a thermal start at that mass also gives at least about 5×10⁻¹⁰ with the right sign.

| Case, x | tan β = 5 | tan β = 10 | tan β = 30 | SM (same solver) | Thermal start |
|---|---|---|---|---|---|
| VIII, 0.1 | 7.8×10⁹ | 7.7×10⁹ | 7.8×10⁹ | 2.1×10¹⁰ | yes |
| VII, 0.1 | 1.1×10¹⁰ | 1.1×10¹⁰ | 1.1×10¹⁰ | 2.2×10¹⁰ | yes |
| VI, 0.1 | 1.3×10¹⁰ | 1.2×10¹⁰ | 1.2×10¹⁰ | 3.0×10¹⁰ | yes |
| II, 0.2 | 3.5×10¹⁰ | 3.1×10¹⁰ | 3.0×10¹⁰ | 1.0×10¹¹ | yes |
| V, 0.1 | 3.3×10¹⁰ | 3.6×10¹⁰ | 3.7×10¹⁰ | 3.8×10¹⁰ | yes |
| I, 10 | 1.8×10¹¹ | 2.5×10¹¹ | 5.7×10¹¹ | 3.6×10¹¹ | yes |
| IV, 10 | 4.7×10¹¹ | 3.3×10¹¹ | 1.4×10¹¹ | 4.7×10¹¹ | only at tan β = 30 |
| III, 10 | 2.2×10¹¹ | 3.1×10¹¹ | 7.2×10¹¹ | 1.8×10¹¹ | no (2–4×10⁻¹⁰) |
| IX, 0.75 | 1.6×10¹¹ | fragile | wrong sign | none | yes at tan β = 5 |

**Results.**

- **Orderings.** Every ordering statement of the SM analysis survives.
  - II and V–VIII need M_sol < M_atm. At x = 3, VI, VII, VIII and II give the wrong sign.
  - I, III and IV need M_atm < M_sol. At x = 0.3 they give the wrong sign by large margins.
  - The exceptions are fragile points, where η_B changes sign as M₁ varies: IV at x = 3 for tan β = 5 and 10, V at x = 3 for tan β = 5, and IX at x = 0.75 for tan β = 10. V at x = 3 also works at tan β = 10 and 30, from about 4–7×10¹¹ GeV.
- **Size of the SUSY effect.** Compared like for like, supersymmetry, including its shift of the flavour transitions, lowers the required M₁ by a factor of about 2–3 for II, VI, VII and VIII. It barely changes V and changes I and IV by up to a factor of 2–3 depending on tan β. It raises III's required mass by up to ×4 at large tan β. The lowest values (VIII, 7.7×10⁹ GeV; VII, 1.1×10¹⁰ GeV) agree with the three-flavour Boltzmann entries of Table 3, so those were not artefacts of the sharp switch.
- **Washout systematic.** Replacing the factor-2 sneutrino-era washout by 4/3 or 4 changes η_B by ×1.14–1.75 and ×0.37–0.76 respectively, with no sign change (`susy_dme/wfac_output.txt`). The required M₁ moves in inverse proportion, up to about ×2.7.

**Gravitino.** Thermal leptogenesis from zero abundance needs T_RH ≳ M₁. For a 0.1–10 TeV unstable gravitino, its hadronic decays during nucleosynthesis limit T_RH to about 10⁶ GeV (Fujii, Ibe and Yanagida, hep-ph/0310142, and references there). That excludes every case. A gravitino above roughly 50–100 TeV decays before nucleosynthesis. The remaining bound comes from the LSPs its decays produce, Ω_LSP h² ≈ 0.054 (m_LSP/100 GeV)(T_RH/10¹⁰ GeV), which allows T_RH up to about 2×10¹⁰ GeV for a 100 GeV LSP (Antusch, Arganda, Herrero and Teixeira, hep-ph/0607263). In that scenario:
- VI, VII and VIII fit with room to spare;
- II and V fit within the washout systematic;
- I, III and IV (1.4–7×10¹¹ GeV) would need an LSP lighter than a few GeV.

So, within supersymmetry, the cases that survive gravitino bounds most comfortably are the M_sol < M_atm cases, and the gravitino has to be heavy.

**Limitations.** As in the SM runs, no scatterings and no spectator or superequilibrium-breaking effects are included. The high-temperature scattering issue of Section 9.9 applies here too, again mainly to I, III and IV.

### 5.2 The gravitino: what survives, and how it is tested

The gravitino cannot be observed directly: it couples with gravitational strength. But the bound it places on these models runs through the lightest superpartner (LSP), and the LHC does test that. Code and outputs are in `susy_dme/` (`trh.py`, `lsp_bound.py`, `tanb2.py`).

**1. Minimum reheating temperature, computed directly.** We started the MSSM density-matrix evolution at z_RH = M₁/T_RH, with no heavy (s)neutrinos and no asymmetry. For each M₁ we found the T_RH giving η_B = 6.12×10⁻¹⁰, then minimised over M₁ (tan β = 10; `susy_dme/trh_output.txt`):

| Case | lowest T_RH (GeV) | at M₁ (GeV) |
|---|---|---|
| VIII | 1.1×10¹⁰ | ≈ 5×10¹⁰ |
| V | 1.15×10¹⁰ | ≈ 4×10¹⁰ |
| VII | 1.5×10¹⁰ | ≈ 3×10¹⁰ |
| VI | 2.0×10¹⁰ | ≈ 6–8×10¹⁰ |
| II | 4.4×10¹⁰ | ≈ 4×10¹⁰ |

I, III and IV need well above 10¹¹ GeV. These minima sit somewhat above M₁min of Table 3b, because a lower reheating temperature has to be paid for with a larger M₁.

**2. LSPs from gravitino decay.** Each thermally produced gravitino decays to one LSP, with Y₃/₂ = n/s = c×10⁻¹²(T_RH/10¹⁰ GeV). We take c = 2.3 (QCD only, Bolz, Brandenburg and Buchmüller), 3.2 (including electroweak processes, as given by Ellis et al., arXiv:1512.05701) and 4.5 (about a factor of 2 higher, covering Rychkov and Strumia). Requiring Ω_LSP h² ≤ 0.12 gives the heaviest LSP each case allows:

| Case | m_LSP,max (GeV), c = 2.3 / 3.2 / 4.5 |
|---|---|
| VIII | 174 / 125 / 89 |
| V | 166 / 119 / 85 |
| VII | 128 / 92 / 66 |
| VI | 97 / 70 / 50 |
| II | 44 / 31 / 22 |

**3. Confronting the LHC.**

- *Wino LSP* (the anomaly-mediation default). ATLAS disappearing-track searches exclude pure winos up to 660 GeV (arXiv:2201.02472), so all nine cases are excluded.
- *Higgsino LSP.* The disappearing-track search excludes pure higgsinos up to 210 GeV only for chargino–neutralino splittings below 0.3 GeV. The radiative splitting of a pure higgsino, about 0.34 GeV, falls in the region where no search has had sensitivity since LEP. The practical floor is therefore LEP's chargino limit of about 100 GeV.
  - VIII and V survive for a higgsino between about 100 GeV and 125 GeV (up to about 170 GeV with the lowest production coefficient).
  - VII survives only with the lowest coefficient.
  - VI and II would need an LSP below the LEP floor.
- *Bino LSP.* This is not directly constrained in a split spectrum. But with heavy scalars a bino annihilates too weakly and is overproduced thermally, unless something else (co-annihilation) removes it.

**4. The way out: a heavier gravitino.** If the gravitino decays early enough, the LSPs it produces annihilate with each other while there are still enough of them to meet, and their abundance stays below the dark-matter density whatever T_RH was. We took the decay width as (193/384π)m³/M̄²_P and calibrated the annihilation rate to the thermal relic masses (wino 2.9 TeV, higgsino 1.1 TeV) (`susy_dme/lsp_bound_output.txt`). On that basis, the bound disappears for:

- **Higgsino LSP:** m₃/₂ ≳ 0.5–2 PeV (for a 100–210 GeV higgsino).
- **Wino LSP:** m₃/₂ ≳ 5 PeV (660 GeV wino) to ≳ 40 PeV (2 TeV wino).

The annihilation-cap estimate is good to a factor of about 2. With m₃/₂ in this range and scalars near m₃/₂, a 125 GeV Higgs needs small tan β. We therefore repeated the minimum-mass scan at tan β = 2 (`susy_dme/tanb2_output.txt`): VIII 8.3×10⁹, VII 1.0×10¹⁰, VI 1.3×10¹⁰, V 2.4×10¹⁰, II 3.5×10¹⁰ GeV. These are within about 30% of the tan β = 10 values, and the orderings are unchanged.

**Summary.** Supersymmetric thermal leptogenesis in these models now has two possible homes.

- **Mini-split, m₃/₂ ≈ 0.1–1 PeV.** Only VIII and V survive, and only with a higgsino LSP lighter than about 125–170 GeV. That is a sharp, falsifiable target. Better coverage of the 0.3–1 GeV higgsino splitting gap at the LHC, or a future lepton collider, would close it or find it.
- **Split supersymmetry, m₃/₂ ≳ 1–40 PeV.** All the M_sol < M_atm cases survive, but there is little to see at colliders. The tests move to dark matter (a light higgsino LSP as a sub-dominant component, or a thermal 2.9 TeV wino) and to electron EDM searches, as in split-SUSY studies (e.g. arXiv:2206.11912).

In both homes, the neutrino-sector predictions (δ, ordering, sin²θ₂₃) are exactly those of the non-supersymmetric analysis.

## 6. Renormalisation-group running of the predictions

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

## 7. Which experiment tests which case

The predictions are the paper's best fits (Table 5 of the source paper), shown with our leptogenesis status. Supersymmetric running at large tan β shifts sin²θ₂₃ by up to +0.03 and δ by less than 2° (Section 9.1).

| Case | δ (°) | sin²θ₂₃ (octant) | m_ββ (meV) | Leptogenesis (this work) |
|---|---|---|---|---|
| II | 183 | 0.485 (lower) | 3.2 | robust in 1/5 ≲ x ≲ 1/2, ~2×10¹¹ GeV |
| VIII | 216 | 0.575 (upper) | 3.6 | robust, M_sol < M_atm, few ×10¹⁰ |
| III | 208 | 0.512 (≈ maximal) | 3.5 | M_sol > M_atm (x ≳ 5), ~1–2×10¹², treatment-dependent |
| I | 249 | 0.485 (lower) | 3.6 | M_sol > M_atm, ≳ 10¹², treatment-dependent |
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
- **sin²θ₁₂ (JUNO).** It already disfavours the S4′ cases and A5 X–XIV. JUNO's final precision, combined with the running of Section 6, constrains tan β case by case in supersymmetric versions.
- **Σmν (cosmology).** All cases have m₁ = 0 and Σmν ≈ 58.9 meV, the minimum allowed for normal ordering. Current ΛCDM bounds are 56.5–59.2 meV (95%) depending on the data combination (Section 3). Forecasts reach σ(Σmν) ≈ 15 meV (Planck+DESI) down to about 7 meV (Stage-4 CMB with future galaxy surveys; arXiv:2412.04959). A cosmological detection near 59 meV would support these models. A robust bound below about 58 meV would exclude them, together with all normal-ordering spectra, and would point to a problem in the cosmological model instead.
- **Neutrinoless double-beta decay.** m_ββ ≈ 2–4 meV is far below next-generation reach (LEGEND-1000, nEXO: ~10–20 meV), so these experiments do not test the models. A positive signal in the next generation would rule them all out.

### 7.1 Case VIII in detail

Case VIII is the most robust case for leptogenesis. It has the lowest required scale in both the SM and the MSSM, and it is the last case standing under the tightest gravitino constraint (Section 5.2). This section collects everything that tests it. Code and outputs are in `case8/`.

**Predictions** (`case8/region_output.txt`; tempered Markov chain over (m_a, r, η) with the low-energy χ² of Section 9.4; ranges at Δχ² ≤ 9):

| Quantity | Best fit | Δχ² ≤ 9 range |
|---|---|---|
| sin²θ₁₂ | 0.3056 | 0.3044–0.3068 |
| sin²θ₂₃ | 0.577 | 0.569–0.585 (upper octant) |
| δ | 216° | 215°–217° |
| Ordering | normal, m₁ = 0 | |
| Σm | 58.7 meV | 58.1–59.3 meV |
| m_ββ | 3.60 meV | 3.50–3.70 meV |

GUT-scale running moves δ by 0.4° and sin²θ₂₃ by 0.002 (Section 9.8). The predictions are therefore essentially a point: δ is fixed to ±1°, and sin²θ₂₃ to ±0.008.

**Against current data.**

- **δ.** The joint T2K+NOvA analysis (arXiv:2510.19888, normal ordering) gives δ = −0.87π with 1σ range [−1.08π, −0.52π]. VIII's −0.80π is inside it. NuFIT 6.0 (with Super-K atmospheric data) gives 212°(+26/−41); VIII's 216° is near the best fit.
- **sin²θ₂₃.** This is the decisive quantity. Accelerator data favour the upper octant: T2K+NOvA give 0.561 (+0.021/−0.039), with VIII's 0.577 inside 1σ, and NuFIT 6.0 without Super-K atmospheric data gives 0.561 (+0.012/−0.015). With Super-K atmospheric data, NuFIT 6.0 moves to the lower octant, 0.470 (+0.017/−0.013), with a 3σ range of 0.435–0.585. VIII then sits at the edge of the allowed range. The octant is still open, and VIII needs it to come out upper, at about 0.57–0.58.
- **sin²θ₁₂.** 0.3056 against JUNO's 0.3036 ± 0.0064: 0.3σ.
- **Σm.** 58.7 meV, essentially the normal-ordering minimum because m₁ = 0 (true of every two-right-handed-neutrino model). It is consistent with DESI DR2's Σm < 64 meV (95%, ΛCDM). A robust cosmological bound below 58 meV would exclude the whole class, not VIII specifically.

**Future tests, in order of decisiveness.**

1. **Octant of θ₂₃** (DUNE, Hyper-K, and atmospheric data from IceCube and Super-K/Hyper-K). If θ₂₃ lies in the lower octant, VIII is excluded. If it lies in the upper octant, VIII predicts the value to within ±0.008.
2. **δ** (DUNE, Hyper-K). VIII needs 216° ± 1°. The expected long-baseline resolution near this value is of order 10°, so a measurement away from about 200–230° would exclude VIII. This test also separates VIII from the other cases: V 291°, VI 281°, VII 332°, II 183°, I 249°, IV 259°, IX 357°. Only III (208°) is close, and III is in the opposite octant (sin²θ₂₃ = 0.512).
3. **sin²θ₁₂** (JUNO full data, aiming at sub-percent precision). VIII's band is 0.3044–0.3068.
4. **m_ββ = 3.6 meV and Σm = 58.7 meV.** These are below next-generation reach for m_ββ and at the edge of cosmological reach for Σm. They test the two-right-handed-neutrino class rather than VIII alone.

**Leptogenesis robustness at the joint-fit point** (x = 0.1, M₁ = 2.1×10¹⁰ GeV; `case8/lepto_checks_output.txt`). Each entry is the ratio to the 2DME result:

| Check | Ratio |
|---|---|
| Thermal start | 0.70 |
| 2BE2F | 0.58 |
| 2BE3F | 1.98 |
| Decoherence rates × 0.3 | 0.95 |
| Decoherence rates × 3 | 1.20 |
| ΔL = 1 scatterings, full BDP prescription | 0.58 |
| ΔL = 1 scatterings, T ≤ M₁ only | 0.88 |
| MSSM sneutrino-washout systematic (Section 5.1) | 0.72–1.17 |

The sign is the same in every treatment and the spread is a factor of 2–3. So VIII's required M₁ lies in roughly 1–4×10¹⁰ GeV in the SM and 0.8–2×10¹⁰ GeV in the MSSM, whatever the treatment.

In short, VIII is the cleanest leptogenesis case. It predicts an upper-octant θ₂₃ ≈ 0.577 together with δ ≈ 216°, a combination that no other case shares. DUNE and Hyper-K will test both directly.

## 8. Outlook: low-scale leptogenesis and the degeneracy question

The full analyses summarised here, each with an independent AI re-derivation, are in docs/low_scale_details.md.

- **Resonant leptogenesis** (details A; check: docs/independent_check_resonant.md). With nearly degenerate heavy neutrinos, every case can produce the asymmetry down to M ~ 10³ GeV, below gravitino bounds. This needs a degeneracy of d ≲ 10⁻⁹ at 1 TeV (≲ 10⁻⁶ at 10⁶ GeV). For I and III–VIII, the required ordering agrees with the hierarchical regime. II and IX are flavour-driven and fragile.
- **Radiative resonant leptogenesis** (details B; check: docs/independent_check_radiative.md). Suppose the masses are exactly degenerate at the GUT scale. Then one-loop running supplies the splitting (d ≈ 6–7.5 Γ/M), and the CP effect comes from y_τ, which fixes the sign case by case.
  - SM: fails, a factor of about 8 short.
  - MSSM: I, III, IV, V, VII and VIII produce matter within tan β windows that are compatible with JUNO and the running of Section 6 (IV marginally). VI produces antimatter. II and IX are disfavoured.
- **Can these models supply the degeneracy?** (details C). In every assignment of the source paper, the two heavy neutrinos carry different modular weights (0 and 2). These are needed for the two alignments. Their masses are therefore independent parameters, and no symmetry within that framework can make them equal. Degeneracy would need structure beyond these models, for example equal-weight assignments or a sector-exchange symmetry in a multiple-modular-symmetry realisation. In Wang and Zhou's S4 model [arXiv:1910.09473], by contrast, the modular symmetry itself makes the right-handed neutrinos degenerate. Outside modular symmetry, King, Manna, Roshan and Sil obtain the degeneracy from a global U(1)_L × Z₂ that forces an off-diagonal (Dirac-like) right-handed mass, split by higher-dimensional operators, giving resonant leptogenesis at 10⁶–10¹³ GeV [[arXiv:2412.14121]](https://arxiv.org/abs/2412.14121) and, in a GeV-scale version, Higgs-decay leptogenesis [[arXiv:2610.20729]](https://arxiv.org/abs/2610.20729). This is a model-building question we leave to specialists.

### 8.1 Towards SU(5): a no-go for the direct embedding, and the way around it

Could these cases sit inside an SU(5) grand unified theory, which would bring proton decay into the same framework? A modular SU(5) version of the Littlest Seesaw exists with three S4 symmetries (de Medeiros Varzielas, King and Levy, arXiv:2309.15901). The A5 fixed-point cases have not been embedded. We checked feasibility (`gut/`).

**Where the charged-lepton sector sits.** In all nine cases the charged-lepton mixing matrix is exactly the eigenbasis of ρ(ST) for the 3 or 3′ representation, in the basis of arXiv:1812.11289, to 4×10⁻⁴ (`gut/residual_output.txt`). So τ_ℓ = ω. At that point every weight-k multiplet obeys ρ(ST)Y(ω) = (−ω²)^(−k) Y(ω). As a result:
- a triplet form is the ST eigenvector selected by k mod 6;
- an A5-singlet form is a level-1 form, nonzero at ω only for k ≡ 0 (mod 6), since E₄(ω) = 0 and E₆(ω) ≠ 0.

**No-go.** In SU(5), 5̄ = (d^c, L) and 10 = (Q, u^c, e^c). The e^c are A5 singlets of weights k_i, so the 10_i inherit them.

- *Charged leptons.* Three independent rows need the e^c Yukawas to use all three ST eigenvectors, so k_i/2 must be distinct mod 3.
- *Up quarks.* The 10_i 10_j couplings, with a 5 or a 45 Higgs, need singlet forms of weight k_i + k_j. These survive only where k_i/2 + k_j/2 ≡ 0 (mod 3). M_u then has the texture [[a,0,0],[0,0,b],[0,c,0]] in that basis:
  - with only a 5 Higgs (b = c), two up-type quarks are degenerate;
  - with a 45 Higgs the masses can be split, but only with fine tuning.
- *Down quarks.* M_d = M_eᵀ, up to Clebsch factors, makes the left-handed down rotation trivial.
- *Result.* The CKM matrix is the identity. An enumeration of all 162 weight assignments with distinct residues (k_i ≤ 16), with random 5 and 45 couplings and independent Clebsches, gives quark mixing below 4×10⁻⁸ in every trial (`gut/nogo_output.txt`).

So **no SU(5) embedding in which the 10-plets are A5 singlets of the charged-lepton modulus, at exactly τ_ℓ = ω, can produce quark mixing.** This holds for all nine cases.

**The way around it.** The quark sector needs flavour structure of its own: for example a further modulus, weighton fields, or fixed-point deviations in the quark sector only. SU(5) then ties the left-handed down-quark rotation to the right-handed charged-lepton rotation, because both live in the 10. That reaches the PMNS matrix only through θ_L ≈ θ_R m_i/m_j, so it is suppressed by charged-lepton mass ratios. Applied to case VIII (`gut/leakage_output.txt`):

| Right-handed rotation size | max shift in sin²θ₁₂ | max shift in sin²θ₂₃ | max shift in δ |
|---|---|---|---|
| CKM-sized (natural in SU(5)) | 0.0007 | 0.0025 | 0.6° |
| maximal (worst case) | 0.0033 | 0.059 | 8.4° |

With CKM-sized right-handed rotations, which is natural because they then are the down-quark mixing, VIII's predictions stay inside their own Δχ² ≤ 9 window. A realistic SU(5) completion is therefore possible. It needs:
- extra quark-sector structure;
- the usual non-minimal Higgs content for the down-quark and charged-lepton mass ratios;
- quark mixing that enters mainly through the 10.

**What it would and would not give.** Gauge-mediated (dimension-6) proton decay in such a completion would have its overall rate set by the unification scale. Its channel pattern would be set mostly by the new quark-sector structure. The fixed-point charged-lepton rotation enters only through the 5̄ current (d^c with L), so how much of VIII's flavour fingerprint survives into the decay channels needs the full model. We do not claim it. Whatever the GUT, there is a model-independent link: the electroweak sphalerons that converted the lepton asymmetry into baryons are the same B+L-violating, B−L-conserving transitions that make nucleons unstable at zero temperature through instantons. That rate is suppressed by about e^(−4π/α_W) ~ 10⁻¹⁷⁰ ('t Hooft 1976). Because both those transitions and dimension-6 proton decay conserve B − L, the B − L asymmetry made by the heavy neutrinos is never removed by them.

### 8.2 Linking to inflation: reheating, the spectral index and inflaton-fed leptogenesis

Leptogenesis needs the universe to have been hot enough, and the reheating temperature T_RH also fixes how many e-folds of inflation N* separate the CMB pivot scale from the end of inflation. That gives a two-way link between the inflation model and the leptogenesis scale. Code is in `inflaton/`.

**Reheating sets the inflation predictions.** We take the hilltop-with-valley family V = V₀(1 − (φ/μ)^p)² and Starobinsky as reference. N* follows from the expansion history (Planck 2018 X, eq. 47; matter-like reheating, k* = 0.05 Mpc⁻¹), solved self-consistently with the CMB normalisation (`inflaton/inflation/reheat_link.py`). N* = 52–57, not 60, for T_RH between 10¹⁰ GeV and instant reheating. Across the family with r < 0.034, the highest n_s is (`inflaton/inflation/max_ns_output.txt`, steep-hill limit p → ∞):

| T_RH | highest n_s (r < 0.034) | r there | Starobinsky n_s |
|---|---|---|---|
| ≈ 10⁷ GeV | ≈ 0.964 | ≈ 0.034 | 0.961 |
| 10¹⁰ GeV | 0.9656 | 0.033 | 0.963 |
| instant | 0.968 | 0.029–0.034 | 0.965 |

Against n_s = 0.9682 ± 0.0032 (CMB) the family is fine with fast reheating and about 1.3σ low at 10⁷ GeV. Against the CMB+DESI value of about 0.973 it is 1.6σ to about 3σ low. The highest-n_s members all have r ≈ 0.03, at the current bound and within reach of BICEP Array, Simons Observatory and LiteBIRD. The inflaton mass is 1.8–2.3×10¹³ GeV throughout.

**Inflaton-fed leptogenesis.** The inflaton is heavier than case VIII's heavy neutrinos, so it can decay into them directly. If it decays to pairs of N₁ with branching ratio BR, instantaneously at T_RH, it injects Y_N₁ = (3/2) BR T_RH/m_φ. We evolve this with the density-matrix solver from z_RH = M₁/T_RH, with washout, inverse decays and thermal production all included (`inflaton/nonthermal.py`; m_φ = 2.2×10¹³ GeV; case VIII, x = 0.1). The lowest T_RH giving η_B = 6.12×10⁻¹⁰ for BR = 1 (`inflaton/nonthermal_output.txt`) is:

| M₁ (GeV) | ε₁ | lowest T_RH, SM | lowest T_RH, MSSM (tan β = 10) |
|---|---|---|---|
| 3×10¹⁰ | 1.5×10⁻⁶ | — | 1.2×10⁹ |
| 10¹¹ | 5.0×10⁻⁶ | 7.2×10⁸ | 3.7×10⁸ |
| 3×10¹¹ | 1.5×10⁻⁵ | 2.4×10⁸ | 1.2×10⁸ |
| 10¹² | 5.0×10⁻⁵ | 7.2×10⁷ | 3.7×10⁷ |
| 3×10¹² | 1.5×10⁻⁴ | 2.4×10⁷ | 1.2×10⁷ |

The required T_RH falls as 1/M₁, the analytic non-thermal scaling, down to the kinematic limit M₁ < m_φ/2 ≈ 10¹³ GeV. That limit corresponds to T_RH ≈ 7×10⁶ GeV (SM) and 3×10⁶ GeV (MSSM). For smaller BR the required T_RH scales up as 1/BR. The thermal minimum is about 10¹⁰ GeV, so inflaton-fed leptogenesis lowers it by a factor of 100 to 1000.

(A numerical note: the solver in `check/dme_check/mydme.py` sets the Bessel functions to zero above z = 600, which stops injected heavy neutrinos from decaying at very low T_RH. `susy_dme/mssm_dme.py` now uses the exact scaled ratio K₁/K₂. Thermal results are unchanged; for example, VIII and V reproduce their Table 3b points to 0.7%.)

**What follows.**

1. *Supersymmetry is rescued.* At T_RH ≈ 10⁷ GeV the gravitino → LSP bound of Section 5.2 allows LSP masses up to about 140 TeV, so any LHC-allowed wino or higgsino is fine. The gravitino need only be heavy enough to escape nucleosynthesis bounds at that T_RH, roughly tens of TeV.
2. *The price is paid in n_s.* Lower reheating means fewer e-folds and a redder spectrum: the highest n_s drops from about 0.968 to about 0.964, and the tension with CMB+DESI grows to about 3σ.
3. *So the two pictures make different predictions:*
   - **Hot reheating** (SM, thermal leptogenesis at ≥ 10¹⁰ GeV): n_s up to 0.968 and r ≈ 0.03;
   - **Cool reheating** (supersymmetric, inflaton-fed at about 10⁷ GeV): n_s ≲ 0.964 and r ≈ 0.034.

   CMB experiments of the next decade, aiming at σ(n_s) ≈ 0.002, can tell these apart. In this framework a precise n_s measures how hot the universe got, and therefore how the matter was made.

**Testing the fork against current data** (`inflaton/inflation/forks.py`). We take the highest n_s the family reaches with r < 0.034, for each reheating temperature, and compare it with n_s = 0.9682 ± 0.0032 (CMB) and 0.9728 ± 0.0029 (CMB+DESI DR2), both from arXiv:2512.10613:

| Fork | T_RH (GeV) | best n_s | low by, CMB | low by, CMB+DESI |
|---|---|---|---|---|
| Cool (inflaton-fed) | 3×10⁶ – 10⁸ | 0.9638–0.9646 | 1.1–1.4σ | 2.8–3.1σ |
| Hot (thermal) | 10¹⁰ – instant | 0.9657–0.9683 | 0.0–0.8σ | 1.5–2.4σ |

Today's data mildly prefer the hot fork. The size of that preference depends on whether DESI BAO is included, and DESI BAO is itself in about 2–3σ tension with the CMB under ΛCDM. In both forks the highest-n_s members sit at r ≈ 0.033–0.034, so r does not separate them. The forks' best n_s differ by 0.0037, which is only about 1.9σ at a future σ(n_s) = 0.002. The fork is therefore a lean, not a decisive test. It is also sensitive to the equation of state during reheating, here assumed matter-like. What does separate the forks is supersymmetry: the cool fork is what supersymmetric versions need at about 10⁷ GeV, while the hot fork needs either no supersymmetry or a gravitino heavier than about a PeV. A measurement of r well below 0.03 would put the whole hilltop family, and both forks, under pressure.

**Narrowing the hot fork.**

- *Its lower edge.* In the SM the lowest reheating temperature for thermal leptogenesis is 1.4×10¹⁰ GeV for case VIII (at M₁ ≈ 5×10¹⁰ GeV) and about 2×10¹⁰ GeV for V (`inflaton/hot_trh_sm_output.txt`). These are close to the MSSM values of Section 5.2.
- *n_s and r cannot pin T_RH on their own.* At a measured r = 0.03, n_s moves by about 0.0027 between T_RH = 10¹⁰ GeV and instant reheating. It moves by about 0.0045 between hill shapes p = 4 and p → ∞ (`inflaton/inflation/hot_band_output.txt`). The two effects are degenerate, so the CMB constrains a combination of the hill's shape and the reheating temperature. The hot fork predicts n_s = 0.961–0.968 at r = 0.03, and 0.959–0.968 at r = 0.02. A robust n_s ≥ 0.970 would exclude the whole family, in both forks.
- *The decisive test is the inflationary gravitational-wave background at 0.1–10 Hz.* Modes that re-entered the horizon during reheating are suppressed, and the knee sits at f ≈ 1.4 Hz × (T_RH/10⁷ GeV) in the convention of Nakayama et al. (arXiv:0802.2452). Our own horizon-entry estimate is about 5 times lower (`inflaton/inflation/gw_knee_output.txt`).
    - For the cool fork, with T_RH = 3×10⁶–10⁸ GeV, the knee falls inside the DECIGO/BBO band.
    - For the hot fork, with T_RH ≥ 1.4×10¹⁰ GeV, the knee is at kHz or above, and the band sees a flat plateau of Ω_GW h² ≈ 4×10⁻¹⁷ for r = 0.03.
    
    Studies of these proposed missions find that T_RH can be measured when it is about 10^6.5–10^7.5 GeV (arXiv:1406.1666), and that a detection of the flat spectrum gives a lower bound on T_RH (arXiv:1010.5246). A future space interferometer would therefore separate the forks cleanly. It would see a knee in the cool fork and a flat spectrum in the hot fork, which the CMB tilt cannot do.

**Can the wide hill reheat hot enough?** (`inflaton/inflation/coupling_window_output.txt`). The hot fork needs T_RH ≥ 1.4×10¹⁰ GeV, which means an inflaton decay width Γ ≥ 275 GeV for m_φ ≈ 2.2–2.4×10¹³ GeV. The coupling must also not spoil the hill: the one-loop correction during inflation, with the field at φ ≈ μ_hill, must stay below about 1% of V₀.

| Channel | Moderate hill (p = 6, μ = 30 M_Pl) | Steepest hill (p = 64, μ = 364 M_Pl) |
|---|---|---|
| φ → HH, coupling μ_H φ\|H\|² | 3.9×10⁸ to 2.1×10¹² GeV: open | 4.1×10⁸ to 2.1×10¹¹ GeV: open |
| φ → NN, Yukawa y | 1.8×10⁻⁵ to 1.7×10⁻⁴: open | needs y ≥ 1.7×10⁻⁵ but flatness allows y ≤ 1.5×10⁻⁵: closed |

So the main line is self-consistent. A trilinear Higgs coupling, with the sign that keeps the Higgs stable during inflation, reheats the universe hot enough for thermal leptogenesis in case VIII. For the steepest hills the inflaton cannot instead feed the heavy neutrinos directly, because the field excursion is too large. The same flatness limit caps T_RH at roughly 10¹³–10¹⁴ GeV, so the hot fork's practical n_s ceiling is about 0.967, not the instant-reheating value of 0.968. These estimates use a crude one-loop criterion (logarithm ≈ 10, 1% of V₀) and should be read as orders of magnitude.

Caveats: instantaneous inflaton decay; production during reheating at temperatures above T_RH is not included; and BR(φ → N₁N₁) ≈ 1 is assumed, which needs an inflaton coupled mainly to the right-handed neutrinos.

### 8.3 Feasibility: the flavour modulus as the inflaton (exploratory)

In modular models the modulus τ plays the role of a "flavon": its resting point fixes the mixing. King and Wang showed that τ can also be the inflaton. In their model it starts near τ = i and ends exactly at the de Sitter vacuum τ = ω (arXiv:2405.08924). Case VIII's charged-lepton modulus sits at exactly ω (Section 8.1). So we asked whether τ_ℓ could be the inflaton for case VIII. Code is in `joshitron/`.

**Rebuild.** We derived the potential from the supergravity F-term with W ∝ H(τ)/η⁶, H = 1 + αδ:

V ∝ [(2 Im τ)²/3 · |H′ − (3i/2π) Ĝ₂ H|² + (A − 3)|H|²] / [(2 Im τ)³ |η|¹²],

which reduces to their Eq. 7 for H = 1. Checks:
- τ = i becomes a saddle at A = 3.596, as in the paper;
- the modified best fit (A = 3.636, α = −2.73×10⁻³) gives n_s = 0.966 at N = 55, as in the paper (`joshitron/kw_check_output.txt`), when we use *their* field normalisation. The normalisation check below shows their field is √2 times the canonical one; the numbers in this section are corrected for that;
- our r is 10⁻⁶ to a few ×10⁻⁵, within an order of magnitude of theirs.

**Results** (`joshitron/feasibility_output.txt`):

- **Flavour.** The vacuum is exactly τ = ω, so case VIII's charged-lepton sector, and with it every VIII prediction, is untouched. By contrast, a vacuum displaced from ω by about 0.02, as in Ding et al. (arXiv:2411.18603), would perturb U_ℓ at O(10⁻²) and blur VIII's ±1° δ prediction.
- **Inflaton.** In the standard normalisation, retuned to Planck n_s (A = 3.605–3.617, α = −2.73×10⁻³), the inflaton mass at ω is m_φ ≈ 1.2–2.0×10¹² GeV, with H_inf ≈ 4–7×10¹¹ GeV. (Their normalisation at their benchmark gives 2.4×10¹² GeV.) That is heavy enough to decay into heavy neutrinos with M₁ < m_φ/2 ≈ 0.6–1.0×10¹² GeV. In the small-field A4 model of Ding et al. the inflaton was too light (≲ 10⁸ GeV), and leptogenesis failed there.
- **Reheating.** Planck-suppressed modulus decay, Γ = c² m_φ³/(4π M_Pl²), gives T_RH ≈ 4×10⁷ to 8×10⁸ GeV for c = 0.3–3 (`joshitron/feasibility_std_output.txt`; it was 10⁸–10⁹ GeV before the normalisation correction). That is too cool for thermal leptogenesis, which needs at least 1.4×10¹⁰ GeV. It can suit inflaton-fed leptogenesis (Section 8.2) with M₁ up to the kinematic limit, but only for c ≳ 1–3. At c = 3 it needs BR(φ → N₁N₁) ≥ 0.10–0.63 (SM) or 0.05–0.32 (MSSM), depending on M₁ and m_φ. At c = 0.3 it would need BR > 1, which is impossible. If the heavy-neutrino masses depend on τ_ℓ, the φ → NN coupling is also Planck-suppressed, of order M_N/M_Pl. The branching ratio is then roughly (2M₁/m_φ)² × O(1), about 10–30% near the kinematic limit, which is in the required range. This is the model-building condition: the heavy neutrinos must feel the inflaton modulus. In the source paper they carry weights only under their own moduli.
- **Spectral index.** With self-consistent reheating, N* ≈ 49–50. The published best fit then drops to n_s ≈ 0.962, but α ≈ −3×10⁻³ restores n_s ≈ 0.966 at N* = 49.5 (`joshitron/scan_ns_output.txt`). So n_s is tunable here, not a prediction.
- **Gravitational waves.** r ≈ 3–9×10⁻⁶ (standard normalisation). A B-mode detection at r ≈ 0.03 would exclude this scenario, while the wide hill of Section 8.2 requires such a detection. The reheating knee of Section 8.2 would sit at about 10–100 Hz, but with Ω_GW ~ 10⁻²⁰ it is unobservable.

**Verdict.** The scenario is feasible but not yet a model. It would make the flavour modulus the hill, the flavour-setter and the source of the heavy neutrinos. Its sharp predictions are:
- no detectable primordial B-modes;
- case VIII's δ ≈ 216° with an upper-octant θ₂₃;
- M₁ just below m_φ/2;
- T_RH ≈ 10⁸–10⁹ GeV (corrected: 4×10⁷–8×10⁸ GeV), which is compatible with a supersymmetric gravitino.

What is missing is an explicit assignment in which the heavy-neutrino masses depend on τ_ℓ without disturbing VIII's structure, and a proper reheating calculation with the waterfall field that ends inflation. Section 8.4 shows that, with the vacuum at exactly ω, the first of these cannot work: the residual symmetry forbids the needed decay.

**Normalisation check against King and Wang (2405.08924, v3; `joshitron/kw_normalisation.py`, `kw_retune.py`, `kw_mass_fixed_output.txt`).** From their Kähler potential K = −3 log(2 Im τ), the metric is K_ττ̄ = 3/(4(Im τ)²). With the standard kinetic term K_ττ̄|∂τ|² (K = |Φ|² gives canonical Φ = (a+ib)/√2), their fields t = e^{−ρ/√3} and θ = 2 arctan(e^{x/√3}) give L_kin = ¼[(∂ρ)² + (∂x)²]. So the canonical fields are ρ/√2 and x/√2. This agrees with the α-attractor result T = e^{−√(2/3)φ} for K = −3 log(T + T̄). Their Eq. 9 (checked on the v3 PDF, page 3) reads L_kin = 3 (∂t, ∂θ) diag(t⁻², csc²θ) (∂t, ∂θ)ᵀ. With their substitutions this gives (∂ρ)² + (∂x)². The text then states L = ½[(∂ρ)² + (∂x)²], which is a factor-2 internal inconsistency. The standard result is ¼[(∂ρ)² + (∂x)²]. Their analytic slow-roll formulas (e.g. Eq. 18, ε ≈ 0.750x⁶ from V ≈ 1 − 0.306x⁴) treat x as canonical, so the factor propagates into n_s and r. A plausible origin, our inference only: the real-coordinate Hessian of K, ∂²_{Im τ}K = 3/(Im τ)², used with a ½, reproduces their stated ½(∂x)². The complex Kähler metric is 3/(4(Im τ)²), which is 4× smaller. The effect of using x as if it were canonical:
- **Their benchmark is excluded in the standard normalisation:** A = 3.636, α = −2.73×10⁻³ gives n_s ≈ 0.930 at N = 55 (their normalisation: 0.964–0.966).
- **The model survives after retuning:** A = 3.6055 or 3.6174 (same α) gives n_s = 0.968 at N = 55, with r = 3×10⁻⁶ or 9×10⁻⁶ and m_φ(ω) = 1.2×10¹² or 2.0×10¹² GeV.
- **What changes:** benchmark values, r, the inflaton mass and everything that depends on them. The model's viability does not.

The authors may use a convention we have not identified. But the factor-2 step between their Eq. 9 and the following sentence is internal to the paper, so it does not depend on conventions. The check should be read as "their stated canonical fields do not follow from their stated Kähler potential and kinetic term", and is worth raising politely. The corrected numbers above are used everywhere in this note. Section 8.4's conclusion gets stronger: a lighter inflaton reheats less, so the |u₀| needed for reheating moves further from the |u₀| ≲ 0.003 that VIII needs. Section 8.10 already used the standard normalisation.

### 8.4 A selection rule: the fixed point that protects the predictions also protects the inflaton from decaying

Section 8.3 left one condition open: the modulus must decay into the heavy neutrinos. At exactly τ = ω this is forbidden by the residual symmetry. Code and outputs are in `joshitron/`. The argument was checked by an independent referee pass, whose corrections are included below.

**The rule.** γ = ST fixes ω, with cω + d = −ω². The modulus fluctuation transforms as δτ → ω² δτ, so it has weight +2 in the matter convention Φ → (cτ + d)^(−k) Φ (checked numerically in `joshitron/residual_decay_output.txt`). The residual Z₃ is exact at the vacuum. It acts as an R-symmetry, because W → −W. So δτ, which carries a nontrivial charge, cannot couple linearly to any residual-neutral final state.

Any pair with a nonzero mass term at ω is neutral. That includes:
- a single heavy neutrino pair N₁N₁;
- particle–antiparticle pairs;
- |H|²;
- gauge-boson pairs;
- gravitino pairs.

The physical, Kähler-normalised derivative coupling is the Maass derivative. At ω this reduces to the Serre derivative D f = f′ − (πi w/6) E₂ f, because Ê₂(ω) = E₂(ω) − 3/(π Im ω) = 0. The Serre derivative of a nonvanishing singlet form vanishes at ω. For example D E₆ ∝ E₄², numerically 4×10⁻¹¹ against |E₆′| ≈ 10. The plain holomorphic derivative f′(ω) is not zero, which is why the distinction matters. Equivalently, the gradients of the modular invariants √((2 Im τ)^w |f|²) for E₆, E₆² and Δ vanish at ω to 10⁻⁹.

**What survives.**

- *Flavour-changing three-body decays* through ∂_τ Y_ℓ · δτ · L e^c H_d, with coupling y′/M_Pl. These give T_RH of roughly 10⁴–10⁶ GeV (an order-of-magnitude estimate that depends on the model). That is above the nucleosynthesis bound, but far too low for thermal or inflaton-fed leptogenesis at M₁ ≳ 10¹⁰ GeV.
- *Couplings through the neutral cubic invariant u³*, e.g. u³N₁N₁. After inflation the amplitude is large, |u| ≈ 0.27 from i to ω, so a nonlinear condensate decay is not negligible at first. It switches off as the amplitude redshifts and leaves an incomplete-decay remnant. This needs a numerical treatment, which we have not done.
- *φ → N L H_u* would be allowed if the Dirac Yukawas depended on τ_ℓ. In the source models they depend on τ_atm and τ_sol instead.
- *Anomalies.* An uncancelled modular anomaly would give a linear δτ F F̃ coupling. With Green–Schwarz cancellation its coefficient is proportional to Ê₂(ω) = 0. We assume anomaly freedom.
- *Gravitinos.* F_τ = 0 at ω, so there is no moduli-induced gravitino problem.

**The trade-off away from ω** (`joshitron/offset_tradeoff_output.txt`). If the vacuum sits a distance |u₀| from ω, the neutral-pair couplings switch on in proportion to |u₀|. But the charged-lepton mixing also rotates, by O(|u₀|) and O(|u₀|²) with O(1) coefficients:

| \|u₀\| | max shift in δ | T_RH (c = 1) | inflaton-fed leptogenesis for VIII |
|---|---|---|---|
| 0.001 | 0.9° | 9×10⁵ GeV | impossible |
| 0.003 | 2.6° | 3×10⁶ GeV | impossible |
| 0.01 | 8.8° | 9×10⁶ GeV | impossible |
| 0.1 | up to 180° | 9×10⁷ GeV | needs BR ≥ 0.43 (MSSM), 0.84 (SM) |
| 0.3 | up to 180° | 3×10⁸ GeV | needs BR ≥ 0.14 (MSSM), 0.28 (SM) |

VIII keeps its ±1° δ prediction only for |u₀| ≲ 0.001–0.003. The modulus reheats enough for VIII's leptogenesis only for |u₀| ≳ 0.1. These two windows do not overlap.

**Conclusion.** The flavour modulus cannot be both VIII's exact fixed point and the field whose decay makes VIII's matter. The same residual symmetry that makes the predictions sharp also locks the modulus against the decays it would need. One route remains open: a separate, residual-neutral field, such as the waterfall field that ends King–Wang inflation (their toy Appendix C), could do the reheating and feed the heavy neutrinos. That makes it a two-field picture again, and the modulus's own oscillation then still needs the decay analysis above. **Attribution.** The underlying principle is not new. Moduli stabilised at points of enhanced symmetry are charged under the residual symmetry, which has been discussed in string phenomenology as a possible solution to the cosmological moduli problem (arXiv:hep-th/9806124, hep-th/0003175). Moduli trapping at enhanced symmetry points has also been studied in modular flavour models (arXiv:2307.13230). Ding et al. (arXiv:2411.18603) note that the residual symmetry at ω complicates flavour and choose a minimum slightly away from it, but do not state the decay rule. What this section adds is narrower: the rule applied to modular-flavour inflation with inflaton-fed leptogenesis, and the quantitative trade-off for case VIII, whose two windows do not overlap. We have not found that application in the literature, but our search was limited.

### 8.5 Could the protected modulus be the dark matter? (feasibility: no testable version)

The selection rule of Section 8.4 makes a modulus at exactly ω long-lived, so we checked whether the flavour modulus could be the dark matter (`joshitron/modulus_dm_output.txt`).

- **Lifetime.** Same-flavour pairs, γγ and e⁺e⁻ are forbidden at any order while the residual symmetry is exact. What remains are flavour-changing pairs with couplings g ≈ κ·max(m_i, m_j)/M_Pl:
    - above the μe threshold (106 MeV), φ → μe gives lifetimes of 10¹²–10¹⁶ s for κ = 1, far too short for dark matter;
    - below it, only flavour-changing neutrino pairs remain, with lifetimes of 10³⁵–10⁴⁰ s.
    
    So a viable candidate must weigh less than about 106 MeV, which needs an unusually light modulus.
- **Production.** At a fixed point the classical displacement vanishes, because linear terms are forbidden, so misalignment can only come from inflationary fluctuations. The relic needs φ₀ ≈ 4×10⁹ to 7×10¹⁰ GeV. Without a Hubble-induced mass, fluctuations at H ≈ 4.7×10¹³ GeV overproduce by 10³⁶ or more. With a Hubble-induced mass of order H, the usual supergravity outcome, the field is pinned and the relic is negligible. The right abundance needs that mass tuned near the boundary between the two.
- **Signals.** In the viable window the only decays are invisible neutrino pairs, and linear couplings to matter are forbidden, so there is no fifth force either.

**Verdict.** A protected flavour modulus could be dark matter only if it is very light and its abundance is tuned, and it would then be undetectable. We do not pursue it. One by-product is a constraint rather than a model: a heavier fixed-point modulus, if produced, decays into flavour-changing lepton pairs on timescales of 10¹²–10¹⁶ s, which would inject energy after recombination.

### 8.6 What the flavour modulus fixes: shapes, not sizes

Sections 8.3–8.5 tested whether the flavour modulus, sitting at its fixed points, could also be the inflaton or the dark matter. Both answers were no. This section records what it does do, and how robust that is.

**Why fixed points.** Any modular-invariant potential is stationary at τ = i and ω (arXiv:2510.19927; arXiv:hep-th/9806124). These are the natural resting points.

**How they set the flavour.** At a fixed point a residual subgroup survives, and it forces each Yukawa vector to be one of its eigenvectors. Case VIII uses three such residual symmetries:
- ST at τ_ℓ = ω for the charged leptons;
- one stabiliser at τ_atm for the atmospheric Dirac column;
- one stabiliser at τ_sol for the solar Dirac column.

Together they fix every direction, so the mixing angles, δ, the octant and the sign of η_B (Section 3). They fix no size: m_a, r, the relative phase η, the three charged-lepton masses and M₁ are all free. The same residual symmetry also forbids linear couplings of the modulus, so it cannot be pushed off its fixed point and cannot decay into neutral pairs (Section 8.4).

**Robustness** (`joshitron/robustness_output.txt`). All three moduli are displaced together by |u|, with generic O(1) coefficients along the other residual eigen-directions, and m_a, r, η are refitted to the oscillation data:

| \|u\| | max shift in δ (median) | max shift in sin²θ₂₃ (median) | worst χ² |
|---|---|---|---|
| 10⁻⁵ | 0.011° (0.003°) | 0.00005 | 0.11 |
| 10⁻⁴ | 0.10° (0.03°) | 0.0006 | 0.15 |
| 10⁻³ | 0.86° (0.33°) | 0.0047 | 0.60 |
| 3×10⁻³ | 3.8° (0.8°) | 0.013 | 1.4 |
| 10⁻² | 16° (2.6°) | 0.057 | 36 |

VIII's ±1° prediction needs |u| ≲ 10⁻³. Statistical studies of flux vacua find moduli typically within |δτ| ≈ 10⁻⁵ of fixed points (Ishiguro, Okada, Otsuka, arXiv:2206.04313). At that level VIII's predictions move by about 0.01°. On the other hand, generating the charged-lepton hierarchy from the deviation itself (the near-fixed-point mechanism, with m_μ/m_τ ~ |u|) would need |u| ~ 0.06, which is incompatible with VIII's predictions. In case VIII the residual symmetry fixes shapes, and the sizes come from elsewhere.

### 8.7 Where the sizes could come from: an SO(10)-like test

Section 8.6 showed that the residual symmetries fix directions, not magnitudes. In the source paper, the two Majorana masses M_atm and M_sol are free constants. This section asks whether a grand-unified relation can supply them, and whether the result survives contact with leptogenesis. The test can strengthen or weaken the argument; it is not tuned to pass.

**Assumption.** In SO(10) and Pati–Salam models, the neutrino Dirac matrix is tied to the up-quark Yukawas. For two right-handed neutrinos, we impose that the singular values of m_D = v [y_a Y_atm, y_s Y_sol] equal f·(y_c, y_t) at a scale μ. Here f = 1 for a Dirac mass from the 10 alone and f = 3 for the 126 Clebsch. The up-quark eigenvalue drops out with the absent third heavy neutrino. With each case's fitted m_a and r held fixed, the seesaw then *predicts* M_atm = y_a²v²/m_a and M_sol = y_s²v²/(r m_a). The density-matrix solver then predicts η_B with no further freedom. The up-quark Yukawas come from our validated SM running: y_t = 0.438 and y_c = 1.42×10⁻³ at 2×10¹⁶ GeV, matching the 2510.01312 values of 0.445 and 1.45×10⁻³.

**Solver fix found on the way.** The heavy-neutrino hierarchy here is about 10⁴ in mass. At that hierarchy, the loop functions ξ(x) and f_C, f_S, evaluated directly, lose all precision once (M₂/M₁)² ≳ 10⁶; they need M₂/M₁ ≳ 10³. A run on case VIII against ULYSSES 2DME, scanning x from 0.1 down to 10⁻⁵, exposed this. The functions now switch to their large-x series. Our solver then agrees with ULYSSES to 0.2% at every hierarchy (`sizes/hier_check.py`). Every earlier result in this note had M₂/M₁ < 10³ and is unchanged; the SM-limit validation still reproduces to 10⁻⁹.

**Case VIII.** There are two branches, depending on which heavy neutrino carries the top-like coupling (`sizes/so10_test.py`, `so10_fstar.py`).

| Branch | M₁ (lighter) | M₂ | η_B / η_B^obs (f = 1 → 3) |
|---|---|---|---|
| top-like on N_atm (natural) | N_sol, 0.8–1×10¹⁰ (f = 1) to 0.7–1×10¹¹ GeV (f = 3) | N_atm, 10¹⁴–10¹⁵ GeV | +0.16 → +1.8 (μ = 2×10¹⁶); +0.24 → +2.5 (μ = 10¹²) |
| top-like on N_sol | N_atm, 2–3×10⁹ (f = 1) to 2–3×10¹⁰ GeV (f = 3) | N_sol, 10¹⁴–10¹⁵ GeV | −0.00 → −0.08 (wrong sign, too small) |

The observed value is hit on the natural branch at f* = 2.28 for a zero start and 1.85 for a thermal start (μ = 2×10¹⁶ GeV), and at f* = 1.91 and 1.55 respectively for μ = 10¹² GeV. In all cases M₁ = 2.6–3.9×10¹⁰ GeV (N_sol) and M₂ ≈ 4–6×10¹⁴ GeV. The solver's Yukawa matrix reproduces f*(y_c, y_t) to 10⁻³. The ordering is the one VIII needs (N_sol lighter), M₂ sits below the GUT scale, and M₁ sits where the hot-fork reheating of Section 8.2 (T_RH ≳ 1.4×10¹⁰ GeV) already placed it.

**Does it discriminate?** We ran the same sizing for all nine cases at μ = 2×10¹⁶ GeV with a zero start (`sizes/so10_allcases.py`). η_B/η_B^obs on the natural branch:

| Case | f = 1 | f = 2 | f = 3 | Verdict |
|---|---|---|---|---|
| VIII | +0.16 | +0.76 | +1.77 | passes, f* ≈ 2.3 (smallest) |
| VI | +0.12 | +0.58 | +1.32 | passes, f* ≈ 2.7 |
| VII | +0.13 | +0.55 | +1.20 | passes, f* ≈ 2.8 |
| V | +0.12 | +0.49 | +1.11 | passes, f* ≈ 2.9 |
| II | +0.00 | +0.01 | −0.02 | fails (far too small) |
| III | −0.19 | −0.66 | −1.23 | fails (wrong sign) |
| I | −0.17 | −0.67 | −1.51 | fails (wrong sign) |
| IV | −0.06 | −0.21 | −0.33 | fails (wrong sign) |
| IX | −0.01 | −0.07 | −0.15 | fails (wrong sign) |

The other branch fails for every case (|η_B| ≤ 0.05 η_B^obs). The sign is a shape, fixed by the residual symmetries (Section 8.6), so the SO(10) sizing acts as a genuine filter. Four of nine cases pass with f between 1 and 3. Combined with the gravitino bound (Section 5.2), only **VIII and V** pass both, and VIII needs the smaller Clebsch factor.

**What this does and does not show.**
- *Strengthens:* a standard grand-unified relation, imported with no new parameters except an O(1) Clebsch factor, gives VIII the right heavy-neutrino ordering, the right sign and the right magnitude of the baryon asymmetry. It does this at the same M₁ ≈ 3×10¹⁰ GeV that the inflation analysis independently needs. The wrong branch and five of nine cases fail, so passing is not automatic.
- *Weakens or limits:* f* ≈ 1.6–2.3 lies between the pure-10 (f = 1) and pure-126 (f = 3) values, so a realistic model needs a 10 + 126 mixture with an O(1) coefficient. This is a consistency check, not a parameter-free prediction. We have also not built the SO(10) model: we did not check the down-quark and charged-lepton relations, the left-handed rotation that aligns the up-quark basis with our U_ℓ = ST-eigenvector basis (we assumed it is absorbed), or the SO(10) breaking chain. A direct embedding of the A5 modular structure in SU(5) was already a no-go (Section 8.1), and the same obstacle would need revisiting for SO(10).
- *Contrast with the literature:* standard SO(10)-inspired leptogenesis with three right-handed neutrinos gives M₁ ~ 10⁵ GeV (from y_u) and needs N₂ leptogenesis (Di Bari, review 2604.19434). With only two right-handed neutrinos, the y_u state is absent, the charm-like state becomes N₁, and N₁ leptogenesis works. We did not find this two-right-handed-neutrino version with (y_c, y_t) singular values in the literature (King's two-RHN papers treat the Yukawas as free). The closest related work is Ding, King, Lu and Qu's SO(10)×A4 modular model (2206.14675), which fits rather than imposes the relation and finds M₁ ~ 3–7×10¹⁰ GeV, the same scale as here.

Book-level summary: the flavour modulus fixes the shapes. A grand-unified relation to the quarks can plausibly fix the sizes, and when it does, the shapes decide which cases survive. VIII is the one that survives most comfortably.

### 8.8 Testing the embedding: down quarks, quark mixing, the third heavy neutrino and the breaking chain

Section 8.7 found that a continuous factor f ≈ 2 reproduces η_B. Here we ask whether a real grand-unified embedding delivers this. In a real embedding the factor is discrete, and the same structure also has to get the down quarks, the charged leptons, quark mixing and the symmetry-breaking scales right. Code and outputs are in `sizes/` (`ps_tests.py`, `mappingB_eps.py`, `ps_mssm.py`). Literature numbers are quoted with arXiv references; GUT-scale Yukawas come from 2510.01312 unless stated.

**Which group.** In SO(10), each generation's L and N^c sit in one 16, so they must carry the same flavour representation and modular weight. Our cases have L as a triplet and N_atm, N_sol as singlets, so **direct SO(10) embedding is excluded**. This is the same structural obstacle as the SU(5) no-go of Section 8.1. Pati–Salam (PS, SU(4)×SU(2)_L×SU(2)_R) keeps (Q, L) in (4,2,1) and (u^c, d^c, e^c, N^c) in (4̄,1,2), so the left/right split is allowed. Modular A4 PS models with exactly this split exist (Ding, Jiang, King, Lu, Qu, 2404.06520, models 3–4). In PS the operator coupling L to F^c_i gives the up-quark column and the Dirac column i together, differing only by a **discrete** Clebsch: f_i = 1 from (1,2,2) or 3 from (15,2,2). The same holds for down quarks versus charged leptons.

**Two ways to assign the families.** Mapping A (ours): N_atm ↔ top family, N_sol ↔ charm family, and the up-family heavy neutrino is decoupled. Mapping B (King's PS models, 1406.7005, 1705.01555, 1710.03229): N_atm ↔ up, N_sol ↔ charm, and the top-family heavy neutrino is heavy (~10^15–10^16 GeV).

**(1) Leptogenesis with discrete Clebsches, mapping A** (SM, μ = 2×10¹⁶ GeV, zero start). η_B depends only on f_c, because N_sol is the decaying state; f_t changes only M_atm (1.1–1.3×10¹⁴ GeV for f_t = 1, about 10¹⁵ GeV for f_t = 3).

| Case | f_c = 1 | f_c = 3 | M_sol at f_c = 3 |
|---|---|---|---|
| VIII | 0.16 | 1.77 | 6.8×10¹⁰ GeV |
| V | 0.12 | **1.11** | 6.0×10¹⁰ GeV |
| VI | 0.12 | 1.32 | 7.0×10¹⁰ GeV |
| VII | 0.13 | 1.21 | 5.6×10¹⁰ GeV |

MSSM (tan β = 10, 2510.01312 Yukawas), f_c = 3, zero start: VIII 1.71, V 1.37, VI 1.24, VII 2.24. f_c = 1 fails for every case. **The Clebsch that leptogenesis selects, (15,2,2) on the second family, is the textbook Georgi–Jarlskog assignment.** No continuous factor is needed. V lands within 11% (SM); VIII overshoots by about 1.8×. That overshoot is comparable to the inputs' spread: η_B ∝ M₁ ∝ y_c², the running scale, initial conditions, and the ±1σ fit region.

**(2) The third heavy neutrino.** Mapping A: the up-family state has |m_D| = f_u y_u v ≈ 0.5–1.5 MeV. It leaves the light spectrum and the asymmetry untouched (contamination < 0.1 meV, washout K < 0.1) for M₃ > 2.4×10⁶ GeV (f_u = 1) or 2.2×10⁷ GeV (f_u = 3). This is easily satisfied. Mapping B: the top-family state adds (y_t v)²/M₃ to the light masses: 5.8 meV at 10¹⁵ GeV and 0.58 meV at 10¹⁶ GeV. Staying below 0.1 meV needs M₃ > 5.8×10¹⁶ GeV.

**(3) Mapping B fails leptogenesis for our cases.** With the top neutrino in the loop and its column along τ (the best direction for CKM; see below), ε(N_sol) is at most 1.1×10⁻⁷ (VIII) and 4.7×10⁻⁸ (V) at M₃ = 10¹⁵ GeV. That point already spoils the two-neutrino predictions. ε falls as 1/M₃ (≤ 10⁻⁸ at 10¹⁶ GeV), compared with 3.3×10⁻⁶ (VIII) and 1.5×10⁻⁶ (V) in mapping A. The very light N_atm (10⁴–10⁵ GeV, K ≈ 37) then washes out further. In the pure two-neutrino limit η_B ≈ 0. So of the two assignments, only ours can make the asymmetry.

**(4) Down quarks and charged leptons.** In PS, family 3 with (1,2,2) predicts y_τ = y_b, and family 2 with (15,2,2) predicts y_μ = 3 y_s. Measured GUT-scale ratios (2510.01312): SM y_τ/y_b ≈ 1.59, y_μ/y_s ≈ 4.40, y_e/y_d ≈ 0.41. MSSM with thresholds: y_τ/y_b ≈ 1.31–1.35, y_μ/y_s = 4.33 ± 0.06, y_e/y_d = 0.410 ± 0.007. Our own SM run gives y_b/y_τ = 0.62 at 2×10¹⁶ GeV, consistent. The double ratio (y_μ/y_s)(y_d/y_e) = 10.58 ± 0.11 excludes pure Georgi–Jarlskog (9) by more than 4σ (2510.01312). So the Clebsch that leptogenesis selects for the up/neutrino sector cannot also be the whole story in the down/charged-lepton sector. Down and charged lepton need a different bidoublet mixture from up and neutrino, or a non-minimal operator such as the 9/2 option in 1406.7005. This costs at least one extra parameter. It is not fatal, but the "one operator per family" picture is not enough.

**(5) Quark mixing: the main failure of mapping A.** In PS, Q shares L's flavour structure. So V_uL is fixed by the Dirac columns (up to the per-column Clebsches), and if down quarks and charged leptons come from the same operators, V_dL = V_eL. At the fixed point, the charged-lepton columns are residual-symmetry eigenvectors, so V_dL is exactly U_ℓ. The prediction is then CKM = V_uL† in the charged-lepton mass basis:

| Case | \|V_us\| | \|V_cb\| | \|V_ub\| | \|V_tb\| |
|---|---|---|---|---|
| VIII (mapping A) | 0.29 | 0.57 | 0.49 | 0.66 |
| V | 0.42 | 0.69 | 0.37 | 0.62 |
| VI | 0.40 | 0.55 | 0.40 | 0.74 |
| VII | 0.47 | 0.76 | 0.31 | 0.58 |
| observed | 0.225 | 0.042 | 0.0037 | 0.999 |

The reason is structural. In mapping A the top-family column is Y_atm, which has large e, μ and τ components, and that large lepton mixing is inherited by the quarks. Mapping B avoids this because the top column is free and can point along τ. With that best choice |V_cb| and |V_ub| come out at the observed size (0.016–0.038 and 0.006–0.012), but |V_us| is 0.44–0.96. King's models fix the Cabibbo angle with extra down-sector operators (1406.7005, 1705.01555, 1710.03229). So the leptogenesis-viable assignment (A) and the CKM-friendly assignment (B) are different. **Mapping A can only survive if the down quarks get their own left rotation of about 35° away from the charged leptons**, which means a large, non-minimal down sector (as in 1705.01555, where an adjoint 45_H splits Y_d from Y_e). The down quarks would then not sit at the residual-symmetry point. That is a real cost, not a small correction.

**(6) Breaking chain.** The heavy masses in mapping A are fixed by the seesaw: M_atm ≈ 1.1–1.7×10¹⁴ GeV (f_t = 1) and M_sol ≈ 6×10¹⁰ GeV (f_c = 3). They need a right-handed breaking scale v_R ≳ M_atm/√(4π) ≈ 3–5×10¹³ GeV.
- *Non-SUSY SO(10) → PS without D-parity:* M_I = 10^9.4 (two-loop) or 10^11.1 (one-loop), M_GUT = 10^16.3–10^16.6. Proton decay is allowed (τ_p ~ 10^38 yr), but v_R is 300–30,000× too low for M_atm (1911.11411).
- *Non-SUSY SO(10) → PS with D-parity:* M_I = 10^13.6–10^13.7. Our own one-loop check gives 10^13.7. M_atm would then just about be reachable (y_R ≈ 3), but M_GUT = 10^14.9 gives τ_p ~ 3×10^31 yr. That is excluded by Super-K (> 2.4×10^34 yr, 2010.16098).
- *SUSY PS* breaking near 10¹⁶ GeV reaches both scales with perturbative couplings, and the MSSM numbers in (1) apply. Here the earlier gravitino results matter: VIII and V survive for a 0.1–1 PeV gravitino (Section 5.2). M_sol ≈ 6×10¹⁰ GeV then needs T_RH of about 10¹⁰ GeV or more, which is the hot fork.

**Verdict.**
- *Strengthens:* the up-quark sizing survives with a discrete, textbook Clebsch. The factor-2 tuning of Section 8.7 is gone: the (15,2,2) assignment lands η_B within a factor 2 for all four surviving cases, and V within about 10%. Our family assignment is the only one of the two that makes the asymmetry. The extra heavy neutrino is harmless.
- *Weakens:* in its minimal form the embedding fails on quark mixing (|V_cb| ≈ 0.6 against 0.04). The same Clebsch is disfavoured in the down/charged-lepton ratios. Non-SUSY breaking chains cannot supply M_atm. A working model therefore needs supersymmetric Pati–Salam (not SO(10)) plus a non-minimal down sector carrying its own large mixing.

So the "sizes from the up quarks" idea holds up as an effective relation for the neutrino sector. As a full quark–lepton unified model it is not yet viable, and quark mixing is the obstacle to solve.

### 8.9 One round on quark mixing: can the down quarks have their own fixed point?

Section 8.8 found that the minimal Pati–Salam embedding of mapping A predicts |V_cb| ≈ 0.6. The reason is that the quark doublets inherit the large mixing of the Dirac columns while the down quarks follow the charged leptons. This round tests whether giving the down quarks their own modular structure fixes this. The hope was that it would turn the problem into a prediction. Code is in `quarks/`.

**Step 1: the down quarks must be split from the charged leptons, and minimal Pati–Salam can't do that.** Small CKM needs V_dL ≈ V_uL. Large PMNS needs V_eL = U_ℓ ≠ V_uL. So d and e must differ in their left rotations by large angles. With the renormalisable Pati–Salam operators, each operator gives e/d = 1 ((1,2,2)) or −3 ((15,2,2)). Write Y_e = −3X + Z and Y_d = X + Z, with X carrying the charged-lepton structure and Z the down structure. The leak of Z into e is ρ/3 and the leak of X into d is 1/ρ, where ρ = |Z|/|X|. The best achievable is ρ = √3, which leaves both leaks at 1/√3 ≈ 0.58. That is far from the clean split needed. The split needs either a higher-dimensional operator with a zero Clebsch, or a tuned mixture of the two bidoublets' down-type vevs. Either way that is one extra, adjusted parameter.

**Step 2, strict test: down modulus exactly at its own fixed point.** If b and s both come from one modulus τ_d at a fixed point, residual symmetry makes V_dL the eigenbasis of the stabiliser. This mirrors U_ℓ being the ST eigenbasis at ω. We enumerated all A5 elements of order 3 and 5 in the doublets' representation. There are 16 distinct eigenbases, and each has 6 assignments to (d, s, b), giving 96 options with no free parameters. **All 96 fail** for VIII, V, VI and VII: |V_cb| ≥ 0.2 in every option (best |V_cb| = 0.68 for VIII, 0.27 for V).

**Step 3, loose test: b and s columns independently at any non-degenerate fixed-point direction (63 directions), or along the Dirac directions.** That gives 4,160 pairs, and none passes.
- *b aligned with the top column (same modulus and form):* |V_cb| ≈ 2×10⁻⁴ and |V_ub| ≈ 0. This is the right *pattern* (small mixing) but 200× too small.
- *Cabibbo angle:* with b along the top, 2–3 of the 63 fixed-point directions for s give |V_us| within 10% of 0.225 (VIII 3, V 2, VI 3, VII 0). Random directions would give about 1.2 (p ≈ 0.02 each). So this is consistent with chance and is not evidence.
- *V_cb and V_ub:* these need the bottom column tilted by about 2.4° (0.042 rad) from the top column toward the charm vector, plus about 0.2° toward the up vector. At an exact fixed point the column is either exactly aligned or an eigenvector of another element, which the strict test showed is far too misaligned. So V_cb needs a **small deviation from a fixed point** (a separate down modulus with |u| ~ 0.04). It is not a residual-symmetry prediction.

**Verdict.** The fixed-point idea does not predict quark mixing. Down quarks exactly at a fixed point are ruled out (all 96 options). The working version needs three extra ingredients: a tuned bidoublet mixture to split d from e, a bottom column held aligned with the top but tilted by about 2.4°, and a strange-column direction chosen from 63. That *accommodates* the CKM matrix, much as King's Pati–Salam models do with extra down-sector operators, but predicts nothing. Quark mixing is the "small departures from alignment" story, not the "symmetry fixes the shapes" story. This fits the "shapes, not sizes" picture of Section 8.6: residual symmetries fix the lepton shapes, while the small quark angles look like sizes (deviations), and the symmetry does not set them. We stop here and record the quark sector as an open problem for any unified version of these models.

### 8.10 Dark energy: can a modulus at a fixed point be the DESI dark energy?

DESI DR2 BAO combined with the CMB and supernovae prefers evolving dark energy. The w0waCDM fits (2503.14738, Table 5; Δχ² vs ΛCDM in brackets):

| Combination | w0 | wa | Preference |
|---|---|---|---|
| + Pantheon+ | −0.838 ± 0.055 | −0.62 (+0.22/−0.19) | 2.8σ |
| + Union3 | −0.667 ± 0.088 | −1.09 (+0.31/−0.27) | 3.8σ |
| + DES-Y5 | −0.752 ± 0.057 | −0.86 (+0.23/−0.20) | 4.2σ |

After the DES supernova recalibration, DESI+CMB+DES gives −0.803 ± 0.054 and −0.72 ± 0.21 at 3.2σ (2511.07517). The full DES multi-probe analysis gives −0.82 ± 0.05 and −0.63 (+0.21/−0.18) at 3.0σ (2605.27221). The fits prefer crossing into the phantom regime (w < −1), which single-field quintessence cannot do (2503.14743). Hilltop and thawing models improve the fit only modestly (2505.18937, 2506.21542).

The question here: modular-invariant potentials always have critical points at the fixed points (2510.19927), so a modulus sitting there is a natural dark-energy candidate. Could one of *our flavour* moduli be it, or must it be a separate field? We did not find any earlier work that ties the dark-energy modulus to the flavour modulus and works out the resulting drift of fermion masses or mixing (the closest is 2509.22781, which leaves this open). Code is in `dark_energy/`.

**Tools.** A thawing-quintessence solver (`thaw.py`) for any potential V = V₀U(φ) with Planck-like background. V₀ is tuned to Ω_DE = 0.6889, and (w0, wa) is fitted over z < 2. In the Λ limit it returns w0 = −1 to 10⁻¹⁵. The flavour moduli use K = −3 log(2 Im τ), so a displacement u from a fixed point (disc coordinate) is φ = √6 |u| M_Pl canonically.

**(1) A flavour modulus cannot be the DESI dark energy.** Case VIII's predictions need |u| ≲ 10⁻³ today (Section 8.6), so φ_today ≲ 2.4×10⁻³ M_Pl. The table gives the largest effect for each hilltop curvature, with the field ending exactly at that cap (`flavour_as_de.py`):

| η_V | 1 + w0 | wa |
|---|---|---|
| −0.3 | 7×10⁻⁸ | −1×10⁻⁷ |
| −1 | 7×10⁻⁷ | −1×10⁻⁶ |
| −3 | 4×10⁻⁶ | −7×10⁻⁶ |
| −10 | 1.8×10⁻⁵ | −3×10⁻⁵ |
| −30 | no thawing solution | |

A flavour-modulus dark energy is therefore indistinguishable from Λ: 1 + w0 ≲ 2×10⁻⁵, against DESI's σ(w0) ≈ 0.05. It runs the other way too. A displacement large enough for DESI (Δφ ~ 0.3 M_Pl, |u| ~ 0.1) would wreck VIII's predictions by orders of magnitude.

**Drift of lepton masses (charged-lepton modulus τ_ℓ).** μ = m_p/m_e is constant to about 10⁻⁷ back to z = 0.89 (methanol in PKS1830−211: 1311.3438, 1412.7757, 2105.08015). Atomic clocks give μ̇/μ = −8(36)×10⁻¹⁸ yr⁻¹ (2010.06620). The residual-symmetry selection rule (Section 8.4) removes linear couplings at ω, so Δ ln m_e ≈ κ·2|u₀||Δu| at second order, with κ = O(1) (unknown, since we have no charged-lepton forms). With |u₀| = 10⁻³ and the field motion since z = 2 from the table, Δ ln m_e ~ 4×10⁻⁷ (η_V = −1) to 2×10⁻⁶ (η_V = −10). This is at or above the quasar bound, so a light τ_ℓ is excluded even at the tiny 1 + w0 values in the table. The neutrino-sector moduli (τ_atm, τ_sol) don't affect m_e and are limited only by today's predictions. The equivalence-principle bound (MICROSCOPE, η = (−1.5 ± 2.7)×10⁻¹⁵, 2209.15487) is weakened by the same selection rule: with no linear coupling at ω, a light modulus has no direct fifth force at first order. The selection rule helps, but not enough: for a DESI-sized displacement (|u| ~ 0.1), the quadratic drift ~ |u|² ~ 10⁻² still exceeds the μ bound by about 10⁵. **The flavour moduli must be heavy (m ≫ H₀), which is also what keeps the predictions stable.**

**(2) A separate modulus at ω in the King–Wang potential class is a de Sitter minimum, not a hilltop.** For V = Λ⁴[(2y)²/3 |H′ − (3i/2π)Ĝ₂H|² + (A−3)|H|²]/[(2y)³|η|¹²] with H = 1 + α(j/1728 − 1)², the point ω gives de Sitter only for A > 3. There we find (`modular_eta.py`, standard canonical normalisation; the curvature is isotropic, as Z3 requires) **η_V = 1 + 1/(A − 3) > 1 for α = 0**. For example: η_V = 6 at A = 3.2, 2 at A = 4, and 1.33 at A = 6. The α dependence is weak except near A = 3 or α ≈ −1. So ω is always a minimum in this class. Because η_V = O(1), the modulus mass is m ~ (1.2–2.5)H₀, tied to the dark-energy density with no extra tuning beyond the usual one for V₀. So a modulus displaced from ω starts moving around now.

**(3) Its dark energy has the wrong shape for DESI.** Thawing toward ω from a displacement φ_i, with the real modular profile in two directions (`modular_thaw.py`):
- along the arc toward i: 1 + w0 ≤ 0.02 and |wa| ≤ 0.03 (the potential is flat near i);
- vertically: w0 down to −0.87 to −0.94, but wa ≥ 0 (e.g. A = 6, φ_i = 0.6: w0 = −0.885, wa ≈ 0; A = 4, φ_i = 0.6: w0 = −0.93, wa = +0.29). The field has already passed the minimum's turning point and is slowing, so w is falling toward today.

DESI wants w0 ≈ −0.8 *with* wa ≈ −0.6 to −0.9, with w rising toward today. A modulus at a minimum gives the right sign of 1 + w0 but not the right trend. Hilltop modular potentials do exist: the dilaton at its self-dual point has η ≈ −7.2 and w0 = −0.79 (2506.02731). But in the class used here, ω is never one, and no single-field version can produce DESI's phantom crossing.

**Verdict.**
- *Clear negative, and a clean prediction:* our flavour moduli are not the dark energy. If DESI's evolving dark energy is confirmed, it must come from a different sector, and our framework predicts **no correlated drift** of lepton mixing or masses over cosmic time. A future detection of μ variation, or of a redshift dependence of lepton mixing tied to dark energy, would contradict it.
- *Neutral for the dark-energy modulus idea:* a separate modulus at ω gives quintessence with η_V = O(1), and its thawing epoch matches the dark-energy era without extra tuning. In the King–Wang class it produces w0 ≳ −0.9 with wa ≥ 0, which does not reproduce the DESI trend.
- *A link worth noting:* case VIII has m₁ = 0, so Σm_ν = 58.1–59.3 meV, at the normal-ordering minimum. DESI's ΛCDM bound Σm_ν < 64 meV (95%) leaves little room, and it loosens to 160 meV in w0wa (2503.14738). If the ΛCDM bound drops below about 58 meV, the tension is with normal ordering itself, not just VIII. Evolving dark energy would relieve it.

*Convention note.* This section uses the standard canonical normalisation. The King–Wang arc variable x is √2 times the canonical field; see the normalisation check in Section 8.3, which corrects the inflation numbers there.

## 9. Validation

### 9.1 A bug in ULYSSES 3.0.2's two-flavour solver

An independent AI re-derivation (docs/independent_check_susy.md) found that ULYSSES 3.0.2's `EtaB_2BE2F` (`fast_RHS` in `etab2BE2F.py`) leaves ε_ee out of the source term of the τ⊥ (e+μ) equation, while its washout correctly includes the e flavour. ULYSSES's own one-heavy-neutrino version (`etab1BE2F.py`) sums them (`epsbb = epsee+epsmm`). The 2DME and 2BE3F solvers are not affected. We confirmed the bug by reading the source.

`code/uls_fix.py` restores ε_ee + ε_μμ and is applied to every 2BE2F run in this note. Effects:
- **Case IX** loses its 2BE2F window, and a 2DME re-check shows it works only from a thermal initial abundance (Table 2 corrected).
- **Cases II, III, VII and VIII:** the fix moves individual values by up to about 30%.

An earlier independent check used the same ULYSSES version, so it could not catch this. The bug has been reported to the ULYSSES authors as a GitHub issue, with a minimal reproduction (`check/ulysses_2BE2F_bug_repro.py`). On 18 December 2026 the ULYSSES team acknowledged the report (issue #16) and said they will implement the fix after Christmas. Once a fixed release is out, the 2BE2F cross-checks here will be rerun against it.

### 9.2 Rephasing invariance

 (`preflight/rephasing.py`). Physical results must not change under random rephasing of the lepton doublets or sign flips of the heavy neutrinos. We checked five cases with 2DME (zero and thermal start), 2BE2F, 2BE3F and 2RESmix: η_B changes by at most 1×10⁻⁵ (relative), which is the ODE tolerance.

### 9.3 Benchmark against King, Molina Sedgwick and Rowley

We used the published Littlest Seesaw benchmarks of [[arXiv:1808.01005]](https://arxiv.org/abs/1808.01005): their Table 2 Yukawas and heavy masses, cases A1, D1, A2 and D2 (SM). Scripts: `preflight/king2018.py`, `preflight/king2018_analytic.py`.

**What is reproduced.** The signs and low-energy phases: δ is −85° (A) and −92° (D), against their Table 3 values of −89.0° (A1), −87.4° (A2), −93.2° (D1) and −93.0° (D2). The few-degree differences are most likely from their renormalisation-group running down from Λ_GUT, which this check leaves out, and η_B > 0. The CP asymmetries ε_α and washout parameters K_α agree with their printed hierarchical formulas (their Eqs. 24–25) to three significant figures in all four cases. For A1, for example, ε_μ = −2.23×10⁻⁶, ε_τ = −7.43×10⁻⁷ and K_μ = K_τ = 36.7. (An earlier version of our analytic check gave −2.32×10⁻⁶ for A1: floating-point round-off in the loop function at M₂/M₁ ≈ 6400, fixed with log1p. ULYSSES itself uses a stable form and was not affected.)

**The magnitudes do not match their Table 3.**

| Y_B (×10⁻¹⁰) | A1 | D1 | A2 | D2 |
|---|---|---|---|---|
| ULYSSES 2BE2F (this work) | 0.244 | 0.237 | 0.237 | 0.238 |
| Their printed recipe (Eqs. 17–32), applied as written | 0.285 | 0.275 | 0.278 | 0.276 |
| Published (their Table 3) | 0.860 | 0.860 | 0.860 | 0.861 |

**Our normalisation checks out.**
- ULYSSES agrees with their printed recipe to within about 20%.
- ULYSSES's one-flavour solver agrees with the textbook Buchmüller–Di Bari–Plümacher result to within 13–17%.
- On our own A5 benchmarks, ULYSSES agrees with the analytic recipe to within 12%, with the same sign.

So the difference lies between their published values and their own printed formulas. It is a constant factor of 3.1 ± 0.1 for A-type and D-type benchmarks alike, which points to a global normalisation rather than an efficiency effect. Dividing their values by 37/12 (the sphaleron factor) reproduces three of the four to 1%, but a factor of π would fit equally well, and we have not seen their code. We therefore do not assert an error. Two differences from their set-up are known and both are small. Their footnote 4 says they run the Yukawas from Λ_GUT down to M₂ before computing leptogenesis. We have now reproduced that running (next paragraph): it changes their recipe's Y_B by less than 0.3% in all four benchmarks. Their Eq. 29 evaluates the N₁ abundance with the flavoured K_α rather than the total K₁ (a few per cent at K ≈ 30). Neither comes close to a factor of 3. Because Y_B was a fit target (their Table 1; it dominates χ², their Section 6.4) and ε₁ ∝ M₁ at fixed light masses, a factor of 37/12 would move their fitted M₁ up by about 3, not change their low-energy predictions.

**Their running reproduced** (`preflight/king2018_running.py`, output in `preflight/king2018_running_output.txt`). We wrote the one-loop renormalisation-group equations of the SM with two right-handed neutrinos, integrating out each heavy neutrino at its mass as REAP does, and checked every beta function against PyR@TE 3, which derives them independently from a model file: they agree to 7×10⁻¹⁵ at random complex points (`preflight/pyrate_check.py`; the Weinberg-operator coefficients, which PyR@TE cannot produce, are those of Antusch et al.). Running their Table 2 inputs from Λ_GUT to M_Z with two Standard Model inputs fitted, the Higgs quartic and y_t(M_Z), reproduces all 24 entries of their Table 3 (θ₁₂, θ₁₃, θ₂₃, Δm²₂₁, Δm²₃₁, δ for A1, D1, A2, D2) to their rounding; the largest difference is 0.4° in δ for A1. So our reading of their model and conventions is complete. Through all of this their recipe gives Y_B = 0.286, 0.276, 0.278, 0.276 (×10⁻¹⁰) against the published 0.860. The running does not account for the factor of 3.

The fitted inputs correspond to a heavier Higgs (about 165 GeV) and top than measured, probably the defaults of the REAP version used; we cannot confirm this without REAP. With today's values the same benchmarks give Δm² about 35–40% above the data, so their fitted masses would shift by roughly 15–20%. This is a side remark and does not affect anything in this note. With the normalisation used here, every minimum mass in this note stands. Under the published normalisation they would be about 3× lower, with signs and orderings unchanged.

### 9.4 Fit-region robustness

 (`preflight/fit_region.py`). Each case's three parameters (m_a, r, η) were sampled around the best fit, keeping points with Δχ² ≤ 9 (≈ 97% for three parameters) against JUNO sin²θ₁₂, sin²θ₁₃, Δm²₂₁ (JUNO), Δm²₃₁ (NuFIT 6.0) and with sin²θ₂₃ in its 3σ range (19–24 points per case). At each case's benchmark (an ordering and mass where its conclusion holds), all nine cases keep their sign and η_B ≥ 6.1×10⁻¹⁰ at every sampled point. With about 20 points per case, this bounds the failure rate to roughly ≲ 14% (95%) near the best fit; it says nothing about other χ² minima, such as the CP-conjugate point discussed in Section 2. The radiative-resonant MSSM sign (Section 8, tan β = 30) is kept at every point except for IV (95%).

### 9.5 Robust windows re-derived

 (`preflight/robust_windows.py`). Re-deriving the robust windows of cases II, III, VII, VIII and IX with all three treatments and the corrected 2BE2F gives the windows in Table 2:
- **II:** robust only for 1/5 ≲ x ≲ 1/2, and for x ≳ 10.
- **III:** robust only for x ≳ 5.
- **VII and VIII:** confirmed robust for all x < 1.
- **IX:** confirmed to have no robust window.

### 9.6 Model inputs verified from first principles

All 18 alignment vectors (atmospheric and solar, for cases I–IX) and both charged-lepton matrices were recomputed from A5 modular symmetry (`preflight/verify_alignments.py`).
- **Method.** At a fixed point τ = γ(τ₀), a weight-k multiplet satisfies Y(τ) = (cτ+d)^k ρ(h)Y(τ) for the stabiliser h. Where that eigenspace is one-dimensional (all weight-4 solar vectors), symmetry alone fixes the alignment. Elsewhere (weight 2), the forms are evaluated explicitly.
- **Result.** Every vector matches the source paper's printed values to ≤ 5×10⁻⁴, which is its three-digit rounding. Both U_ℓ diagonalise ρ(ST) to the same precision.

### 9.7 Density-matrix solver checked against an independent implementation

A separate AI session wrote its own two-heavy-neutrino density-matrix solver from the literature (arXiv:1112.4528, 1804.05066) before reading ULYSSES's `etab2DME.py`, then compared the two at 14 points: II at x = 1/10–1/2 (zero and thermal start), VII, VIII, III, I and IX (`check/dme_check/`; docs/independent_check_dme.md).
- **Agreement.** Signs agree everywhere, and magnitudes agree to ≤ 0.1% (0.7% at a near-cancellation). The residual comes entirely from ULYSSES's rounded decoherence-rate constants; with those constants adopted, agreement is ≤ 5×10⁻⁵.
- **Sensitivity.** Deliberately broken variants (ε_ee dropped, wrong conjugate, missing ½, halved Γ_τ) are off by large factors, so the comparison is sensitive to bugs of the kind found in 2BE2F.
- **Line-by-line reading.** No error found in `etab2DME.py`.
- **Case II window.** The zero-start sign flip lies at x ≈ 0.11, moving only to 0.10–0.12 when the decoherence rates are varied by 0.6–1.5×. From zero start, η_B reaches 6.1×10⁻¹⁰ at x ≈ 0.15, so II's lower edge is ≈ 1/7 in 2DME alone; the three-treatment window quoted in Table 2 (from 1/5) stands.

### 9.8 Joint high-scale fit including the baryon asymmetry

The fits above take the source paper's low-energy parameters and then ask what heavy-neutrino masses make enough matter. King, Molina Sedgwick and Rowley instead fit everything at once: parameters defined at the GUT scale, run down, and Y_B included in the fit. We now do the same for cases I–IX (code in `refit/`). Parameters (m_a, r, η) and the heavy masses are set at Λ = 2×10¹⁶ GeV and run to M_Z with the one-loop SM + two right-handed-neutrino equations of Section 9.3 (today's measured SM inputs, thresholds at each heavy mass). The low-energy χ² (sin²θ₁₂, sin²θ₁₃, Δm²₂₁, Δm²₃₁) is minimised, and the lighter heavy mass M₁ is solved so that ULYSSES 2DME, fed the Yukawas run down to M₂, gives η_B = 6.12×10⁻¹⁰. The two steps are iterated once. Because η_B scales with M₁ at fixed light masses, the baryon asymmetry fixes M₁ and leaves the low-energy fit essentially untouched.

| Case | x = M_sol/M_atm | χ²_min | sin²θ₂₃ | δ (refit / paper) | M₁ for η_B = 6.12×10⁻¹⁰ (GeV) |
|---|---|---|---|---|---|
| V | 0.1 / 0.2 / 0.5 | 1.82 | 0.514 | −68.6° / −69.1° | 3.8×10¹⁰ / 7.8×10¹⁰ / 1.6×10¹¹ |
| VI | 0.1 / 0.2 / 0.5 | 0.003 | 0.544 | −78.8° / −78.8° | 2.9×10¹⁰ / 5.9×10¹⁰ / 9.6×10¹⁰ |
| VII | 0.1 / 0.2 / 0.5 | 0.017 | 0.487 | −28.2° / −28.1° | 2.0×10¹⁰ / 3.0×10¹⁰ / 5.8×10¹⁰ |
| VIII | 0.1 / 0.2 / 0.5 | 0.10 | 0.577 | −144.1° / −144.5° | 2.1×10¹⁰ / 4.9×10¹⁰ / 5.3×10¹⁰ |
| II | 1/4 / 1/3 / 1/2 | 0.039 | 0.487 | −176.5° / −176.6° | 7.0×10¹⁰ / 7.1×10¹⁰ / 9.4×10¹⁰ |
| I | 3 / 10 | 1.79 | 0.486 | −111.1° / −111.4° | wrong sign / 4.3×10¹¹ |
| III | 3 / 10 | 0.016 | 0.513 | −151.8° / −152.1° | wrong sign / 2.1×10¹¹ |
| IV | 3 / 10 | 0.003 | 0.456 | −101.2° / −101.2° | 9.5×10¹¹ / 5.3×10¹¹ |
| IX | 0.75 | 0.017 | 0.514 | −3.9° / −3.4° | 1.2×10¹¹ (thermal start) |

What this shows:

- **The predictions survive.** Including Y_B and GUT-scale running moves δ by at most 0.5° and sin²θ₂₃ by at most 0.002, and χ²_min is unchanged. The low-energy predictions of all nine cases are not affected by asking them to make the baryon asymmetry as well.
- **The orderings are unchanged.** I and III give the wrong sign at x = 3 and need x ≈ 10; V–VIII and II need M_sol < M_atm. This is the same pattern as Section 3.
- **The fitted M₁ is the 2DME-from-zero value.** It is lower than the headline-table values for I, III and IV, because the headline table asks for success in every treatment. At the refit points, 2BE2F gives about a third of the 2DME answer for I and III, and IV starting from a thermal abundance gives the wrong sign (`refit/check_tree_output.txt`). So those cases stay treatment-dependent, exactly as labelled. For V–VIII the treatments agree within a factor of about 1.6.
- **Running alone changes η_B by −12% to +25%** at fixed parameters, compared with feeding ULYSSES the unrun Yukawas. This is within the uncertainty already quoted.

In short, the fitted heavy mass is the only thing the baryon asymmetry adds; it does not pull the light-neutrino predictions. This is the answer to "what does a joint fit change?": almost nothing at low energy, and it pins M₁ to the values in the last column.

### 9.9 Flavour decoherence and scatterings at the refit points

ULYSSES 2DME is already the full three-flavour density-matrix equation of Blanchet, Di Bari, Jones and Marzola (arXiv:1112.4528), with τ and μ decoherence switched on by their thermal widths. So the disagreement with the two-flavour Boltzmann solver (2BE2F) for I, III and IV is not caused by a missing flavour. We tested the refit points of Section 9.8 in three ways (`refit/flavour_check.py`, `refit/scatter_check.py`, `refit/scatter_split.py`). All cases are in strong washout (K₁ ≈ 17–70; `refit/kvals_output.txt`).

**Decoherence rates.** Scaling the τ and μ widths by 0.3 and by 3 (a generous range for their coefficients) changes η_B as follows:

| Case | widths × 0.3 | widths × 3 |
|---|---|---|
| III | 1.08 | 0.94 |
| IV (x = 10) | 1.29 | 0.94 |
| V | 0.96 | 0.98 |
| VII | 0.95 | 1.09 |
| I | 1.6 | 0.77 |
| IV (x = 3) | 0.24 | 1.19 |

The limits behave as they should. With instant decoherence the answer moves towards the flavoured Boltzmann results, and with none it moves away from the unflavoured one. The second effect is real: with two heavy neutrinos coupling to different lepton directions, part of the asymmetry made by N₂ escapes N₁'s washout, and 2BE1F cannot see this. For I, III and IV, 2BE2F fails because it assumes complete τ decoherence at M₁ ≈ 2–9×10¹¹ GeV, which is the transition region. It also mishandles the asymmetry made by N₂ at M₂ ≈ 2–5×10¹² GeV, above the transition. The density matrix is the right tool here, and the decoherence uncertainty is modest. The exception is IV at x = 3, which is fragile: with no decoherence it gives the wrong sign, and it also gives the wrong sign from a thermal start.

**ΔL = 1 scatterings.** 2DME leaves these out. ULYSSES 3DMEsct includes them using the Buchmüller–Di Bari–Plümacher fits (hep-ph/0401240), applied to the lighter heavy neutrino only. We ran it with the third heavy neutrino decoupled; 3DME then reproduces 2DME exactly. The factors are relative to 2DME:

| Case | with scatterings | scatterings at T ≤ M₁ only |
|---|---|---|
| II | 0.83 | |
| VII | 0.68 | 0.84 |
| V | 0.56 | 0.91 |
| IV (x = 10) | 0.52 | 0.96 |
| III | 0.20 | 0.97 |
| I | −0.30 (sign flip) | 0.96 |

Splitting the prescription shows that almost all of the change comes from the region T > M₁, through the scattering production term (`refit/scatter_split_output.txt`). Restricted to T ≤ M₁, the effect is between −3% and −16% for every case tested (last column). The BDP fits are zero-temperature fits with a logarithmic infrared cut-off. They were derived for one flavour and are least reliable at T ≫ M₁, where thermal masses matter (Giudice et al., hep-ph/0310123). Yet that is exactly where cases I, III and IV make their asymmetry, through N₂ decays at T ≈ M₂ = 10 M₁.

**Conclusion.** For II and V–VIII the result is robust. The required M₁ rises by at most a factor of about 1.8 even with the full high-temperature scattering prescription. For I, III and IV the density-matrix result is stable against decoherence rates and late-time scatterings, but depends on how ΔL = 1 scatterings of the lighter neutrino act while the heavier one is still decaying. Current standard tools do not settle that, so "treatment-dependent" in the headline table now has a specific meaning. The same treatment without scatterings is standard in the literature, including the King group's own ULYSSES 2DME analyses (arXiv:2407.02701).

## 10. Caveats

- **Supersymmetry.** It is treated approximately (Section 5), with a washout-normalisation systematic of ×0.45–1.6 on η_B. A full MSSM treatment with scatterings, spectators and a smooth flavour transition has not been done, and the gravitino constraint on reheating is not resolved.
- Inputs are the paper's three-digit values.
- Conventions were checked independently. The Yukawa must be complex-conjugated for ULYSSES, and η_B > 0 means baryons. This sign convention reproduces the Littlest Seesaw benchmark of arXiv:1808.01005 (Section 9.3); one benchmark is a consistency check, not a proof. An implicit A5 singlet contraction, L₁Y₁ + L₂Y₃ + L₃Y₂, swaps entries 2 and 3 of the columns. It is numerically harmless here.
- The leptogenesis scans count η_B ≥ 6.1×10⁻¹⁰ as viable, assuming M₁ can be lowered to avoid overproduction.
- ULYSSES's non-resonant equations are unreliable where the two heavy neutrinos are nearly degenerate (|x − 1| ≲ 0.1).
- No spectator or thermal corrections beyond ULYSSES's defaults are included. Renormalisation-group running of the light-neutrino parameters is estimated in Section 6 (one loop, τ-Yukawa only).
- The equilibrium neutrino mass m* is 1.0×10⁻³ eV in ULYSSES and in our supersymmetric patch, and 1.08×10⁻³ eV in the analytic recipe of Section 9.3.
- We did not run leptogenesis for the S4′ cases. JUNO already disfavours them: cases A and B predict sin²θ₁₂ = 0.318 (2.2σ), and C and D predict 0.333 (4.6σ). The A5 cases X–XIV are excluded or strongly disfavoured by JUNO (Section 3.1) and were not run.
