# Leptogenesis in the A5 modular fixed-point Littlest Seesaw models

Josh Butler (independent researcher, Stafford, UK). Version 1.1, 16 December 2026. See AI_USE.md for how AI tools were used.

## 1. Motivation

Two-right-handed-neutrino (2RHN) "Littlest Seesaw" models predict the whole lepton mixing matrix from three real parameters. The best-known class, CSD(n) with n ≈ 3 (TM1 mixing), predicts sin²θ₁₂ ≈ 0.318. JUNO's 207-day result gives sin²θ₁₂ = 0.3036 ± 0.0064 [[JUNO, July 2026]](https://indico.ihep.ac.cn/event/28557/contributions/223670/attachments/104658/141298/JUNO_reactor_oscillation_chenzhiyuan.pdf), which puts TM1 about 2.3σ away.

Shang, Lu, Ding and King [[arXiv:2601.09598; JHEP 06 (2026) 036]](https://arxiv.org/abs/2601.09598) scanned minimal modular fixed-point 2RHN models and found viable cases based on S4′ and A5. The A5 cases II, III, VII, VIII and IX predict sin²θ₁₂ ≈ 0.305, in good agreement with the new JUNO value. That paper fits the oscillation data. It does not discuss leptogenesis (we checked the full text through the conclusions), and leaves only the GUT embedding as future work. We test leptogenesis here.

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

**Table 2. Leptogenesis.** Requirement: η_B ≈ 6.1×10⁻¹⁰ with the correct sign. x = M_sol/M_atm. M₁ is the lighter heavy neutrino. "Robust" means the result holds in all three ULYSSES variants: 2DME with zero initial N abundance, 2DME with thermal initial abundance, and 2BE2F. Values are cross-checked by an independent reproduction (docs/independent_check.md).

| Case | Required ordering | Smallest M₁ that works | Notes |
|---|---|---|---|
| II | x < 1 is robust | 0.9–1.1×10¹¹ GeV (6–7×10¹⁰ with thermal initial abundance) | For x > 1 it needs M₁ ≳ 2–8×10¹¹. For 1.5 ≲ x ≲ 5 the sign flips with thermal initial abundance, so that range is not robust. x ≈ 0.7 gives the wrong sign in 2BE2F. |
| III | x > 1 is required | ≈ 4–8×10¹¹ (from x ≈ 1.5; 2DME-zero needs x ≳ 5–10) | x < 1 gives the wrong sign in every variant. |
| VII | x < 1 | 2.2–3.6×10¹⁰ GeV | Wrong sign for x > 1 below 10¹² GeV. |
| VIII | x < 1 | ≈ 4–5×10¹⁰ GeV (2×10¹⁰ only at x = 0.1) | Wrong sign for x > 1 below 10¹² GeV. |
| IX | only near x ≈ 0.7 | ≳ 1.8–3×10¹¹ GeV | Wrong sign almost everywhere else, so fragile. Its δ ≈ 357° is close to CP-conserving. |

Windows that appear only for M₁ ≳ 3×10¹² GeV are not counted here. The two-flavour treatments are not valid that high.

**Other checks.**
- **DESI:** all cases have m₁ = 0 and Σmν = 58.9 meV, inside the DESI DR2+Lyα+CMB bound of 59.2 meV (95%, ΛCDM) [[arXiv:2607.27410]](https://arxiv.org/abs/2607.27410).
- **δ:** all five values lie inside the T2K+NOvA 3σ range for normal ordering.

## 4. Conclusions

The A5 modular fixed-point models that fit JUNO's 2026 data can also explain the baryon asymmetry through thermal leptogenesis. Leptogenesis also predicts which of the two right-handed neutrinos is lighter, and that differs from case to case:

- **Case II** has the lowest χ² in the original fit. It works robustly when the "solar" right-handed neutrino is the lighter one (x < 1), with M₁ ≈ 10¹¹ GeV.
- **Cases VII and VIII** also need x < 1, down to M₁ of a few ×10¹⁰ GeV.
- **Case III** needs the opposite ordering (x > 1).
- **Case IX** works only in a narrow window near x ≈ 0.7.

These ordering requirements are a new constraint on model building. They also show that leptogenesis in these models can be sensitive to the initial abundance of the heavy neutrinos when x is between about 1.5 and 5.

## 4b. Supersymmetric re-run (v1.1)

The source models are supersymmetric, so we repeated the Boltzmann analysis with the main MSSM modifications. The patch is in `susy/susy_uls.py`, implemented on top of ULYSSES 2BE2F/2BE3F:

- **CP asymmetry.** The MSSM loop function f(y) = √y[2/(1−y) − ln((1+y)/y)] replaces the SM one, and the lepton-number-conserving self-energy term doubles.
- **Couplings and masses.** h = m_D/v_u, m*_MSSM = sin²β × 1.58×10⁻³ eV, and g* = 228.75.
- **Sneutrinos.** Their decays and inverse decays double both the source and the washout. That treatment is valid in strong washout; here K ≈ 50.
- **Conversion.** a_sph = 8/23, with g* dilution.
- **Flavour regime.** Two-flavour for (1+tan²β)10⁹ < M₁ < (1+tan²β)10¹² GeV, three-flavour below.

**Validation.**
- With SM settings, the patched CP asymmetries reproduce ULYSSES exactly.
- The MSSM/SM loop ratio tends to 2 in the hierarchical limit.
- On the hierarchical CSD(3) benchmark, η_MSSM/η_SM = 1.26, close to the literature estimate of about √2 in strong washout.

**Table 3. Smallest lighter-N mass (GeV) giving η_B ≥ 6.1×10⁻¹⁰ with the correct sign.** Grid: M₁ ∈ {1, 3, 10, 30, 100}×10¹⁰. A dash means none up to 10¹² GeV.

| Case, x = M_sol/M_atm | SM (2BE2F) | MSSM, tan β = 5 | MSSM, tan β = 30 |
|---|---|---|---|
| II, x = 0.1–0.3 | 3×10¹¹ | 1×10¹¹ | 1×10¹¹ |
| II, x = 0.5 | 10¹² | 3×10¹¹ | 1×10¹¹ |
| II, x = 0.7 | – | – | 1×10¹¹ |
| II, x = 1.5–10 | 10¹² | 10¹² | 10¹² |
| III, x < 1 | – | – | – |
| III, x = 1.5–10 | 10¹² | 10¹² | 10¹² |
| VII, x = 0.1–0.3 | 3×10¹⁰ | 3×10¹⁰ | 3×10¹⁰ |
| VII, x = 0.5–0.7 | 10¹¹ | 3×10¹⁰–10¹¹ | 3×10¹⁰–10¹¹ |
| VII, x > 1 | – | – | – |
| VIII, x = 0.1 | 10¹¹ | 10¹⁰ | 10¹⁰ |
| VIII, x = 0.3–0.7 | 10¹¹ | 10¹¹ | 3×10¹⁰ |
| VIII, x > 1 | – | – | – |
| IX, x = 0.7 only | 10¹² | 3×10¹¹ | 10¹² |

**Result.** Supersymmetry leaves the qualitative picture unchanged.
- **Orderings.** The required heavy-neutrino orderings are the same: II, VII and VIII want M_sol < M_atm; III needs M_sol > M_atm; IX works only near x ≈ 0.7.
- **Mass bounds.** The bounds shift down by up to a factor of about 3, in line with the expected SUSY enhancement. The results are similar for tan β = 5 (two-flavour regime) and tan β = 30 (mostly three-flavour).
- **Gravitino tension.** Reheating temperatures T_RH ≳ M₁ ~ 10¹⁰–10¹¹ GeV remain in tension with the gravitino bound unless the gravitino is heavy.

**Limitations.** This is an approximate MSSM treatment, not a full one: decays and inverse decays only, no scatterings, no MSSM spectator A-matrix, and N/Ñ dynamics exact only in strong washout.

## 5. Caveats

- **Supersymmetry.** It is treated approximately (Section 4b). A full MSSM Boltzmann treatment with scatterings and spectator effects has not been done, and the gravitino constraint on reheating is not addressed.
- Inputs are the paper's three-digit values.
- Conventions were checked independently. The Yukawa must be complex-conjugated for ULYSSES, and η_B > 0 means baryons (checked against the Littlest Seesaw benchmark, which shares authors with ULYSSES). An implicit A5 singlet contraction, L₁Y₁ + L₂Y₃ + L₃Y₂, swaps entries 2 and 3 of the columns. It is numerically harmless here.
- The leptogenesis scans count η_B ≥ 6.1×10⁻¹⁰ as viable, assuming M₁ can be lowered to avoid overproduction.
- ULYSSES's non-resonant equations are unreliable where the two heavy neutrinos are nearly degenerate (|x − 1| ≲ 0.1).
- No spectator or thermal corrections beyond ULYSSES's defaults are included, and no renormalisation-group running of the light-neutrino parameters.
- We did not examine the S4′ cases or other A5 cases.
