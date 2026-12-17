# Independent AI re-derivation (separate session): approximate supersymmetric re-run

*These checks were made by separate AI sessions that had not seen the original work. They are not peer review. Section references in this file refer to the note's numbering at the time; see CHANGELOG.md for the current numbering.*

Scope: `susy/susy_uls.py`, `susy/validate.py`, `susy/a5_susy.py`, `susy/a5_susy_scan.json`, `code/a5_lepto.py`, `code/a5_cases.py`, and ULYSSES 3.0.2 as installed (`/usr/local/lib/python3.13/site-packages/ulysses`). All my scripts are in `/tmp/referee_susy` (`t1_eps.py` … `t9_exact.py`). Nothing in the repo was edited apart from this file.

## Verdict

**Accept with corrections (major).** The MSSM physics in the patch is implemented correctly: the loop function, the 4/3 coefficient and its sign, v_u, the h rescaling, a_sph and the g* dilution. The patch really is active in 2BE2F and 2BE3F, and I reproduce the JSON to every printed digit. However:

1. ULYSSES 3.0.2's `2BE2F` solver drops ε_ee from the τ⊥ source term. This affects both the SM and the MSSM 2BE2F numbers. Once corrected, **case IX has no viable window up to 10¹² GeV in any Boltzmann treatment (SM or MSSM)**, and several Table 3 entries move.
2. The statement that the bounds shift down "by up to a factor of about 3, in line with the expected SUSY enhancement" mixes two different effects. At a fixed flavour regime, SUSY lowers M₁,min by only about 1.1–2.0. The larger shifts come from the step-function switch to three-flavour Boltzmann equations.
3. Several smaller statements need correcting: K ≈ 50, the m* value, and the grid-limited Table 3 values that contradict Table 2.

## Check 1: MSSM CP asymmetry

**Loop function.** The SM form (Covi–Roulet–Vissani) is f(y) = √y[1 + 1/(1−y) − (1+y)ln((1+y)/y)], and the MSSM form is f(y) = √y[2/(1−y) − ln((1+y)/y)]. Both are as in Covi et al. and Antusch–King–Riotto. I checked numerically that ULYSSES's `f1(r) = −(2/3) r f_SM(r²)` holds exactly (r = 1.2–100), so the patch's `f1_mssm(r) = −(2/3) r f_MSSM(r²)` is the right translation. Large-y limit: f_MSSM → −3/√y = 2 × f_SM. The ratio f_MSSM/f_SM is 1.977–1.982 for r = 1.2–2, 1.990 at r = 3 and 2.000 at r ≥ 30.

**L-conserving term.** In the SM it is 1/(1−y) (2/3 in ULYSSES's normalisation, since 3/(32π) × 2/3 × 2 = 1/(8π)). In the MSSM it is 2/(1−y), so 4/3 in ULYSSES's normalisation is correct. The patch places the 4/3 on the term that sums to zero over flavour (the (h†h)_ki-type term). Its index structure and the 1j·(A − A*) sign pattern are identical to ULYSSES `epsilon1ab`/`epsilon2ab` (I compared term by term).

**Independent formula check** (case II, x = 0.3, M₁ = 10¹¹; my own Covi-form implementation):

| α | SM ULYSSES | SM Covi | MSSM patch | MSSM Covi |
|---|---|---|---|---|
| e | 2.1905e-7 | −2.1905e-7 | 4.3634e-7 | −4.3634e-7 |
| μ | −1.9515e-6 | +1.9515e-6 | −3.8873e-6 | +3.8873e-6 |
| τ | 3.4811e-7 | −3.4811e-7 | 6.9433e-7 | −6.9433e-7 |

The overall minus sign is ULYSSES's h-convention (h ↔ h*). It is the same for SM and MSSM, so the patch inherits the already-checked sign convention. ε₂ also agrees to all digits. The MSSM/SM ratio for ε₁ is 1.992–1.995 here.

**Is the patch active?** Yes. I wrapped the instance methods with call counters. In both `2BE2F` and `2BE3F`, `EtaB` calls the patched `epsilon1ab` 6 times, `epsilon2ab` 6 times and `f1` 36 times. Both classes also call the *unpatched* `self.epsilon(...)` to build an `_ETA` list, but that list is immediately overwritten, so the unpatched values do not enter the result. `validate.py` reproduces "SM-mode eps check" exactly (−1.45176e-7 both ways).

**Robustness note.** `epsilon` (unflavoured) and `epsilon*_reg` (resonant) are not patched. Any 1F or RES model would silently use SM asymmetries. `run()` never selects them today, but there is no guard against it (see corrections).

## Check 2: Normalisations

**v_u and h.** `vev = 174 sinβ` and `h/sinβ` leave m̃₁ = (h†h)₁₁v_u²/M₁ unchanged, so the light-neutrino data are preserved. ε scales as 1/sin²β, which is physical (ε ∝ M₁ m_atm/v_u²). There is no double counting. In the benchmark, ε alone gives a ratio of 2.000, and adding the v_u rescaling gives 2.080 = 2/sin²β (tanβ = 5).

**m\*.** The note says m*_MSSM = sin²β × 1.58×10⁻³ eV. The code uses `mstar = 0.5 × 1e-12 × (1.58/1.08) × sin²β` GeV. ULYSSES's SM default is 1.0×10⁻³ eV, not 1.08×10⁻³, so the implemented m*_MSSM (before the washout halving) is **1.46×10⁻³ sin²β eV**. This keeps the SM-to-MSSM ratio (√(228.75/106.75) = 1.464) consistent with ULYSSES's own SM. That is the defensible choice, but the note's statement is not what the code does. Using 1.58×10⁻³ literally would raise the benchmark ratio from 1.26 to 1.38.

**g\* = 228.75.** This is correct for the MSSM. The `gstar` kwarg is not read by the 2BE solvers. g* enters only through m* and normfact, so there is no double counting.

**normfact.** 0.013 × (8/23)/(28/79) × (106.75/228.75) × 2:
- a_sph(MSSM) = (8N_f + 4N_H)/(22N_f + 13N_H) = 32/92 = 8/23 for N_H = 2. Correct.
- The 1/g* dilution is correct.
- The factor 2 for Ñ is correct in strong washout. The asymmetry is produced when N and Ñ are non-relativistic, where both have g = 2 and equal Maxwell–Boltzmann abundances. Relativistically, Ñ would carry 4/3 of N's abundance, so the factor is not exact for weak washout or thermal initial conditions.

**Washout doubling (m\* halved).** This doubles D as well as W. The source term εD(N − N_eq) is independent of D only when the *total* K₁ ≫ 1. I tested the alternative (D at K, W at 2K): η changes by 0–2% for the benchmark, II, VII and III, and by −15% for VIII x = 0.1 (tanβ = 30, 3F). The source approximation is therefore adequate.

The *size* of the washout enhancement is a larger, unquoted systematic. A factor 2 is the standard simple treatment (Giudice et al. style). Allowing for the partition of the asymmetry between leptons and sleptons, or for both species carrying the doubled two-channel width, gives factors anywhere from about 4/3 to 4. Over that range η moves by **×0.45 to ×1.6** (`t8_sens.py`). This is comparable to the whole SUSY effect being claimed.

**Analytic expectation for the benchmark** (CSD(3), M₁ = 10¹¹, M₂ = 10¹³, tanβ = 5, 2BE2F):

η_M/η_S ≈ 2 (ε) × 2 (Ñ) × 0.467 (g*) × 0.981 (a_sph) × (K_M/K_S)^(−p)

- K_M/K_S = 2/(1.464 sin²β) = 1.42.
- p = 1.17 is the effective κ-slope that I extracted from ULYSSES by halving m* (SM K₁ = 53).
- This gives **1.21**, or 1.29 with p = 1.
- The code gives **1.259**. The stepwise breakdown is: ε only 2.000 → +v_u 2.080 → +g*, sin²β in m* 3.13 → +washout ×2 1.374 → +normfact 1.259.

So the code agrees with the analytic estimate to about 4%. It is also consistent with "≈ √2" in the sense that √2 ≈ 2√(106.75/228.75) = 1.37 before the a_sph and K^0.17 corrections.

## Check 3: Flavour regimes and model choice

The thresholds (1+tan²β)10⁹ and (1+tan²β)10¹² GeV are the standard ones. For tanβ = 5 they are 2.6×10¹⁰ and 2.6×10¹³; for tanβ = 30 they are 9.0×10¹¹ and 9.0×10¹⁴. `run()` applies them correctly for the grid. The SM column is forced to 2BE2F, which is appropriate for 10¹⁰–10¹² GeV.

There are two issues:
- `run()` never selects a one-flavour solver above (1+tan²β)10¹² GeV. This is harmless for this grid but unguarded.
- The threshold is applied as a sharp step, and the 3F result is systematically larger here: SM 3F/2F = 2.3 for II x = 0.3 and 3.3 for VIII x = 0.1. Several MSSM minima therefore sit exactly where the regime switches. Examples:
  - VIII x = 0.1, tanβ = 5: viable at 10¹⁰ (3F, η = 8.3×10⁻¹⁰) but *not* at 3×10¹⁰ (2F, 5.1×10⁻¹⁰).
  - II x = 2 and III x = 5, tanβ = 30: the exact minimum is pinned at the 9.0×10¹¹ boundary.

  The transition really spans about an order of magnitude in T, so these entries are regime-switch artefacts, not SUSY effects.

## Check 4: Independent re-run, and a ULYSSES bug

I rebuilt h from `a5_cases`/`a5_lepto` and re-ran II (x = 0.3, 0.7), III (x = 0.3, 2), VII (x = 0.3), VIII (x = 0.1) and IX (x = 0.7) at all five M₁ values. **Every SM, tanβ = 5 and tanβ = 30 value matches the JSON to all printed digits, including the signs.** Table 3 transcribes the JSON grid correctly.

**Bug in ULYSSES 3.0.2 `etab2BE2F.py` (`fast_RHS`).**

```
rhs4 = eps1mm*d1*(N1-n1eq)+eps2mm*d2*(N2-n2eq) - 0.5*w1*(2*(c1m*c1mc+c1e*c1ec)*Nbb) - ...
```

The τ⊥ washout uses P_μ + P_e, but the source uses only ε_μμ. It should be ε_μμ + ε_ee. ULYSSES's own `etab1BE2F.py` does it correctly (`epsbb = epsee+epsmm`). `2BE3F` and `2DME` are not affected. I monkey-patched `fast_RHS` in my own scripts only (`t2_scan.py`) and re-ran the full 5 × 9 × 5 grid.

| Point (M₁ = 10¹¹) | SM 2BE2F as shipped → fixed | MSSM tanβ = 5 2BE2F as shipped → fixed |
|---|---|---|
| II x = 0.3 | 5.29 → 5.67 (×10⁻¹⁰) | 8.75 → 9.22 |
| II x = 0.7 | −0.89 → −0.34 | −0.57 → **+0.13** (sign flip) |
| VIII x = 0.1 | 14.0 → 18.0 | 17.1 → 21.9 |
| IX x = 0.7 | 1.99 → **0.58** | 2.11 → **0.14** |
| III x = 2 | 1.25 → 1.17 | 1.56 → 1.46 |

Grid minima (Table 3 format) change as follows. All other rows are unchanged.

| Row | As in note (SM / tanβ = 5 / tanβ = 30) | With ε_ee restored |
|---|---|---|
| II x = 0.5 | 10¹² / 3×10¹¹ / 10¹¹ | 3×10¹¹ / 3×10¹¹ / 10¹¹ |
| VII x = 0.5 | 10¹¹ / 3×10¹⁰ / 3×10¹⁰ | 10¹¹ / 10¹¹ / 3×10¹⁰ |
| VIII x = 0.3, 0.5 | 10¹¹ / 10¹¹ / 3×10¹⁰ | 10¹¹ / 3×10¹⁰ / 3×10¹⁰ |
| **IX x = 0.7** | 10¹² / 3×10¹¹ / 10¹² | **– / – / –** |

**Case IX.** With the fix, IX x = 0.7 does not reach 6.1×10⁻¹⁰ below 10¹² GeV in SM or MSSM 2BE2F, and 2BE3F gives the wrong sign. In SM 2DME (unaffected by the bug), IX for x = 0.6–0.8:
- with zero initial abundance, η peaks at about +3×10⁻¹⁰ near 10¹¹ and turns negative above about 3×10¹¹;
- with thermal initial abundance, it is viable from about 2×10¹¹ (x = 0.7) or 10¹¹ (x = 0.8).

So **IX survives only with thermal initial abundance**. The 2BE2F support for IX in Table 2 and in the earlier `independent_check.md` (which used the same ULYSSES) is an artefact of the bug.

**Exact minima.** η ∝ M₁ exactly at fixed x within one flavour regime (checked across the grid), so M₁,min can be solved rather than read off the factor-3 grid (`t9_exact.py`, with the bug fixed):

| Case, x | SM 2F | MSSM tanβ = 5 | MSSM tanβ = 30 |
|---|---|---|---|
| II 0.1 / 0.3 | 1.08×10¹¹ | 5.9 / 6.6×10¹⁰ (2F) | 3.4 / 3.2×10¹⁰ (3F) |
| II 0.5 | 2.6×10¹¹ | 1.4×10¹¹ | 4.7×10¹⁰ (3F) |
| II 0.7 | – | – | 6.7×10¹⁰ (3F only) |
| III 2 | 5.2×10¹¹ | 4.2×10¹¹ | 7.4×10¹¹ |
| VII 0.1 / 0.3 | 2.8 / 3.0×10¹⁰ | 1.1 / 1.5×10¹⁰ (3F) | 1.1 / 1.5×10¹⁰ (3F) |
| VIII 0.1 / 0.3 | 3.4×10¹⁰ | 7.3×10⁹ / 1.2×10¹⁰ (3F) | 7.6×10⁹ / 1.2×10¹⁰ (3F) |
| IX 0.7 | – | – | – |

The SM column (1.1×10¹¹ for II, 3–4×10¹⁰ for VIII) agrees with Table 2. The grid values in Table 3 (3×10¹¹ and 10¹¹) do not; that difference is only grid coarseness.

**How large is the SUSY effect alone?** I compared η/M₁ at a fixed flavour regime:

| | II 0.3 | II 0.5 | VII 0.3 | VIII 0.1 | III 2 |
|---|---|---|---|---|---|
| 2F (SM vs tanβ = 5) | 1.65 | 2.0 | 1.35 | 1.22 | 1.25 |
| 3F (SM vs tanβ = 30) | 1.58 | – | 1.45 | 1.76 | 1.08 |

The SUSY effect on M₁,min is therefore about **1.1–2**. The factors of 3–6 in the MSSM columns (for example VIII: 3.4×10¹⁰ → 7×10⁹) come from 3F versus 2F. For III x = 2, tanβ = 30 is actually *worse* than the SM (7.4×10¹¹ versus 5.2×10¹¹), because 3F hurts there.

**Ordering pattern.** The claim holds for II, VII and VIII (x < 1) and for III (x > 1 only; x < 1 has the wrong sign in every column). For IX it fails: with the bug fixed there is no window at all. "II x = 0.7 works at tanβ = 30" is a three-flavour effect (SM 2BE3F also gives +6×10⁻¹⁰ at 10¹¹), not a SUSY one.

## Check 5: Proportionality of claims and caveats

**Washout regime.** The note's "K ≈ 50" is not accurate.

| | K₁ (SM, ULYSSES m*) | K₁ (MSSM, tanβ = 5) | K₂ |
|---|---|---|---|
| II, VII, VIII, IX (x < 1) | 16–18 | 23–25 | 42–75 |
| III x = 2 | 44 | 62 | 16 (SM), 23 (MSSM) |
| CSD(3) benchmark | 53 | | |

Total K₁ ≫ 1, which is what the sneutrino source treatment needs, so that part is fine. The flavoured K₁α can be small, though:
- II: K_e = K_τ ≈ 1.1;
- VII and IX: K_e = K_μ ≈ 1.0;
- VIII: K_μ ≈ 0.3.

These weakly washed-out flavours often dominate the final asymmetry. Examples: τ in II 2F gives +8.7×10⁻¹⁰ out of a 5.3×10⁻¹⁰ total, and μ in VIII 3F gives 6.5×10⁻⁹ out of 8.1×10⁻⁹. The literature "√2 in strong washout" rule therefore should not be invoked as the justification for these points. The BEs handle it, but the washout-normalisation systematic above applies.

**Gravitino.** The caveat is proportionate. The MSSM minima of about 7×10⁹ to 10¹¹ GeV remain well above the usual T_RH ≲ 10⁹–10¹⁰ GeV for m₃/₂ ~ 0.1–1 TeV. Note that the lowest MSSM values exist only through the 3F switch.

**Approximate treatment.** The limitations paragraph is honest, but three things should be added:
- the O(1) washout-normalisation systematic (×0.45–1.6);
- the use of sharp flavour thresholds;
- that no MSSM RG running of the light-neutrino parameters was done (relevant at tanβ = 30).

## Required corrections

1. **ULYSSES 2BE2F ε_ee omission.** Fix it locally: subclass `EtaB_2BE2F`, or replace `ulysses.etab2BE2F.fast_RHS` with a version using `(eps1mm+eps1ee)` and `(eps2mm+eps2ee)` in `rhs4` (see `/tmp/referee_susy/t2_scan.py`). Then re-run `susy/a5_susy.py` and the 2BE2F columns behind Table 2. Consequences:
   - Table 3 IX row becomes "– / – / –".
   - II x = 0.5 SM becomes 3×10¹¹.
   - VII x = 0.5 tanβ = 5 becomes 10¹¹.
   - VIII x = 0.3–0.7 tanβ = 5 becomes 3×10¹⁰ (x = 0.7 stays 10¹¹).
   - Table 2 IX row: replace with "viable only with thermal initial N abundance (2DME), x ≈ 0.7–0.8, M₁ ≳ 1–2×10¹¹; no window in 2DME-zero or in corrected 2BE2F".
   - Re-examine Table 2 note "II x ≈ 0.7 gives the wrong sign in 2BE2F". It is still negative after the fix, but 2.6× smaller.
   - Sections 4 and 4b bullets on IX: change to "IX is not viable except with thermal initial abundance".
   - Consider reporting the bug upstream.
2. **Section 4b "Mass bounds" bullet.** Replace with: "At fixed flavour regime, SUSY lowers M₁,min by a factor of about 1.1–2. Larger shifts in Table 3 (up to about 6 for VIII) come from the switch to three-flavour Boltzmann equations below (1+tan²β)10⁹ GeV, which is applied as a sharp threshold."
3. **m\*.** State "m*_MSSM = m*_ULYSSES √(g*_MSSM/g*_SM) sin²β = 1.46×10⁻³ sin²β eV (ULYSSES SM m* = 1.0×10⁻³ eV)". Do not claim 1.58×10⁻³ unless the SM default is also changed to 1.08×10⁻³.
4. **"K ≈ 50".** Replace with "K₁ ≈ 16–18 (SM) / 23–25 (MSSM) for x < 1 and about 44/62 for III x > 1. Flavour projections K₁α are as low as 0.3–1.1."
5. **Limitations.** Add the washout-normalisation systematic: "doubling the washout is the standard approximation; alternatives from 4/3 to 4 change η by ×0.45–1.6". Also add sharp flavour thresholds and no MSSM RG running.
6. **Table 3.** Quote exact minima (η ∝ M₁ within a regime), or at least flag that grid steps are a factor of 3 and that the SM column is grid-limited relative to Table 2. Mark which MSSM entries come from the 3F regime.
7. **Code (`susy_uls.run`).**
   - Assert `model in {'2BE2F','2BE3F'}` when `susy=True`, because `epsilon`/`epsilon*_reg` are unpatched.
   - Raise or warn when M₁ > (1+tan²β)10¹² instead of silently using 2F.
   - Fix the docstring "m* halved" wording so it is clear that the m* actually used is 0.73×10⁻³ sin²β eV.

What does not need correcting: the loop function, the 4/3 coefficient and its sign, v_u and the h rescaling, a_sph = 8/23, the g* dilution, the Ñ factor 2, the validation numbers (1.999, 2.000, exact SM ε match, 1.26), and the transcription of the JSON into Table 3.
