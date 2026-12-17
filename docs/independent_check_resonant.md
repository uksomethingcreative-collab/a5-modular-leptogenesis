# Independent AI re-derivation (separate session): resonant leptogenesis

*These checks were made by separate AI sessions that had not seen the original work. They are not peer review. Section references in this file refer to the note's numbering at the time; see CHANGELOG.md for the current numbering.*

Referee scripts (not committed): `/tmp/referee_res/mysolver.py` (independent solver), `t1.py`–`t11.py` (tests quoted below). ULYSSES 3.0.2 as installed. Branch `draft-v1.4`, files read: `docs/note.md` §4f, `code/a5_resonant.py`, `code/a5_resonant_window.py`, `data/a5_resonant.json`, `code/a5_lepto.py`, `code/a5_cases.py`, `code/a5_cases_extra.py`, `ulysses/ulsbase.py`, `ulysses/etab2RES{,sp,mix}.py`.

## Verdict

**The main results stand, but one statement about the solvers is wrong and several claims are overstated.**

- I found no coding bug of the 2BE2F kind in 2RESsp or 2RESmix. The ε argument order, the flavour labels and the projector order all match the `fast_RHS` signatures, and every ε that is passed in is used.
- An independent three-flavour Boltzmann solver, written from the Pilaftsis–Underwood formula, reproduces the sign of η_B for **all nine cases in both orderings** at M = 10⁶ GeV, d = 10⁻⁸. Its magnitude agrees with 2RESmix to within 2–8%. When I add ε_osc and spectators, it agrees with 2RESsp to within 1–5%. The ordering rule in the table is therefore correct as computed.
- **Factual error in the note.** 2RESsp is *not* "2RES-free". It uses `epsiloniaaRES`, which is ε_mix + ε_osc: exactly the CP asymmetry of the 2RES solver that ULYSSES flags as buggy. 2RES and 2RESmix are line-for-line identical except for this ε_osc term. So 2RESsp is "2RES plus spectators". The "up to 1.7×" difference between the solvers is almost entirely the ε_osc doubling (×2 for d ≫ Γ/M) times a spectator factor of about 0.8. It is not two independent treatments agreeing.
- **The single-sign result is structural, not a numerical finding.** With the regulated PU ε, the sign of every ε_iα is fixed by sign(M_i − M_j) times an M- and d-independent coupling combination, and K_α does not depend on M. η_B is therefore odd under swapping the ordering, and within the classical treatment its sign cannot change with M or d. The 20-point consistency is a sanity check, not 20 pieces of evidence.
- **The II and IX flavour-driven claim is verified, but it is fragile.** It holds only in the three-flavour regime (T ≲ 10⁹ GeV). In a two-flavour (τ, e+μ) or one-flavour treatment, II and IX flip sign. The "8/9 agree with hierarchical" match for II therefore comes from different physics in the two regimes. "The ordering is a property of each model, not of the scale" is overstated for II and IX.
- The low-mass (10³ GeV) claims hold qualitatively. Stopping at sphaleron freeze-out changes η_B by a factor of 0.93–1.28 and never changes the sign. They should still be worded more cautiously.

## Check 1: the resonant CP asymmetry in ULYSSES

**Formula.** `epsiloniaaRESmix(a,i,j)` computes

ε_iα = −Im[h*_{αi} h_{αj} (h†h)_ij + (M_i/M_j) h*_{αi} h_{αj} (h†h)_ji] / [(h†h)_ii (h†h)_jj] × (M_i² − M_j²) M_i Γ_j / [(M_i² − M_j²)² + M_i² Γ_j²]

with Γ_j = (h†h)_jj M_j/8π. This is the Pilaftsis–Underwood ε (hep-ph/0309342, hep-ph/0506107) with the PU regulator M_i²Γ_j², times −1. `epsiloniaaRES` adds f_osc with the Dev–Millington–Pilaftsis–Teresi regulator (M_i² − M_j²)² + (M_iΓ_i + M_jΓ_j)² det[Re h†h]/((h†h)_ii(h†h)_jj), which matches arXiv:1404.1003.

**Sign.** The overall minus is ULYSSES's convention: its ε is the source of N_αα = B/3 − L_α, with η_B = +0.013 Σ N_αα. I checked this numerically against ULYSSES's own hierarchical `epsilon1ab(a,a)`, whose sign convention the project validated with the LS benchmark. At d = 10⁻³ the two agree flavour by flavour to better than 0.1% (case I: [1.506, −17.22, 38.15]×10⁻¹⁰ resonant vs [1.505, −17.22, 38.16]×10⁻¹⁰ hierarchical; same for II and IX). At d = 0.1 they agree to about 5%, the difference being the vertex term. `epsiloniaaRES` gives exactly twice these values (ε_osc = ε_mix for d ≫ Γ/M).

**Index and argument order.** I checked these in both files.
- `_ETA = [eps(2,1,0), eps(1,1,0), eps(0,1,0), eps(2,0,1), eps(1,0,1), eps(0,0,1)]` is unpacked as `eps2tt, eps2mm, eps2ee, eps1tt, eps1mm, eps1ee`. Here a = 2/1/0 is τ/μ/e (the `hterm` docstring says 0 = e), and i = 1 is N₂. Correct.
- These six are passed to `fast_RHS(y0, eps2tt, eps2mm, eps2ee, eps1tt, eps1mm, eps1ee, C, d1, d2, w1, w2, n1eq, n2eq)` in the same order. Correct.
- `_C = [c1a(2), c1a(1), c1a(0), c2a(2), …]` is unpacked as `c1t, c1m, c1e, c2t, …`. Correct.
- The state vector is (N1, N2, Ntt, Nmm, Nee), with `flavourindices = [2, 3, 4]`. Correct.
- Every ε and projector enters the equation for its own flavour, and nothing is passed in and then ignored.
- The 2RESsp spectator rows (C^ℓ_αβ + C^Φ_β) have the right flavour indices.
- Tightening the 2RESsp ODE tolerance (it uses the odeintw default) to atol 10⁻¹⁴ leaves η_B unchanged to 5 digits (`t3.py`).

**Why 2RES is flagged.** `diff etab2RES.py etab2RESmix.py` shows that the two differ **only** in calling `epsiloniaaRES` (mix + osc) instead of `epsiloniaaRESmix`. `diff etab2RES.py etab2RESsp.py` shows that 2RESsp differs from 2RES only by the spectator factors (and a looser atol). The source gives no reason for the "# Buggy" comment. The only physics difference between the flagged solver and the unflagged 2RESmix is the ε_osc term, so the flag most plausibly concerns ε_osc. Adding ε_osc to ε_mix in classical Boltzmann equations is known to be contested, because it double-counts in some regimes. **2RESsp inherits whatever the problem is.** Numerically, 2RES runs without trouble and matches my own mix + osc, no-spectator solver (case II: 1.495×10⁻⁷ vs 1.540×10⁻⁷). So it is not a crash or an indexing bug. 2RESmix is the cleaner treatment. 2RESsp should be described as an ε_mix + ε_osc upper variant.

## Check 2: independent recomputation of the sign

`mysolver.py` implements the following from scratch, without ULYSSES code:
- the PU ε_iα in the physical lepton-asymmetry convention;
- the equations for Δ_α = B/3 − L_α, with source −ε_iα D_i (N_i − N_i^eq) and washout W_i P_iα Δ_α;
- D_i and W_i from Bessel functions;
- m* computed (1.07×10⁻¹² GeV);
- zero initial N abundance, LSODA with rtol 10⁻⁸, and η_B = 0.01277 Σ Δ_α.

h comes from `a5_lepto.h_matrix`. Results at M = 10⁶ GeV, d = 10⁻⁸ (`t2.py`):

| Case | Ordering | mine (no spectators) | ULYSSES 2RESmix | mine/mix | 2RESsp |
|---|---|---|---|---|---|
| I | sol lighter / atm lighter | −1.24e-7 / +1.24e-7 | −1.18e-7 / +1.18e-7 | 1.05 | ∓1.88e-7 |
| II | sol / atm | +7.70e-8 / −7.70e-8 | +7.47e-8 / −7.47e-8 | 1.03 | ±1.25e-7 |
| III | sol / atm | −6.15e-8 / +6.15e-8 | −5.72e-8 / +5.72e-8 | 1.08 | ∓9.15e-8 |
| IV | sol / atm | −8.32e-8 / +8.32e-8 | −7.86e-8 / +7.86e-8 | 1.06 | ∓1.27e-7 |
| V | sol / atm | +1.23e-7 / −1.23e-7 | +1.17e-7 / −1.17e-7 | 1.05 | ±1.86e-7 |
| VI | sol / atm | +8.32e-8 / −8.32e-8 | +7.86e-8 / −7.86e-8 | 1.06 | ±1.27e-7 |
| VII | sol / atm | +6.14e-8 / −6.14e-8 | +5.71e-8 / −5.71e-8 | 1.08 | ±9.14e-8 |
| VIII | sol / atm | +2.92e-7 / −2.92e-7 | +2.74e-7 / −2.74e-7 | 1.06 | ±4.58e-7 |
| IX | sol / atm | −7.79e-8 / +7.79e-8 | −7.56e-8 / +7.56e-8 | 1.03 | ∓1.26e-7 |

The signs agree in 18 of 18 runs. With ε_osc and spectators (442/711, −32/711, 16/79) added, my solver reproduces 2RESsp to a ratio of 0.98–1.05 at M = 10³ and 10⁶ GeV and d = 10⁻⁸ to 10⁻¹⁴ (`t4.py`). My spectator-only variant (ε_mix only) gives 0.8× my no-spectator result. So spectators *reduce* η_B, and the 2RESsp excess over 2RESmix comes from ε_osc.

**Is the 8/9 agreement with the hierarchical results real?** As a statement of what the codes give, yes. The resonant signs are right, and the hierarchical orderings quoted in Tables 2 and 4 are as stated. Physically, the agreement is expected for the seven cases that follow the total asymmetry: the resonant self-energy term and the hierarchical asymmetry near x ~ 1–10 share the same Im[(h†h)₁₂²] structure. For II, the agreement does **not** come from a common mechanism. See Check 5.

## Check 3: the lower end of the d window

Γ/M from `t7.py`, for the lighter and heavier state in the matter-making ordering:
- M = 10³ GeV: 1.7×10⁻¹⁴ to 7.2×10⁻¹⁴;
- M = 10⁴ GeV: 1.7×10⁻¹³ to 7.2×10⁻¹³;
- M = 10⁶ GeV: 1.7×10⁻¹¹ to 7.2×10⁻¹¹;
- M = 10⁸ GeV: 1.7×10⁻⁹ to 7.2×10⁻⁹.

The main scan therefore includes points with d ≪ Γ/M: d = 10⁻¹² at 10⁶ GeV, and d = 10⁻¹² and 10⁻¹⁰ at 10⁸ GeV. These count towards "20 points, single sign".

**The regulator.** The PU regulator behaves as it should mathematically. ε_mix ∝ x/(1 + x²) with x ≈ 2dM/Γ_j. It peaks at d ≈ Γ/2M and falls linearly for smaller d (η_B ∝ d), so it never changes sign. The η_B maximum sits at d/(Γ/M) ≈ 0.25: about 2.5×10⁻⁵ for case I at 10⁶ GeV.

For d ≲ Γ/M the result depends on the regulator (case I, M = 10⁶ GeV):

| d/(Γ/M) | PU-mix | mix + osc | (M_iΓ_i − M_jΓ_j)² regulator |
|---|---|---|---|
| 25 | 1.24e-6 | 2.49e-6 | 1.24e-6 |
| 0.25 | 2.46e-5 | 3.40e-5 | 2.05e-5 |
| 0.0025 | 4.6e-7 | 5.7e-7 | 2.5e-7 |

The spread is about 2×, with the sign unchanged. In this regime the classical treatment is not reliable. N₁–N₂ coherence, flavour coherence and thermal mass splittings matter: the thermal splitting is of order (h†h)T²/M, which is comparable to Γ at T ~ M. The upper limits on d quoted in the note all lie at d/(Γ/M) ~ 10⁴–10⁵, where the regulator does not matter. They are robust against this issue.

The scan never reaches a lower edge of the window. At 10⁶ GeV, η_B is still 4×10⁻⁸ at d = 10⁻¹⁴. The lower edge would lie at d ~ 10⁻¹⁶, deep in the non-classical regime. The note should say that the lower edge is not determined, rather than imply that any d below the upper limit works.

## Check 4: validity at low mass (M ~ 10³ GeV)

**Integration range.** ULYSSES integrates z = M/T from 10⁻³ to **z_max = 1000** (the default) and converts with a fixed `normfact` = 0.013 ≈ (28/79)/27. There is no sphaleron freeze-out. At M = 10³ GeV, freeze-out (T ≈ 131.7 GeV) is at z ≈ 7.6. Asymmetry generated or washed out after that point should not be converted.

**Effect of stopping at freeze-out.** I stopped my solver at z = M/131.7 (`t6.py`):
- M = 10³ GeV, d = 10⁻⁹:
  - I, IV, V, VI, VIII: η_B ×1.14–1.16;
  - III, VII: ×1.28;
  - II, IX: ×0.93. The weakly washed-out electron asymmetry is still growing at z = 7.6.
- M = 10⁴ GeV: ×1.00 (z_sph = 76).
- The sign never changes. The d upper limits at 10³ GeV move by the same factors (η_B ∝ 1/d).

**Not included at 10³ GeV.** These are additional O(10–100%) effects:
- B/(B−L) = 12/37 rather than 28/79 below the crossover;
- ΔL = 1 scatterings with top quarks and gauge bosons. Rescaling every K by ×2 halves η_B; rescaling by ×½ changes it by ×0.7 for II and IX and ×2.8 for III and VII;
- thermal masses, and N decays in the Higgs phase.

**Spectator coefficients.** The 2RESsp coefficients (442/711, −32/711, 16/79; hep-ph/0601084) are for the regime where all SM Yukawa interactions are in equilibrium. Strictly, that holds only at the low end of this mass range, not at M = 10⁶–10⁸ GeV. This is a ~20% effect on η_B.

**Conclusion.** The 10³ GeV statements hold qualitatively (sign, and d ≲ 10⁻⁹ to within a factor of about 1.3). They should be presented as order-of-magnitude statements, with an explicit note that the solver ignores sphaleron freeze-out.

## Check 5: the flavour-driven claim for II and IX

Per-flavour final asymmetries from my solver at M = 10⁶ GeV, d = 10⁻⁸, matter-making ordering (`t5.py`):

| Case | Σε (physical) | ε_e/Σε | K_e, K_μ, K_τ | η_e, η_μ, η_τ (×10⁻⁸) | η_B | one-flavour sign |
|---|---|---|---|---|---|---|
| II | +6.1e-4 | −0.20 | 3.3, 26.9, 25.2 | +14.0, −9.9, +3.6 | +7.7e-8 | − |
| IX | +6.0e-4 | −0.21 | 3.3, 25.2, 26.9 | +14.0, +3.6, −9.9 | +7.8e-8 | − |
| I | −1.0e-3 | +0.07 | 3.5, 22.6, 30.4 | +7.5, −8.8, +13.7 | +1.2e-7 | + |
| III | −1.0e-3 | −0.03 | 3.3, 26.9, 25.9 | −3.6, +2.7, +7.1 | +6.2e-8 | + |

The other cases are like I. For II and IX, the total ε has the "wrong" sign. The electron ε is only about 20% of the total and has the opposite sign, but K_e is about 8× smaller than K_μ and K_τ. The electron then wins by |η_e|/|η_μ + η_τ| ≈ 2.2. **The claim is verified.**

How robust is it (`t8.py`, `t9.py`, `t10.py`)?
- **Holds:**
  - spectators (II: e/(μ+τ) ratio 1.5, still matter);
  - ε_osc added (2.2);
  - thermal initial abundance (2.7);
  - K ×0.5 (1.4), ×2 (2.3) and ×4 (2.1);
  - sphaleron stop at 10³ GeV (η_B ×0.93).
- **Fails:**
  - **K ×0.25** (ratio 0.49): the sign flips for both II and IX;
  - **two-flavour (τ, e+μ) treatment**: II −4.1×10⁻⁸, IX −5.7×10⁻⁸, so the sign flips;
  - **one-flavour treatment**: flips.

  All other cases keep their sign in all three flavour treatments.
- **Input perturbations** (ad hoc: η ± 0.02, r ± 2%, alignment entries ±1% in modulus and ±0.02 rad in phase; not constrained to refit the oscillation data):
  - II and IX make matter in 37/40 points. Every failure coincides with ε_e changing sign.
  - I and IV–VIII make matter in 40/40. III makes matter in 40/40, with ε_e flipping once without changing the result.

Consequences:
1. The resonant results for II and IX hold **only** where three flavours are resolved (T ≲ 10⁹ GeV), and they rest on a small, cancellation-prone ε_e.
2. The hierarchical II result (M₁ ~ 10¹¹ GeV, two-flavour regime) picks the same ordering for a *different* reason. If the resonant regime were pushed above ~10⁹ GeV, II and IX would prefer the opposite ordering. So for these two cases, the ordering is *not* scale-independent.

## Check 6: other overstatements

- "the two solvers agree on the sign at every point (their magnitudes differ by up to about 1.7×)": they share the ε numerator, the washout and the conversion. Their difference is ε_osc (×2) times spectators (×0.8). Agreement on sign is guaranteed by construction. I checked the data: the ratio 2RESsp/2RESmix is 0.94–1.68.
- "The ordering is a property of each model, not of the scale": not true for II and IX (Check 5).
- "Γ/M ≈ 10⁻¹⁴–10⁻¹¹": correct for M = 10³–10⁶ GeV (more precisely 1.7×10⁻¹⁴ to 7×10⁻¹¹). The 10⁸ GeV scan points have Γ/M ~ 10⁻⁹, above two of the scanned d values.
- "The upper limit on d grows roughly in proportion to M": correct. It is exact in this treatment, because ε ∝ (Γ/M)/d ∝ M/d and K does not depend on M. Except at 10³ GeV, the whole scan is a function of the single variable d/(Γ/M).
- The note does not say that the lower edge of the d window was not found, or that it would lie in the non-classical regime.

## Required corrections (exact replacement text for docs/note.md §4f)

**1.** Replace the Setup bullet

> - Solvers: ULYSSES 2RESsp (with low-temperature spectator effects) and 2RESmix. ULYSSES's own `__init__` flags the plain 2RES solver as buggy, so it is not used.

with

> - Solvers: ULYSSES 2RESmix (Pilaftsis–Underwood ε_mix, no spectators) and 2RESsp. 2RESsp uses ε_mix + ε_osc (the CP asymmetry of the 2RES solver, which ULYSSES's `__init__` flags as buggy without giving a reason) plus low-temperature spectator factors. It is therefore not independent of 2RES, and we treat it as an upper variant. 2RESmix is our reference. An independent referee solver (decays and inverse decays, three flavours, PU ε) reproduces 2RESmix to within 8%, and 2RESsp to within 5% once ε_osc and spectators are added (docs/independent_check_resonant.md).

**2.** Replace the first sentence of **Results**

> Each ordering gives a single sign at every one of its 20 scan points, and the two solvers agree on the sign at every point (their magnitudes differ by up to about 1.7×).

with

> Each ordering gives a single sign at every one of its 20 scan points, and the two solvers agree on the sign at every point. This is expected by construction: with the regulated ε, every flavoured asymmetry is proportional to sign(ΔM) times a coupling combination that depends on neither M nor d, and the washout parameters do not depend on M. Swapping the ordering simply reverses the sign of η_B. The two solvers differ in magnitude by up to 1.7×, almost entirely from the ε_osc term in 2RESsp (×2 for d ≫ Γ/M), partly offset by its spectator factors (×≈0.8).

**3.** Replace

> So for eight of the nine cases, the required ordering is the same in the hierarchical regime (M₁ ~ 10¹⁰–10¹² GeV) and the resonant regime (M down to ~TeV). The ordering is a property of each model, not of the scale.

with

> So for eight of the nine cases, the required ordering is the same in the hierarchical regime (M₁ ~ 10¹⁰–10¹² GeV) and the resonant regime (M down to ~TeV). For I and III–VIII, the same coupling combination sets the sign in both regimes, so the ordering is a property of the model. For II the agreement is partly coincidental: its resonant sign is set by the electron flavour, which is resolved only below ~10⁹ GeV. In a two-flavour or one-flavour treatment, the resonant sign of II and IX reverses.

**4.** Replace the second bullet of "How the sign is set"

> - For II and IX, the total has the opposite sign. The result is driven by the electron flavour, which carries a smaller asymmetry but is much more weakly washed out (|h_e|² is about 7× smaller than |h_μ|², |h_τ|²). These two cases are therefore flavour-driven, and more sensitive to the washout treatment.

with

> - For II and IX, the total has the opposite sign. The result is driven by the electron flavour. Its CP asymmetry is only about 20% of the total, and of opposite sign, but it is about 8× less washed out (K_e ≈ 3 vs K_μ, K_τ ≈ 25). The electron then wins by a factor of about 2.2 at the end. This survives spectators, ε_osc, thermal initial abundance and a factor of 2 either way in all washout rates. It fails if the washout is 4× weaker, in any two-flavour or one-flavour treatment, and in about 10% of small (1–2%) perturbations of the model inputs, where ε_e changes sign. The II and IX results are therefore the least robust in this section.

**5.** Replace the paragraph beginning "The upper limit on d grows roughly in proportion to M." up to "We do not provide one." with

> The upper limit on d grows in proportion to M. In this treatment ε ∝ (Γ/M)/d and the washout does not depend on M, so the results depend only on d/(Γ/M). The decay widths are Γ/M ≈ 2×10⁻¹⁴–7×10⁻¹¹ for M = 10³–10⁶ GeV (≈ 2–7×10⁻⁹ at 10⁸ GeV). The quoted upper limits lie at d/(Γ/M) ~ 10⁴–10⁵, where the regulated asymmetry is reliable. We did not find a lower edge of the window. η_B peaks at d ≈ 0.25 Γ/M and falls only linearly below it, so the lower edge lies at d ≪ Γ/M, where the classical treatment does not apply (different regulators differ there by about 2×). Such a degeneracy needs a reason: in these modular models the two heavy-neutrino masses come from separate singlet mass terms, so a degenerate pair would need an extra symmetry or a coincidence. We do not provide one.

**6.** Replace the third Limitations bullet

> - At M ~ TeV, sphaleron decoupling near 130 GeV matters. 2RESsp includes low-temperature spectator factors but not a full electroweak-crossover treatment.

with

> - At M ~ TeV, sphaleron decoupling near 130 GeV matters. ULYSSES integrates to z = 1000 and converts with a fixed factor of 28/79, ignoring sphaleron freeze-out. Stopping at z = M/131.7 GeV changes η_B at M = 10³ GeV by ×0.93 (II, IX) to ×1.28 (III, VII), without changing any sign. Effects that are also not included at TeV: the broken-phase conversion factor (12/37), ΔL = 1 scatterings, and thermal masses. The 10³ GeV limits on d should be read as accurate to a factor of about 2. The 2RESsp spectator factors assume all SM Yukawa interactions are in equilibrium, which is not true at the upper end of the scanned masses.

**7.** In the Limitations, after the first bullet, add

> - The scan points with d < Γ/M (d = 10⁻¹² at 10⁶ GeV; d = 10⁻¹² and 10⁻¹⁰ at 10⁸ GeV) lie outside the regime where the classical treatment is valid. They are kept only to show that the sign does not change.
