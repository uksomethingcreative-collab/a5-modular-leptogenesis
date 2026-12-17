# Independent AI re-derivation (separate session): density-matrix solver

*This check was made by a separate AI session. It is not peer review.*

**Scope.** I checked ULYSSES 3.0.2 `EtaB_2DME` (`ulysses/etab2DME.py` plus its helpers in `ulsbase.py`) against a density-matrix solver I wrote myself. I wrote my solver first, from the literature, before I opened `etab2DME.py`. I read `ulsbase.py` only for its global constants (v, m*, g*, M_P) and for D, W and N_eq. Scripts are in `/tmp/dme_check/`:
- `mydme.py`: my solver
- `pts.py`: the test points
- `run_all.py`: the comparison (output in `results.json`)
- `t2.py`: the run with the width coefficients matched
- `mutants.py`: deliberately broken variants
- `t3.py`: the three-flavour limit and the sign-flip scan

## 1. My solver (written before reading etab2DME.py)

The equations follow Blanchet, Di Bari, Jones & Marzola (arXiv:1112.4528) and Moffat, Pascoli & Turner (arXiv:1804.05066). Here z = M₁/T and M₁ is the lighter heavy neutrino.

- dN_i/dz = −D_i (N_i − N_i^eq), for i = 1, 2.
- dn/dz = Σ_i [ ε^(i) D_i (N_i − N_i^eq) − ½ W_i {P^(i), n} ] − (Γ_τ/Hz)[I_τ,[I_τ,n]] − (Γ_μ/Hz)[I_μ,[I_μ,n]].

**Definitions**
- P^(i)_αβ = h_αi h*_βi / (h†h)_ii.
- ε^(i)_αβ = 3/(32π (h†h)_ii) Σ_{j≠i} { i[h_αi h*_βj (h†h)_ji − h*_βi h_αj (h†h)_ij] ξ(x_j)/√x_j + (2i/3)/(x_j−1) [h_αi h*_βj (h†h)_ij − h*_βi h_αj (h†h)_ji] }.
  - Here ξ(x) = (2/3) x [(1+x) ln((1+x)/x) − (2−x)/(1−x)] and x_j = M_j²/M_i².
  - I checked numerically that ε is Hermitian.
  - Its diagonal equals the Di Bari scalar formula, which is −ε(Covi–Roulet–Vissani). That is the convention docs/independent_check.md established for ULYSSES (positive EtaB means baryons).
- N_eq = (3/8) z_i² K₂(z_i), D_i = K_i r_i² z K₁(z_i)/K₂(z_i) and W_i = (K_i r_i/4) z_i³ K₁(z_i), with z_i = r_i z and r_i = M_i/M₁.
- K_i = (h†h)_ii v²/(M_i m*), with v = 174 GeV and m* = 10⁻³ eV (the ULYSSES defaults).
- Γ_α/(Hz) = 8×10⁻³ y_α² M₁/H(M₁), which does not depend on z. Here y_α = m_α/v, g* = 106.75 and M_P = 1.22×10¹⁹ GeV.
- η_B = 0.013 Tr n.
- Initial conditions: n = 0, with N_i = 0 (zero start) or N_i = N_i^eq(z_min) (thermal start), at z_min = 10⁻³.

**Numerics.** I used Radau with rtol = 10⁻⁹. Tightening to rtol = 10⁻¹¹ with z_min = 10⁻⁴ changes no result in its 5th digit.

**Yukawas.** These come from the repo's `basis`/`h_matrix`, with the lighter neutrino in column 0. ULYSSES was called exactly as in `preflight/fit_region.py`, with `etaB()`: `which_param='manual'`, M₃ = 10¹⁸·⁵ and m = −30.

## 2. Comparison

| Case | x | M₁ (GeV) | start | ULYSSES 2DME | mine | ratio | ratio with ULYSSES's rounded widths |
|---|---|---|---|---|---|---|---|
| II | 1/10 | 2e11 | zero | −1.588e-10 | −1.577e-10 | 1.0070 | 0.99995 |
| II | 1/5 | 2e11 | zero | +1.072e-9 | +1.072e-9 | 0.9993 | 1.00000 |
| II | 1/3 | 2e11 | zero | +1.105e-9 | +1.106e-9 | 0.9991 | 1.00000 |
| II | 1/2 | 2e11 | zero | +8.333e-10 | +8.344e-10 | 0.9988 | 1.00000 |
| II | 1/10 | 2e11 | thermal | +1.386e-9 | +1.387e-9 | 0.9991 | 1.00000 |
| II | 1/5 | 2e11 | thermal | +1.592e-9 | +1.593e-9 | 0.9992 | 1.00000 |
| II | 1/3 | 2e11 | thermal | +1.537e-9 | +1.538e-9 | 0.9993 | 1.00000 |
| II | 1/2 | 2e11 | thermal | +1.309e-9 | +1.309e-9 | 0.9995 | 0.99999 |
| VII | 1/10 | 1e11 | zero | +2.675e-9 | +2.676e-9 | 0.9999 | 1.00000 |
| VII | 1/10 | 1e11 | thermal | +2.300e-9 | +2.301e-9 | 0.9995 | 1.00000 |
| VIII | 1/10 | 1e11 | zero | +2.940e-9 | +2.940e-9 | 1.0000 | 1.00000 |
| III | 10 | 1e12 | zero | +3.745e-9 | +3.744e-9 | 1.0003 | 1.00000 |
| I | 10 | 1e12 | zero | +2.401e-9 | +2.399e-9 | 1.0010 | 1.00000 |
| IX | 0.75 | 3e11 | thermal | +1.340e-9 | +1.341e-9 | 0.9996 | 0.99999 |

**Agreement.** The sign agrees everywhere. The magnitude agrees to ≤ 0.1%, except 0.7% at the near-cancellation point II x = 1/10 from zero.

**Cause of the residual.** ULYSSES hard-codes Γ_τ/(Hz) = 485×10⁻¹⁰ M_P/M₁ and Γ_μ/(Hz) = 1.7×10⁻¹⁰ M_P/M₁. These are rounded versions of the same formula; mine evaluates to 486.4×10⁻¹⁰ and 1.720×10⁻¹⁰. With ULYSSES's coefficients put into my solver, every point agrees to ≤ 5×10⁻⁵, which is the ODE tolerance.

**The comparison is discriminating.** I deliberately broke my solver in several ways (`mutants.py`; ratios are relative to ULYSSES). Each change below would have been detected at the 10⁻⁵ level:
- Conjugating the off-diagonal ε, or transposing P: ratios −1.2 to 11.7.
- Dropping the off-diagonal ε: ratios −7.4 to 2.8.
- Dropping ε_ee: ratios −1.6 to 6.1.
- Dropping the ½ in the anticommutator: ratios −0.06 to 0.8.
- Dropping the N₂ washout: ratios −7.4 to 3.3.
- Halving Γ_τ: ratios 0.72 to 2.7.
- Dropping ε^(2): changes of 0.2–16%.
- Dropping the μ decoherence: changes of 0.3–12%.

(Conjugating ε and P together is a pure convention, n → nᵀ, and leaves Tr n unchanged.)

**Three-flavour limit.** With both decoherence rates multiplied by 10⁴, my solver reproduces ULYSSES `2BE3F` to within 0.2–0.4% for VII and II, and to within 6% for III at 10¹² GeV.

## 3. Line-by-line reading of etab2DME.py

- **Source.** `eps1tm = epsilon1ab(2,1)` is ε_τμ, entering the equation for N_τμ. In `ulsbase.epsilon1ab`/`epsilon2ab`, the ε_ab formula is identical to mine term by term: the same index order, the same conjugates, f1 = ξ and f2 = (2/3)/(x−1). The third and fourth terms (N₃) vanish for a zero third column. The diagonal entries are passed as real parts. ε_ee appears in the N_ee equation for both N₁ and N₂, so the 2BE2F-type omission is absent here.
- **Washout.** `c1a(a) = h_a1/√(h†h)_11`, so P_ab = c_a c_b*. I expanded {P,n}_αβ for all six independent components (ττ, μμ, ee, τμ, τe, μe), including the n_μτ = n_τμ* and n_eμ = n_μe* substitutions. Every term is present, with the right conjugation and the factor ½. N₂ washout uses the c2 coefficients, W2 and D2.
- **Decoherence.** [I_τ,[I_τ,n]] gives n_τμ and n_τe. [I_μ,[I_μ,n]] gives n_τμ and n_μe. The code has τμ: −(Γ_τ+Γ_μ), τe: −Γ_τ and μe: −Γ_μ, which is correct. The diagonals have no damping, also correct.
- **Rates.** D1, D2, W1, W2, N1Eq and N2Eq agree with my expressions. K_i = (h†h)_ii v²/(M_i m*).
- **Initial conditions.** n = 0 always. N_i = `initial_abundance` × N_i^eq(z_min). Correct for both zero and thermal starts.
- **Output.** η_B = 0.013 × (N_ττ + N_μμ + N_ee) at z = 1000 (`setEvolData`). Correct.
- **Minor, harmless at defaults.** The widths are numeric constants. They do not follow the `vev` or `gstar` keyword arguments, or user-supplied lepton masses; only M_P enters. Two related points are conventions shared with the rest of ULYSSES, not bugs:
  - m* = 10⁻³ eV is fixed independently of g* and M_P; the consistent value would be 1.08×10⁻³ eV.
  - The model has no ΔL = 1 scatterings, thermal masses or spectator effects.

**Verdict: I found no bug in `EtaB_2DME`.** The RHS, signs, factors of ½, the anticommutator and commutator structure, the decoherence coefficients, the initial conditions and the conversion to η_B are all correct. My independent implementation agrees with it to the ODE tolerance.

## 4. Consequences for docs/note.md

No conclusion in the headline table or Table 2 changes. The 2DME inputs are confirmed:
- **II:**
  - x = 1/5, 1/3 and 1/2 at 2×10¹¹ GeV give +0.83 to +1.6×10⁻⁹ from both zero and thermal starts.
  - x = 1/10 from zero gives the wrong sign (−1.6×10⁻¹⁰), but +1.4×10⁻⁹ from a thermal start.
  - The zero-start sign flip lies at x ≈ 0.11. With Γ_τ and Γ_μ scaled by 0.6–1.5, it moves only within x ≈ 0.10–0.12.
  - η_B from zero reaches 6.1×10⁻¹⁰ at x ≈ 0.15.
  - So "for x ≲ 1/10 the wrong sign" and the lower window edge "1/5 ≲ x" stand. The edge could be quoted as ≈ 1/7 at 2×10¹¹ GeV.
- **VII and VIII** at x = 1/10 and 10¹¹ GeV: +2.3 to +2.9×10⁻⁹. Viable.
- **III and I** at x = 10 and 10¹² GeV: +3.7×10⁻⁹ and +2.4×10⁻⁹.
- **IX** at x = 0.75 and 3×10¹¹ GeV, thermal start: +1.3×10⁻⁹. Viable.

This check covers 2DME only. The 2BE2F column of Table 2, with the Section 9.1 fix, was not re-examined here.
