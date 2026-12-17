# Independent AI re-derivation (separate session): radiative resonant leptogenesis

*These checks were made by separate AI sessions that had not seen the original work. They are not peer review. Section references in this file refer to the note's numbering at the time; see CHANGELOG.md for the current numbering.*

Referee scripts (not committed) are in `/tmp/referee_rad/`:
- `mine.py`: analytic leading-order RGE solved for δ = M − M₀·1 directly, my own 2×2 Takagi, and my own three-flavour resonant Boltzmann solver;
- `fullrge.py`: full one-loop running, with coupled gauge, y_t, y_b and y_τ, the flavour-blind terms and the h h†h term;
- `t1.py`–`t7.py`: the tests quoted below.

Files read: note §4d, §4f and §4g; `radiative/*.py` and `*_output.txt`; `code/a5_lepto.py`, `code/a5_cases*.py`; ULYSSES `etab2RESmix.py` and `ulsbase.py`.

## Verdict

**The mechanism, the sign pattern and the MSSM numbers are reproduced. Three statements need correcting, and the conclusions are worded more strongly than the evidence supports.**

- The RGEs are right in the code's convention, the rotation into the mass basis is right, and the CP effect is exactly the y_τ effect: η_B → 0 when y_τ → 0.
- Independent recomputation agrees for all nine cases at MSSM tan β = 30, M₀ = 10⁶ GeV. The signs match in 9/9 cases, and the magnitudes match to 4 digits with my RGE + diagonalisation, both with ULYSSES and with my own solver.
- **The SM numbers at M₀ = 10⁴ GeV are float round-off, not physics.** The code diagonalises M₀·1 + δ with δ/M₀ ~ 10⁻¹¹. The correct SM maximum is |η_B| = 7.4×10⁻¹¹ (VIII), not 1.6×10⁻¹⁰. The SM still fails.
- **The exclusion of II and IX is fragile, as in §4f.** Their total CP asymmetry has the matter-making sign; the electron flavour reverses it. In a one-flavour treatment, or with washout 4× weaker, they make matter. Only VI is excluded robustly.
- **IV's sign is not robust.** It flips in 8 of 40 random ±2% perturbations of the model inputs.
- Full running (coupled y_τ and flavour-blind terms) lowers η_B by 22% at tan β = 10. The minimum tan β values rise by about 10–15%.
- Calling this a "self-contained scenario" and a "sharp prediction" overstates it. The degeneracy symmetry is not constructed, and two of the three exclusions depend on flavour-washout details.

## Check 1: RGEs

**Conventions.** Antusch–Kersten–Lindner–Ratz (hep-ph/0203233) use Y_ν (N×ℓ) and −L ⊃ ν̄_R Y_ν ℓ φ̃.
- SM: 16π² β_M = (Y_νY_ν†)M + M(Y_νY_ν†)ᵀ, and 16π² β_Yν = Y_ν[(3/2)Y_ν†Y_ν − (3/2)Y_e†Y_e] + α_ν Y_ν.
- MSSM: β_M is twice the SM form, and 16π² β_Yν = Y_ν[3Y_ν†Y_ν + Y_e†Y_e] + [3Tr Y_u†Y_u + Tr Y_ν†Y_ν − (3/5)g₁² − 3g₂²] Y_ν.

**Translation to the code's h = Y_νᵀ.**
- Y_νY_ν† = hᵀh* = (h†h)*, so 16π² dM/dt = c_M[(h†h)*M + M(h†h)] with c_M = 1 (SM) and 2 (MSSM). **Correct.**
- (Y_ν Y_e†Y_e)ᵀ = diag(y_e², y_μ², y_τ²) h, so the term is C y_τ² P_τ h with C = −3/2 (SM) and +1 (MSSM). **Correct.**
- (Y_ν Y_ν†Y_ν)ᵀ = h h†h. This is the dropped term, with coefficient 3/2 (SM) or 3 (MSSM).

**Is the sign convention invariant?** The project feeds ULYSSES h* (the conj convention). The equations above are unchanged under h → h* at this order, because M ∝ 1 is real. So the sign of the running is not convention-dependent.

**Dropped terms.**
- *h h†h.* It shifts h†h by ∝ (h†h)², which is relatively O(|h|²/y_τ²) ≲ 10⁻⁵ against the y_τ term, even in the CP-odd combination. Including it explicitly (`t4.py`) changes η_B by < 10⁻⁴ relative in the SM and in the MSSM at tan β = 10, 30 and 50.
- *Flavour-blind terms.* They do not create CP on their own. They do reweight ∫Re(h†h)dt against Re(h†h)(M₀), which changes the magnitude but not the sign: the τ-row factor is monotonic in t.
- With the flavour-blind terms and coupled y_τ included (`t4.py`, fit at low scale), η_B changes relative to the code by:
  - ×0.78 at tan β = 10;
  - ×0.85 at tan β = 30;
  - ×1.08 at tan β = 50;
  - ×1.05 in the SM.

## Check 2: The CP mechanism

**Why the asymmetry vanishes without y_τ.** At first order, M(M₀) = M₀·1 − (c_M M₀/16π²)∫2Re(h†h)dt. Without y_τ, h does not run apart from an overall rescaling, so the mass basis diagonalises Re(h†h). There (h†h)′₁₂ is purely imaginary, so Im[(h†h)′₁₂²] = 0 and the flavour-summed asymmetry vanishes.

The flavoured PU terms do not survive either. With (h†h)₁₂ = iX, the two terms combine to X·Re(h*_{α1}h_{α2})(1 − M_i/M_j) ∝ d. Multiplied by the resonance factor Γ/(2dM), this leaves ε_iα = O(Γ/M) ~ 10⁻¹¹.

**Numerical test** (`t2.py`, my diagonalisation of δ):

| Case | y_τ = 0 | y_τ = 10⁻³ | y_τ = 0.1 |
|---|---|---|---|
| I | η_B = 6×10⁻¹⁶, max\|ε\| = 1.8×10⁻¹² | 4.9×10⁻¹⁴ | 4.9×10⁻¹⁰ |
| II, VI, VIII, IX | below 10⁻¹⁵ | — | — |

So η_B ∝ y_τ² exactly. The SM/MSSM(tan β = 10) ratio is −0.0296 for every case, which equals (C_SM/C_MSSM)(c_M^MSSM/c_M^SM)/101 = −0.0297.

This agrees with the radiative-leptogenesis literature cited (González Felipe–Joaquim–Nobre, Turzyński, Branco et al.): the CP asymmetry vanishes at leading order without charged-lepton Yukawa effects, and it scales with y_τ², i.e. as 1 + tan²β. The note's claim is **confirmed**, and the flavoured asymmetries also vanish (to O(Γ/M)). One consequence the note does not state: **the SM sign is opposite to the MSSM sign for every case**, because C changes sign.

**η_B does not depend on Λ.** In the SM it is unchanged between Λ = 2×10¹⁶ and 1.2×10¹⁹ GeV (VIII: −7.35 vs −7.37×10⁻¹¹), because both the misalignment and the splitting scale with ln(Λ/M₀).

## Check 3: Diagonalisation and sign

**`takagi()` is algebraically correct.** For a real symmetric M, `eigh` gives a real orthogonal V. The phase fix is trivial, because the eigenvalues are positive. Vᵀ M V = diag, and N = V N′ gives h′ = hV, which is consistent. Sorting is ascending and the columns of V are permuted together with the eigenvalues. My analytic 2×2 rotation of δ alone gives the same V and the same η_B (`t1.py`).

**But it loses precision.** It diagonalises M₀·1 + δ in float64 with δ/M₀ ~ 10⁻¹¹ (SM, M₀ = 10⁴ GeV), so the eigenvectors are only good to about 10⁻⁵. That is comparable to the y_τ-induced misalignment in the SM, about 3×10⁻⁵.

At y_τ = 0, the authors' pipeline gives |η_B| of:
- 2×10⁻¹¹ to 1.3×10⁻¹⁰ in the SM at M₀ = 10⁴ GeV;
- about 10⁻¹³ in the MSSM at 10⁶ GeV.

Exact SM values (diagonalising δ; independent of M₀):

| | I | II | III | IV | V | VI | VII | VIII | IX |
|---|---|---|---|---|---|---|---|---|---|
| η_B (10⁻¹¹) | −1.45 | +2.71 | −2.33 | −0.32 | −2.64 | +1.55 | −2.82 | −7.37 | +3.32 |

The code's SM values at 10⁴ GeV (for example VIII at −1.6×10⁻¹⁰ and IV at +3.9×10⁻¹²) are wrong by up to 2× and in sign. The MSSM numbers are affected by at most a few per cent. The code's ODE cross-check does not catch this, because it uses the same `takagi(M0*1+δ)`.

## Check 4: Independent recomputation (MSSM, tan β = 30, M₀ = 10⁶ GeV)

`t1.py` compares my RGE (analytic, in δ), my diagonalisation and my Boltzmann solver with the code:

| Case | Code | Mine + ULYSSES | Mine + own solver | d/(Γ/M) | Total ε (ULYSSES sign) | η_e, η_μ, η_τ (10⁻⁹) |
|---|---|---|---|---|---|---|
| I | +4.429e-9 | +4.429e-9 | +4.429e-9 | 12.4 | + | +2.7, −3.1, +4.8 |
| II | −8.205e-9 | −8.205e-9 | −8.205e-9 | 12.6 | **+** | **−14.7**, +10.2, −3.7 |
| III | +7.103e-9 | +7.103e-9 | +7.103e-9 | 12.5 | + | −4.2, +3.1, +8.2 |
| IV | +9.56e-10 | +9.56e-10 | +9.56e-10 | 11.5 | + | +0.5, +0.6, −0.1 |
| V | +7.94e-9 | +7.94e-9 | +7.94e-9 | 12.4 | + | +4.7, +8.8, −5.5 |
| VI | −4.76e-9 | −4.76e-9 | −4.76e-9 | 11.6 | − | −2.2, +0.4, −2.9 |
| VII | +8.56e-9 | +8.56e-9 | +8.56e-9 | 12.5 | + | −5.1, +9.9, +3.8 |
| VIII | +2.25e-8 | +2.25e-8 | +2.25e-8 | 11.3 | + | +11.6, +1.9, +9.0 |
| IX | −1.00e-8 | −1.00e-8 | −1.00e-8 | 12.6 | **+** | **−17.9**, −4.5, +12.4 |

My solver encodes the same equations as 2RESmix, so the 4-digit agreement tests the implementation, not the physics.

**Sign robustness** (`t5.py`, `t6.py`):

| Case | One-flavour sign | Washout ×0.25 | Washout ×0.5 | Washout ×2 | Flips under 40 random ±2% input perturbations |
|---|---|---|---|---|---|
| II | + | + (flips) | − | − | 0 |
| IX | + | + (flips) | − | − | 0 |
| VI | − | − | − | − | 0 |
| IV | + | + | + | + | **8** |
| I, III, V, VII, VIII | + | + | + | + | 0 |

For II and IX, the electron flavour (K_e ≈ 3.5 against K_μ, K_τ ≈ 27) reverses the total, exactly as in §4f. The non-supersymmetric washout normalisation already has a ×0.45–1.6 systematic (§4b). These two exclusions are therefore no firmer than the §4f result for II and IX.

## Check 5: Boundary value

The code uses h(Λ) = h₀ (A5 at Λ). I compared it with fitting at the low scale: iterating h(Λ) until h(M₀) = h₀ to 10⁻¹¹. In leading order (`t4.py`) the difference is:
- ≤ 0.3% at tan β = 10;
- ≤ 2.2% at 30;
- ≤ 6% at 50.

With full running the two choices agree to ≤ 1%. **There is no sign bias.** This is expected, because the CP-odd quantity depends on how h changes between Λ and M₀, not on where the fit is imposed.

The note's description, "keeps the light-neutrino fit to first order", is misleading. With the structure at Λ, the low-scale sin²θ₁₂ shifts exactly as in Table 5. That is actually what makes combining with Table 5 consistent, and it should be said.

## Check 6: Overstatement and the combined windows

**Minimum tan β** (`t7.py`, M₀ = 10⁶ GeV):

| Case | Code (constant y_τ) | Full coupled running |
|---|---|---|
| VIII | 4.9 | 5.6 |
| VII | 8.0 | 9.1 |
| V | 8.3 | 9.4 |
| III | 8.8 | 10.0 |
| I | 11.2 | 12.6 |
| IV | 23.9 | 26.1 |

Table 5 uses coupled y_τ, so the table in §4g mixes treatments. With coupled running the combined windows become:

| Case | Combined window |
|---|---|
| VIII | 6–29 |
| VII | 9–50 |
| V | 31–56 |
| III | 10–32 |
| I | 25–51 |
| IV | 26–41 |

On top of this, the sneutrino systematic (§4b) adds ±15–25% to the lower edges.

**Λ consistency.** Table 5 at Λ = 2×10¹⁶ GeV is the right column to use. Above M₀ the y_τ term in dh/dt has the same coefficient as in κ, and the h h†h and M terms do not move θ₁₂ at the 10⁻⁶ level.

**Splitting.** The note's d/(Γ/M) values use the non-supersymmetric width. In the MSSM, Γ is doubled by the sneutrino and Higgsino channels, so the physical MSSM value is about 6–7.5, not 11–15. The MSSM d also depends on ln(Λ/M₀) (SM: 7.4 at M₀ = 10⁴ GeV against 6.2 at 10⁶ GeV), so "essentially independent of M₀" should read "logarithmically dependent".

**SM failure.** This is robust:
- maximum |η_B| = 7.4×10⁻¹¹, 8× short of the target;
- still 4× short with ε_osc (×2);
- independent of Λ and M₀.

The reason it fails should be stated: y_τ² is small, and the sign is also reversed.

**Missing caveats.**
1. *Thermal masses.* The thermal mass splitting, ~(h†h)T²/16M, is about 20% of the running splitting at T ~ M. It points along Re(h†h)(M₀), not along the running average, so it changes the CP-odd misalignment by O(20–50%). I estimate the sign unchanged for z ≳ 1, but did not compute this.
2. *Soft leptogenesis.* At M₀ ~ 10⁴ GeV, soft B-terms split the sneutrinos and can give a competing asymmetry of either sign.
3. *The symmetry.* A symmetry that enforces M ∝ 1 generally constrains h too. Whether a breaking that acts only on the Yukawas is compatible with the A5 alignments is the central open question. Until it is answered, the scenario is not self-contained.

## Required corrections (exact replacement text for §4g)

1. Replace the SM bullet with:
   > **SM.** η_B has the opposite sign to the MSSM for every case (C < 0), and |η_B| ≤ 7.4×10⁻¹¹ (VIII), independent of M₀ and Λ. This is 8× below the observed value (4× with ε_osc), so this scenario fails in the SM. (Earlier SM values at M₀ = 10⁴ GeV were dominated by round-off from diagonalising M₀·1 + δ; the code now diagonalises δ.)

   Also fix the code: in `run()`, return δ separately and diagonalise δ, not M₀·1 + δ.

2. Replace the splitting bullet with:
   > **Splitting.** The running gives d ≈ 6–7 Γ/M in the SM and 11–15 Γ/M_SM in the MSSM. The latter is ≈ 6–7.5 in units of the MSSM width, which includes the sneutrino and Higgsino channels. This lies inside the resonant window and depends on M₀ only logarithmically, since both the splitting and the width scale as |h|².

3. Replace the boundary-value setup bullet with:
   > Boundary value: h(Λ) equals the case's Yukawa matrix, so the A5 structure holds at Λ and the low-scale sin²θ₁₂ shifts as in Table 5. Imposing the fit at M₀ instead changes η_B by ≤ 2% at tan β ≤ 30 and ≤ 6% at tan β = 50, with no sign change.

4. Replace the MSSM table and its preceding sentence with:
   > **MSSM.** The sign is fixed for each case, independent of tan β and M₀ (coupled one-loop running of gauge, top, bottom and τ Yukawas included; this lowers η_B by 22% at tan β = 10 relative to constant y_τ):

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

5. Replace the Interpretation paragraph with:
   > **Interpretation.** If the supersymmetric versions get their degeneracy from a symmetry at the GUT scale that is broken only by the Yukawas, the splitting needs no tuning. It works at M₀ ~ 10⁴–10⁶ GeV (below the gravitino bounds) and gives a case-by-case sign. Six cases (I, III, IV, V, VII, VIII) produce matter within tan β windows compatible with JUNO; IV only marginally. VI produces antimatter. II and IX produce antimatter only through the same electron-flavour effect as in Section 4f, so their exclusion is no firmer than that. Whether such a symmetry can coexist with the A5 modular alignments is not addressed, so this is a conditional scenario, not a self-contained prediction.

6. Add to Limitations:
   > Thermal mass corrections (~(h†h)T²/16M, about 20% of the running splitting at T ~ M, aligned with Re(h†h)(M₀)) change the CP-odd misalignment at the O(20–50%) level and are not included. At M₀ ~ 10⁴ GeV, soft-SUSY-breaking (soft) leptogenesis could compete. The h h†h term in dh/dt was checked to change η_B by < 10⁻⁴.

7. Replace the cross-check bullet with:
   > Cross-check: a direct ODE integration of h and δ, and an independent referee implementation with full coupled one-loop running (docs/independent_check_radiative.md), agree in sign for every case. The leading-order result is accurate to −22% / −15% / +8% at tan β = 10 / 30 / 50.
