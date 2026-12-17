# Low-scale leptogenesis: full details

This file holds the full text of the low-scale analyses summarised in Section 8 of docs/note.md.

## A. Resonant leptogenesis at low scale (v1.4)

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

## B. Radiative resonant leptogenesis: where the degeneracy could come from (v1.5)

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

## C. Can the modular framework itself make the two masses degenerate? (v1.5)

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

