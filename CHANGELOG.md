# Changelog

Versions are archived on Zenodo (concept DOI: see the README). Section numbers below refer to the note as it was at that version; the note was renumbered in v1.6.

## Unreleased

Exact Jacobian in the density-matrix solvers (`check/dme_check/mydme.py`, `susy_dme/mssm_dme.py`), and smooth K1, K2 in `mydme.py`. The SM solver failed for M2/M1 ≳ 300 (finite-difference Jacobian; reported by the atlas gate-2 audit); A5 never goes above M2/M1 = 10, and seven A5 test points are unchanged to all printed digits. See `check/jacobian_fix/README.md`.

## 1.9.1 (2026-12-22)

DOI: to be added when the release is archived.

**Erratum: sin²β missing from m\* in the MSSM density-matrix solver.** In `susy_dme/mssm_dme.py` the equilibrium neutrino mass was set to m\*_MSSM = 1.46×10⁻³ eV without the factor sin²β, although the note (Section 5.1) states m\* = 1.46×10⁻³ sin²β eV, as it must be: Γ uses h = m_D/v_u, so m\* = 8πv_u²H/M². The washout parameters K were therefore too small by sin²β: about 1% at tan β = 10, 4% at tan β = 5 and 20% at tan β = 2. Found by the gate-2 audit of the modular-fixed-point-leptogenesis atlas (uksomethingcreative-collab/modular-fixed-point-leptogenesis-atlas, `referee/gate2_B2_audit.md`) and checked independently here. The SM runs are not affected.

All MSSM outputs were rerun with the fix (`scan.py`, `trh.py`, `trh_refine.py`, `tanb2.py`, `lsp_bound.py`); the old outputs are kept in `susy_dme/pre_erratum/`. What changed:

- Table 3b: every solvable point moves by less than 0.06 in log₁₀ M₁ (most by less than 0.02); the last printed digit changes in ten cells, mostly at tan β = 5. Two fragile points flip at tan β = 5: III at x = 3 (previously 1.15×10¹² GeV) and IX at x = 3 (previously wrong sign from a thermal start) now have no solution. III at x = 3, tan β = 5 is added to the list of fragile points in Section 5.1.
- Section 5.2, tan β = 2 check (most affected): VIII 1.0×10¹⁰ (was 8.3×10⁹), VII 1.2×10¹⁰ (1.0×10¹⁰), VI 1.5×10¹⁰ (1.3×10¹⁰), V 3.1×10¹⁰ (2.4×10¹⁰), II 3.8×10¹⁰ (3.5×10¹⁰) GeV. Still within about 30% of the tan β = 10 values, and the ordering is unchanged.
- Section 5.2, T_RH and LSP tables: T_RH,min for V 1.16×10¹⁰ GeV (was 1.15×10¹⁰); m_LSP,max changes by 1–3 GeV (VIII 173/124/88, V 163/117/84, II 43/31/22 GeV). `trh_refine.txt`, which the LSP bound uses for VIII, was not previously in the repository and is now included.
- Also fixed: the header comment in `mssm_dme.py` quoted 1.08×10⁻³ eV and 1.58×10⁻³ sin²β eV; the code uses 1.0×10⁻³ eV, giving 1.46×10⁻³ sin²β eV as the note states. Section 10 now notes that ULYSSES's m* = 1.0×10⁻³ eV default is about 7% below the physical value, a roughly 6% effect on η_B in strong washout.
- No conclusion changes: the orderings, the minimum masses at the quoted precision for tan β = 10, the gravitino discussion and the surviving cases (VIII and V with a light higgsino) are as before.

## 1.9 (2026-12-22)

DOI: [10.5281/zenodo.25508328](https://doi.org/10.5281/zenodo.25508328)

Restructure (21 December 2026): the note is split into a core note (`docs/note.md`, Sections 1–7, 9, 10) and an outlook document (`docs/outlook.md`, Section 8, numbering kept). `joshitron/` renamed to `modulus_inflation/`. The King–Wang normalisation remark in Section 8.3 is reworded as a question.


ULYSSES issue #16 (the 2BE2F bug, note Section 9.1) acknowledged by the ULYSSES team on 18 December 2026; they will implement the fix after Christmas. Our runs already use the corrected solver; the 2BE2F cross-checks will be rerun against their fixed release.

Narrowing the hot fork (note Section 8.2): SM lower edge T_RH = 1.4×10¹⁰ GeV (VIII) and 2.1×10¹⁰ GeV (V); n_s and r cannot separate the hill shape from the reheating temperature; the decisive discriminator is the reheating knee in the 0.1–10 Hz gravitational-wave background (DECIGO/BBO), present in the cool fork and absent in the hot one. Main-line coupling window: the wide-hill inflaton reheats above 1.4×10¹⁰ GeV through a trilinear Higgs coupling (open window for every hill); the direct φ → NN channel closes for the steepest hills; flatness caps T_RH at about 10¹³–10¹⁴ GeV, so the hot-fork n_s ceiling is about 0.967.

Modulus-as-inflaton feasibility (note Section 8.3, code in `modulus_inflation/`). A rebuild of King and Wang's modular hilltop inflation, validated against their n_s. The vacuum at exactly ω keeps case VIII intact. Inflaton mass ≈ 2.4×10¹² GeV; modulus reheating 10⁸–10⁹ GeV; inflaton-fed leptogenesis works if BR(φ → N₁N₁) ≳ 0.1–0.7, natural if the heavy-neutrino masses depend on τ_ℓ. Predicts r ~ 10⁻⁵ (no detectable B-modes). n_s is tunable.

Residual-symmetry selection rule (note Section 8.4, independently refereed). At exactly ω the modulus cannot decay linearly into any residual-neutral pair (N₁N₁, Higgs, gauge bosons, gravitinos). The trade-off with a vacuum displaced from ω has no overlap for case VIII: predictions need |u₀| ≲ 0.003, reheating needs |u₀| ≳ 0.1. So the modulus cannot be both VIII's fixed point and its matter-maker; only a separate field, such as the waterfall, remains.

Protected modulus as dark matter (note Section 8.5): no testable version. It would need m < 106 MeV (otherwise φ → μe is too fast) and a tuned abundance (fixed points forbid misalignment), and it would decay only to invisible neutrino pairs.

Shapes, not sizes (note Section 8.6): case VIII's ±1° δ needs all three moduli within |u| ≲ 10⁻³ of their fixed points; the landscape-typical 10⁻⁵ moves δ by 0.01°. A charged-lepton hierarchy from near-fixed-point deviations (|u| ~ 0.06) is incompatible with VIII.

Where the sizes come from (note Section 8.7, code in `sizes/`). We imposed an SO(10)-like relation (Dirac singular values = f·(y_c, y_t), f = 1 for the 10, f = 3 for the 126) with each case's fitted m_a and r, so the seesaw predicts both Majorana masses. For case VIII the natural branch (top-like coupling on N_atm) gives N_sol lightest, M₁ ≈ 2.6–3.9×10¹⁰ GeV, M₂ ≈ 4–6×10¹⁴ GeV, and the observed η_B at f* = 1.6–2.3. The other branch has the wrong sign. Across all nine cases only V, VI, VII and VIII pass for 1 ≤ f ≤ 3 (the rest have the wrong sign or are too small); VIII and V also pass the gravitino bound. This is a consistency check, not a parameter-free prediction (f* lies between the 10 and 126 values).

Solver fix: the loop functions ξ, f_C and f_S now use large-x series. The direct forms lost precision once the heavy-neutrino mass ratio exceeded about 10³. Our solver now agrees with ULYSSES 2DME to 0.2% down to x = 10⁻⁵. No earlier result is affected (all had M₂/M₁ < 10³).

Embedding test (note Section 8.8, code in `sizes/`).
- **SO(10):** direct embedding excluded, because L and N^c must share a 16. Pati–Salam remains, which allows the left/right split.
- **Discrete Clebsches:** with these, η_B depends only on the charm-family factor. The (15,2,2) Georgi–Jarlskog choice f_c = 3 gives η_B/obs = 1.77 (VIII), 1.11 (V), 1.32 (VI) and 1.21 (VII) in the SM, and 1.2–2.2 in the MSSM. f_c = 1 fails.
- **King's reverse assignment** (u on N_atm, top on a third heavy neutrino) gives ε ≤ 10⁻⁷ for our cases and fails.
- **Third heavy neutrino:** harmless above 2×10⁶–2×10⁷ GeV.
- **Minimal embedding fails on CKM:** with V_dL = V_eL the prediction is |V_cb| ≈ 0.55–0.76. It needs a non-minimal down sector.
- **Georgi–Jarlskog disfavoured:** it is now disfavoured in y_μ/y_s and the double ratio (2510.01312).
- **Breaking scales:** non-SUSY Pati–Salam chains cannot reach M_atm ≈ 10¹⁴ GeV (without D-parity, v_R too low) or are excluded by proton decay (with D-parity). Supersymmetric Pati–Salam is required.

Quark-mixing round (note Section 8.9, code in `quarks/`):
- **Renormalisable Pati–Salam Clebsches cannot split down quarks from charged leptons:** the best achievable leakage is 1/√3.
- **Down quarks exactly at their own fixed point are excluded:** all 96 stabiliser eigenbases give |V_cb| ≥ 0.2.
- **Aligning b with the top gives the right small-mixing pattern,** but |V_cb| comes out about 200× too small. V_cb needs a ~2.4° tilt, i.e. a deviation from a fixed point.
- **Cabibbo-angle hits from fixed-point s directions are at chance level** (2–3 of 63 against about 1.2 expected).
- **Conclusion:** quark mixing can be accommodated but not predicted; it is recorded as an open problem.

Dark energy (note Section 8.10, code in `dark_energy/`):
- **Flavour moduli cannot be the DESI dark energy:** keeping VIII's predictions caps 1+w0 at ≲ 2×10⁻⁵.
- **A light τ_ℓ is excluded by the quasar μ bound** even at that level. The residual-symmetry selection rule removes linear couplings, but the quadratic drift is still ~10⁵ over the bound for a DESI-sized displacement.
- **Prediction:** no correlated cosmic drift of lepton masses or mixing.
- **A separate modulus at ω in the King–Wang class is a de Sitter minimum** with η_V = 1 + 1/(A−3) > 1. It thaws now naturally but gives w0 ≳ −0.9 with wa ≥ 0, not DESI's trend.
- **VIII's Σm_ν = 58–59 meV sits at the normal-ordering minimum,** against DESI's ΛCDM bound of 64 meV.
- **Convention flag:** the King–Wang arc parametrisation differs from the standard canonical normalisation by √2 (to verify).

King–Wang normalisation check (note Section 8.3):
- **The check:** from K = −3 log(2 Im τ) and the standard kinetic term, the fields of 2405.08924 are √2 times canonical. Checked on the v3 PDF: Eq. 9 with their substitutions gives (∂ρ)² + (∂x)², and we get ¼[…] (the standard result) where the text states ½[…]. Framed as a question (possible convention we have missed), pending an independent check.
- **Their benchmark:** in the standard normalisation it gives n_s ≈ 0.930 (excluded). Retuning A by 0.5% (3.6055 or 3.6174) restores n_s = 0.968, with r = 3–9×10⁻⁶ and m_φ(ω) = 1.2–2.0×10¹² GeV (was 2.4×10¹²).
- **Section 8.3 corrected:** T_RH = 4×10⁷–8×10⁸ GeV; inflaton-fed leptogenesis needs c ≳ 1–3.
- **Section 8.4 conclusion strengthened.**

## 1.8 (2026-12-17)

DOI: [10.5281/zenodo.25344120](https://doi.org/10.5281/zenodo.25344120)

Joint high-scale fit (note Section 9.8, code in `refit/`): parameters set at the GUT scale, SM running to M_Z, η_B from ULYSSES 2DME included in the fit. δ moves by at most 0.5°, sin²θ₂₃ by at most 0.002, χ²_min unchanged; the orderings are unchanged; the fit fixes M₁ (2×10¹⁰–1.6×10¹¹ GeV for II and V–VIII, 2×10¹¹–10¹² GeV for I, III, IV in 2DME from zero, still treatment-dependent). Flavour and scattering checks at the refit points (note Section 9.9): ULYSSES 2DME is already the full three-flavour density matrix. Decoherence-rate uncertainty changes η_B by under 30% (I: factor 1.6; IV at x = 3 fragile). ΔL = 1 scatterings at T ≤ M₁ change η_B by 3–16%. For I, III and IV, the full BDP scattering prescription changes it by factors of 0.2 to −0.3, entirely from T > M₁, where that prescription is least reliable. This pins down what "treatment-dependent" means for those cases.

Supersymmetric density-matrix treatment of all nine cases (note Section 5.1, code in `susy_dme/`): MSSM extension of the independent density-matrix solver, validated against the SM solver (10⁻⁹) and the Section 5 patch (all digits). Orderings unchanged. Like for like, supersymmetry lowers the required M₁ by about 2–3× for II, VI, VII and VIII (lowest: VIII at 7.7×10⁹ GeV), barely changes V, and raises III at large tan β. With a heavy gravitino (≳ 50–100 TeV) and a light LSP, VI–VIII fit the reheating bound comfortably, II and V marginally, and I, III and IV do not.

Gravitino section (note Section 5.2, code in `susy_dme/`). Minimum reheating temperatures computed directly: VIII and V ≈ 1.1×10¹⁰ GeV, VII 1.5×10¹⁰, VI 2×10¹⁰, II 4×10¹⁰. Turned into a maximum LSP mass via gravitino → LSP decay and confronted with LHC limits. A wino LSP excludes all cases for m₃/₂ ≲ PeV; a higgsino of 100 GeV to about 125–170 GeV keeps VIII and V. LSP re-annihilation removes the bound for m₃/₂ ≳ 0.5–2 PeV (higgsino) or ≳ 5–40 PeV (wino). Masses at tan β = 2 (needed for a 125 GeV Higgs with PeV scalars) are within 30% of tan β = 10.

Case VIII in detail (note Section 7.1, code in `case8/`). Prediction region: δ = 215°–217°, sin²θ₂₃ = 0.569–0.585, sin²θ₁₂ = 0.304–0.307, Σm = 58.1–59.3 meV, m_ββ = 3.5–3.7 meV (Δχ² ≤ 9). Compared with T2K+NOvA 2025 and NuFIT 6.0: δ inside 1σ; θ₂₃ inside 1σ of the accelerator fits, but at the 3σ edge when Super-K atmospheric data are included, so the θ₂₃ octant is the decisive test. Leptogenesis signs are robust in every treatment (spread ×0.58–1.98).

SU(5) feasibility (note Section 8.1, code in `gut/`). All nine cases have the charged-lepton modulus at τ_ℓ = ω. No-go: if the 10-plets are A5 singlets of that modulus at exactly ω, the residual symmetry forces CKM = 1 (all 162 weight assignments checked) and, with only a 5 Higgs, degenerate up quarks. Way around: quark-sector structure of its own. With CKM-sized mixing entering through the 10, case VIII shifts by at most 0.6° in δ and 0.0025 in sin²θ₂₃, inside its own prediction window.

Inflation link (note Section 8.2, code in `inflaton/`). Reheating fixes N* = 52–57, so the hilltop family reaches at most n_s ≈ 0.968 (instant reheating) or 0.9656 (T_RH = 10¹⁰ GeV) at r ≈ 0.03. Inflaton-fed leptogenesis for case VIII works down to T_RH ≈ 7×10⁶ GeV (SM) or 3×10⁶ GeV (MSSM) with BR = 1, rescuing the supersymmetric version from the gravitino bound at the cost of n_s ≲ 0.964. Fixed: `mssm_dme.py` now uses the exact scaled Bessel ratio (thermal results unchanged). Fork test against CMB and CMB+DESI n_s: hot fork 0.0–0.8σ / 1.5–2.4σ low, cool fork 1.1–1.4σ / 2.8–3.1σ low; a mild preference for hot, separation about 1.9σ at a future σ(n_s) = 0.002.

## 1.7 (doi:10.5281/zenodo.25330852)

Validation only, no change to results. All A5 alignment vectors and charged-lepton matrices were recomputed from modular symmetry (note Section 9.6). ULYSSES's density-matrix solver was checked against an independent implementation and found correct (Section 9.7). Benchmark (Section 9.3): our analytic check of the A1 CP asymmetries had floating-point round-off in the loop function; fixed with log1p, it now matches Eq. 24 of arXiv:1808.01005, and the A1 printed-recipe Y_B is 0.285 (was 0.297). ULYSSES results unchanged; the factor of about 3 against their Table 3 stands. Their RG running reproduced with our own one-loop code (every beta function checked against PyR@TE 3): all 24 Table 3 entries match to their rounding, and the running changes their recipe's Y_B by under 0.3%. Related work extended with four recent papers by King and collaborators (arXiv:2407.02701, 2412.14121, 2610.20729, 2611.28224).

## 1.6

Pre-flight checks (rephasing invariance; benchmark against King, Molina Sedgwick and Rowley 2018; fit-region robustness; robust windows re-derived), which narrowed the windows for cases II and III. Red-team review (docs/redteam_review.md). Note restructured, with an abstract and headline table, logical section numbering and related literature added. A false statement about authorship of the 2018 benchmark removed. DESI bounds updated. The Page–Wootters demonstration moved out of this repository.

## 1.5

Adds radiative resonant leptogenesis (note Section 4g, with an independent check in docs/independent_check_radiative.md). If the two heavy neutrinos are exactly degenerate at the GUT scale, running supplies the needed splitting. In the MSSM, cases I, III, IV, V, VII and VIII then make matter within JUNO-compatible tan β windows (IV marginally); VI makes antimatter; II and IX are disfavoured. The SM version fails. Section 4h shows that the source paper's modular assignments cannot themselves enforce the degeneracy (the two heavy neutrinos always have different modular weights), so the scenario is conditional on physics beyond these models.

## 1.4

Adds resonant (near-degenerate) leptogenesis down to ~TeV, which avoids the gravitino problem of the supersymmetric versions (note Section 4f), with an independent check (docs/independent_check_resonant.md). For I and III–VIII, the ordering that makes matter is the same as in the hierarchical regime. II and IX are flavour-driven and fragile. This needs a mass degeneracy of about 10⁻⁹ at 1 TeV, which the models do not explain.

## 1.3 (doi:10.5281/zenodo.25309130)

Adds renormalisation-group running of the predictions (note Section 4d), with an independent check (docs/independent_check_running.md): negligible in the SM and for tan β ≲ 10, but at large tan β JUNO's sin²θ₁₂ constrains tan β case by case. Also adds a map of which experiment tests which case (Section 4e), and a small Page–Wootters demonstration in `demos/` (unrelated to the leptogenesis results).

## 1.2 (doi:10.5281/zenodo.25308878)

Adds four more A5 cases (I, IV, V, VI), with an independent check (docs/independent_check_extra.md). Eight of the nine JUNO-compatible A5 cases make matter from a zero initial abundance, each with a required heavy-neutrino ordering; the two best-fitting cases (I, IV) need the highest scale (≳10¹² GeV). See note Section 4c.

## 1.1 (doi:10.5281/zenodo.25301489)

The key conventions and results were reproduced by an independent check (see docs/independent_check.md). New in v1.1: an approximate supersymmetric re-run (`susy/`), which keeps the same ordering pattern for II, III, VII and VIII, with its own referee report (docs/independent_check_susy.md). v1.1 also fixes a bug in ULYSSES 3.0.2's two-flavour solver (note Section 6). As a result, **case IX is downgraded**: it now works only if the heavy neutrinos start in thermal equilibrium.

## 1.0 (doi:10.5281/zenodo.25297339)

Leptogenesis for A5 cases II, III, VII, VIII and IX with ULYSSES (2DME and 2BE2F): each case requires a specific heavy-neutrino ordering. Independent check in docs/independent_check.md.
