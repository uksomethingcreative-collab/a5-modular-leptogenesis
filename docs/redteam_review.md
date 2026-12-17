# Red-team review of draft v1.6 (AI session asked to read it as a sceptical senior expert would)

*These checks were made by separate AI sessions that had not seen the original work. They are not peer review. Section references in this file refer to the note's numbering at the time; see CHANGELOG.md for the current numbering.*

Scope: README.md, docs/note.md (all of it), AI_USE.md, CITATION.cff, the six docs/independent_check*.md files (skimmed), code/a5_cases.py, code/a5_lepto.py, code/uls_fix.py, preflight/king2018*.py, and the ULYSSES 3.0.2 source. My own scripts are in /tmp/redteam/ (`king_scratch.py`, `alt.py`, `uls1f.py`, `a5chk.py`). They are not part of the repository.

## Verdict

**Would I reply?** Possibly a short, polite reply, but only if the email is short and leads with something concrete that I can check in five minutes. The v1.6 package as it stands would probably not get one. The physics is mostly sound, and I found no error that changes a sign or an ordering. The problem is the first two minutes:

- The README opens with six paragraphs of version history before saying what the repository is.
- The note is 360 lines, with sections numbered 4, 4b–4h by release date rather than by logic, and "corrected in v1.x" all through it.
- There is an unrelated Page–Wootters "demo" in the repository.
- Section 7.2 says, in effect, that my 2018 paper is off by 3.4 and that the authors do not know why.
- Section 5 contains a false statement about my co-authors (see S1).

**What I would say if I replied:** "Thanks. Applying ULYSSES to the A5 fixed-point cases is a reasonable exercise, and the case-by-case ordering of the right-handed neutrinos is mildly interesting. But the models are supersymmetric and your scales are above the gravitino bound, so the SM numbers are not the physical answer. The resonant and radiative sections assume a degeneracy that you yourself show the models cannot produce. On the 2018 factor: [whatever he finds]." If the 2018 point is framed as a precise, checkable question (below), it is the single most likely thing to get a reply, because it concerns his own paper and is quick to settle.

**Novelty.** I searched "leptogenesis modular symmetry littlest seesaw", "leptogenesis A5 modular two right-handed neutrinos fixed point" and "littlest modular seesaw leptogenesis". I found no prior leptogenesis study of the arXiv:2601.09598 cases. The closest hits:
- arXiv:2604.04585: A4, non-holomorphic, type-III seesaw at fixed points;
- arXiv:2603.19104: A5′ inverse seesaw with TeV resonant leptogenesis;
- arXiv:2402.18547: S3 modular 2RHN leptogenesis;
- arXiv:1910.09473 (Wang–Zhou): modular S4 minimal seesaw with resonant leptogenesis;
- arXiv:2211.00654 (Littlest Modular Seesaw): no leptogenesis.

So the novelty claim survives, but it is modest: "applied a public code to nine published cases". None of these papers is cited, which is a serious omission (S4).

## Fatal issues

None found that invalidate the numerical results. In particular, **the factor 3.4 does not come from our pipeline** (see the dedicated section). Two items are fatal *for the email*, though easy to fix: S1 (a false factual statement about King's co-authors) and the current wording of Section 7.2.

## Serious issues

**S1. False statement.** Note Section 5 and docs/independent_check.md (line 50) say the Littlest Seesaw benchmark "shares authors with ULYSSES". It does not:
- King, Molina Sedgwick and Rowley wrote the benchmark paper;
- Granelli, Moffat, Perez-Gonzalez, Schulz and Turner wrote ULYSSES v1;
- Granelli, Leslie, Perez-Gonzalez, Schulz, Shuve, Turner and Walker wrote v2.

King would spot this immediately. Delete it. (The real point, that one benchmark is a consistency check and not a proof, can stay.)

**S2. Section 7.2 is wrongly framed and incomplete.** We can now say where the factor sits: between the published Y_B and the paper's *own printed formulas* (details below). As written, the note invites the reader to suspect that our minimum masses are 3× too high. It also tells the author of the benchmark paper "cause not identified", which reads as an accusation with no content. Rewrite it as in the dedicated section, and in the email ask a question rather than make a claim.

**S3. The headline overclaims for supersymmetric models.** The source models are supersymmetric (holomorphic modular invariance). The note's conclusion, "can also explain the baryon asymmetry through thermal leptogenesis", holds only at M₁ ≈ 10¹⁰–10¹² GeV. That is above the usual T_RH bound, as Section 4b admits. The resonant escape (4f) needs a degeneracy that 4h shows the models cannot provide, and the radiative scenario (4g) assumes it. The honest headline is: *in the SM-like treatment, eight of nine cases work and each picks a heavy-neutrino ordering; in the supersymmetric realisation, thermal leptogenesis is in tension with gravitino bounds unless extra structure is added.* It is also worth mentioning non-holomorphic (non-SUSY) modular symmetry (Qu–Ding 2024 and follow-ups; one hit above uses it for leptogenesis) as the setting in which the SM treatment is self-consistent.

**S4. Related work is missing the modular-leptogenesis literature.** At minimum, cite 1910.09473 (Wang–Zhou), which is directly relevant to 4f/4h because its two RH neutrinos are degenerate by modular symmetry, plus 2402.18547, 2603.19104 and 2604.04585. Also check and cite the modular A4 leptogenesis papers (e.g. Asaka–Heo–Yoshida; Okada–Tanimoto) and any Ding et al. leptogenesis work. I could not verify every reference in the time available. Sending a note to Ding's co-author that cites none of this field looks uninformed.

**S5. The robustness standard is applied inconsistently.**
- Case III's "robust" window (x ≳ 5, M₁ ≈ 1–2×10¹² GeV) relies partly on 2BE2F at the top of, or beyond, its validity. That is exactly the objection the extra referee raised for I and IV, which were then labelled "marginal". Apply the same label to III, or add a 1F/2DME-only statement.
- Table 2 (II: ≈2×10¹¹ robust) and Table 3 (II SM 2BE2F: 1.1×10¹¹) use different definitions without saying so.

**S6. The basis is fitted, not derived.** `code/a5_lepto.py: basis()` chooses the charged-lepton permutation *and* the complex conjugation, which decides the sign of η_B, by best-matching the paper's s12, s13, s23 and δ. I checked that the chosen permutations are consistent: for L ~ 3 they equal the paper's P_ℓ composed with a fixed μ↔τ swap (the "implicit singlet contraction"), and conjugation is the same for all cases. For VIII (L ~ 3′) the implied fixed swap is different (e↔μ-type), which is not explained. For II (δ = 183°) and IX (357°), the conjugation is decided by a ~3° offset from CP conservation. The note should state plainly that the basis is fixed this way, give the derivation, and explain the VIII exception.

**S7. Only a local fit-region check.** Section 7.3 samples about 20 points per case near the best fit, using a χ² that mixes JUNO and NuFIT data and differs from the paper's. It does not ask whether the paper's χ² has another minimum (e.g. near δ → 360° − δ) of similar quality. With today's weak δ constraint, such a minimum could flip the leptogenesis sign. An expert will ask this. Also, 20/20 successes only bound the failure rate to ≲ 14% (95%). Do not call it robust.

**S8. Scope creep.** Sections 4d–4h (RG running, an experiment map, resonant, radiative-resonant, a modular-weight argument), plus the Page–Wootters demo, dilute the one result. 4h makes a model-building claim ("no symmetry can relate them") with no referee check, in an area where King is the expert. Move 4f–4h into a short "Outlook" and delete demos/ from this repository. The demo especially signals "not a physicist".

**S9. Labelling of the AI checks.** The docs/independent_check*.md files are titled "Referee report". They are AI re-derivations, not peer review. Retitle them "Independent re-derivation (AI, separate session)". AI_USE.md itself is fine and appropriately candid. Keep it.

**S10. Unverified external numbers.**
- The DESI bound of 59.2 meV is attributed to arXiv:2607.27410, whose abstract does not mention neutrino mass. The headline DESI DR2 + CMB bound is ≈ 64 meV. Check and quote the right paper and combination; "inside 59.2 meV by 0.3 meV" is a fragile claim either way.
- The JUNO 207-day value is cited from a conference talk (indico PDF). Label it as preliminary.

## Cosmetic issues

- README:
  - "This repository checks whether the five A5 ... cases" and "All five models" (now nine);
  - "Cite as ... v1.3" next to a DOI that CITATION.cff calls v1.6.
- CITATION.cff abstract is stale ("Case II is the most robust ... M1 of about 1e11 GeV" contradicts v1.6).
- Note Section 2: "is under independent check" is stale.
- Section 1: "we checked the full text through the conclusions" is odd to say to the paper's author. Just say the paper does not address leptogenesis.
- Section numbering 4, 4b, …, 4h, then 5, 6, 7. Renumber logically, and move "Version x.y" notes to a CHANGELOG.
- The analytic recipe uses m* = 1.08×10⁻³ eV. ULYSSES and the SUSY patch use 1.0×10⁻³ eV. State it once.
- `preflight/king2018_analytic.py` imports `king2018`, which re-runs all the ULYSSES cases, so the output file is duplicated.
- "Δχ² ≤ 9" for 3 parameters is not "3σ". Say what it is.
- The ULYSSES 2BE2F bug is real. I confirmed it in the 3.0.2 source: `rhs4` uses `eps1mm`/`eps2mm` only, while `etab1BE2F` uses `epsee+epsmm`, and 3.0.2 is the latest on PyPI. Report it upstream before the email goes out, and say that you have.

## The factor 3.4 (King, Molina Sedgwick & Rowley 2018)

**My own calculation, from scratch** (`/tmp/redteam/king_scratch.py`, not using our scripts):
- Inputs: λ = [[0, b e^{iπ/3}], [a, 3b e^{iπ/3}], [a, b e^{iπ/3}]] (A) and the D analogue, with v = 174 GeV and the Table 2 masses.
- Physics: the one-loop Covi–Roulet–Vissani ε₁α with the full SM loop function; K_α = |λ_α1|²v²/(M₁m*) with m* = 1.08×10⁻³ eV; two flavours (τ, e+μ).

| | ε_μ | ε_τ | ε_e | K_μ, K_τ (K_e) | Davidson–Ibarra ε_max |
|---|---|---|---|---|---|
| A1 | −2.32×10⁻⁶ ¹ | −7.74×10⁻⁷ ¹ | 0 | 36.7, 36.7 (0) | 5.05×10⁻⁶ |
| D1 | −2.66×10⁻⁷ | −7.96×10⁻⁷ | 0 | 3.6, 32.0 (3.6) | 1.07×10⁻⁶ |

These agree exactly with the paper's own printed hierarchical formulas (their Eqs. 24–25: −(3/16π)(M₁/M₂)n(n−1)b² sin η, etc.). So ε and K are not the issue.

**Y_B (×10⁻¹⁰), several recipes:**

| Recipe | A1 | D1 | A2 | D2 |
|---|---|---|---|---|
| Standard: (12/37)·Y_N^eq(FD, 3.90×10⁻³)·Σε_ακ_α | 0.268 | 0.249 | 0.251 | 0.250 |
| **Their printed recipe exactly** (Eqs. 17–32: 12/37, Y_N^eq = 45/π⁴g* = 4.33×10⁻³, Blanchet–Di Bari η₋+η₊ for N_in = 0) | 0.297 | 0.275 | 0.278 | 0.276 |
| BDP convention, η_B = 0.96×10⁻²Σεκ, ÷7.04 | 0.289 | 0.267 | 0.270 | 0.268 |
| ULYSSES 2BE2F (ours) | 0.244 | 0.237 | 0.237 | 0.238 |
| **Published (their Table 3)** | 0.860 | 0.860 | 0.860 | 0.861 |

**Is ULYSSES normalised correctly?** Yes:
- ULYSSES 1BE1F against the textbook BDP one-flavour result, η_B = 0.96×10⁻² ε κ(K) at K = 7, 22 and 73: ratio 0.87, 0.85 and 0.83.
- ULYSSES 2BE2F against the printed recipe on our own A5 benchmarks (VII x = 0.3, VIII x = 0.3, II x = 0.3, III x = 10): ratio 0.88–1.12, with the same sign in all four (`/tmp/redteam/a5chk.py`).
- The A1 numbers sit consistently near the Davidson–Ibarra expectation.

No ingredient in our chain is off by a factor of 3.

**Ratio published ÷ their printed recipe, under candidate explanations** (`/tmp/redteam/alt.py`):

| Hypothesis | A1 | D1 | A2 | D2 |
|---|---|---|---|---|
| Printed recipe as written | 2.89 | 3.13 | 3.09 | 3.12 |
| K with v = 246 | 6.4 | 7.3 | 6.8 | 7.2 |
| Two-flavour A-matrix included | 1.90 | 1.99 | 2.03 | 1.98 |
| Three flavours | 2.89 | 1.64 | 3.09 | 1.63 |
| 1/g* instead of Y_N^eq | 1.34 | 1.44 | 1.43 | 1.44 |
| A-matrix and 1/g* | 0.88 | 0.92 | 0.94 | 0.92 |
| **12/37 omitted (Y_{B−L} reported as Y_B)** | **0.94** | **1.01** | **1.00** | **1.01** |
| ε × π (1/8 in place of 1/8π) | 0.92 | 1.00 | 0.99 | 0.99 |

Summing the N₂ contribution is negligible: M₂/M₁ ≥ 150, and ULYSSES includes N₂ anyway. Using v = 246 makes things worse, and three flavours does not give a constant factor.

**Conclusion.** The discrepancy is real. It lies between the published Table 3 values and the paper's *own printed formulas*, by a constant factor of 3.1 ± 0.1 (2.9 for A1, plausibly from the omitted running). It is the same for A-type (K_α ≈ 37, 37) and D-type (K_α ≈ 32, 7) benchmarks, so it is a global normalisation, not an efficiency effect. A single missing 12/37 reproduces three of the four published values to 1%; a stray factor π does the same. Our "3.4" = 3.1 × ≈1.1, where the 1.1 comes from the Maxwell–Boltzmann vs Fermi–Dirac Y_N^eq and the m* convention. **We are not wrong. Every minimum mass in the note stands** (to the usual ±20% between solvers).

Corollary, to be raised only gently: with standard normalisation, the A1 benchmark needs M_atm ≈ 1.6×10¹¹ GeV rather than 5×10¹⁰ GeV. The Littlest Seesaw estimate "M₁ ≈ 4×10¹⁰ GeV" (arXiv:1512.07531, Eq. 25–26) is about 4× below the standard-recipe value.

Suggested email wording: *"Reproducing your Table 2 benchmarks with your Eqs. 17–32, we get Y_B ≈ 0.28×10⁻¹⁰, a factor 3.1 below Table 3, constant across A1–D2. That ratio matches 37/12 to 1%. Could the sphaleron factor have been omitted in the numerics, or are we missing a convention?"* Do not assert an error. We have not seen their code, and π fits equally well.

## Prioritised fix list

1. Rewrite Section 7.2 with the analysis above. Our numbers are validated; the factor sits between their Table 3 and their own Eqs. 17–32; frame it as a question. Update the README line that says "cause not identified".
2. Delete the false "shares authors with ULYSSES" claim (note Section 5 and independent_check.md).
3. Cut the presentation down. Put a one-paragraph abstract plus the headline table at the top of the README and the note. Move version history to a CHANGELOG. Renumber the sections. Remove demos/. Reduce 4f–4h to a half-page outlook.
4. Restate the headline honestly for the supersymmetric models (gravitino tension), and mention non-holomorphic modular symmetry as the setting where the SM treatment applies.
5. Add the related modular-leptogenesis literature (S4), especially Wang–Zhou 1910.09473 next to Section 4h.
6. Apply one robustness standard (III vs I/IV). Reconcile Tables 2 and 3.
7. Document how the basis and conjugation are fixed, and explain the VIII permutation. Check for a second χ² minimum with the opposite δ.
8. Verify the DESI 59.2 meV source and label the JUNO value as preliminary.
9. Fix the stale CITATION.cff abstract, the "five" vs "nine" wording, and the v1.3/v1.6 DOI mismatch. Retitle the "Referee report" files.
10. Report the ULYSSES 2BE2F bug upstream before emailing.
11. Keep the email itself to about 10 lines: who you are, the one finding (ordering per case plus minimum M₁), the 2018 question, and the link.


¹ Correction (17 Dec 2026): these A1 values carried floating-point round-off in the loop function (M₂/M₁ ≈ 6400). The correct values are ε_μ = −2.23×10⁻⁶, ε_τ = −7.43×10⁻⁷, matching Eq. 24 of arXiv:1808.01005, and the A1 printed-recipe Y_B becomes 0.285 (was 0.297). The other three cases and all ULYSSES results are unaffected. Found by reading Eq. 24 against our numbers.
