# Leptogenesis in the A5 modular fixed-point Littlest Seesaw models

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25309130.svg)](https://doi.org/10.5281/zenodo.25309130)

**Version 1.6.** Pre-flight checks (note Section 7): rephasing invariance; a benchmark against King, Molina Sedgwick & Rowley (2018), which reproduces their signs and phases but gives a Y_B about 3.4× smaller (ULYSSES and a standard analytic recipe agree with each other; cause not identified); fit-region robustness; and corrected robust windows for cases II and III.

**Version 1.5.** Adds radiative resonant leptogenesis (note Section 4g, with an independent check in docs/independent_check_radiative.md). If the two heavy neutrinos are exactly degenerate at the GUT scale, running supplies the needed splitting. In the MSSM, cases I, III, IV, V, VII and VIII then make matter within JUNO-compatible tan β windows (IV marginally); VI makes antimatter; II and IX are disfavoured. The SM version fails. Section 4h shows that the source paper's modular assignments cannot themselves enforce the degeneracy (the two heavy neutrinos always have different modular weights), so the scenario is conditional on physics beyond these models.

**Version 1.4.** Adds resonant (near-degenerate) leptogenesis down to ~TeV, which avoids the gravitino problem of the supersymmetric versions (note Section 4f), with an independent check (docs/independent_check_resonant.md). For I and III–VIII, the ordering that makes matter is the same as in the hierarchical regime. II and IX are flavour-driven and fragile. This needs a mass degeneracy of about 10⁻⁹ at 1 TeV, which the models do not explain.

**Version 1.3.** Adds renormalisation-group running of the predictions (note Section 4d), with an independent check (docs/independent_check_running.md): negligible in the SM and for tan β ≲ 10, but at large tan β JUNO's sin²θ₁₂ constrains tan β case by case. Also adds a map of which experiment tests which case (Section 4e), and a small Page–Wootters demonstration in `demos/` (unrelated to the leptogenesis results).

**Version 1.2.** Adds four more A5 cases (I, IV, V, VI), with an independent check (docs/independent_check_extra.md). Eight of the nine JUNO-compatible A5 cases make matter from a zero initial abundance, each with a required heavy-neutrino ordering; the two best-fitting cases (I, IV) need the highest scale (≳10¹² GeV). See note Section 4c.

**Version 1.1.** The key conventions and results were reproduced by an independent check (see docs/independent_check.md). New in v1.1: an approximate supersymmetric re-run (`susy/`), which keeps the same ordering pattern for II, III, VII and VIII, with its own referee report (docs/independent_check_susy.md). v1.1 also fixes a bug in ULYSSES 3.0.2's two-flavour solver (note Section 6). As a result, **case IX is downgraded**: it now works only if the heavy neutrinos start in thermal equilibrium.

This repository checks whether the five A5 modular fixed-point models of Shang, Lu, Ding & King (2026), [arXiv:2601.09598](https://arxiv.org/abs/2601.09598) (cases II, III, VII, VIII and IX), can produce the observed baryon asymmetry of the Universe through thermal leptogenesis. These models predict sin²θ₁₂ ≈ 0.305, so they remain viable after JUNO's 2026 measurements. The paper fits the neutrino data but does not compute leptogenesis. We do, using the published ULYSSES code.

## Headline results

- All five models have non-orthogonal Dirac columns (|cos| = 0.63–0.74), so leptogenesis is not forbidden.
- With the two heavy-neutrino masses free, all five can produce η_B ≈ 6.1×10⁻¹⁰ with the correct sign in ULYSSES (case IX only from a thermal initial abundance), but each case requires a particular heavy-neutrino ordering:
  - **II:** robust only for 1/5 ≲ M_sol/M_atm ≲ 1/2, from M₁ ≈ 2×10¹¹ GeV (corrected in v1.6).
  - **III:** needs M_sol > M_atm, robustly for M_sol/M_atm ≳ 5 at ≈ 1–2×10¹² GeV.
  - **VII and VIII:** need M_sol < M_atm, from a few ×10¹⁰ GeV.
  - **IX:** only near x ≈ 0.7–0.8, and only if the heavy neutrinos start in thermal equilibrium (downgraded in v1.1).
- **v1.2, four more cases:** V and VI are robust for M_sol < M_atm from ≈ 6×10¹⁰ GeV. I and IV need M_sol > M_atm and ≳ 10¹² GeV (marginal; IV is not viable below 3×10¹² GeV in a consistent one-flavour treatment). IV/VI are exact CP mirror images, and I/V approximate ones.
- All nine give Σmν = 58.9 meV (m₁ = 0), inside DESI DR2's ΛCDM bound, and δ values allowed by T2K+NOvA.

The full write-up is in [`docs/note.md`](docs/note.md).

## Reproducing

```
pip install -r requirements.txt
cd code
python a5_cases.py      # reconstructs the five cases; compare with the paper's masses
python a5_lepto.py      # leptogenesis at benchmark points (ULYSSES)
python a5_scan.py 2DME  # full scan (slow); results are already stored in data/
python a5_balanced.py   # optional "balanced hill" add-on, which reads the stored scans
cd ../susy && python validate.py && python a5_susy.py   # supersymmetric re-run
```

## Contents

- `susy/`: an approximate MSSM leptogenesis patch for ULYSSES, with validation and the A5 scan
- `check/`: the independent reproduction (scripts and scan data)
- `code/`: the reconstruction (`a5_cases.py`, `a5_mix*.py`), the leptogenesis runs (`a5_lepto.py`, `a5_scan.py`) and the add-on (`a5_balanced.py`)
- `data/`: the stored scan grids for the 2DME and 2BE2F treatments
- `docs/note.md`: the technical note
- `AI_USE.md`: how AI tools were used

## Author and licence

Josh Butler, independent researcher, Stafford, UK. Cite as: J. Butler, *Leptogenesis in the A5 modular fixed-point Littlest Seesaw models*, v1.3 (2026), Zenodo, doi:[10.5281/zenodo.25309130](https://doi.org/10.5281/zenodo.25309130) (v1.2: doi:[10.5281/zenodo.25308878](https://doi.org/10.5281/zenodo.25308878); v1.1: doi:[10.5281/zenodo.25301489](https://doi.org/10.5281/zenodo.25301489); v1.0: doi:[10.5281/zenodo.25297339](https://doi.org/10.5281/zenodo.25297339)). See also `CITATION.cff`.

The code is released under the MIT licence (`LICENSE`), and the text under CC BY 4.0.
