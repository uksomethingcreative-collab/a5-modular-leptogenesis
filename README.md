# Leptogenesis in the A5 modular fixed-point Littlest Seesaw models

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25297339.svg)](https://doi.org/10.5281/zenodo.25297339)

**Version 1.1.** The key conventions and results were reproduced by an independent check (see docs/independent_check.md). New in v1.1: an approximate supersymmetric re-run (`susy/`), which confirms the same ordering pattern.

This repository checks whether the five A5 modular fixed-point models of Shang, Lu, Ding & King (2026), [arXiv:2601.09598](https://arxiv.org/abs/2601.09598) (cases II, III, VII, VIII and IX), can produce the observed baryon asymmetry of the Universe through thermal leptogenesis. These models predict sin²θ₁₂ ≈ 0.305, so they remain viable after JUNO's 2026 measurements. The paper fits the neutrino data but does not compute leptogenesis. We do, using the published ULYSSES code.

## Headline results

- All five models have non-orthogonal Dirac columns (|cos| = 0.63–0.74), so leptogenesis is not forbidden.
- With the two heavy-neutrino masses free, all five can produce η_B ≈ 6.1×10⁻¹⁰ with the correct sign in ULYSSES (density-matrix and Boltzmann treatments), but each case requires a particular heavy-neutrino ordering:
  - **II:** robust for M_sol < M_atm, from M₁ ≈ 10¹¹ GeV.
  - **III:** needs M_sol > M_atm.
  - **VII and VIII:** need M_sol < M_atm, from a few ×10¹⁰ GeV.
  - **IX:** only in a narrow window.
- All five give Σmν = 58.9 meV (m₁ = 0), inside DESI DR2's ΛCDM bound, and δ values allowed by T2K+NOvA.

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

Josh Butler, independent researcher, Stafford, UK. Cite as: J. Butler, *Leptogenesis in the A5 modular fixed-point Littlest Seesaw models*, v1.0 (2026), Zenodo, doi:[10.5281/zenodo.25297339](https://doi.org/10.5281/zenodo.25297339). See also `CITATION.cff`.

The code is released under the MIT licence (`LICENSE`), and the text under CC BY 4.0.
