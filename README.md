# Leptogenesis in the A5 modular fixed-point Littlest Seesaw models

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25572055.svg)](https://doi.org/10.5281/zenodo.25572055)

Shang, Lu, Ding and King ([arXiv:2601.09598](https://arxiv.org/abs/2601.09598), JHEP 06 (2026) 036) found A5 modular fixed-point models with two right-handed neutrinos. Nine of them (cases I–IX) agree with JUNO's preliminary 2026 measurement of sin²θ₁₂. That paper does not consider leptogenesis. This repository computes thermal leptogenesis for those nine cases with the public ULYSSES code.

**Main result (non-supersymmetric treatment).**
- Eight of the nine cases can produce the observed baryon asymmetry from a vanishing initial heavy-neutrino abundance.
- Each needs a specific ordering of its two heavy neutrinos:
  - V, VI, VII and VIII work robustly with M_sol < M_atm, from M₁ ≈ 3–6×10¹⁰ GeV;
  - II works only for 1/5 ≲ M_sol/M_atm ≲ 1/2;
  - I, III and IV need M_atm < M_sol at ≳ 10¹² GeV, where the result is treatment-dependent;
  - IX works only from a thermal initial abundance.
- The two best-fitting cases (I and IV) are among the hardest to make work.

**Supersymmetry.** The source models are supersymmetric. A full MSSM density-matrix treatment keeps every ordering conclusion and lowers the required scale by about 2–3× for II, VI, VII and VIII (lowest: VIII, 7.7×10⁹ GeV). The gravitino is then the binding constraint. With a gravitino of 0.1–1 PeV, only VIII and V survive, and they need a higgsino LSP of about 100–125 GeV. With a gravitino above about 1–40 PeV, all the M_sol < M_atm cases survive. The source paper's modular assignments cannot themselves make the two heavy neutrinos degenerate.

**Also in the note:**
- a joint GUT-scale fit with the baryon asymmetry included, which leaves every low-energy prediction unchanged to ≤ 0.5°;
- flavour-decoherence and scattering checks, which show exactly where I, III and IV are treatment-dependent;
- a detailed workup of case VIII: δ = 215–217°, sin²θ₂₃ = 0.569–0.585, testable at DUNE and Hyper-K;
- and, in a separate outlook document ([`docs/outlook.md`](docs/outlook.md)), exploratory work: SU(5) feasibility, a link to inflation, the flavour modulus as inflaton or dark matter, and dark energy.

| Case | sin²θ₁₂ | δ | Ordering needed | M₁ (GeV) | Status |
|---|---|---|---|---|---|
| V | 0.295 | 291° | M_sol < M_atm | ≈ 6×10¹⁰ | robust |
| VI | 0.303 | 281° | M_sol < M_atm | ≈ 6×10¹⁰ | robust |
| VII | 0.305 | 332° | M_sol < M_atm | ≈ 3×10¹⁰–10¹¹ | robust |
| VIII | 0.305 | 216° | M_sol < M_atm | ≈ 10¹¹ | robust |
| II | 0.305 | 183° | 1/5 ≲ M_sol/M_atm ≲ 1/2 | ≈ 2×10¹¹ | narrow window |
| III | 0.305 | 208° | M_atm < M_sol | ≈ 1–2×10¹² | high scale, treatment-dependent |
| I | 0.295 | 249° | M_atm < M_sol | ≈ 0.6–2×10¹² | high scale, treatment-dependent |
| IV | 0.303 | 259° | M_atm < M_sol | ≈ 2–3×10¹² | marginal |
| IX | 0.305 | 357° | M_sol/M_atm ≈ 0.7–0.8 | ≈ 1–2×10¹¹ | thermal start only |

Each ordering is tied to the sign of sin δ that the case predicts: CP conjugation flips both δ and the asymmetry.

The core write-up is [`docs/note.md`](docs/note.md): method, results for the nine cases, the supersymmetric version and the gravitino, renormalisation-group running, which experiment tests which case (with case VIII in detail), and validation, including a benchmark against King, Molina Sedgwick and Rowley (2018) and a bug found in ULYSSES 3.0.2, which has been reported upstream.
Exploratory follow-ups (low-scale leptogenesis, SU(5), inflation, dark matter, dark energy) are in [`docs/outlook.md`](docs/outlook.md).

Version history is in [`CHANGELOG.md`](CHANGELOG.md).

## Reproducing

```
pip install -r requirements.txt
cd code
python a5_cases.py && python a5_extra_check.py   # reconstruct the nine cases; compare with the paper
python a5_scan.py 2DME                           # main scan (slow); results stored in data/
python a5_scan_extra.py dme0                     # cases I, IV, V, VI
cd ../preflight && python king2018.py && python rephasing.py && python robust_windows.py
```

## Contents

- `code/`: reconstruction of the cases, leptogenesis runs, resonant scans, and `uls_fix.py` (the ULYSSES 2BE2F fix)
- `susy/`, `running/`, `radiative/`: supersymmetric patch, RG running, radiative resonant analysis
- `preflight/`: validation (rephasing, 2018 benchmark, fit region, robust windows)
- `check/`: independent re-derivations' scripts, and the ULYSSES bug reproduction
- `data/`: stored scan grids
- `docs/note.md`: the core technical note; `docs/outlook.md`: exploratory follow-ups; `docs/independent_check*.md`: independent AI re-derivations; `docs/redteam_review.md`: red-team review
- `AI_USE.md`: how AI tools were used

## Author, citation and licence

Josh Butler, independent researcher, Stafford, UK. Cite via `CITATION.cff` or the DOI badge above (each version also has its own DOI, listed in CHANGELOG.md).

The code is released under the MIT licence (`LICENSE`), and the text under CC BY 4.0.
