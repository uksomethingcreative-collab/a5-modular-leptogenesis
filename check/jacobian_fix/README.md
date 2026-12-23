# Exact Jacobian for the density-matrix solvers

Reported by the atlas gate-2 audit (uksomethingcreative-collab/modular-fixed-point-leptogenesis-atlas, 22 December 2026): the solvers fail for heavy-mass ratios M2/M1 above about 300.

Change: both `check/dme_check/mydme.py` and `susy_dme/mssm_dme.py` now pass the exact Jacobian to `solve_ivp`. The equations are affine in the abundances, so J[:,k] = rhs(z, e_k) − rhs(z, 0). `mydme.py` also computes K1 and K2 as kve(n,x)·e^−x (no cut at x = 600) and the decay term D with the scaled ratio kve(1)/kve(2), as `mssm_dme.py` already did.

Checks (scripts `cmp.py`, `big.py`; run as `python3 check/jacobian_fix/cmp.py <repo root>`; for the "before" numbers, point them at a checkout of v1.9.1, e.g. `git worktree add ../a5-v191 v1.9.1`):
- `a5_points_before/after.txt`: seven A5 points (SM, MSSM tan β = 10, MSSM tan β = 2 thermal start), 21 values, identical to all seven printed digits. No A5 result changes.
- `large_ratio_before/after.txt`: before, only the SM solver fails (ValueError) for M2/M1 ≳ 300; the MSSM solver already ran, because it used the scaled Bessel ratio. After, both run up to M2/M1 = 3333, the MSSM values are unchanged, and η_B levels off smoothly as N2 decouples.
