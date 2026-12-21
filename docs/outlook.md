# Outlook and explorations: A5 modular fixed-point Littlest Seesaw models

Josh Butler (independent researcher, Stafford, UK). Companion to the core note, [`note.md`](note.md). This document holds the exploratory work that grew out of the core leptogenesis analysis. It keeps the core note's section numbers (8.x), so cross-references still work. It is exploration, not the main result: the main result (the heavy-neutrino ordering for the nine cases and the case-VIII prediction) is in the core note, Sections 1–7 and 9.

## 8. Outlook: low-scale leptogenesis and the degeneracy question

The full analyses summarised here, each with an independent AI re-derivation, are in docs/low_scale_details.md.

- **Resonant leptogenesis** (details A; check: docs/independent_check_resonant.md). With nearly degenerate heavy neutrinos, every case can produce the asymmetry down to M ~ 10³ GeV, below gravitino bounds. This needs a degeneracy of d ≲ 10⁻⁹ at 1 TeV (≲ 10⁻⁶ at 10⁶ GeV). For I and III–VIII, the required ordering agrees with the hierarchical regime. II and IX are flavour-driven and fragile.
- **Radiative resonant leptogenesis** (details B; check: docs/independent_check_radiative.md). Suppose the masses are exactly degenerate at the GUT scale. Then one-loop running supplies the splitting (d ≈ 6–7.5 Γ/M), and the CP effect comes from y_τ, which fixes the sign case by case.
  - SM: fails, a factor of about 8 short.
  - MSSM: I, III, IV, V, VII and VIII produce matter within tan β windows that are compatible with JUNO and the running of Section 6 (IV marginally). VI produces antimatter. II and IX are disfavoured.
- **Can these models supply the degeneracy?** (details C). In every assignment of the source paper, the two heavy neutrinos carry different modular weights (0 and 2). These are needed for the two alignments. Their masses are therefore independent parameters, and no symmetry within that framework can make them equal. Degeneracy would need structure beyond these models, for example equal-weight assignments or a sector-exchange symmetry in a multiple-modular-symmetry realisation. In Wang and Zhou's S4 model [arXiv:1910.09473], by contrast, the modular symmetry itself makes the right-handed neutrinos degenerate. Outside modular symmetry, King, Manna, Roshan and Sil obtain the degeneracy from a global U(1)_L × Z₂ that forces an off-diagonal (Dirac-like) right-handed mass, split by higher-dimensional operators, giving resonant leptogenesis at 10⁶–10¹³ GeV [[arXiv:2412.14121]](https://arxiv.org/abs/2412.14121) and, in a GeV-scale version, Higgs-decay leptogenesis [[arXiv:2610.20729]](https://arxiv.org/abs/2610.20729). This is a model-building question we leave to specialists.

### 8.1 Towards SU(5): a no-go for the direct embedding, and the way around it

Could these cases sit inside an SU(5) grand unified theory, which would bring proton decay into the same framework? A modular SU(5) version of the Littlest Seesaw exists with three S4 symmetries (de Medeiros Varzielas, King and Levy, arXiv:2309.15901). The A5 fixed-point cases have not been embedded. We checked feasibility (`gut/`).

**Where the charged-lepton sector sits.** In all nine cases the charged-lepton mixing matrix is exactly the eigenbasis of ρ(ST) for the 3 or 3′ representation, in the basis of arXiv:1812.11289, to 4×10⁻⁴ (`gut/residual_output.txt`). So τ_ℓ = ω. At that point every weight-k multiplet obeys ρ(ST)Y(ω) = (−ω²)^(−k) Y(ω). As a result:
- a triplet form is the ST eigenvector selected by k mod 6;
- an A5-singlet form is a level-1 form, nonzero at ω only for k ≡ 0 (mod 6), since E₄(ω) = 0 and E₆(ω) ≠ 0.

**No-go.** In SU(5), 5̄ = (d^c, L) and 10 = (Q, u^c, e^c). The e^c are A5 singlets of weights k_i, so the 10_i inherit them.

- *Charged leptons.* Three independent rows need the e^c Yukawas to use all three ST eigenvectors, so k_i/2 must be distinct mod 3.
- *Up quarks.* The 10_i 10_j couplings, with a 5 or a 45 Higgs, need singlet forms of weight k_i + k_j. These survive only where k_i/2 + k_j/2 ≡ 0 (mod 3). M_u then has the texture [[a,0,0],[0,0,b],[0,c,0]] in that basis:
  - with only a 5 Higgs (b = c), two up-type quarks are degenerate;
  - with a 45 Higgs the masses can be split, but only with fine tuning.
- *Down quarks.* M_d = M_eᵀ, up to Clebsch factors, makes the left-handed down rotation trivial.
- *Result.* The CKM matrix is the identity. An enumeration of all 162 weight assignments with distinct residues (k_i ≤ 16), with random 5 and 45 couplings and independent Clebsches, gives quark mixing below 4×10⁻⁸ in every trial (`gut/nogo_output.txt`).

So **no SU(5) embedding in which the 10-plets are A5 singlets of the charged-lepton modulus, at exactly τ_ℓ = ω, can produce quark mixing.** This holds for all nine cases.

**The way around it.** The quark sector needs flavour structure of its own: for example a further modulus, weighton fields, or fixed-point deviations in the quark sector only. SU(5) then ties the left-handed down-quark rotation to the right-handed charged-lepton rotation, because both live in the 10. That reaches the PMNS matrix only through θ_L ≈ θ_R m_i/m_j, so it is suppressed by charged-lepton mass ratios. Applied to case VIII (`gut/leakage_output.txt`):

| Right-handed rotation size | max shift in sin²θ₁₂ | max shift in sin²θ₂₃ | max shift in δ |
|---|---|---|---|
| CKM-sized (natural in SU(5)) | 0.0007 | 0.0025 | 0.6° |
| maximal (worst case) | 0.0033 | 0.059 | 8.4° |

With CKM-sized right-handed rotations, which is natural because they then are the down-quark mixing, VIII's predictions stay inside their own Δχ² ≤ 9 window. A realistic SU(5) completion is therefore possible. It needs:
- extra quark-sector structure;
- the usual non-minimal Higgs content for the down-quark and charged-lepton mass ratios;
- quark mixing that enters mainly through the 10.

**What it would and would not give.** Gauge-mediated (dimension-6) proton decay in such a completion would have its overall rate set by the unification scale. Its channel pattern would be set mostly by the new quark-sector structure. The fixed-point charged-lepton rotation enters only through the 5̄ current (d^c with L), so how much of VIII's flavour fingerprint survives into the decay channels needs the full model. We do not claim it. Whatever the GUT, there is a model-independent link: the electroweak sphalerons that converted the lepton asymmetry into baryons are the same B+L-violating, B−L-conserving transitions that make nucleons unstable at zero temperature through instantons. That rate is suppressed by about e^(−4π/α_W) ~ 10⁻¹⁷⁰ ('t Hooft 1976). Because both those transitions and dimension-6 proton decay conserve B − L, the B − L asymmetry made by the heavy neutrinos is never removed by them.

### 8.2 Linking to inflation: reheating, the spectral index and inflaton-fed leptogenesis

Leptogenesis needs the universe to have been hot enough, and the reheating temperature T_RH also fixes how many e-folds of inflation N* separate the CMB pivot scale from the end of inflation. That gives a two-way link between the inflation model and the leptogenesis scale. Code is in `inflaton/`.

**Reheating sets the inflation predictions.** We take the hilltop-with-valley family V = V₀(1 − (φ/μ)^p)² and Starobinsky as reference. N* follows from the expansion history (Planck 2018 X, eq. 47; matter-like reheating, k* = 0.05 Mpc⁻¹), solved self-consistently with the CMB normalisation (`inflaton/inflation/reheat_link.py`). N* = 52–57, not 60, for T_RH between 10¹⁰ GeV and instant reheating. Across the family with r < 0.034, the highest n_s is (`inflaton/inflation/max_ns_output.txt`, steep-hill limit p → ∞):

| T_RH | highest n_s (r < 0.034) | r there | Starobinsky n_s |
|---|---|---|---|
| ≈ 10⁷ GeV | ≈ 0.964 | ≈ 0.034 | 0.961 |
| 10¹⁰ GeV | 0.9656 | 0.033 | 0.963 |
| instant | 0.968 | 0.029–0.034 | 0.965 |

Against n_s = 0.9682 ± 0.0032 (CMB) the family is fine with fast reheating and about 1.3σ low at 10⁷ GeV. Against the CMB+DESI value of about 0.973 it is 1.6σ to about 3σ low. The highest-n_s members all have r ≈ 0.03, at the current bound and within reach of BICEP Array, Simons Observatory and LiteBIRD. The inflaton mass is 1.8–2.3×10¹³ GeV throughout.

**Inflaton-fed leptogenesis.** The inflaton is heavier than case VIII's heavy neutrinos, so it can decay into them directly. If it decays to pairs of N₁ with branching ratio BR, instantaneously at T_RH, it injects Y_N₁ = (3/2) BR T_RH/m_φ. We evolve this with the density-matrix solver from z_RH = M₁/T_RH, with washout, inverse decays and thermal production all included (`inflaton/nonthermal.py`; m_φ = 2.2×10¹³ GeV; case VIII, x = 0.1). The lowest T_RH giving η_B = 6.12×10⁻¹⁰ for BR = 1 (`inflaton/nonthermal_output.txt`) is:

| M₁ (GeV) | ε₁ | lowest T_RH, SM | lowest T_RH, MSSM (tan β = 10) |
|---|---|---|---|
| 3×10¹⁰ | 1.5×10⁻⁶ | — | 1.2×10⁹ |
| 10¹¹ | 5.0×10⁻⁶ | 7.2×10⁸ | 3.7×10⁸ |
| 3×10¹¹ | 1.5×10⁻⁵ | 2.4×10⁸ | 1.2×10⁸ |
| 10¹² | 5.0×10⁻⁵ | 7.2×10⁷ | 3.7×10⁷ |
| 3×10¹² | 1.5×10⁻⁴ | 2.4×10⁷ | 1.2×10⁷ |

The required T_RH falls as 1/M₁, the analytic non-thermal scaling, down to the kinematic limit M₁ < m_φ/2 ≈ 10¹³ GeV. That limit corresponds to T_RH ≈ 7×10⁶ GeV (SM) and 3×10⁶ GeV (MSSM). For smaller BR the required T_RH scales up as 1/BR. The thermal minimum is about 10¹⁰ GeV, so inflaton-fed leptogenesis lowers it by a factor of 100 to 1000.

(A numerical note: the solver in `check/dme_check/mydme.py` sets the Bessel functions to zero above z = 600, which stops injected heavy neutrinos from decaying at very low T_RH. `susy_dme/mssm_dme.py` now uses the exact scaled ratio K₁/K₂. Thermal results are unchanged; for example, VIII and V reproduce their Table 3b points to 0.7%.)

**What follows.**

1. *Supersymmetry is rescued.* At T_RH ≈ 10⁷ GeV the gravitino → LSP bound of Section 5.2 allows LSP masses up to about 140 TeV, so any LHC-allowed wino or higgsino is fine. The gravitino need only be heavy enough to escape nucleosynthesis bounds at that T_RH, roughly tens of TeV.
2. *The price is paid in n_s.* Lower reheating means fewer e-folds and a redder spectrum: the highest n_s drops from about 0.968 to about 0.964, and the tension with CMB+DESI grows to about 3σ.
3. *So the two pictures make different predictions:*
   - **Hot reheating** (SM, thermal leptogenesis at ≥ 10¹⁰ GeV): n_s up to 0.968 and r ≈ 0.03;
   - **Cool reheating** (supersymmetric, inflaton-fed at about 10⁷ GeV): n_s ≲ 0.964 and r ≈ 0.034.

   CMB experiments of the next decade, aiming at σ(n_s) ≈ 0.002, can tell these apart. In this framework a precise n_s measures how hot the universe got, and therefore how the matter was made.

**Testing the fork against current data** (`inflaton/inflation/forks.py`). We take the highest n_s the family reaches with r < 0.034, for each reheating temperature, and compare it with n_s = 0.9682 ± 0.0032 (CMB) and 0.9728 ± 0.0029 (CMB+DESI DR2), both from arXiv:2512.10613:

| Fork | T_RH (GeV) | best n_s | low by, CMB | low by, CMB+DESI |
|---|---|---|---|---|
| Cool (inflaton-fed) | 3×10⁶ – 10⁸ | 0.9638–0.9646 | 1.1–1.4σ | 2.8–3.1σ |
| Hot (thermal) | 10¹⁰ – instant | 0.9657–0.9683 | 0.0–0.8σ | 1.5–2.4σ |

Today's data mildly prefer the hot fork. The size of that preference depends on whether DESI BAO is included, and DESI BAO is itself in about 2–3σ tension with the CMB under ΛCDM. In both forks the highest-n_s members sit at r ≈ 0.033–0.034, so r does not separate them. The forks' best n_s differ by 0.0037, which is only about 1.9σ at a future σ(n_s) = 0.002. The fork is therefore a lean, not a decisive test. It is also sensitive to the equation of state during reheating, here assumed matter-like. What does separate the forks is supersymmetry: the cool fork is what supersymmetric versions need at about 10⁷ GeV, while the hot fork needs either no supersymmetry or a gravitino heavier than about a PeV. A measurement of r well below 0.03 would put the whole hilltop family, and both forks, under pressure.

**Narrowing the hot fork.**

- *Its lower edge.* In the SM the lowest reheating temperature for thermal leptogenesis is 1.4×10¹⁰ GeV for case VIII (at M₁ ≈ 5×10¹⁰ GeV) and about 2×10¹⁰ GeV for V (`inflaton/hot_trh_sm_output.txt`). These are close to the MSSM values of Section 5.2.
- *n_s and r cannot pin T_RH on their own.* At a measured r = 0.03, n_s moves by about 0.0027 between T_RH = 10¹⁰ GeV and instant reheating. It moves by about 0.0045 between hill shapes p = 4 and p → ∞ (`inflaton/inflation/hot_band_output.txt`). The two effects are degenerate, so the CMB constrains a combination of the hill's shape and the reheating temperature. The hot fork predicts n_s = 0.961–0.968 at r = 0.03, and 0.959–0.968 at r = 0.02. A robust n_s ≥ 0.970 would exclude the whole family, in both forks.
- *The decisive test is the inflationary gravitational-wave background at 0.1–10 Hz.* Modes that re-entered the horizon during reheating are suppressed, and the knee sits at f ≈ 1.4 Hz × (T_RH/10⁷ GeV) in the convention of Nakayama et al. (arXiv:0802.2452). Our own horizon-entry estimate is about 5 times lower (`inflaton/inflation/gw_knee_output.txt`).
    - For the cool fork, with T_RH = 3×10⁶–10⁸ GeV, the knee falls inside the DECIGO/BBO band.
    - For the hot fork, with T_RH ≥ 1.4×10¹⁰ GeV, the knee is at kHz or above, and the band sees a flat plateau of Ω_GW h² ≈ 4×10⁻¹⁷ for r = 0.03.
    
    Studies of these proposed missions find that T_RH can be measured when it is about 10^6.5–10^7.5 GeV (arXiv:1406.1666), and that a detection of the flat spectrum gives a lower bound on T_RH (arXiv:1010.5246). A future space interferometer would therefore separate the forks cleanly. It would see a knee in the cool fork and a flat spectrum in the hot fork, which the CMB tilt cannot do.

**Can the wide hill reheat hot enough?** (`inflaton/inflation/coupling_window_output.txt`). The hot fork needs T_RH ≥ 1.4×10¹⁰ GeV, which means an inflaton decay width Γ ≥ 275 GeV for m_φ ≈ 2.2–2.4×10¹³ GeV. The coupling must also not spoil the hill: the one-loop correction during inflation, with the field at φ ≈ μ_hill, must stay below about 1% of V₀.

| Channel | Moderate hill (p = 6, μ = 30 M_Pl) | Steepest hill (p = 64, μ = 364 M_Pl) |
|---|---|---|
| φ → HH, coupling μ_H φ\|H\|² | 3.9×10⁸ to 2.1×10¹² GeV: open | 4.1×10⁸ to 2.1×10¹¹ GeV: open |
| φ → NN, Yukawa y | 1.8×10⁻⁵ to 1.7×10⁻⁴: open | needs y ≥ 1.7×10⁻⁵ but flatness allows y ≤ 1.5×10⁻⁵: closed |

So the main line is self-consistent. A trilinear Higgs coupling, with the sign that keeps the Higgs stable during inflation, reheats the universe hot enough for thermal leptogenesis in case VIII. For the steepest hills the inflaton cannot instead feed the heavy neutrinos directly, because the field excursion is too large. The same flatness limit caps T_RH at roughly 10¹³–10¹⁴ GeV, so the hot fork's practical n_s ceiling is about 0.967, not the instant-reheating value of 0.968. These estimates use a crude one-loop criterion (logarithm ≈ 10, 1% of V₀) and should be read as orders of magnitude.

Caveats: instantaneous inflaton decay; production during reheating at temperatures above T_RH is not included; and BR(φ → N₁N₁) ≈ 1 is assumed, which needs an inflaton coupled mainly to the right-handed neutrinos.

### 8.3 Feasibility: the flavour modulus as the inflaton (exploratory)

In modular models the modulus τ plays the role of a "flavon": its resting point fixes the mixing. King and Wang showed that τ can also be the inflaton. In their model it starts near τ = i and ends exactly at the de Sitter vacuum τ = ω (arXiv:2405.08924). Case VIII's charged-lepton modulus sits at exactly ω (Section 8.1). So we asked whether τ_ℓ could be the inflaton for case VIII. Code is in `modulus_inflation/`.

**Rebuild.** We derived the potential from the supergravity F-term with W ∝ H(τ)/η⁶, H = 1 + αδ:

V ∝ [(2 Im τ)²/3 · |H′ − (3i/2π) Ĝ₂ H|² + (A − 3)|H|²] / [(2 Im τ)³ |η|¹²],

which reduces to their Eq. 7 for H = 1. Checks:
- τ = i becomes a saddle at A = 3.596, as in the paper;
- the modified best fit (A = 3.636, α = −2.73×10⁻³) gives n_s = 0.966 at N = 55, as in the paper (`modulus_inflation/kw_check_output.txt`), when we use *their* field normalisation. The normalisation check below shows their field is √2 times the canonical one; the numbers in this section are corrected for that;
- our r is 10⁻⁶ to a few ×10⁻⁵, within an order of magnitude of theirs.

**Results** (`modulus_inflation/feasibility_output.txt`):

- **Flavour.** The vacuum is exactly τ = ω, so case VIII's charged-lepton sector, and with it every VIII prediction, is untouched. By contrast, a vacuum displaced from ω by about 0.02, as in Ding et al. (arXiv:2411.18603), would perturb U_ℓ at O(10⁻²) and blur VIII's ±1° δ prediction.
- **Inflaton.** In the standard normalisation, retuned to Planck n_s (A = 3.605–3.617, α = −2.73×10⁻³), the inflaton mass at ω is m_φ ≈ 1.2–2.0×10¹² GeV, with H_inf ≈ 4–7×10¹¹ GeV. (Their normalisation at their benchmark gives 2.4×10¹² GeV.) That is heavy enough to decay into heavy neutrinos with M₁ < m_φ/2 ≈ 0.6–1.0×10¹² GeV. In the small-field A4 model of Ding et al. the inflaton was too light (≲ 10⁸ GeV), and leptogenesis failed there.
- **Reheating.** Planck-suppressed modulus decay, Γ = c² m_φ³/(4π M_Pl²), gives T_RH ≈ 4×10⁷ to 8×10⁸ GeV for c = 0.3–3 (`modulus_inflation/feasibility_std_output.txt`; it was 10⁸–10⁹ GeV before the normalisation correction). That is too cool for thermal leptogenesis, which needs at least 1.4×10¹⁰ GeV. It can suit inflaton-fed leptogenesis (Section 8.2) with M₁ up to the kinematic limit, but only for c ≳ 1–3. At c = 3 it needs BR(φ → N₁N₁) ≥ 0.10–0.63 (SM) or 0.05–0.32 (MSSM), depending on M₁ and m_φ. At c = 0.3 it would need BR > 1, which is impossible. If the heavy-neutrino masses depend on τ_ℓ, the φ → NN coupling is also Planck-suppressed, of order M_N/M_Pl. The branching ratio is then roughly (2M₁/m_φ)² × O(1), about 10–30% near the kinematic limit, which is in the required range. This is the model-building condition: the heavy neutrinos must feel the inflaton modulus. In the source paper they carry weights only under their own moduli.
- **Spectral index.** With self-consistent reheating, N* ≈ 49–50. The published best fit then drops to n_s ≈ 0.962, but α ≈ −3×10⁻³ restores n_s ≈ 0.966 at N* = 49.5 (`modulus_inflation/scan_ns_output.txt`). So n_s is tunable here, not a prediction.
- **Gravitational waves.** r ≈ 3–9×10⁻⁶ (standard normalisation). A B-mode detection at r ≈ 0.03 would exclude this scenario, while the wide hill of Section 8.2 requires such a detection. The reheating knee of Section 8.2 would sit at about 10–100 Hz, but with Ω_GW ~ 10⁻²⁰ it is unobservable.

**Verdict.** The scenario is feasible but not yet a model. It would make the flavour modulus the hill, the flavour-setter and the source of the heavy neutrinos. Its sharp predictions are:
- no detectable primordial B-modes;
- case VIII's δ ≈ 216° with an upper-octant θ₂₃;
- M₁ just below m_φ/2;
- T_RH ≈ 10⁸–10⁹ GeV (corrected: 4×10⁷–8×10⁸ GeV), which is compatible with a supersymmetric gravitino.

What is missing is an explicit assignment in which the heavy-neutrino masses depend on τ_ℓ without disturbing VIII's structure, and a proper reheating calculation with the waterfall field that ends inflation. Section 8.4 shows that, with the vacuum at exactly ω, the first of these cannot work: the residual symmetry forbids the needed decay.

**Normalisation check against King and Wang (2405.08924, v3; `modulus_inflation/kw_normalisation.py`, `kw_retune.py`, `kw_mass_fixed_output.txt`).** From their Kähler potential K = −3 log(2 Im τ), the metric is K_ττ̄ = 3/(4(Im τ)²). With the standard kinetic term K_ττ̄|∂τ|² (K = |Φ|² gives canonical Φ = (a+ib)/√2), their fields t = e^{−ρ/√3} and θ = 2 arctan(e^{x/√3}) give L_kin = ¼[(∂ρ)² + (∂x)²]. So the canonical fields are ρ/√2 and x/√2. This agrees with the α-attractor result T = e^{−√(2/3)φ} for K = −3 log(T + T̄). Their Eq. 9 (checked on the v3 PDF, page 3) reads L_kin = 3 (∂t, ∂θ) diag(t⁻², csc²θ) (∂t, ∂θ)ᵀ. With their substitutions this gives (∂ρ)² + (∂x)². The text then states L = ½[(∂ρ)² + (∂x)²]. We get L_kin = ¼[csc²θ (∂ρ)² + (∂x)²], i.e. ¼(∂x)² on the inflationary path ρ = 0, the standard result for this Kähler potential, where the text states ½. Are we missing a convention? We have not been able to find one, An independent, blind re-derivation (docs/independent_check_kw_normalisation.md) found the same ¼ and no standard convention giving ½; whether the factor carries into their n_s, r and e-fold numbers cannot be settled without their code or a recomputed benchmark. Their analytic slow-roll formulas (e.g. Eq. 18, ε ≈ 0.750x⁶ from V ≈ 1 − 0.306x⁴) treat x as canonical, so the factor propagates into n_s and r. A plausible origin, our inference only: the real-coordinate Hessian of K, ∂²_{Im τ}K = 3/(Im τ)², used with a ½, reproduces their stated ½(∂x)². The complex Kähler metric is 3/(4(Im τ)²), which is 4× smaller. The effect of using x as if it were canonical:
- **Their benchmark is excluded in the standard normalisation:** A = 3.636, α = −2.73×10⁻³ gives n_s ≈ 0.930 at N = 55 (their normalisation: 0.964–0.966).
- **The model survives after retuning:** A = 3.6055 or 3.6174 (same α) gives n_s = 0.968 at N = 55, with r = 3×10⁻⁶ or 9×10⁻⁶ and m_φ(ω) = 1.2×10¹² or 2.0×10¹² GeV.
- **What changes:** benchmark values, r, the inflaton mass and everything that depends on them. The model's viability does not.

The authors may well use a convention we have not identified, so this is a question, not a claim of an error: as we read it, their stated canonical fields do not seem to follow from their stated Kähler potential and kinetic term, and we would welcome a correction if we have misread it. The numbers below use the standard normalisation; with theirs, the benchmark values in their paper apply unchanged. The corrected numbers above are used everywhere in this note. Section 8.4's conclusion gets stronger: a lighter inflaton reheats less, so the |u₀| needed for reheating moves further from the |u₀| ≲ 0.003 that VIII needs. Section 8.10 already used the standard normalisation.

### 8.4 A selection rule: the fixed point that protects the predictions also protects the inflaton from decaying

Section 8.3 left one condition open: the modulus must decay into the heavy neutrinos. At exactly τ = ω this is forbidden by the residual symmetry. Code and outputs are in `modulus_inflation/`. The argument was checked by an independent referee pass, whose corrections are included below.

**The rule.** γ = ST fixes ω, with cω + d = −ω². The modulus fluctuation transforms as δτ → ω² δτ, so it has weight +2 in the matter convention Φ → (cτ + d)^(−k) Φ (checked numerically in `modulus_inflation/residual_decay_output.txt`). The residual Z₃ is exact at the vacuum. It acts as an R-symmetry, because W → −W. So δτ, which carries a nontrivial charge, cannot couple linearly to any residual-neutral final state.

Any pair with a nonzero mass term at ω is neutral. That includes:
- a single heavy neutrino pair N₁N₁;
- particle–antiparticle pairs;
- |H|²;
- gauge-boson pairs;
- gravitino pairs.

The physical, Kähler-normalised derivative coupling is the Maass derivative. At ω this reduces to the Serre derivative D f = f′ − (πi w/6) E₂ f, because Ê₂(ω) = E₂(ω) − 3/(π Im ω) = 0. The Serre derivative of a nonvanishing singlet form vanishes at ω. For example D E₆ ∝ E₄², numerically 4×10⁻¹¹ against |E₆′| ≈ 10. The plain holomorphic derivative f′(ω) is not zero, which is why the distinction matters. Equivalently, the gradients of the modular invariants √((2 Im τ)^w |f|²) for E₆, E₆² and Δ vanish at ω to 10⁻⁹.

**What survives.**

- *Flavour-changing three-body decays* through ∂_τ Y_ℓ · δτ · L e^c H_d, with coupling y′/M_Pl. These give T_RH of roughly 10⁴–10⁶ GeV (an order-of-magnitude estimate that depends on the model). That is above the nucleosynthesis bound, but far too low for thermal or inflaton-fed leptogenesis at M₁ ≳ 10¹⁰ GeV.
- *Couplings through the neutral cubic invariant u³*, e.g. u³N₁N₁. After inflation the amplitude is large, |u| ≈ 0.27 from i to ω, so a nonlinear condensate decay is not negligible at first. It switches off as the amplitude redshifts and leaves an incomplete-decay remnant. This needs a numerical treatment, which we have not done.
- *φ → N L H_u* would be allowed if the Dirac Yukawas depended on τ_ℓ. In the source models they depend on τ_atm and τ_sol instead.
- *Anomalies.* An uncancelled modular anomaly would give a linear δτ F F̃ coupling. With Green–Schwarz cancellation its coefficient is proportional to Ê₂(ω) = 0. We assume anomaly freedom.
- *Gravitinos.* F_τ = 0 at ω, so there is no moduli-induced gravitino problem.

**The trade-off away from ω** (`modulus_inflation/offset_tradeoff_output.txt`). If the vacuum sits a distance |u₀| from ω, the neutral-pair couplings switch on in proportion to |u₀|. But the charged-lepton mixing also rotates, by O(|u₀|) and O(|u₀|²) with O(1) coefficients:

| \|u₀\| | max shift in δ | T_RH (c = 1) | inflaton-fed leptogenesis for VIII |
|---|---|---|---|
| 0.001 | 0.9° | 9×10⁵ GeV | impossible |
| 0.003 | 2.6° | 3×10⁶ GeV | impossible |
| 0.01 | 8.8° | 9×10⁶ GeV | impossible |
| 0.1 | up to 180° | 9×10⁷ GeV | needs BR ≥ 0.43 (MSSM), 0.84 (SM) |
| 0.3 | up to 180° | 3×10⁸ GeV | needs BR ≥ 0.14 (MSSM), 0.28 (SM) |

VIII keeps its ±1° δ prediction only for |u₀| ≲ 0.001–0.003. The modulus reheats enough for VIII's leptogenesis only for |u₀| ≳ 0.1. These two windows do not overlap.

**Conclusion.** The flavour modulus cannot be both VIII's exact fixed point and the field whose decay makes VIII's matter. The same residual symmetry that makes the predictions sharp also locks the modulus against the decays it would need. One route remains open: a separate, residual-neutral field, such as the waterfall field that ends King–Wang inflation (their toy Appendix C), could do the reheating and feed the heavy neutrinos. That makes it a two-field picture again, and the modulus's own oscillation then still needs the decay analysis above. **Attribution.** The underlying principle is not new. Moduli stabilised at points of enhanced symmetry are charged under the residual symmetry, which has been discussed in string phenomenology as a possible solution to the cosmological moduli problem (arXiv:hep-th/9806124, hep-th/0003175). Moduli trapping at enhanced symmetry points has also been studied in modular flavour models (arXiv:2307.13230). Ding et al. (arXiv:2411.18603) note that the residual symmetry at ω complicates flavour and choose a minimum slightly away from it, but do not state the decay rule. What this section adds is narrower: the rule applied to modular-flavour inflation with inflaton-fed leptogenesis, and the quantitative trade-off for case VIII, whose two windows do not overlap. We have not found that application in the literature, but our search was limited.

### 8.5 Could the protected modulus be the dark matter? (feasibility: no testable version)

The selection rule of Section 8.4 makes a modulus at exactly ω long-lived, so we checked whether the flavour modulus could be the dark matter (`modulus_inflation/modulus_dm_output.txt`).

- **Lifetime.** Same-flavour pairs, γγ and e⁺e⁻ are forbidden at any order while the residual symmetry is exact. What remains are flavour-changing pairs with couplings g ≈ κ·max(m_i, m_j)/M_Pl:
    - above the μe threshold (106 MeV), φ → μe gives lifetimes of 10¹²–10¹⁶ s for κ = 1, far too short for dark matter;
    - below it, only flavour-changing neutrino pairs remain, with lifetimes of 10³⁵–10⁴⁰ s.
    
    So a viable candidate must weigh less than about 106 MeV, which needs an unusually light modulus.
- **Production.** At a fixed point the classical displacement vanishes, because linear terms are forbidden, so misalignment can only come from inflationary fluctuations. The relic needs φ₀ ≈ 4×10⁹ to 7×10¹⁰ GeV. Without a Hubble-induced mass, fluctuations at H ≈ 4.7×10¹³ GeV overproduce by 10³⁶ or more. With a Hubble-induced mass of order H, the usual supergravity outcome, the field is pinned and the relic is negligible. The right abundance needs that mass tuned near the boundary between the two.
- **Signals.** In the viable window the only decays are invisible neutrino pairs, and linear couplings to matter are forbidden, so there is no fifth force either.

**Verdict.** A protected flavour modulus could be dark matter only if it is very light and its abundance is tuned, and it would then be undetectable. We do not pursue it. One by-product is a constraint rather than a model: a heavier fixed-point modulus, if produced, decays into flavour-changing lepton pairs on timescales of 10¹²–10¹⁶ s, which would inject energy after recombination.

### 8.6 What the flavour modulus fixes: shapes, not sizes

Sections 8.3–8.5 tested whether the flavour modulus, sitting at its fixed points, could also be the inflaton or the dark matter. Both answers were no. This section records what it does do, and how robust that is.

**Why fixed points.** Any modular-invariant potential is stationary at τ = i and ω (arXiv:2510.19927; arXiv:hep-th/9806124). These are the natural resting points.

**How they set the flavour.** At a fixed point a residual subgroup survives, and it forces each Yukawa vector to be one of its eigenvectors. Case VIII uses three such residual symmetries:
- ST at τ_ℓ = ω for the charged leptons;
- one stabiliser at τ_atm for the atmospheric Dirac column;
- one stabiliser at τ_sol for the solar Dirac column.

Together they fix every direction, so the mixing angles, δ, the octant and the sign of η_B (Section 3). They fix no size: m_a, r, the relative phase η, the three charged-lepton masses and M₁ are all free. The same residual symmetry also forbids linear couplings of the modulus, so it cannot be pushed off its fixed point and cannot decay into neutral pairs (Section 8.4).

**Robustness** (`modulus_inflation/robustness_output.txt`). All three moduli are displaced together by |u|, with generic O(1) coefficients along the other residual eigen-directions, and m_a, r, η are refitted to the oscillation data:

| \|u\| | max shift in δ (median) | max shift in sin²θ₂₃ (median) | worst χ² |
|---|---|---|---|
| 10⁻⁵ | 0.011° (0.003°) | 0.00005 | 0.11 |
| 10⁻⁴ | 0.10° (0.03°) | 0.0006 | 0.15 |
| 10⁻³ | 0.86° (0.33°) | 0.0047 | 0.60 |
| 3×10⁻³ | 3.8° (0.8°) | 0.013 | 1.4 |
| 10⁻² | 16° (2.6°) | 0.057 | 36 |

VIII's ±1° prediction needs |u| ≲ 10⁻³. Statistical studies of flux vacua find moduli typically within |δτ| ≈ 10⁻⁵ of fixed points (Ishiguro, Okada, Otsuka, arXiv:2206.04313). At that level VIII's predictions move by about 0.01°. On the other hand, generating the charged-lepton hierarchy from the deviation itself (the near-fixed-point mechanism, with m_μ/m_τ ~ |u|) would need |u| ~ 0.06, which is incompatible with VIII's predictions. In case VIII the residual symmetry fixes shapes, and the sizes come from elsewhere.

### 8.7 Where the sizes could come from: an SO(10)-like test

Section 8.6 showed that the residual symmetries fix directions, not magnitudes. In the source paper, the two Majorana masses M_atm and M_sol are free constants. This section asks whether a grand-unified relation can supply them, and whether the result survives contact with leptogenesis. The test can strengthen or weaken the argument; it is not tuned to pass.

**Assumption.** In SO(10) and Pati–Salam models, the neutrino Dirac matrix is tied to the up-quark Yukawas. For two right-handed neutrinos, we impose that the singular values of m_D = v [y_a Y_atm, y_s Y_sol] equal f·(y_c, y_t) at a scale μ. Here f = 1 for a Dirac mass from the 10 alone and f = 3 for the 126 Clebsch. The up-quark eigenvalue drops out with the absent third heavy neutrino. With each case's fitted m_a and r held fixed, the seesaw then *predicts* M_atm = y_a²v²/m_a and M_sol = y_s²v²/(r m_a). The density-matrix solver then predicts η_B with no further freedom. The up-quark Yukawas come from our validated SM running: y_t = 0.438 and y_c = 1.42×10⁻³ at 2×10¹⁶ GeV, matching the 2510.01312 values of 0.445 and 1.45×10⁻³.

**Solver fix found on the way.** The heavy-neutrino hierarchy here is about 10⁴ in mass. At that hierarchy, the loop functions ξ(x) and f_C, f_S, evaluated directly, lose all precision once (M₂/M₁)² ≳ 10⁶; they need M₂/M₁ ≳ 10³. A run on case VIII against ULYSSES 2DME, scanning x from 0.1 down to 10⁻⁵, exposed this. The functions now switch to their large-x series. Our solver then agrees with ULYSSES to 0.2% at every hierarchy (`sizes/hier_check.py`). Every earlier result in this note had M₂/M₁ < 10³ and is unchanged; the SM-limit validation still reproduces to 10⁻⁹.

**Case VIII.** There are two branches, depending on which heavy neutrino carries the top-like coupling (`sizes/so10_test.py`, `so10_fstar.py`).

| Branch | M₁ (lighter) | M₂ | η_B / η_B^obs (f = 1 → 3) |
|---|---|---|---|
| top-like on N_atm (natural) | N_sol, 0.8–1×10¹⁰ (f = 1) to 0.7–1×10¹¹ GeV (f = 3) | N_atm, 10¹⁴–10¹⁵ GeV | +0.16 → +1.8 (μ = 2×10¹⁶); +0.24 → +2.5 (μ = 10¹²) |
| top-like on N_sol | N_atm, 2–3×10⁹ (f = 1) to 2–3×10¹⁰ GeV (f = 3) | N_sol, 10¹⁴–10¹⁵ GeV | −0.00 → −0.08 (wrong sign, too small) |

The observed value is hit on the natural branch at f* = 2.28 for a zero start and 1.85 for a thermal start (μ = 2×10¹⁶ GeV), and at f* = 1.91 and 1.55 respectively for μ = 10¹² GeV. In all cases M₁ = 2.6–3.9×10¹⁰ GeV (N_sol) and M₂ ≈ 4–6×10¹⁴ GeV. The solver's Yukawa matrix reproduces f*(y_c, y_t) to 10⁻³. The ordering is the one VIII needs (N_sol lighter), M₂ sits below the GUT scale, and M₁ sits where the hot-fork reheating of Section 8.2 (T_RH ≳ 1.4×10¹⁰ GeV) already placed it.

**Does it discriminate?** We ran the same sizing for all nine cases at μ = 2×10¹⁶ GeV with a zero start (`sizes/so10_allcases.py`). η_B/η_B^obs on the natural branch:

| Case | f = 1 | f = 2 | f = 3 | Verdict |
|---|---|---|---|---|
| VIII | +0.16 | +0.76 | +1.77 | passes, f* ≈ 2.3 (smallest) |
| VI | +0.12 | +0.58 | +1.32 | passes, f* ≈ 2.7 |
| VII | +0.13 | +0.55 | +1.20 | passes, f* ≈ 2.8 |
| V | +0.12 | +0.49 | +1.11 | passes, f* ≈ 2.9 |
| II | +0.00 | +0.01 | −0.02 | fails (far too small) |
| III | −0.19 | −0.66 | −1.23 | fails (wrong sign) |
| I | −0.17 | −0.67 | −1.51 | fails (wrong sign) |
| IV | −0.06 | −0.21 | −0.33 | fails (wrong sign) |
| IX | −0.01 | −0.07 | −0.15 | fails (wrong sign) |

The other branch fails for every case (|η_B| ≤ 0.05 η_B^obs). The sign is a shape, fixed by the residual symmetries (Section 8.6), so the SO(10) sizing acts as a genuine filter. Four of nine cases pass with f between 1 and 3. Combined with the gravitino bound (Section 5.2), only **VIII and V** pass both, and VIII needs the smaller Clebsch factor.

**What this does and does not show.**
- *Strengthens:* a standard grand-unified relation, imported with no new parameters except an O(1) Clebsch factor, gives VIII the right heavy-neutrino ordering, the right sign and the right magnitude of the baryon asymmetry. It does this at the same M₁ ≈ 3×10¹⁰ GeV that the inflation analysis independently needs. The wrong branch and five of nine cases fail, so passing is not automatic.
- *Weakens or limits:* f* ≈ 1.6–2.3 lies between the pure-10 (f = 1) and pure-126 (f = 3) values, so a realistic model needs a 10 + 126 mixture with an O(1) coefficient. This is a consistency check, not a parameter-free prediction. We have also not built the SO(10) model: we did not check the down-quark and charged-lepton relations, the left-handed rotation that aligns the up-quark basis with our U_ℓ = ST-eigenvector basis (we assumed it is absorbed), or the SO(10) breaking chain. A direct embedding of the A5 modular structure in SU(5) was already a no-go (Section 8.1), and the same obstacle would need revisiting for SO(10).
- *Contrast with the literature:* standard SO(10)-inspired leptogenesis with three right-handed neutrinos gives M₁ ~ 10⁵ GeV (from y_u) and needs N₂ leptogenesis (Di Bari, review 2604.19434). With only two right-handed neutrinos, the y_u state is absent, the charm-like state becomes N₁, and N₁ leptogenesis works. We did not find this two-right-handed-neutrino version with (y_c, y_t) singular values in the literature (King's two-RHN papers treat the Yukawas as free). The closest related work is Ding, King, Lu and Qu's SO(10)×A4 modular model (2206.14675), which fits rather than imposes the relation and finds M₁ ~ 3–7×10¹⁰ GeV, the same scale as here.

Book-level summary: the flavour modulus fixes the shapes. A grand-unified relation to the quarks can plausibly fix the sizes, and when it does, the shapes decide which cases survive. VIII is the one that survives most comfortably.

### 8.8 Testing the embedding: down quarks, quark mixing, the third heavy neutrino and the breaking chain

Section 8.7 found that a continuous factor f ≈ 2 reproduces η_B. Here we ask whether a real grand-unified embedding delivers this. In a real embedding the factor is discrete, and the same structure also has to get the down quarks, the charged leptons, quark mixing and the symmetry-breaking scales right. Code and outputs are in `sizes/` (`ps_tests.py`, `mappingB_eps.py`, `ps_mssm.py`). Literature numbers are quoted with arXiv references; GUT-scale Yukawas come from 2510.01312 unless stated.

**Which group.** In SO(10), each generation's L and N^c sit in one 16, so they must carry the same flavour representation and modular weight. Our cases have L as a triplet and N_atm, N_sol as singlets, so **direct SO(10) embedding is excluded**. This is the same structural obstacle as the SU(5) no-go of Section 8.1. Pati–Salam (PS, SU(4)×SU(2)_L×SU(2)_R) keeps (Q, L) in (4,2,1) and (u^c, d^c, e^c, N^c) in (4̄,1,2), so the left/right split is allowed. Modular A4 PS models with exactly this split exist (Ding, Jiang, King, Lu, Qu, 2404.06520, models 3–4). In PS the operator coupling L to F^c_i gives the up-quark column and the Dirac column i together, differing only by a **discrete** Clebsch: f_i = 1 from (1,2,2) or 3 from (15,2,2). The same holds for down quarks versus charged leptons.

**Two ways to assign the families.** Mapping A (ours): N_atm ↔ top family, N_sol ↔ charm family, and the up-family heavy neutrino is decoupled. Mapping B (King's PS models, 1406.7005, 1705.01555, 1710.03229): N_atm ↔ up, N_sol ↔ charm, and the top-family heavy neutrino is heavy (~10^15–10^16 GeV).

**(1) Leptogenesis with discrete Clebsches, mapping A** (SM, μ = 2×10¹⁶ GeV, zero start). η_B depends only on f_c, because N_sol is the decaying state; f_t changes only M_atm (1.1–1.3×10¹⁴ GeV for f_t = 1, about 10¹⁵ GeV for f_t = 3).

| Case | f_c = 1 | f_c = 3 | M_sol at f_c = 3 |
|---|---|---|---|
| VIII | 0.16 | 1.77 | 6.8×10¹⁰ GeV |
| V | 0.12 | **1.11** | 6.0×10¹⁰ GeV |
| VI | 0.12 | 1.32 | 7.0×10¹⁰ GeV |
| VII | 0.13 | 1.21 | 5.6×10¹⁰ GeV |

MSSM (tan β = 10, 2510.01312 Yukawas), f_c = 3, zero start: VIII 1.71, V 1.37, VI 1.24, VII 2.24. f_c = 1 fails for every case. **The Clebsch that leptogenesis selects, (15,2,2) on the second family, is the textbook Georgi–Jarlskog assignment.** No continuous factor is needed. V lands within 11% (SM); VIII overshoots by about 1.8×. That overshoot is comparable to the inputs' spread: η_B ∝ M₁ ∝ y_c², the running scale, initial conditions, and the ±1σ fit region.

**(2) The third heavy neutrino.** Mapping A: the up-family state has |m_D| = f_u y_u v ≈ 0.5–1.5 MeV. It leaves the light spectrum and the asymmetry untouched (contamination < 0.1 meV, washout K < 0.1) for M₃ > 2.4×10⁶ GeV (f_u = 1) or 2.2×10⁷ GeV (f_u = 3). This is easily satisfied. Mapping B: the top-family state adds (y_t v)²/M₃ to the light masses: 5.8 meV at 10¹⁵ GeV and 0.58 meV at 10¹⁶ GeV. Staying below 0.1 meV needs M₃ > 5.8×10¹⁶ GeV.

**(3) Mapping B fails leptogenesis for our cases.** With the top neutrino in the loop and its column along τ (the best direction for CKM; see below), ε(N_sol) is at most 1.1×10⁻⁷ (VIII) and 4.7×10⁻⁸ (V) at M₃ = 10¹⁵ GeV. That point already spoils the two-neutrino predictions. ε falls as 1/M₃ (≤ 10⁻⁸ at 10¹⁶ GeV), compared with 3.3×10⁻⁶ (VIII) and 1.5×10⁻⁶ (V) in mapping A. The very light N_atm (10⁴–10⁵ GeV, K ≈ 37) then washes out further. In the pure two-neutrino limit η_B ≈ 0. So of the two assignments, only ours can make the asymmetry.

**(4) Down quarks and charged leptons.** In PS, family 3 with (1,2,2) predicts y_τ = y_b, and family 2 with (15,2,2) predicts y_μ = 3 y_s. Measured GUT-scale ratios (2510.01312): SM y_τ/y_b ≈ 1.59, y_μ/y_s ≈ 4.40, y_e/y_d ≈ 0.41. MSSM with thresholds: y_τ/y_b ≈ 1.31–1.35, y_μ/y_s = 4.33 ± 0.06, y_e/y_d = 0.410 ± 0.007. Our own SM run gives y_b/y_τ = 0.62 at 2×10¹⁶ GeV, consistent. The double ratio (y_μ/y_s)(y_d/y_e) = 10.58 ± 0.11 excludes pure Georgi–Jarlskog (9) by more than 4σ (2510.01312). So the Clebsch that leptogenesis selects for the up/neutrino sector cannot also be the whole story in the down/charged-lepton sector. Down and charged lepton need a different bidoublet mixture from up and neutrino, or a non-minimal operator such as the 9/2 option in 1406.7005. This costs at least one extra parameter. It is not fatal, but the "one operator per family" picture is not enough.

**(5) Quark mixing: the main failure of mapping A.** In PS, Q shares L's flavour structure. So V_uL is fixed by the Dirac columns (up to the per-column Clebsches), and if down quarks and charged leptons come from the same operators, V_dL = V_eL. At the fixed point, the charged-lepton columns are residual-symmetry eigenvectors, so V_dL is exactly U_ℓ. The prediction is then CKM = V_uL† in the charged-lepton mass basis:

| Case | \|V_us\| | \|V_cb\| | \|V_ub\| | \|V_tb\| |
|---|---|---|---|---|
| VIII (mapping A) | 0.29 | 0.57 | 0.49 | 0.66 |
| V | 0.42 | 0.69 | 0.37 | 0.62 |
| VI | 0.40 | 0.55 | 0.40 | 0.74 |
| VII | 0.47 | 0.76 | 0.31 | 0.58 |
| observed | 0.225 | 0.042 | 0.0037 | 0.999 |

The reason is structural. In mapping A the top-family column is Y_atm, which has large e, μ and τ components, and that large lepton mixing is inherited by the quarks. Mapping B avoids this because the top column is free and can point along τ. With that best choice |V_cb| and |V_ub| come out at the observed size (0.016–0.038 and 0.006–0.012), but |V_us| is 0.44–0.96. King's models fix the Cabibbo angle with extra down-sector operators (1406.7005, 1705.01555, 1710.03229). So the leptogenesis-viable assignment (A) and the CKM-friendly assignment (B) are different. **Mapping A can only survive if the down quarks get their own left rotation of about 35° away from the charged leptons**, which means a large, non-minimal down sector (as in 1705.01555, where an adjoint 45_H splits Y_d from Y_e). The down quarks would then not sit at the residual-symmetry point. That is a real cost, not a small correction.

**(6) Breaking chain.** The heavy masses in mapping A are fixed by the seesaw: M_atm ≈ 1.1–1.7×10¹⁴ GeV (f_t = 1) and M_sol ≈ 6×10¹⁰ GeV (f_c = 3). They need a right-handed breaking scale v_R ≳ M_atm/√(4π) ≈ 3–5×10¹³ GeV.
- *Non-SUSY SO(10) → PS without D-parity:* M_I = 10^9.4 (two-loop) or 10^11.1 (one-loop), M_GUT = 10^16.3–10^16.6. Proton decay is allowed (τ_p ~ 10^38 yr), but v_R is 300–30,000× too low for M_atm (1911.11411).
- *Non-SUSY SO(10) → PS with D-parity:* M_I = 10^13.6–10^13.7. Our own one-loop check gives 10^13.7. M_atm would then just about be reachable (y_R ≈ 3), but M_GUT = 10^14.9 gives τ_p ~ 3×10^31 yr. That is excluded by Super-K (> 2.4×10^34 yr, 2010.16098).
- *SUSY PS* breaking near 10¹⁶ GeV reaches both scales with perturbative couplings, and the MSSM numbers in (1) apply. Here the earlier gravitino results matter: VIII and V survive for a 0.1–1 PeV gravitino (Section 5.2). M_sol ≈ 6×10¹⁰ GeV then needs T_RH of about 10¹⁰ GeV or more, which is the hot fork.

**Verdict.**
- *Strengthens:* the up-quark sizing survives with a discrete, textbook Clebsch. The factor-2 tuning of Section 8.7 is gone: the (15,2,2) assignment lands η_B within a factor 2 for all four surviving cases, and V within about 10%. Our family assignment is the only one of the two that makes the asymmetry. The extra heavy neutrino is harmless.
- *Weakens:* in its minimal form the embedding fails on quark mixing (|V_cb| ≈ 0.6 against 0.04). The same Clebsch is disfavoured in the down/charged-lepton ratios. Non-SUSY breaking chains cannot supply M_atm. A working model therefore needs supersymmetric Pati–Salam (not SO(10)) plus a non-minimal down sector carrying its own large mixing.

So the "sizes from the up quarks" idea holds up as an effective relation for the neutrino sector. As a full quark–lepton unified model it is not yet viable, and quark mixing is the obstacle to solve.

### 8.9 One round on quark mixing: can the down quarks have their own fixed point?

Section 8.8 found that the minimal Pati–Salam embedding of mapping A predicts |V_cb| ≈ 0.6. The reason is that the quark doublets inherit the large mixing of the Dirac columns while the down quarks follow the charged leptons. This round tests whether giving the down quarks their own modular structure fixes this. The hope was that it would turn the problem into a prediction. Code is in `quarks/`.

**Step 1: the down quarks must be split from the charged leptons, and minimal Pati–Salam can't do that.** Small CKM needs V_dL ≈ V_uL. Large PMNS needs V_eL = U_ℓ ≠ V_uL. So d and e must differ in their left rotations by large angles. With the renormalisable Pati–Salam operators, each operator gives e/d = 1 ((1,2,2)) or −3 ((15,2,2)). Write Y_e = −3X + Z and Y_d = X + Z, with X carrying the charged-lepton structure and Z the down structure. The leak of Z into e is ρ/3 and the leak of X into d is 1/ρ, where ρ = |Z|/|X|. The best achievable is ρ = √3, which leaves both leaks at 1/√3 ≈ 0.58. That is far from the clean split needed. The split needs either a higher-dimensional operator with a zero Clebsch, or a tuned mixture of the two bidoublets' down-type vevs. Either way that is one extra, adjusted parameter.

**Step 2, strict test: down modulus exactly at its own fixed point.** If b and s both come from one modulus τ_d at a fixed point, residual symmetry makes V_dL the eigenbasis of the stabiliser. This mirrors U_ℓ being the ST eigenbasis at ω. We enumerated all A5 elements of order 3 and 5 in the doublets' representation. There are 16 distinct eigenbases, and each has 6 assignments to (d, s, b), giving 96 options with no free parameters. **All 96 fail** for VIII, V, VI and VII: |V_cb| ≥ 0.2 in every option (best |V_cb| = 0.68 for VIII, 0.27 for V).

**Step 3, loose test: b and s columns independently at any non-degenerate fixed-point direction (63 directions), or along the Dirac directions.** That gives 4,160 pairs, and none passes.
- *b aligned with the top column (same modulus and form):* |V_cb| ≈ 2×10⁻⁴ and |V_ub| ≈ 0. This is the right *pattern* (small mixing) but 200× too small.
- *Cabibbo angle:* with b along the top, 2–3 of the 63 fixed-point directions for s give |V_us| within 10% of 0.225 (VIII 3, V 2, VI 3, VII 0). Random directions would give about 1.2 (p ≈ 0.02 each). So this is consistent with chance and is not evidence.
- *V_cb and V_ub:* these need the bottom column tilted by about 2.4° (0.042 rad) from the top column toward the charm vector, plus about 0.2° toward the up vector. At an exact fixed point the column is either exactly aligned or an eigenvector of another element, which the strict test showed is far too misaligned. So V_cb needs a **small deviation from a fixed point** (a separate down modulus with |u| ~ 0.04). It is not a residual-symmetry prediction.

**Verdict.** The fixed-point idea does not predict quark mixing. Down quarks exactly at a fixed point are ruled out (all 96 options). The working version needs three extra ingredients: a tuned bidoublet mixture to split d from e, a bottom column held aligned with the top but tilted by about 2.4°, and a strange-column direction chosen from 63. That *accommodates* the CKM matrix, much as King's Pati–Salam models do with extra down-sector operators, but predicts nothing. Quark mixing is the "small departures from alignment" story, not the "symmetry fixes the shapes" story. This fits the "shapes, not sizes" picture of Section 8.6: residual symmetries fix the lepton shapes, while the small quark angles look like sizes (deviations), and the symmetry does not set them. We stop here and record the quark sector as an open problem for any unified version of these models.

### 8.10 Dark energy: can a modulus at a fixed point be the DESI dark energy?

DESI DR2 BAO combined with the CMB and supernovae prefers evolving dark energy. The w0waCDM fits (2503.14738, Table 5; Δχ² vs ΛCDM in brackets):

| Combination | w0 | wa | Preference |
|---|---|---|---|
| + Pantheon+ | −0.838 ± 0.055 | −0.62 (+0.22/−0.19) | 2.8σ |
| + Union3 | −0.667 ± 0.088 | −1.09 (+0.31/−0.27) | 3.8σ |
| + DES-Y5 | −0.752 ± 0.057 | −0.86 (+0.23/−0.20) | 4.2σ |

After the DES supernova recalibration, DESI+CMB+DES gives −0.803 ± 0.054 and −0.72 ± 0.21 at 3.2σ (2511.07517). The full DES multi-probe analysis gives −0.82 ± 0.05 and −0.63 (+0.21/−0.18) at 3.0σ (2605.27221). The fits prefer crossing into the phantom regime (w < −1), which single-field quintessence cannot do (2503.14743). Hilltop and thawing models improve the fit only modestly (2505.18937, 2506.21542).

The question here: modular-invariant potentials always have critical points at the fixed points (2510.19927), so a modulus sitting there is a natural dark-energy candidate. Could one of *our flavour* moduli be it, or must it be a separate field? We did not find any earlier work that ties the dark-energy modulus to the flavour modulus and works out the resulting drift of fermion masses or mixing (the closest is 2509.22781, which leaves this open). Code is in `dark_energy/`.

**Tools.** A thawing-quintessence solver (`thaw.py`) for any potential V = V₀U(φ) with Planck-like background. V₀ is tuned to Ω_DE = 0.6889, and (w0, wa) is fitted over z < 2. In the Λ limit it returns w0 = −1 to 10⁻¹⁵. The flavour moduli use K = −3 log(2 Im τ), so a displacement u from a fixed point (disc coordinate) is φ = √6 |u| M_Pl canonically.

**(1) A flavour modulus cannot be the DESI dark energy.** Case VIII's predictions need |u| ≲ 10⁻³ today (Section 8.6), so φ_today ≲ 2.4×10⁻³ M_Pl. The table gives the largest effect for each hilltop curvature, with the field ending exactly at that cap (`flavour_as_de.py`):

| η_V | 1 + w0 | wa |
|---|---|---|
| −0.3 | 7×10⁻⁸ | −1×10⁻⁷ |
| −1 | 7×10⁻⁷ | −1×10⁻⁶ |
| −3 | 4×10⁻⁶ | −7×10⁻⁶ |
| −10 | 1.8×10⁻⁵ | −3×10⁻⁵ |
| −30 | no thawing solution | |

A flavour-modulus dark energy is therefore indistinguishable from Λ: 1 + w0 ≲ 2×10⁻⁵, against DESI's σ(w0) ≈ 0.05. It runs the other way too. A displacement large enough for DESI (Δφ ~ 0.3 M_Pl, |u| ~ 0.1) would wreck VIII's predictions by orders of magnitude.

**Drift of lepton masses (charged-lepton modulus τ_ℓ).** μ = m_p/m_e is constant to about 10⁻⁷ back to z = 0.89 (methanol in PKS1830−211: 1311.3438, 1412.7757, 2105.08015). Atomic clocks give μ̇/μ = −8(36)×10⁻¹⁸ yr⁻¹ (2010.06620). The residual-symmetry selection rule (Section 8.4) removes linear couplings at ω, so Δ ln m_e ≈ κ·2|u₀||Δu| at second order, with κ = O(1) (unknown, since we have no charged-lepton forms). With |u₀| = 10⁻³ and the field motion since z = 2 from the table, Δ ln m_e ~ 4×10⁻⁷ (η_V = −1) to 2×10⁻⁶ (η_V = −10). This is at or above the quasar bound, so a light τ_ℓ is excluded even at the tiny 1 + w0 values in the table. The neutrino-sector moduli (τ_atm, τ_sol) don't affect m_e and are limited only by today's predictions. The equivalence-principle bound (MICROSCOPE, η = (−1.5 ± 2.7)×10⁻¹⁵, 2209.15487) is weakened by the same selection rule: with no linear coupling at ω, a light modulus has no direct fifth force at first order. The selection rule helps, but not enough: for a DESI-sized displacement (|u| ~ 0.1), the quadratic drift ~ |u|² ~ 10⁻² still exceeds the μ bound by about 10⁵. **The flavour moduli must be heavy (m ≫ H₀), which is also what keeps the predictions stable.**

**(2) A separate modulus at ω in the King–Wang potential class is a de Sitter minimum, not a hilltop.** For V = Λ⁴[(2y)²/3 |H′ − (3i/2π)Ĝ₂H|² + (A−3)|H|²]/[(2y)³|η|¹²] with H = 1 + α(j/1728 − 1)², the point ω gives de Sitter only for A > 3. There we find (`modular_eta.py`, standard canonical normalisation; the curvature is isotropic, as Z3 requires) **η_V = 1 + 1/(A − 3) > 1 for α = 0**. For example: η_V = 6 at A = 3.2, 2 at A = 4, and 1.33 at A = 6. The α dependence is weak except near A = 3 or α ≈ −1. So ω is always a minimum in this class. Because η_V = O(1), the modulus mass is m ~ (1.2–2.5)H₀, tied to the dark-energy density with no extra tuning beyond the usual one for V₀. So a modulus displaced from ω starts moving around now.

**(3) Its dark energy has the wrong shape for DESI.** Thawing toward ω from a displacement φ_i, with the real modular profile in two directions (`modular_thaw.py`):
- along the arc toward i: 1 + w0 ≤ 0.02 and |wa| ≤ 0.03 (the potential is flat near i);
- vertically: w0 down to −0.87 to −0.94, but wa ≥ 0 (e.g. A = 6, φ_i = 0.6: w0 = −0.885, wa ≈ 0; A = 4, φ_i = 0.6: w0 = −0.93, wa = +0.29). The field has already passed the minimum's turning point and is slowing, so w is falling toward today.

DESI wants w0 ≈ −0.8 *with* wa ≈ −0.6 to −0.9, with w rising toward today. A modulus at a minimum gives the right sign of 1 + w0 but not the right trend. Hilltop modular potentials do exist: the dilaton at its self-dual point has η ≈ −7.2 and w0 = −0.79 (2506.02731). But in the class used here, ω is never one, and no single-field version can produce DESI's phantom crossing.

**Verdict.**
- *Clear negative, and a clean prediction:* our flavour moduli are not the dark energy. If DESI's evolving dark energy is confirmed, it must come from a different sector, and our framework predicts **no correlated drift** of lepton mixing or masses over cosmic time. A future detection of μ variation, or of a redshift dependence of lepton mixing tied to dark energy, would contradict it.
- *Neutral for the dark-energy modulus idea:* a separate modulus at ω gives quintessence with η_V = O(1), and its thawing epoch matches the dark-energy era without extra tuning. In the King–Wang class it produces w0 ≳ −0.9 with wa ≥ 0, which does not reproduce the DESI trend.
- *A link worth noting:* case VIII has m₁ = 0, so Σm_ν = 58.1–59.3 meV, at the normal-ordering minimum. DESI's ΛCDM bound Σm_ν < 64 meV (95%) leaves little room, and it loosens to 160 meV in w0wa (2503.14738). If the ΛCDM bound drops below about 58 meV, the tension is with normal ordering itself, not just VIII. Evolving dark energy would relieve it.

*Convention note.* This section uses the standard canonical normalisation. The King–Wang arc variable x is √2 times the canonical field; see the normalisation check in Section 8.3, which corrects the inflation numbers there.

