# Independent check: kinetic normalisation in King & Wang, arXiv:2405.08924

**Source read.** The PDF and abstract download were blocked by the network proxy. I read the arXiv HTML (https://arxiv.org/html/2405.08924) only through a summarising fetch tool, which quoted Eqs. (3), (4) and (9) and the text around them. I did not see the raw page or PDF, so a typesetting detail could have been lost. The project's own derivation files were not consulted.

**What they print.**
- Eq. (4): K = -3 log(2 Im τ). This equals -3 log(-i(τ - τ̄)).
- τ = t e^{iθ}.
- Eq. (9): L_kin = 3 (∂t, ∂θ) diag(t^{-2}, csc²θ) (∂t, ∂θ)^T.
- Field redefinition: t = e^{-ρ/√3}, θ = 2 arctan(e^{x/√3}).
- Stated result: "L = (∂ρ² + ∂x²)/2 − V", followed by "ρ = 0 is fixed".

**Independent derivation.** Write v = Im τ.
- ∂_τ∂_τ̄ K = -3/(τ - τ̄)² = 3/(4v²). Then L_kin = K_{ττ̄} |∂τ|². This is the standard convention: with K = |Φ|², it gives a canonical complex Φ = (a + ib)/√2.
- With τ = t e^{iθ}, |dτ|² = dt² + t² dθ² and v = t sin θ. So:
  **L_kin = (3/4) csc²θ [ (∂t/t)² + (∂θ)² ].**
  The factor csc²θ multiplies both terms, and the overall factor is 3/4, not 3.
- Substituting the fields: ∂t/t = -∂ρ/√3. With y = x/√3, sin θ = 2e^y/(1 + e^{2y}) = sech y, so ∂θ = sin θ ∂x/√3.
- Hence **L_kin = ¼ csc²θ (∂ρ)² + ¼ (∂x)²**. On the arc ρ = 0 this is exactly **¼ (∂x)²**. I checked this with sympy: the metric is diag(¼ cosh²(x/√3), ¼).

**Cross-check with α-attractors.** Take K = -3 log(T + T̄) and real T = e^{-√(2/3)φ}. Then L = (3/4)(∂T/T)² = ½ (∂φ)², which is canonical. Here 2 Im τ plays the role of T + T̄. Setting θ = π/2 and matching t = e^{-ρ/√3} to t = e^{-√(2/3)φ} gives ρ = √2 φ, so L = ¼ (∂ρ)². That agrees with my result.

**Comparisons.**
1. Eq. (9) as printed, with the stated substitution, gives 3t^{-2}(∂t)² = (∂ρ)² and 3csc²θ(∂θ)² = (∂x)². That makes L_kin = (∂ρ)² + (∂x)², not ½(...). So the stated canonical form does not follow even from their own Eq. (9). It is off by a factor 2 in the other direction.
2. Eq. (9) does not follow from Eq. (4). It is 4× too large, and the csc²θ factor is missing from the t term. The off-arc point doesn't matter for inflation at ρ = 0.
3. The correct result is ¼(∂x)². The canonical inflaton is x/√2, or equivalently their stated form holds for x̂ = x/√2.

**Conventions that would rescue the ½.** None of the standard ones work:
- L = 2K_{ij̄}∂φ∂φ̄ is non-standard.
- K = -6 log(2 Im τ) contradicts their Eq. (4).
- A different M_Pl convention rescales V, not the ratio between the kinetic term and the field definition.
- Writing τ in terms of real or complex components changes nothing, because |∂τ|² = (∂Re τ)² + (∂Im τ)².

The fields would be canonical only if t = e^{-√2 ρ/√3} and tan(θ/2) = e^{√2 x/√3}.

**Verdict: (b).** Under the conventions they state (Eq. 4 with the standard supergravity kinetic term), the stated canonical Lagrangian is too large by a factor of 2: the correct result is ¼, not ½. Their printed Eq. (9) is also inconsistent with both Eq. (4) and their stated result.

**What is not settled.** I can't tell whether this is only a typo in the text or whether it carries into their numbers for n_s, r and the e-folds. If they used ½(∂x)² with V(x) as written, then ε, η and N are mis-scaled: φ_can = x/√2, so ε_true = 2ε_stated, η_true = 2η_stated, and N_true = N_stated/2. Settling this needs their numerical code or a recomputation of one benchmark point.

Suggested wording for the note: "With K = -3 log(2 Im τ) we find L_kin = ¼[csc²θ(∂ρ)² + (∂x)²], where the text states ½. Are we missing a convention?"
