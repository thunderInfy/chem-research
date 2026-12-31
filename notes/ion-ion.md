# The ion-ion energy of fcc and hcp, and what cancels between them

**Status: sections 1 to 5 were written and committed before the program and before any ball of this task.** Results are in section 6 once there are any.
The float value 98.19101 µRy per atom of [`fcc-hcp-helium.md`](fcc-hcp-helium.md) was known when this was written.

This is about our model: reduced Hartree-Fock (no exchange, no correlation), a local pseudopotential, fixed nuclei without zero-point motion, ideal c/a, one density. It does not say which structure helium has.

Formulas are in Hartree until the end of a section and are then doubled for Ry. Lengths in bohr. [proven] means a complete proof here or in the note cited, on paper, read by nobody else yet.

## 1. The total energy per atom [proven]

A cell of volume Ω has n nuclei at the sites τ_i and nZ electrons with density ρ. A nucleus acts on an electron through the pseudopotential v(r) = −Z/r + w(r), where w falls off like a Gaussian. Let α = ∫ w d³r. The nuclei repel each other as point charges, Z²/r.

Each Coulomb sum of the infinite crystal diverges, so we screen first: 1/r becomes e^{−λr}/r with λ > 0, whose transform is 4π/(K² + λ²). Everything per cell is then absolutely convergent. The energy of the crystal is **defined** as the limit λ → 0 for the neutral whole. That is the convention.
With ρ_G = (1/Ω)∫_cell ρ e^{−iG·x} and ρ_0 = nZ/Ω, the G = 0 terms per cell are:

| part | its G = 0 term | why |
|---|---|---|
| electron-electron | + 2π n²Z²/(Ωλ²) | ½ Ω ρ_0² · 4π/λ² |
| nucleus-electron | − 4π n²Z²/(Ωλ²) + n²Zα/Ω | nZ electrons, each in the mean (n/Ω)(−4πZ/λ² + α) |
| nucleus-nucleus | not split into G yet: J_λ = ½Z² Σ_{i,j} Σ'_R e^{−λr}/r, r = \|τ_i − τ_j + R\| | the prime drops i = j, R = 0 |

Put the point charges Z into a uniform background of density −nZ/Ω. With the screened interaction the energy per cell is points-points + points-background + background-background:

    I_λ  =  J_λ − 4π n²Z²/(Ωλ²) + 2π n²Z²/(Ωλ²)  =  J_λ − 2π n²Z²/(Ωλ²),        I = lim I_λ.                              (1)

So J_λ = I_λ + 2πn²Z²/(Ωλ²), and the terms in 1/λ² add up to 2π − 4π + 2π = 0. What is left as λ → 0, per cell, is

    E_total  =  E  +  I  +  n² Z α/Ω,                                                                                       (2)
    E  =  kinetic energy + Ω Σ_{G≠0} V_G* ρ_G + ½ Ω Σ_{G≠0} 4π|ρ_G|²/G².

E is "the electronic energy with the G = 0 terms dropped": V_0 = 0 and no ρ_0 in the Hartree term. This is the E of our records ([`rhf-local-psp.md`](rhf-local-psp.md), section 1). I and α do not depend on the state, so (2) also holds between the infima.

**All signs are plus.** Per atom, with Ω_a = Ω/n:

    e_total  =  E/n  +  I/n  +  Zα/Ω_a.                                                                                    (3)

**What cancels.** The last term depends on the pseudopotential and on the volume per atom, not on the places of the atoms. For the same atom and the same Ω_a it is the same number in every crystal. A pseudopotential has also swallowed the energy of the core; helium has none, and it would be a constant per atom. Nothing else was left out in (2). So

    e_total(fcc) − e_total(hcp)  =  (E_fcc + I_fcc) − (E_hcp/2 + I_hcp/2),      E and I per cell of 1 and of 2 atoms.          (4)

**The volumes are equal, exactly.**

- fcc: a = 7.4, Ω_a = 7.4³/4 = 405.224/4 = 101.306.
- hcp: a² = 27.38, c² = (8/3)a². Ω = (√3/2) a² c, so Ω² = (3/4) a⁴ (8/3) a² = 2a⁶ and Ω_a² = a⁶/2 = 27.38³/2.
- 27.38 = 7.4²/2, so Ω_a² = 7.4⁶/16 = (7.4³/4)². Both are positive, hence equal. In numbers 27.38³/2 = 10262.905636 = 101.306².

*Limits of the definition.* A finite piece of crystal could differ by surface terms. We do not prove that its energy per atom tends to (3). Both crystals have inversion symmetry, and (4) uses one and the same definition for both.

## 2. Ewald's formula, and why the split drops out [proven]

For λ ≥ 0 and r > 0,  e^{−λr}/r = (2/√π) ∫_0^∞ e^{−r²t² − λ²/(4t²)} dt. Cut the integral at any t = η > 0. For λ > 0:

- *t > η* gives a sum over the pairs that converges for every λ ≥ 0. At λ = 0 the term is erfc(ηr)/r, and it is never larger for λ > 0, so the limit goes through the sum.
- *t < η*: add the term i = j, R = 0, which at r = 0 is (2/√π)∫_0^η e^{−λ²/(4t²)} dt → 2η/√π, and take it away again. The full sum over R goes to a sum over G by Poisson's formula for Gaussians. The transform of this part is
  2π ∫_0^η t^{−3} e^{−(G²+λ²)/(4t²)} dt = 4π e^{−(G²+λ²)/(4η²)}/(G²+λ²).
- *G = 0*, with the background of (1): (2πn²Z²/Ω)(e^{−λ²/(4η²)} − 1)/λ² → −πn²Z²/(2Ωη²).

Together, per cell and in Ha, with S(G) = Z Σ_i e^{iG·τ_i}:

    I = ½Z² Σ_{i,j} Σ'_R erfc(ηr)/r  +  (2π/Ω) Σ_{G≠0} |S(G)|² e^{−G²/(4η²)}/G²  −  (η/√π) nZ²  −  π(nZ)²/(2Ωη²).              (5)

This is formula (1) of [`energy-claims.md`](energy-claims.md), which that note takes as known.

**The split drops out:** I_λ in (1) contains no η, and (5) is its limit for every η > 0. So balls from two values of η must overlap. They would not if one term were missing or had a wrong factor, because the last two terms alone change with η.

## 3. The tails [proven in [`energy-claims.md`](energy-claims.md), sections 2.1 to 2.3]

All squared distances are xᵀMx with x rational and M the metric (a_i·a_j), which is rational for fcc, for hcp with c²/a² = 8/3 and for the hexagonal cell of fcc below. All G² are 4π² times a rational. So exact integers decide which point is in a sum.
Both sums have terms ≥ 0 and lie between the partial sum and the partial sum plus a bound for the rest. The proof in short, for a lattice L or a translate, cells P around the points with circumradius ϱ, f decreasing, a cut c and s = c − 2ϱ > 0:

    Σ_{p∈L, |p|>c} f(|p|)  ≤  (1/Ω) ∫_{|x|>s+ϱ} f(|x| − ϱ) d³x  ≤  (4π/Ω)(1 + ϱ/s)² ∫_s^∞ f(t) t² dt,

because the cells do not overlap and |x| ≤ |p| + ϱ in the cell of p. With erfc(y) ≤ e^{−y²}:

    rest of the R sum  ≤  (2π/(Ωη²)) (1 + ϱ/s)² e^{−η²s²}                       for each of the n² pairs,
    rest of the G sum  ≤  (4π/Ω*) (1 + ϱ*/s)² (2η²/s) e^{−s²/(4η²)} · n²Z²,     Ω* = (2π)³/Ω.

These are the bounds that `src/chemcert/ewald.py` computes. The new program uses that file and does not repeat it.

**fcc in the hexagonal cell.** Layers A, B, C at heights 0, D, 2D: a² = 27.38, c = 3D with D² = 2a²/3, so c² = 6a². Sites (0, 0, 0), (1/3, 2/3, 1/3), (2/3, 1/3, 2/3). Its energy divided by 3 must be that of the primitive cell.

## 4. The difference, plane by plane, without Ewald's split [proven]

Both crystals are stacks of the same triangular layers (lattice constant a, area per atom A = (√3/2)a²) at the distance D = √(2/3) a. Seen from an atom, the layer n steps away is shifted by s_n:

- fcc: s_n = n·s;   hcp: s_n = 0 for even n, ±s for odd n;   s = (1/3, 2/3).

With the screened interaction, a layer at height z ≠ 0 acts on a unit charge through (2π/A) Σ_g e^{−κ|z|} cos(g·s_n)/κ, κ = √(g² + λ²), g in the reciprocal lattice of the layer (Poisson in two dimensions). Subtract I_λ/n of the two crystals: the background, the sum inside the layer and all terms g = 0 are the same in both
and drop out exactly. The rest converges uniformly as λ → 0. For g = (i, j), g·s = 2π(i + 2j)/3, so the cosine is

- 1 for every shift if 3 divides i − j: no difference;
- otherwise 1 for shift 0 and −1/2 for shift ±s. Then cos(hcp) − cos(fcc) = (3/2)([2 divides n] − [3 divides n]).

With q = e^{−gD} the sum over n is geometric. Layers above and below give a factor 2 that cancels the ½ of the pair energy; doubling for Ry gives, **per atom in Ry**,

    I_hcp/2 − I_fcc  =  (6πZ²/A) Σ_{g: 3∤(i−j)} (1/g) [ q²/(1−q²) − q³/(1−q³) ],      g² = (16π²/(3a²)) (i² + ij + j²).         (6)

**The sign needs no computer.** The bracket is (q² − q³)/((1−q²)(1−q³)) > 0, so with ideal c/a and equal volume the ion-ion energy of hcp lies above that of fcc.

*By hand.* The six shortest g have gD = 4π√2/3 = 5.92384, bracket 7.136e-6, g = 1.38654, A = 23.7118: 3.1798 · 6 · 7.136e-6/1.38654 = 9.819e-5 Ry.

**Its tail.** Take all (i, j) with max(|i|, |j|) ≤ K. There are 8k points with max = k, and i² + ij + j² ≥ (3/4)k², so g ≥ 2πk/a. The bracket is at most q²/(1−q²), and that divided by g falls with g. Let x = e^{−4πD/a} = e^{−4π√(2/3)} ≈ 3.5e-5. The rest of the sum in (6) is ≥ 0 and at most

    Σ_{k>K} 8k · (a/(2πk)) · x^k/(1−x)  =  (4a/π) x^{K+1}/(1−x)².                                                            (7)

(6) shares with (5) the definition (1), the constant Z² and the geometry of the layers. It shares neither the split, the structure factors, nor the constants of the last two terms.

## 5. What is fixed before the program runs

- Radius below 1e-6 µRy per atom, for both energies and for the difference.
- Three values of η, the hexagonal cell of fcc against the primitive one, and (6) against (5): the balls must overlap.
- Published constants lie within one unit of their last printed digit of the ball: bcc, fcc and hcp of Baiko, Potekhin and Yakovlev, simple cubic of Kozhberov.
- Mistakes put in on purpose must be caught: no self term, the background with the wrong sign, one atom moved, a tail left out.
- **If the enclosure of the difference does not agree with 98.19101 µRy in its printed digits, we stop and report it.**
- The difference enters the decision with the sign of (4): hcp is lower in the model if (E_fcc + I_fcc) − (E_hcp/2 + I_hcp/2) > 0, and a larger I_hcp counts against hcp.
