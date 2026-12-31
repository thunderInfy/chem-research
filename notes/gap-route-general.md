# The gap route beyond helium: more bands, nonlocal potentials

*Status: the propositions and lemmas are paper proofs, not yet read by a second reader. The numbers for new crystals are computed in floats or estimated; none is a bound.*

**Answer.** More bands cost nothing in the proof, and a nonlocal potential needs two repairs. The route reaches fcc argon at an estimated 5 CPU h. It stops at crystals with no indirect gap in this model, silicon for one.

| extension | what holds | what breaks | repair | cost |
|---|---|---|---|---|
| n bands, local V | Theorems A and B, all lemmas (proved) | level 0 as separator; programs that mix n and atoms | one level ν for all k (Prop. 1, proved) | n·r² per Gauss point; H2 cell: 0.3 CPU h (estimated) |
| small gap g | everything, if g > 0 is indirect | nothing in the proof | sharper loss per band (Prop. 2, proved) | width ∝ 1/g, mesh ∝ g^(−3/2), degrees ∝ 1/g (estimated) |
| separable V_nl | Theorems A and B, Lemmas 1 to 3, l = 1 too (proved) | exact quadrature | Taylor polynomials in k, shift 2ne (Prop. 3, proved); d = 8 to 10 (floats) | about × 2.5 per Gauss point (estimated) |
| | | W(k) affine plus \|k\|² | curvature C₂ (Lemma 6', proved); the bound of C₂ over a cell is **not written** | mesh loss × (1 + C₂/2), about 2 |

The model is definition (C) of [`theorems.md`](theorems.md), reduced Hartree-Fock without exchange and correlation, with projectors added where stated: nothing here is a statement about a real crystal. We read sections 0 to 6 of [`gap-route.md`](gap-route.md) again for this and found no error. Notation is from there.

## 1. More bands, local potential

Let n be the number of occupied bands, N = 2n electrons per cell, and ν a real number. Put H_ν = H − ν, M_ν = U\*HU − νS. Hypotheses, at every k:

- **(H1ν)** λ_{n+1}(H(k)) ≥ ν + β with β > 0; **(H3ν)** M_ν ≤ −μ with μ > 0, and ‖M_ν‖ ≤ m̄; (H2), (H4) as before.

**Proposition 1 (proved).** With δ = β + μ/(1+ε), B₀ = 2νn + 2⟨Tr[(1−F)M_ν]⟩ − ½‖s‖_h² and R = ⟨‖HU − UX‖_F²⟩ for any matrix polynomial X(k), Theorems A and B hold as they stand. Neither n nor N needs to be related to the number of atoms.

*Proof.* A state has ⟨Tr γ_k⟩ = n, so ⟨Tr Hγ_k⟩ = νn + ⟨Tr H_νγ_k⟩. Lemma 1 never uses the levels. Lemma 2 applied to H_ν with β asks for D = β − Y\*H_νY > 0, and Y\*H_νY = S^{−1/2}M_νS^{−1/2} ≤ −μS⁻¹ ≤ −μ/(1+ε). Now 0 separates exactly n levels of H_ν(k) from the rest at every k, so Tr H_νγ_k ≥ Σ_{i≤n}(λ_i − ν) for every 0 ≤ γ_k ≤ 1. Since (1−YY\*)U = 0, also (1−YY\*)HY = (1−YY\*)(HU − UX)S^{−1/2} for any X; Theorem A had X = M. The rest is unchanged. ∎

*ν must be one number.* With ν(k) the first step gives ⟨ν(k) Tr γ_k⟩, and Tr γ_k may differ from n at single k. So an indirect gap is needed, not only a direct one, and a crystal without one stops here. In helium ν = 0 works by luck: v has mean 0, which is no natural zero. In diamond and argon the top occupied level is positive (section 4), so ν is needed. In section 5 of the old note, replace β by ν + β; b does not contain the constant.

**Where n is the number of atoms.** Only in names. n counts *bands* in 2nτ, F, M, D, the columns of T and the codimension in Lemma 6. It counts *atoms* only in the structure factor and the tail of V. In `check.py` the two are mixed: `2*cr.atoms*tau`, the shape of the frame, a closed formula for the eigenvalues of 2 × 2 matrices, and T built from the places of the atoms. These need code, not proof.

**Loss with n.** B₀, q, R and 2nτ grow in proportion to the size of the cell, so per atom nothing is lost. ε and m̄ are sums of Frobenius norms, too large by at most √n; they only multiply q. (2c_Kq)² grows faster than n and is of order q². One δ for all bands is wasteful, because the residual of a deep band is divided by the distance from the *top* band:

**Proposition 2 (proved).** Put N(k) = βS − M_ν and G(k) = (HU−UX)\*(HU−UX). The loss in Theorem A is at most 2⟨Tr N⁻¹G⟩. If 0 < d ≤ N(k) ≤ d' for all k, it is at most 2⟨Tr[(d + d' − N)G]⟩/(dd'), the integral of a polynomial.

*Proof.* D = S^{−1/2}NS^{−1/2}, and the residual of Y is (1−YY\*)(HU−UX)S^{−1/2}. So the loss is 2⟨Tr S^{1/2}N⁻¹S^{1/2}·S^{−1/2}G'S^{−1/2}⟩ = 2⟨Tr N⁻¹G'⟩ with 0 ≤ G' ≤ G. For x in [d, d'], (x−d)(d'−x) ≥ 0 gives 1/x ≤ (d + d' − x)/(dd'). ∎

It also removes the factor 1/(1−ε). It gains at most d'/d, and only as far as R sits in deep bands.

## 2. The gap

Let g be the indirect gap and d_g the smallest direct gap of H. The scalings are estimates; the inequalities behind them are proved.

- **Width.** 2R/(δ(1−ε)) with δ < g: at fixed R the width grows like 1/g. In the certificates β is far below λ_{n+1} and still δ ≈ 0.13 Ry. For the crystals below we take δ = g/2.
- **Mesh.** The loss ½(1−1/p)ℓ² must fit into the part of g that β leaves free, so ℓ ∝ √g and the number of points grows like g^{−3/2}. This is small: section 4 counts 6 to 126 points.
- **Degrees.** This is where a small gap costs. U(k) is analytic in a strip whose width falls with d_g; in the two-band model with levels ±√((g/2)² + (pκ)²) the branch point is at κ = ig/(2p), so the degree for a given R grows like ln(1/R)/d_g. The quadrature has (3m+4)³ points, so its cost grows like d_g^{−3} at worst.

## 3. Nonlocal potential

Now H(k) = |G+k|² + v + V_nl(k), V_nl(k) = P(k)hP(k)\*, where P has one column per projector, entries p_i(G+k) times a structure factor, and h is a real symmetric matrix that may be indefinite.

**What survives (proved).** V_nl(k) is bounded, of finite rank, and its energy 2⟨Tr V_nlγ_k⟩ is linear in γ. So Lemma 1 (the square completes in ρ alone), Lemma 2, Propositions 1 and 2 and Theorems A and B hold word for word, with H the full operator.

**Symmetry (proved).** For an orthogonal T, Σ_m Y_lm(qT)Y_lm(q'T) = Σ_m Y_lm(q)Y_lm(q'); for l = 1 this is qT·q'T = q·q'. The radial parts depend on |q| only, and h does not depend on m. If T permutes equal atoms up to one translation, the structure factors give the sign χ(G)χ(G'). So V_nl(kT)_{GT,G'T} = χ(G)χ(G')V_nl(k)_{GG'}, and Lemma 3 holds. The *single* l = 1 columns are mixed by T; only their sum over m is symmetric, which is all that is used.

**What breaks 1: exact quadrature.** p_i(G+k) is a Gaussian times a polynomial, so neither M nor HU is a polynomial in k.

**Proposition 3 (proved).** Let Ṽ(k) be symmetric with ‖V_nl(k) − Ṽ(k)‖ ≤ e at every k, 𝓔̃ and Ẽ the functional and its infimum with Ṽ, and H̃ = H − V_nl + Ṽ. Then |E − Ẽ| ≤ 2ne, and λ_{n+1}(H̃) ≥ λ_{n+1}(H) − e.

*Proof.* |Tr(V_nl − Ṽ)γ_k| ≤ e Tr γ_k, whose mean is ne; the spin factor is 2. Take infima. The second part is Weyl's inequality. ∎

*The polynomial.* On each wedge take P̃ = the Taylor polynomial of total degree d of p_i(G+k) at one point of the wedge, for |G| ≤ K_p, and 0 beyond. Ṽ = P̃hP̃\*. On the other wedges it is defined by symmetry; that it jumps between wedges is harmless, as nothing asks for continuity in k. With e_P ≥ ‖P − P̃‖ at every k of the wedge, e ≤ ‖h‖(2‖P‖e_P + e_P²). The part of P beyond K_p enters e_P by its norm, a Gaussian tail; e_P comes from Cauchy's estimate on a complex ball, as p_i is entire.

*Degrees.* HU then has degree m + 2d, M has 2m + 2d. Take X of degree at most 2m + 2 in R (Proposition 1 allows any X). The integrands of B₀, q and R have degree at most max(6m+4, 4m+2d+2, 2m+4d). For d ≤ m + 1 this is the old 6m + 4: the same Gauss points. M needs 2m+2d+1 Chebyshev points per axis, more than the old 2m+3.

*Tail beyond Q.* Unchanged for v. For V_nl it is part of e.

**What breaks 2: the step from mesh points to all k.** W(k) is no longer affine plus |k|². The polynomial is not needed here; curvature is enough.

**Lemma 6' (proved).** Let 𝒯 be a fixed subspace of codimension n, and suppose d²/dt² ⟨f, V_nl(k+tξ)f⟩ ≤ C₂|f|² for all k and k+tξ in a cell, |ξ| = 1. Let the cell be the convex hull of k_1, …, k_p and k = Σt_ik_i. If ⟨f,H(k_i)f⟩ ≥ (β' + (1 + C₂/2)L)|f|² for f ∈ 𝒯 and every i, with L ≥ Σt_i|k_i−k|², then λ_{n+1}(H(k)) ≥ β'.

*Proof.* Let φ(k) = ⟨f,V_nl(k)f⟩. Taylor's formula at k gives φ(k_i) ≤ φ(k) + φ'(k)(k_i−k) + ½C₂|k_i−k|²|f|². In the mean with weights t_i the linear terms cancel: φ(k) ≥ Σt_iφ(k_i) − ½C₂L|f|². For the kinetic term Σt_i|G+k_i|² − |G+k|² = Σt_i|k_i−k|² exactly, and v does not depend on k. So ⟨f,H(k)f⟩ ≥ β'|f|² on 𝒯; min-max. ∎

So the old mesh works with the loss times 1 + C₂/2 and V_nl itself evaluated at the points. From P'' and P', C₂ ≤ ‖h‖(2‖P''‖‖P‖ + 2‖P'‖²); a certificate must bound these lattice sums for all k of a cell. That bound is not written here; C₂ below is in floats.

*The blocks.* V_nl also couples the finite block 𝒫 to the rest, which Lemma 6 excludes. Here h ≥ 0, for diamond and for argon. With f = a + b, a on 𝒫: ⟨f,V_nlf⟩ ≥ (1−η)⟨a,V_nla⟩ − (1/η−1)⟨b,V_nlb⟩ for 0 < η < 1, by Cauchy-Schwarz. The last term is subtracted from c_Q. Both parts are block diagonal, so Lemma 6 applies again with a slightly larger 𝒫. (The inequality is proved; the size of 𝒫 is an estimate.) An indefinite h needs the same for its negative part, with −(1+η) and −(1+1/η).

## 4. The crystals

All numbers here are floats of the model, at a modest cutoff, or estimates from them. The commands are in [`experiments/gaproute_general/`](../experiments/gaproute_general/README.md).

**Choice.** Only H, He, Li and Be have no projector in the GTH table we use ([screening](crystal-screening.md)), so every candidate from neon on is nonlocal. For (a) we take parallel H2 on hcp sites at half volume, *a model cell, not an observed structure*, and LiH as a case with a small gap. For (b) argon and diamond. Silicon has no indirect gap in this model (−0.05 Ry, [older note](nonlocal-scoping.md)): the route stops there.

| crystal | V, bohr³ | n | cutoff, Ry | top occupied | lowest empty | indirect gap | same at a lower cutoff |
|---|---|---|---|---|---|---|---|
| fcc He | 101.3 | 1 | 300 | −0.0832 | 0.6354 | 0.719 | |
| H2, half volume | 257.7 | 2 | 150 | 0.1844 | 0.4709 | 0.287 | 0.285 (60 Ry) |
| LiH | 115.0 | 2 | 100 | 0.7594 | 0.8140 | 0.055, direct at X | |
| fcc Ar | 253.0 | 4 | 60 | 0.5117 | 0.7743 | 0.263, direct at Γ | 0.262 (40 Ry) |
| diamond | 76.6 | 4 | 100 | 2.1188 | 2.3028 | 0.184 | 0.189 (60 Ry, coarser k-grid) |

The k-grid is 4³, for diamond 6³ (on 4³ its gap is 0.192, so the coarse grid matters at 0.01 Ry). For fcc helium the program gives −1.405695 Ry at 300 Ry; T10 has −1.4058218. The difference, 1.3·10⁻⁴ Ry, is the cutoff and the k-grid; at 170 Ry and a 2³ grid it is 1.6·10⁻². A test checks the energy at two cutoffs.

**What R needs.** R is the sum of the waves beyond K, the r columns and the degrees. For the degrees, at the largest r tried:

| crystal | 6-4-4 | 8-6-4 | 10-8-6 | 12-10-8 | 14-12-10 |
|---|---|---|---|---|---|
| fcc He | 1.9e-7 | 1.1e-9 | 3.7e-10 | | |
| H2 | 8.0e-7 | 4.6e-7 | 9.5e-10 | | |
| Ar | 1.3e-6 | 1.0e-8 | 4.4e-10 | | |
| diamond | 5.3e-5 | 3.7e-6 | 2.3e-7 | 3.0e-8 | 7.5e-9 |
| LiH | 5.7e-5 | 3.1e-5 | 4.2e-6 | | |

(Part of R on |G| ≤ K, in Ry². H2 has r = 140 at 10-8-6 and 100, with too few snapshots, before it.) Argon behaves like helium. Diamond and LiH pay for their gap in degrees, as section 2 says.

**Estimates for a full check.** Times are scaled from the 286 CPU s of the fcc record, stage by stage (`costs.py`). The same scaling predicts 817 s and 3.3 GB for hcp helium; the record is 593 s and 2.56 GB. The factor 2.5 per point for the projectors is an operation count, not a measurement. Mesh points are for the local proof, with C₂ in floats.

| crystal | K, waves | r | degrees | Taylor d, e | mesh points, C₂ | memory | CPU h | width per atom |
|---|---|---|---|---|---|---|---|---|
| (a) H2, half volume | 30, 117 000 | 100 | 10-8-6 | | 18 | 3.6 GB | 0.3 | 0.03 µRy |
| (a) LiH, *degrees extrapolated* | 30, 52 000 | 140 | 18-16-14 | | 126 | 2.2 GB | 4.6 | 0.13 µRy |
| (b) Ar | 21, 40 000 | 160 | 10-8-6 | 8, 2.1e-10 | 18, 1.9 | 1.2 GB | 4.8 | 0.02 µRy |
| (b) Ar, coarse | 18, 25 000 | 100 | 8-6-4 | 8, 2.1e-10 | 18, 1.9 | 0.6 GB | 1.2 | 2 µRy |
| (b) diamond | 24, 18 000 | 160 | 14-12-10 | 10, 2.1e-12 | 40, 1.8 | 0.6 GB | 13 | 0.10 µRy |

**What dominates:** n · r² · (number of Gauss points), the r × r forms at every quadrature point; for argon it is 98 % of the time. The number of columns r is the one to lower. The mesh costs little. The plane waves matter only for H2, in time and in memory.

For comparison, our older route was estimated at 40 CPU h for argon at a width of 10⁻³ Ry, and at 42 CPU h for this H2 cell ([direct strip](direct-strip.md), [screening](crystal-screening.md)).

**What the estimates leave out.** (i) The density is self-consistent at 60 to 150 Ry, while K = 21 for argon means 441 Ry; the trial density must be converged there first, in floats. (ii) The width counts 2R/δ, 2m̄q and 4ne; the density term is taken as small, as in helium. (iii) 𝒫 is assumed to be 1000 to 2000 waves; for the crystals with projectors we used 331 and left out the coupling of the blocks.

## 5. Recommendation

**Build it, for fcc argon.** About 5 CPU h and 1.2 GB for a width near 0.02 µRy per atom, or 1 to 2 CPU h for 2 µRy, both estimates that could be wrong by a factor of 3. Order of work:

1. ν, and n separate from the number of atoms, in the checker. Test: it must give the hcp interval again.
2. On paper: a bound of C₂ over a whole cell and of e_P. Without them there is no proof for argon, whatever the run costs.
3. The coarse argon run, then the fine one.

Diamond second: the smaller basis does not help, as its gap asks for higher degrees. H2 at half volume is the cheapest, but it is not an observed crystal; it is worth a run only as a test of step 1. LiH is the local crystal to do if one without projectors is wanted, once its degrees have been measured and not extrapolated.

**What would change our mind.** A converged density that lowers argon's gap below about 0.15 Ry or raises r above 300. A proved C₂ more than ten times the float value, as the mesh grows with its power 3/2. A measured factor for the projectors above 10 in place of 2.5. Or an interest only in real argon: this model has no exchange and no correlation, so no width makes it an answer to that.

## Sources

Parameters: the GTH-PADE table in the copy of PySCF, entries for C (q4) and Ar (q8), read there. The table goes back to Hartwigsen, Goedecker and Hutter, arXiv:cond-mat/9803286; the text we could extract stops before the carbon row. Diamond lattice: Paszkowicz et al. (2010), Acta Phys. Pol. A 117; read: the abstract and the data table. Addresses and values are in the [README](../experiments/gaproute_general/README.md).
