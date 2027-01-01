# Proofs for the energy checker and the join that stand in no other note

`energy.py` and `taylor.py` use Propositions 1 and 3 of [the general note](../../notes/gap-route-general.md) and Theorem 2 of
[the projector note](../../notes/gap-route-projectors.md). Below is what they use beyond that and what does not fit in a docstring. Several of these arguments
come from [the review of the energy checker](reading-energy.md); we checked each one against the code and wrote it in our own words.
[Section 8](#8-the-join) is the argument of `join.py`, which proves the gap and the interval in one run. Earlier versions of this file were read twice by a model of another
family in a clean room. The [first reading](reading-join.md) was before the repairs listed in [answer-join.md](answer-join.md). The [second](reading-join-2.md) was after
them and covers the fourth level in section 8. What was changed after the second reading is in [answer-join-2.md](answer-join-2.md). Nobody outside the team has read these
changes, and no person outside the team has read any of it.

Notation: n bands, two spins, Ry. ⟨·⟩ is the mean over the zone, † the adjoint, ‖·‖ the operator norm and ‖·‖_F the Frobenius norm. γ_k is the occupation
matrix of one spin. u = 2⁻⁵³ is the unit roundoff of binary64.

## 1. The energy

For G ≠ 0 let h_G = 8π/(Ω|G|²) and

    V_G = (2/Ω) exp(−r²|G|²/2) [ −4πZ/|G|² + (2π)^{3/2} r³ C₁ ],

times the structure factor, with one more term for C₂ in helium. V₀ = 0 and the Hartree term has no G = 0 part. With ρ_G = 2⟨Σ_J γ_k(J+G, J)⟩,

    E = inf { 2⟨Tr (|k+G|² + P h P†) γ_k⟩ + Σ_{G≠0} V_G ρ_{−G} + ½ Σ_{G≠0} h_G |ρ_G|² }    over 0 ≤ γ_k ≤ 1 with ⟨Tr γ_k⟩ = n.

There is no exchange and no correlation. For argon a = 10.04 bohr, Ω = a³/4 = 253.012016 bohr³, n = 4, Z = 8, r = 0.4 bohr, C₁ = −7.1 Ha, C₂ = 0.

So E is the electronic energy per primitive cell with the G = 0 coefficients of the Hartree potential and of the local ionic potential set to zero. The usual
total energy has two more constants, which depend on neither k nor γ. **They are floats here, not enclosures, and are in no interval of ours**:

| for this argon lattice | Ry per cell (float) |
|---|---|
| ion-ion energy, Ewald sum of the charges 8 in a neutralising background | −29.2262124246 |
| finite part of the local pseudopotential at G = 0: 8 · (2/Ω)[2πZr² + (2π)^{3/2}r³C₁] = 0.5085910034 − 0.4525712492 | +0.0560197542 |
| sum | −29.1701926704 |

We computed both with a program of our own and got the digits of the review.

## 2. The residual term

Let L(k) = A(k) − ν, where A is the operator that the program integrates, with n-column trial frame U in its domain, S = U†U, F = S − 1, M = U†LU. Suppose at every k that
‖F‖ ≤ ε < 1, M ≤ −μ < 0 and λ_{n+1}(L) ≥ β > 0, and put δ = β + μ/(1+ε).

**Claim.** For every matrix X, the sum of the n lowest levels of L is at least Tr S⁻¹M − ‖LU − UX‖_F² / (δ(1−ε)).

*Proof.* Y = US^{−1/2} has orthonormal columns; let Q = YY†. Y†LY = S^{−1/2}MS^{−1/2} ≤ −μS⁻¹ ≤ −μ/(1+ε). Put B = β − L and D = Y†BY, so D ≥ δ.
The form of B is positive on no space of more than n dimensions, since λ_{n+1}(L) ≥ β, and it is positive on the n-dimensional range of Y. For f in the form domain
let g = f − YD⁻¹(BY)†f. Then Y†Bg = 0. If ⟨g,Bg⟩ were positive, g and the range of Y would span n+1 dimensions on which B is positive. So ⟨g,Bg⟩ ≤ 0, and
expanding the square gives B ≤ BYD⁻¹Y†B. Take the trace of this over the range of the positive part of B; the right side is positive, so its trace there is at most its full trace:

    Tr B₊ ≤ Tr D⁻¹ Y†B²Y.

Now BY = YD − (1−Q)LY, with orthogonal parts, so Y†B²Y = D² + G with G = [(1−Q)LY]†(1−Q)LY, and Tr B₊ ≤ Tr D + Tr D⁻¹G ≤ nβ − Tr Y†LY + Tr G/δ.
The n lowest levels λ_j of L satisfy Σ(β − λ_j) ≤ Tr B₊. Hence Σλ_j ≥ Tr Y†LY − Tr G/δ, and Tr Y†LY = Tr S⁻¹M. Last, (1−Q)U = 0, so
(1−Q)LY = (1−Q)(LU − UX)S^{−1/2}, and Tr G ≤ ‖LU − UX‖_F²/(1−ε). ∎

*What the program charges.* The bound for all admissible γ: 1.) Tr Lγ is at least the sum of the negative levels of L, and these are the n lowest, since Y†LY < 0 and λ_{n+1} > 0.
2.) Two spins and the mean over k give 2R/(δ(1−ε)). 3.) The program has 1 − F in place of S⁻¹ = (1−F) + F²S⁻¹. As −m̄ ≤ M ≤ 0, the term 2⟨Tr F²S⁻¹M⟩ lies
between −2m̄q/(1−ε) and 0, with q = ⟨‖F‖_F²⟩ (F, S⁻¹ commute and F²S⁻¹ ≥ 0).

*The upper end* takes γ = Q. Q − U(1−F)U† = UF²S⁻¹U† (as S⁻¹ − (1−F) = F²S⁻¹) is ≥ 0 and has trace Tr F², in the mean q. With two spins no Fourier coefficient of the
density changes by more than 2q, so |ρ_Q − s|_h ≤ a + 2c_K q, where a is the distance for U(1−F)U† and
c_K² the sum of h_G over 0 < |G| ≤ 2K; beyond 2K both densities of trial frames are 0.

**ν.** For fixed U and A, raising ν by t ≥ 0 changes −M by tS. The best μ, inf_k λ_min(−M), then grows by at least t(1−ε) and at most t(1+ε), so
δ = β + μ/(1+ε) changes by a number between −2εt/(1+ε) and 0. That is a statement about the best numbers. The program computes μ, m̄ and X again, and they may change otherwise.

## 3. Products of floats in the Taylor coefficients (η)

A coefficient of P~ is a sum of at most four products of at most four factors, times a constant. `taylor.table` computes it in floats.

*One factor.* `taylor.nearest` tests for every factor a, against its ball, that |a − exact| ≤ 2u|a| + 2⁻¹⁸⁰ and |a| ≤ 2⁸.

*One product* has three multiplications. The computed product of two floats with exact product z is z(1+θ) + ξ with |θ| ≤ u and |ξ| ≤ 2⁻¹⁰⁷⁵, where ξ ≠ 0 only in the range
of underflow. Let p₀ be the exact product of the four float factors and p the computed one. The ξ of one multiplication goes through the later ones, and each
later factor with its relative error is below 257. So the three of them change the product by at most D, and the relative errors have to be taken from p back to p₀:

    D = (257² + 257 + 1)·2⁻¹⁰⁷⁵,        |p₀| ≤ (|p| + D)/(1−u)³.

Now go from p₀ to the product of the exact factors, one factor at a time. The absolute parts 2⁻¹⁸⁰ give at most 4·257³·2⁻¹⁸⁰. With R₀ = ((1+2u)⁴ − 1) + ((1+u)³ − 1) the
whole error of p is at most

    R₀|p|/(1−u)³ + 4·257³·2⁻¹⁸⁰ + D(1 + R₀/(1−u)³) ≤ 12u|p| + 2⁻¹⁵⁰.

(The relative part is 0 if p = 0, so the sign is ≤ and not <.)

*Four products* need three additions, which add at most ((1+u)³ − 1)Σ|p|; an addition has no underflow error, since it is exact in the subnormal range. The float sum A of
the moduli is at least (1−u)³Σ|p|. So the error of the coefficient is at most (12u + (1+u)³ − 1)/(1−u)³·A + 4·2⁻¹⁵⁰ ≤ 16u·A + 2⁻¹⁴⁵.

*The integer.* The coefficient times 2⁵⁶ (exact, a power of two) is rounded to an integer, which adds at most 2⁻⁵⁷. The program charges 32u·A + 2⁻¹⁴⁰ + 2⁻⁵⁷, twice the first
part and more than the second, and tests A < 16. The integer need not be the one nearest to the exact coefficient, and nothing uses that.

*Their sum.* For a monomial α the errors in the five columns form a matrix with 5·rows entries, whose Frobenius norm is at most the constant part times √(5 rows) plus the relative
part times the root of ΣA². In the coordinates of the expansion each |monomial| is at most X^α with X = (½,½,½), so summing over α with these weights bounds
the error of the polynomial on the wedge. Multiplying by ‖h‖^{1/2} gives η. ∎

## 4. A float sum of squares

`taylor.root_of_squares(square, count)` gets a float sum of squares and a number `count` that is not smaller than the number of squares, and not smaller than one plus the
number of additions on the way from any square to the result.

**Claim.** If z is that sum, in any order of summation, then the exact sum of the squares is at most (1−u)^{−count}(z + count · 2⁻¹⁰⁷⁵).

*Proof.* A computed square y satisfies x² ≤ (y + 2⁻¹⁰⁷⁵)/(1−u): a relative error u, or in the range of underflow an absolute error of at most 2⁻¹⁰⁷⁵, half of the smallest positive float.
An addition of nonnegative floats has only a relative error, since it is exact in the subnormal range: a + b ≤ z/(1−u). Go through the tree of the additions from the leaves.
On the way from a leaf to the root there are at most count − 1 additions, and one factor belongs to the square. There are at most count leaves. ∎

For count ≤ 10¹², which the program tests, the factor is below 1.0002; the program uses 1.01 and adds count·2⁻¹⁰⁷⁵. In the coarse run each monomial has 468,645 squares, five
for each of 93,729 rows, and the program passes 937,295: an upper bound, and a larger count is safe in both places. The factor 1.01 alone, as it was before, is false: the square of 2⁻⁶⁰⁰ is the float 0. For the numbers of the coarse run it did hold.

## 5. The top eigenvalue between the points of the grid

On a cube the entries of a Hermitian matrix are cosine polynomials, M(θ) = Σ_j C_j cos(j₁θ₁)cos(j₂θ₂)cos(j₃θ₃). Let x be a fixed unit vector and f(θ) = ⟨x, M(θ)x⟩. Then
|∂²f/∂θ_i²| ≤ Σ_j j_i²‖C_j‖_F. Let I_i be linear interpolation in θ_i between grid points at distance h_i. In one variable |f − I_i f| ≤ (h_i²/8) sup|∂_i²f|. From

    1 − I₁I₂I₃ = (1 − I₁) + I₁(1 − I₂) + I₁I₂(1 − I₃)

and because each I_i does not increase the largest modulus, |f − I₁I₂I₃f| ≤ Σ_i (h_i²/8) Σ_j j_i²‖C_j‖_F everywhere. The interpolated value is a mean of values at grid points, so it is at most the largest
top eigenvalue on the grid. The bound does not depend on x; take the supremum over x at the end. No derivative of an eigenvalue occurs, so crossings of levels do no harm. ∎

## 6. The distance of the densities

`energy.density_distance` forms the density of C, the integral of the coefficients of U(1−F)U† in the trial columns, in integers.

*Factor.* C is r by r. It is replaced by ZZ†, where Z may have fewer than r columns, and the columns uZ by integers b/2⁴⁴. With b' = b/2⁴⁴ and d ≥ ‖uZ − b'‖_F, the trace norm of the change is at most
‖u‖²√r‖C − ZZ†‖_F for the first step and 2‖b'‖_F d + d² for the second. A coefficient of the density changes by at most the trace norm, twice for two spins.

*Autocorrelation.* The sums Σ b_{J+G}b_J are exact integers in units of 2⁻⁸⁸. For each column they are rounded to units of 2⁻⁵⁶, an error of at most 2⁻⁵⁷ before the factor 2 of the spin.

*No wrap.* By Cauchy and Schwarz the rounded coefficient of a column is at most ⌊(Σb² + 2³¹)/2³²⌋ in modulus. The program tests that the sum of these numbers over all columns is below 2⁶².
A total T, |T| < 2⁶², is split as T = 2²⁴H + L with 0 ≤ L < 2²⁴, so |H| ≤ 2³⁸. The sums over the group, of at most 2¹⁰ elements, are at most 2⁴⁸ and below 2³⁴ in modulus (T = −2⁶² + 1 has H = −2³⁸, so the first can be attained), and int64
holds both. The two are put together in Python integers.

*Result.* Every error above is a difference of densities of trial columns, so it vanishes beyond |G| = 2K. If no coefficient is wrong by more than t, the h-norm of the error is
at most t(Σh_G)^{1/2} ≤ t c_K, with the sum over 0 < |G| ≤ 2K only; over all G it would diverge. The group keeps |G|, so the mean over the group does not increase this. ∎

## 7. Rotated pieces

The program integrates over one wedge W per piece of the zone and counts the images TW without computing them. What stands behind this is a definition, not a property of the Taylor
polynomial. At the point Tk, k in W, *define* the frame as Π_T U(k), X as X(k), and the polynomial projectors as Π_T P^(k), where Π_T is the unitary map of the coefficients of
plane waves that belongs to T (a permutation of the rows with the signs χ). Then:

- the operator Π_T P^(k)hP^(k)†Π_T† is as close to V_nl(Tk) as P^hP^† is to V_nl(k), because V_nl(Tk) = Π_T V_nl(k) Π_T†. So e is the same. Here the tests of `nonlocal_symmetry` are used;
- S, M, the residual and all scalars are those at k, because the kinetic part, v and s have the symmetry, which is tested;
- the density of the image is the rotated density. The program takes the mean over the group coefficient by coefficient and then the norm.

Where two pieces meet either choice will do: the faces have measure zero, and all bounds hold for both. The rounded Taylor polynomial of one wedge, continued to another, need not have the
symmetry, and nothing assumes it. Nor is any symmetry asked of the states that compete in E: the lower end uses that all γ_k obey the bound at their own k. ∎

## 8. The join

`join.py` runs the code of `gap.py` and of `energy.py` on one trial file, for argon. The gap half proves a statement about λ₅; the energy half needs one. Here is why the
first is the second, and which of the equalities used are tested by the program.

Let w⁰ be the potential of the trial density with w⁰₀ = 0 ([GAP.md](GAP.md#which-density-and-which-h)), V_nl the exact nonlocal potential, v the potential of the energy half
(w⁰ cut at nq, each coefficient rounded to a multiple of 2⁻⁵⁶), and P^hP^† its polynomial projectors, with ‖V_nl(k) − P^hP^†‖ ≤ e at every k. n = 4.

**The two theorems.**

- *(G)*, from the gap half: Lemma 7 of the general note on each cell, and Weyl's inequality for w − v'. Here v' is the potential in the cells, w⁰ cut at nq and rounded to 2⁻⁴⁰. Lemma 7 and the symmetry
  of v' give λ₅(|G+k|² + v' + V_nl(k)) ≥ β' + τ_gap at every k. Only then do we pass to w, which need not have the symmetry. For **every** w of the class
  (W) of GAP.md and every k, λ₅(|G+k|² + w + V_nl(k)) ≥ β'.
- *(E)*, from the energy half: Propositions 1 and 3. Let H̃(k) = |G+k|² + v + P^hP^†. Suppose that the energy half has run to its end with every test passed, so that
  ‖S − 1‖ ≤ ε < 1 and M ≤ −μ < 0 at every k and B₀, R, q, m̄, a, c_K, e, τ are enclosed; that the assumptions about the [arithmetic](README.md#what-an-interval-rests-on)
  hold; and that parts read from a state directory, if any, are what this program wrote for the same data. If then λ₅(H̃(k)) ≥ ν + β for every k with β > 0, E lies in the
  printed interval, in which δ = β + μ/(1+ε).

A bound of λ₅ alone would not do: with U = 0 the matrix S has no inverse, and there is no interval. The bound of λ₅ is the one premise of (E) that the energy half does not
prove for argon.

*How (E) hangs together.* Let A = H̃, let s be the trial density, and ‖f‖²_h = Σ_{G≠0} h_G |f_G|². Let γ be any state of finite energy that competes in
[section 1](#1-the-energy), with density ρ. Its energy is

    8ν + 2⟨Tr (A−ν)γ⟩ − ½‖s‖²_h + ½‖ρ−s‖²_h + 2⟨Tr [(w⁰−v) + (V_nl − P^hP^†)] γ⟩.

To see it, note that the last term turns A into |G+k|² + w⁰ + V_nl, and that w⁰ = V + h s. So the two traces together contain the cross term Σ h_G s_G ρ_{−G}, which the
energy does not have, and −½‖s‖²_h + ½‖ρ−s‖²_h = ½‖ρ‖²_h − Σ h_G s_G ρ_{−G} takes it out. The term 8ν pays for the shift, as 2⟨Tr γ⟩ = 8. For the same reason, and as
γ ≥ 0, the last term is at most 8(τ+e) in modulus. For the lower end, drop ½‖ρ−s‖²_h ≥ 0 and use section 2 for 2⟨Tr (A−ν)γ⟩. For the upper end, take the projection on the
trial space and bound the square. Both use the premises on S and M, not only the one on λ₅.

**Claim.** If v is in (W) and β := β' − e − ν > 0, the interval holds without an assumption about λ₅.

*Proof.* (W) is a class of potentials, and (G) holds for each of its members, so also for w = v: λ₅(|G+k|² + v + V_nl(k)) ≥ β' for every k. By Weyl's inequality, the second part of
Proposition 3, λ₅(H̃(k)) ≥ β' − e = ν + β. This is the hypothesis of (E). On the images of a wedge the polynomial projectors are defined by rotation and e is the same
([section 7](#7-rotated-pieces)), so the step holds at every k of the zone. ∎

**v is in (W).** The conditions one by one, each tested on the integers that the energy half used:

| (W) asks | tested |
|---|---|
| w_−G = conj(w_G) for all G | v is an array of integers, so it is real, and v_−G = v_G for each vector |
| w₀ = 0 | v has no coefficient at G = 0 |
| \|w_G − w⁰_G\| ≤ 2⁻⁵⁶ for 0 < \|G\|² ≤ nq u² | v has each of these vectors once; the upper end of the ball of \|v_G − V_G − h_G s_G\|, with V, h and s of the *gap half*, is at most 2⁻⁵⁶ |
| w_G = w⁰_G or w_G = 0 for each larger G | v has no vector beyond nq, so there it is 0 |

The third row does not say that v_G is the multiple of 2⁻⁵⁶ nearest to w⁰_G, and nothing needs it: if w⁰_G is 0.499 units and was computed as 0.501, v_G is one unit, and it passes.

v and v' are two separate roundings of w⁰: v to 2⁻⁵⁶ in the energy half, v' to 2⁻⁴⁰ in the gap half. v' is not made from v.

A second test does not use the distance to w⁰: Σ_G |v_G − v'_G|, in integers, is at most τ_gap, which the gap half added to β' in its cells. Since v and v' both give self-adjoint
operators (the first row of the table, and the same for v'), Weyl's inequality gives (G) for w = v from this and from the bound β' + τ_gap that is already proved for v'.

**The fourth level and the gap of the trial operator.** The energy half also bounds the occupied levels, and with (G) this gives a gap.

*Claim.* Let H(k) = |G+k|² + w + V_nl(k). In a successful run, for every k of the zone,

    λ₄(H(k)) ≤ ν − μ/(1+ε) + e          for w = v,
    λ₄(H(k)) ≤ ν − μ/(1+ε) + e + τ      for w = w⁰, with τ ≥ ‖w⁰ − v‖ from the energy half,

and λ₅(H(k)) ≥ β' for both. So the gap λ₅ − λ₄ is at least β' − ν + μ/(1+ε) − e = β + μ/(1+ε) = δ at every k for w = v, and at least δ − τ for w = w⁰. The bounds do not
depend on k, so the gap between the bands is an indirect one as well: min_k λ₅ − max_k λ₄ has the same lower bound.

*Proof.* Let A = |G+k|² + v + P^hP^†. In the notation of [section 2](#2-the-residual-term), L = A − ν, S = U†U with ‖S − 1‖ ≤ ε < 1, and M = U†LU ≤ −μ < 0; the program proves ε and μ for
all k. S is invertible, so Y = US^{−1/2} has four orthonormal columns, in the domain of A. As S ≤ 1+ε, S⁻¹ ≥ 1/(1+ε), and

    Y†AY = ν + S^{−1/2}MS^{−1/2} ≤ ν − μS⁻¹ ≤ ν − μ/(1+ε).

The range of Y has dimension four, so by the min-max principle λ₄(A) ≤ ν − μ/(1+ε). H for w = v differs from A by V_nl − P^hP^†, of norm at most e, and H for w = w⁰ by w⁰ − v more, of
norm at most τ. Weyl's inequality gives the two bounds. On the images of a wedge U and P^ are defined by rotation with the same S, M and e ([section 7](#7-rotated-pieces)). Last, (G) holds
for w = v and for w = w⁰, which are both in (W). ∎

For any other w in (W) the same argument gives τ plus 2⁻⁵⁶ for each vector 0 < |G|² ≤ nq u² in place of τ. `join.trial_gap` computes the bounds in fractions, from the upper ends of
ε, e and τ and the lower end of μ.

*Of which operator.* w⁰ is the potential of the **trial** density, v the same potential cut and rounded. This does not establish the gap at a self-consistent minimizer, whose density
we do not know. It says nothing about the gap of real argon: the model has no exchange and no correlation. The bound of λ₄ uses the trial frame. It is an upper bound, and no
two-sided enclosure of λ₄.

**The account.** Four errors occur, and each is charged where it arises and not again:

| error | charged | not charged |
|---|---|---|
| P^hP^† in place of V_nl in the hypothesis | e in β = β' − e − ν | in the gap half, which has the exact V_nl |
| P^hP^† in place of V_nl in the energy, \|E − Ẽ\| ≤ 2ne | 2ne at each end | |
| v in place of w⁰ in the energy: rounding, and the cut beyond nq | 2nτ at each end, τ of the energy half | in β: (G) holds for v itself, not only for w⁰ |
| v' in the cells in place of any w of (W), for the rounding to 2⁻⁴⁰ and the tail of w beyond nq | τ_gap, the τ of the gap half, in α of Lemma 7 | in the energy, where v' does not occur |

So e is charged twice because it is two errors, one of the operator and one of the energy.

After the run `join.account` makes the sum again. It takes the exact ends (dyadic fractions) of the balls B₀, R, q, ε, μ, m̄, a, c_K, e and τ. From them it computes in fractions, always
with the end that is on the safe side, the number D for δ, the five terms t₁, …, t₅, and the two ends l and u. Write x₋ and x₊ for the ends of a ball x, and [L, H] for the
interval of the energy half. The allowance is

    s = (B₀₊ − B₀₋)/2²⁰ + (1 + |B₀₊| + D + t₁ + … + t₅)/2⁹⁰,

and the tests are

    D − s ≤ δ₋ ≤ D,    t_i ≤ (term i)₊ ≤ t_i + s,    l − s ≤ L ≤ l,    u ≤ H ≤ u + s,    L ≤ H.

s is below 4.74·10⁻²⁰ Ry in the coarse run and below 5.09·10⁻²⁰ in the fine one. We chose it as a limit for the distance to the safe side; it is not a proved size of the
rounding of the balls.

*What this proves.* If the balls B₀, R, …, τ contain their numbers, [l, u] is a valid interval, and [L, H] contains it. On the harmful side the tolerance is zero.

*What it finds.* A number on the harmful side of the sum is refused, whatever the amount. A number farther than s from the sum on the safe side is refused as well. So these are
refused: a charge larger than s that is missing in an end, since with the charge the end is within s of the sum, and without it the end is on the harmful side; and a charge
larger than s that is taken twice. The smallest charge is 8τ, about 1.5·10⁻¹² Ry in both runs and far above s. The tests leave e out of β and 8e and 8τ out of an end, on the
numbers of the coarse run, and all of this is refused.

*What it does not find.*

- An error inside the padding. A ball is a little wider than the sum in fractions: in the coarse run L is 1.85·10⁻²² Ry below l, and H as much above u. An end moved inwards by
  less than this passes, and so would a missing charge that small. A charge smaller than s could be taken twice. In all these cases [L, H] still contains [l, u], so the
  interval is not wrong.
- An error in B₀, R, q, ε, μ, m̄, a or c_K themselves, which are taken from the energy half. For example, 2ν in place of 8ν would move B₀ and both ends by −6ν = −3.456 Ry and
  pass every test of `account`. That `energy.check` has 8ν, as 2nν with n = 4, was checked by reading it. A test in the join would need the trace without the shift and ½‖s‖²_h
  from the energy half ([list for the next remake](README.md#for-the-next-remake-of-the-records)).

The printed decimals must lie outside the exact ends, by at most 10⁻¹⁴. And τ of the energy half must not be below the rounding of v plus the sum of |V_G| for
nq u² < |G|² ≤ 2 nq u²; the rest of its tail is proved in `energy.tail` and not tested here. τ_gap is not computed a second time. All this checks the additions. It is no second
proof of the numbers that are added.

**Same operator.** That both halves speak of one H is tested on the objects that they used, not on digests: nq; each integer s_G, as decoded, as handed to the energy half's
potential, and at each vector G; a, Ω and the reciprocal lattice; Z, r_loc, C₁, and C₂ = 0; the radii of the projectors and the matrix h, all as fractions or integers; four bands in both, so that λ_{n+1}
is the fifth level; the units of s and v. The matrix root of h in the gap half is in balls. That it is a root of h is proved by its
construction, a Cholesky factorisation in balls of the fractions h. The join only tests that the ball of each entry of the product meets the entry of h. This rejects disjoint
enclosures and nothing more: the ball [1 − r, 1 + r] of an entry meets 1 also if the entry should be 1 + r/2. That both halves have the same h is tested on the fractions. Of the projectors
as functions of k the program compares one point, k = W/2, on the rows that the energy half keeps (93,729 in the coarse run; the other rows of the exact P are not 0, and e contains them). There the Taylor polynomial is its constant term, and it has to agree with the exact P(k) of the gap half
within 2⁻⁴³, more than its rounding can be. That the polynomial is close to V_nl at the other k is the theorem behind e and not a comparison.

**What the tests do not show.** They compare the two halves with each other. An error that both share can escape: both take the constants and the data of the channels from
`../gaproute_projectors/bounds.py` and some of the lattice code from `../gaproute/core.py`. Some shared errors are still refused, for example three bands in both halves, since
the join asks for four. The tests do not replace the proofs of (G) and (E). Nor do they
make the program a checker of other programs or of a record: that the objects compared are the ones used follows from reading the code.

The gap half alone says nothing about λ₄, and (E) does not use the bound of λ₄ above: it has its own condition for the occupied levels, M ≤ −μ < 0, and the bound comes from that.
