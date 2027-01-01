# What changes in the proof from argon to diamond

A model of another family has read this blind ([the reading](reading.md), [what was done](README.md#the-blind-reading-and-what-was-done)). No person outside the team has.

The energy half for argon is proved in [../gaproute_bands/PROOFS.md](../gaproute_bands/PROOFS.md) ("the argon proofs" below), from Propositions 1 and 3 of
[../../notes/gap-route-general.md](../../notes/gap-route-general.md). This file holds what is different for diamond: the symmetry argument, the two columns of the projectors,
the potential, and the join. The sections of the argon proofs on the energy (1), the residual (2), sums of squares (4), the top eigenvalue (5) and the density (6) are
used as they are, with n = 4 bands, 8 electrons and the cell volume Ω = a³/4 of the two atoms.

Notation: u = 2π/a; a reciprocal vector is G = u m with integers m₁, m₂, m₃ of one parity; σ(m) = m₁ + m₂ + m₃. The atoms are at ±τ with τ = (a/8)(1, 1, 1), so G·τ = πσ(m)/4. Vectors are rows
and T acts on the right. T runs through the 48 signed permutation matrices, and G → GT maps the lattice to itself.

## 1. Symmetry with the signs of two atoms

### The sign

[Lemma D1](../../notes/gap-route-diamond-symmetry.md): for each T there are a sign δ(T) and a function χ_T(m) = ±1 with

    cos(πσ(mT)/4) = χ_T(m) cos(πσ(m)/4),      sin(πσ(mT)/4) = δ(T) χ_T(m) sin(πσ(m)/4),      χ_T(m + m') = χ_T(m) χ_T(m').

Here N is the set of components of m that change sign under T, δ(T) = (−1)^|N|, E = N if |N| is even and the complement of N if it is odd, and χ_T(m) = (−1)^(Σ_E m_i / 2). E has 0
or 2 elements, and m_i + m_j is even, so χ_T is well defined and is a character of the lattice. Three consequences:

- (a) χ_T(G − G') = χ_T(G) χ_T(G').
- (b) χ_{TT'}(G) = χ_T(G) χ_{T'}(GT). *Proof.* Both sides are characters of G. Where the cosine is not 0, (b) follows from D1 applied twice, and that holds
  for all m with σ(m) ≢ 2 mod 4. These m generate the lattice: (1,1,1), (1,1,−1), (1,−1,1) and (−1,1,1) have σ = 3 or 1, and they generate all triples of one
  parity. ∎
- (c) With T' = T⁻¹ in (b): χ_{T⁻¹}(GT) = χ_T(G), since χ_1 = 1.

Define Π_T on coefficients of plane waves by (Π_T x)_{GT} = χ_T(G) x_G. It is unitary and real.

### The operator goes to itself

**Lemma 1.** Let v_{GT} = χ_T(G) v_G for all G and T. Then H(kT) = Π_T H(k) Π_T⁻¹ for H(k) = |k+G|² + v + V_nl(k) with the exact V_nl.

*Proof.* The entry (GT, G'T) of the right side is χ_T(G) χ_T(G') H(k)_{GG'}.
Kinetic part: diagonal, χ_T(G)² = 1, and |kT + GT| = |k + G|.
Potential: χ_T(G) χ_T(G') v_{G−G'} = χ_T(G−G') v_{G−G'} = v_{(G−G')T}, by (a).
Nonlocal part: V_nl = h(CCᵀ + SSᵀ) with C(G) = f(|k+G|) cos(G·τ) and S(G) = f(|k+G|) sin(G·τ). By D1 C_{kT}(GT) = χ_T(G) C_k(G) and S_{kT}(GT) = δ(T) χ_T(G) S_k(G), that is C_{kT} = Π_T C_k and
S_{kT} = δ(T) Π_T S_k. The sign δ(T) cancels in SSᵀ. So the same Π_T serves all three parts. ∎

It matters that χ is the same in v and in both columns. With χ = 1 in one of them and not in the others the proof breaks, and for our data the lemma is then false. (It could
still hold if every coefficient with χ = −1 were zero.) s enters the lemma only through v = V + h s: a change of s that leaves v alone does not touch it. s needs the same χ because v is made
from it, and for Lemma 2 below. If the two columns had different numbers h, the lemma would still hold; if they were coupled by an off-diagonal number, it would not, for the T with
δ = −1. This is about the cosine and the sine column and not about the two atoms: different weights on the two atoms couple the columns.

The sign χ comes from the translation that belongs to T, not from the exchange of the atoms. Inversion exchanges them and has χ = 1; a T that changes two signs,
together with its translation, leaves each atom in its place up to a vector of the lattice, and has χ = −1 at some G.

### Frame, X and polynomial projectors on the images

This is a definition, as in section 7 of the argon proofs. For k in one of the three wedges W and each T put, at the point kT,

    U(kT) = Π_T U(k),      X(kT) = X(k),      P^(kT) = Π_T P^(k) D_T,   D_T = diag(1, δ(T)).

Here X(k) is **not** M(k) = Uᵀ(H̃ − ν)U. It is the symmetric matrix of polynomials whose Chebyshev coefficients are those of M of degree at most 2m + 2 in each coordinate, m being the degree of
the frame there, rounded to doubles (`choose_x`). The bound of the residual holds for every symmetric X, but the exact quadrature uses the degree of this one: Tr XSX has degree at most
2(2m + 2) + 2m = 6m + 4. M contains the projectors twice, to degree 2d, so with X = M the bound would be 6m + 4d, which is 6m + 32 for d = 8, and the argument for the number of Gauss points would fail.

Where two images meet either choice will do; those k have measure zero and the bounds hold for both. Then:

- ‖V_nl(kT) − P^ h P^ᵀ(kT)‖ = ‖V_nl(k) − P^ h P^ᵀ(k)‖ ≤ e, because h is a number and D_T² = 1;
- H̃(kT) = Π_T H̃(k) Π_T⁻¹, so S = UᵀU, M, the residual, and every trace are those at k. The mean over the wedges, each with its share
  (its volume divided by that of the three together: 3/8, 3/8 and 1/4), is the mean over the zone;
- nobody claims that the Taylor polynomial of one wedge, continued to an image, is the one defined here. Nothing needs it.

The hypothesis on the gap, λ₅(H(k)) ≥ β' for all k, is a statement about the exact V_nl and about v, and Lemma 1 takes it from the wedges to the zone in the gap half. The
states that compete in E need not have any symmetry.

### The density of the trial state

For real columns and a real symmetric 4 × 4 matrix A(k) with A(kT) = A(k) let σ_k(G) = 2 Σ_{G'} Σ_{nl} U(k)_{G'n} A(k)_{nl} U(k)_{G'+G,l}. The program takes A = 2 − S, which is allowed since S(kT) = S(k). So
its σ is the density, with both spins, of the surrogate D₀ = U(2 − S)Uᵀ. That is neither the density of UUᵀ nor that of the orthogonal projection Q = U S⁻¹ Uᵀ: A does change the density. It does not
change how the density transforms, because A acts on the band index. The step from D₀ to Q is charged apart, with the term 2 c_K q (argon proofs, section 2).

**Lemma 2.** The mean over the zone of this density, for the frame of the last subsection, is

    σ(G) = (1/48) Σ_T χ_T(G) σ_W(GT),      σ_W = the mean of σ_k over the wedges with their shares.

It fulfils σ(GT) = χ_T(G) σ(G).

*Proof.* By (a), σ_{kT}(GT) = 2 Σ_{G'} χ_T(G') χ_T(G'+G) Σ_{nl} U(k)_{G'n} A(k)_{nl} U(k)_{G'+G,l} = χ_T(G) σ_k(G). So σ_{kT}(G) = χ_T(GT⁻¹) σ_k(GT⁻¹). Sum over T, and call T⁻¹ again T:
the factor is χ_{T⁻¹}(GT) = χ_T(G) by (c). For the last claim, σ(GT) = (1/48) Σ_{T'} χ_{T'}(GT) σ_W(GTT') = (1/48) Σ_{T'} χ_T(G) χ_{TT'}(G) σ_W(GTT') by (b), and TT' runs
through the group. ∎

With χ = 1 in this sum the result is another density, and its distance to s can be very different. What the signs do not touch is the bound η of the errors of the coefficients on their way
through the mean: section 6 of the argon proofs bounds moduli, and a sign changes none. The integers: |total| < 2⁶² is tested, each total is split at bit 24, and each half is added 48 times with a sign, so nothing leaves 64 bits.

### What the program tests

`energy.symmetry` runs at the start of every check and refuses otherwise, in integers and for **each** of the 48 T:

| hypothesis | test |
|---|---|
| T is a signed permutation of the components, 48 different ones, −1 among them | `operations`, `symmetry` |
| E has 0 or 2 elements, so χ_T is a character | `symmetry` |
| \|GT\| = \|G\|, v_{GT} = χ_T(G) v_G and s_{GT} = χ_T(G) s_G, on every vector with a coefficient | `symmetry` |
| cosine → χ cosine, sine → δχ sine, on every row of the projectors, from σ mod 8; two columns | `symmetry` |
| h is one positive number | `symmetry` |
| the mean density has the symmetry of Lemma 2, against the signs of `diamond_model.sign`, which are made without the operations | `mean_over_group` |

The test of the projectors is about phases. It does not read the coefficients of the Taylor table, so a wrong number there or a sine column of zeros passes it; only a column that is missing is
refused. `mean_over_group` tests a necessary condition: a density with a wrong factor, or zero, has the symmetry too.

The cosine of eighth turns is represented by the integer 2a + b for a + b/√2, which is one to one on the five values 0, ±1/√2, ±1. Inversion makes v_{−G} = v_G (there χ = 1), so
v is real and even and real frames are allowed.

### The potential

V_G = 2 cos(πσ/4) V_loc(|G|), two atoms, with V_loc the local part of one GTH ion with both constants C₁ and C₂, from `diamond_model.local`. v is made at one vector of each star and
taken to the others with the sign of D1 (`dm.sign`, tested there against the cosine). The error of v at each vector is that at the representative, because V, h and s obey the same rule. τ is the
sum of these errors plus the tail Σ|V_G| over |G|² > nq u², Lemma D3 (`dm.local_tail`), and s has no coefficient there. At G = 0 both V and the Hartree term are set to 0.

*What that leaves out of E.* With a cut-off for the Coulomb terms, charge neutrality (8 electrons, two ions of charge 4) cancels the divergent parts and leaves two finite constants, which do not
depend on the state: the energy per cell of the ions in the neutralising background (Ewald), and 8 · (2/Ω) · 2[2πZr² + (2π)^{3/2} r³ (C₁ + 3C₂)] Ry from the G = 0 coefficient of the short-range
part of the local potential. The nonlocal part is complete, at G = 0 too.

## 2. The two columns, and the rule for e

### The columns in exact form

With R = 0.30455321 and h = 2 · 9.52284179 Ry, both exact decimals,

    C(G) = A g(|k+G|) cos(πσ/4),     S(G) = A g(|k+G|) sin(πσ/4),     g(q) = exp(−R²q²/2),     A = (2/Ω)^{1/2} · 8^{1/2} π^{3/4} R^{3/2}.

A holds the √2 of the two atoms. A, √2 and the eighth turns are irrational. One could move A² into h, and use a 2 × 2 rotation by an eighth turn for odd σ. We do the
other thing that the plan allowed: for each σ mod 8 the number c = A cos(πσ/4), or A sin(πσ/4), is one ball, rounded once to a double, and the error enters η.

P~(k) is the Taylor polynomial of total degree d of (C, S) about the centre W/2 of the wedges, on the rows |G| ≤ K_p, and 0 on the others. Since g is a product of three Gaussians,
the coefficient of x^α is c · t₁ · t₂ · t₃, *one* product of four factors. P^ has the integers nearest to 2⁵⁶ times the float products as coefficients.

### η ≥ ‖(P~ − P^) h^{1/2}‖

Section 3 of the argon proofs treats a sum of at most four such products. Each factor passes the same test (`nearest`: within 2u|a| + 2⁻¹⁸⁰, and at most 2⁸). Here the sum has one
term, so its bound for one product applies, 12u|p| + 2⁻¹⁵⁰, and the integer adds 2⁻⁵⁷. The program charges 32u|p| + 2⁻¹⁴⁰ + 2⁻⁵⁷ with 32u = 16 · 2⁻⁵², more than is needed.

For one monomial the errors form a matrix of 2 · rows entries. Its Frobenius norm is at most (2⁻⁵⁷ + 2⁻¹⁴⁰)(2 rows)^{1/2} + 32u (Σp²)^{1/2}. Σp² has 2 · rows squares. Each square goes through at most rows − 1
additions in its column and two more, so the count 4 · rows + 2 given to `root_of_squares` is larger than both numbers it has to exceed. On the wedges |x^α| ≤ X^α, with X_i the largest
distance of a corner from W/2 in coordinate i, since |x_i| is convex. Summing over α with these weights and multiplying by h^{1/2} gives η. ∎

### The rule for e

Write Q = P h^{1/2} for the exact columns and Q^ = P^ h^{1/2}; h > 0, so V_nl = QQᵀ and the polynomial operator is Q^Q^ᵀ. With ‖Q − Q^‖ ≤ δ + η =: ω,

    ‖QQᵀ − Q^Q^ᵀ‖ = ‖(Q − Q^)Qᵀ + Q^(Q − Q^)ᵀ‖ ≤ ω(‖Q‖ + ‖Q^‖) ≤ ω(2‖Q‖ + ω) = e.

δ ≥ ‖(P − P~)h^{1/2}‖ and the bound of ‖Q‖ are those of Theorem 2 for diamond in
[../../notes/gap-route-projectors-diamond.md](../../notes/gap-route-projectors-diamond.md), imported from `../diamond_projectors/bounds.py`: δ² is the bound of the Taylor remainder on the near rows plus that of the rows beyond K_p. Both
are for the two atoms and for all k of the wedges; the program tests that its wedges are those of that theorem.

Values of `columns.operator_error`, in Ry, with K_p in bohr⁻¹ (the rows are |G| ≤ K_p, not |m| ≤ K_p):

| d | K_p | rows | δ | η | ‖Q‖ | e | 2·8e, both ends |
|---|---|---|---|---|---|---|---|
| 8 | 36 | 60375 | 2.049·10⁻¹⁰ | 1.115·10⁻¹³ | 4.364 | 1.7896·10⁻⁹ | 2.863·10⁻⁸ |
| 9 | 36 | 60375 | 1.031·10⁻¹¹ | 1.127·10⁻¹³ | 4.364 | 9.1015·10⁻¹¹ | 1.456·10⁻⁹ |

e enters three times: V_nl → P^hP^ᵀ changes the energy by at most 8e at each end (Proposition 3: 2ne with n = 4), and λ₅ falls by at most e, so β = β' − e − ν. The sign of h is not used in the
energy step. In argon, where h is a matrix with a negative eigenvalue, the rule needs ‖h‖; here it does not.

## 3. The join

`join.py` runs the code of `../diamond_gap` and then `energy.py` on one trial file. The argument is section 8 of the argon proofs with n = 4, and it is written out here with what is
different.

**Conditions.** Everything in this section is for a run in which

- the energy half ended with every test passed: ‖S − 1‖ ≤ ε < 1 and M ≤ −μ < 0 at every k, and B₀, R, q, m̄, a, c_K, e and τ are enclosed or bounded as the argon proofs say;
- the gap half passed all its cells;
- the arithmetic does what the [README](README.md#what-the-interval-rests-on) assumes: binary64 rounded to nearest, matrix products that are sums of products, exact int64, python-flint, the interpreter and the machine;
- the parts read from a state directory, if there are any, are those that this program computed for the same data. They are **trusted**. The name of the directory is a digest of the data, the settings
  and the programs, but no test relates what is in the files to the data, and the name is no evidence of it. A changed file can move the interval by any amount. The last line of such a run is
  therefore conditional. In our record no part was read (`parts_read_from_state` is empty).

Let w⁰_G = V_G + h_G s_G for 0 < |G|² ≤ nq u², w⁰_G = V_G beyond and w⁰₀ = 0, with V of both atoms and s the trial density. Let v be the potential of the
energy half, v' that of the cells of the gap half, V_nl the exact projectors and P^hP^ᵀ the polynomial ones of section 2, all on the whole zone by section 1.

### The class of potentials

(W) is the set of all w with

    w_−G = conj(w_G),   w₀ = 0,   |w_G − w⁰_G| ≤ 2⁻⁵⁶ for 0 < |G|² ≤ nq u²,   w_G = w⁰_G or w_G = 0 for each larger G.

*(G)*, from the gap half: for **every** w in (W) and every k, λ₅(|G+k|² + w + V_nl(k)) ≥ β'. For v' this holds with β' + τ_gap in place of β', on the wedges by Lemma 7 and on their images by
Lemma 1 (v' has the symmetry). Only then does Weyl's inequality take it to w, at the cost ‖w − v'‖ ≤ Σ|w_G − v'_G| ≤ τ_gap. So w itself need not have the symmetry.

**v is in (W).** `join.member` tests it on the integers that the energy half used:

| (W) asks | tested |
|---|---|
| w_−G = conj(w_G) | v is an array of integers, and v_−G = v_G |
| w₀ = 0 | v has no coefficient at G = 0 |
| \|w_G − w⁰_G\| ≤ 2⁻⁵⁶ up to nq | each of these vectors is there once; \|v_G − V_G − h_G s_G\| ≤ 2⁻⁵⁶ in balls at each star, V, h, s and the sign of D1 from the gap half |
| 0 or w⁰_G beyond nq | v has no vector there |

A second test does not use w⁰: Σ|v_G − v'_G| in integers is at most τ_gap. A third recomputes the sum of |v_G − w⁰_G| and of |V_G| for nq < |G|²/u² ≤ 2 nq. This is a part of ‖w⁰ − v‖ as the
program bounds it, so the τ of the energy half must not be smaller. It catches a τ that lost its
tail only if the sum up to 2 nq is larger than what the rest of τ has to spare, which is so for our data. It is a part of a sum of moduli and not a lower bound of an operator norm, and it does not
prove that the tail beyond 2 nq is right; that is Lemma D3.

### The interval without a hypothesis

**Claim.** Under the conditions above, if v is in (W) and β = β' − e − ν > 0, E lies in the interval, without an assumption about λ₅.

*Proof.* (G) holds for w = v. P^hP^ᵀ differs from V_nl(k) by at most e at every k of the zone (section 1), so λ₅(H̃(k)) ≥ β' − e = ν + β for H̃ = |G+k|² + v + P^hP^ᵀ. That is the one
premise of Propositions 1 and 3 that the energy half does not prove. ∎

Charged, with n = 4: e once in β, for the operator; 8e at each end, for the energy; 8τ at each end for v in place of w⁰ in the energy, and not in β, since (G) holds for v itself. τ_gap is charged in the
cells and nowhere in the energy.

### The fourth level and the gap of the trial operator

**Claim.** Under the same conditions, for every k, λ₄(H(k)) ≤ ν − μ/(1+ε) + e for w = v, and ≤ ν − μ/(1+ε) + e + τ for w = w⁰. With (G), λ₅ − λ₄ ≥ β' minus that number.

*Proof.* M = Uᵀ(H̃ − ν)U ≤ −μ < 0 and ‖S − 1‖ ≤ ε < 1, so Y = US^{−1/2} has four orthonormal columns and YᵀH̃Y ≤ ν − μS⁻¹ ≤ ν − μ/(1+ε). By min-max λ₄(H̃) is not larger, and Weyl's inequality adds
e, and τ for w⁰. ∎

This is a statement about the operator of the **trial** density. This does not establish the gap at a self-consistent minimizer.

### What the program compares, and what it cannot

`compare` runs before the long part and again after it, on the objects that the two halves hold: the digest, nq, the representatives and the integers of the density and s_G at every vector; the lattice
constant, Z, r_loc, C₁, C₂, h, R, the number of atoms, electrons and bands, also against numbers written in `join.py`; the two projector columns at k = W/2, exact in the gap half and the constant
term of the Taylor polynomial in the energy half; and (W).

`account` makes δ, B₀, the five terms and both ends again in fractions from the exact ends of the trace, |s|²_h, R, q, ε, μ, m̄, a, c_K, e and τ. It takes these as they are given: R is the mean of a
squared residual, q the mean of ‖S − 1‖²_F, and a an upper bound of |σ − s|_h for the density of Lemma 2. It does **not** find a wrong value of one of them. A factor 2 for spin lost inside the trace
is of this kind, and so are an error in the average density, a c_K that is too small and a small positive e that is too small.

`energy.symmetry` and `mean_over_group` see only errors that break the signs. For the others there is only the comparison with another computation: `direct.py`, in floats, for a case with 51 waves and
low degrees, and for the data of the run the floats of the [blind reading](reading.md). Neither is a guarantee. The same holds for an error in a formula that both halves take from one file
(`diamond_model.py`). A changed *constant* there is found by the join, against the numbers written in `join.py`.
