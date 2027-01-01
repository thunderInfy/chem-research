# The gap route for diamond: the sign χ, and two bounds of the gap check

Status: paper arguments, written for `experiments/diamond_gap/`. The identities of sections 1 and 2 are also **tested** in exact integers
(`tests/test_diamond_gap.py`): all 48 operations, all reciprocal vectors with |m|² ≤ 300. The general frame is [gap-route-general.md](gap-route-general.md), section 3;
the projector bounds are in [gap-route-projectors-diamond.md](gap-route-projectors-diamond.md). A model of another family has read this note in a clean room and found
Lemmas D1 to D3 sound and four sentences too strong ([the reading and what was done](../experiments/diamond_gap/README.md#the-reading-and-what-was-done)); they are corrected here.

Setting. fcc lattice, constant a, u = 2π/a. Reciprocal vectors are G = um with m an integer triple whose three components have the same parity.
The origin is the middle of a bond; the atoms are at ±r₁, r₁ = (1,1,1)a/8. So

    G·r₁ = (π/4) σ(m),    σ(m) = m₁ + m₂ + m₃,    c(m) := cos(πσ/4),    d(m) := sin(πσ/4),    c² + d² = 1,

and the structure factor of two equal spherical atoms is e^{−iG·r₁} + e^{iG·r₁} = 2c(m). Both c and d depend on σ mod 8 only.

## 1. The sign of each operation

An operation T permutes the components of m and then changes the signs of some of them. Let N be the set of the components **of m** that get a minus
sign, δ(T) = (−1)^{|N|}, and let E be N if |N| is even, and the complement of N if |N| is odd. E has 0 or 2 elements. Define

    χ_T(m) = (−1)^{(Σ_{i∈E} m_i)/2}.

It is ±1, because two components of equal parity have an even sum. It is a character: χ_T(m + m') = χ_T(m) χ_T(m'), since the exponent is linear in m.

**Lemma D1.** For all 48 operations and all reciprocal vectors m,

    c(mT) = χ_T(m) c(m),        d(mT) = δ(T) χ_T(m) d(m).

*Proof.* The permutation does not change σ, so σ(mT) = σ(m) − 2Σ_{i∈N} m_i. If |N| is even, write Σ_N m_i = 2e with the integer e of the
definition of χ: σ(mT) = σ − 4e, the angle πσ/4 moves by −πe, and both cos and sin take the factor (−1)^e. If |N| is odd, then
Σ_N m_i = σ − Σ_E m_i, so σ(mT) = −σ + 2Σ_E m_i = −(σ − 4e) with 2e = Σ_E m_i: cos takes (−1)^e, and sin takes −(−1)^e. ∎

In the words of the general note: if |N| is even, T keeps each atom up to a translation; if |N| is odd, it exchanges the two (r₂ = −r₁). The translation t is 0 or a permutation of
(0,1,1)a/4 up to lattice vectors, and G·t ∈ πℤ. Permutations of the axes, the inversion, and their products have χ = 1.

**What has to have this χ.** Let H(k) = |G+k|² + v_{G−G'} + (V_nl(k))_{GG'} and let D be the diagonal matrix of the signs χ_T(G). If

    v_{mT} = χ_T(m) v_m    for every m,        (S)

then H(kT) is H(k) with the row and the column G renamed to GT and multiplied by χ_T(G) and χ_T(G'), and the two have the same levels. *Proof.* The kinetic part is clear. For v, χ_T(G)χ_T(G') = χ_T(G − G')
because χ_T is a character with values ±1. For the nonlocal part, the two columns √(2/Ω) F(|k+G|) c(G) and √(2/Ω) F(|k+G|) d(G) of section 4 go to
themselves times χ_T(G) and the signs 1 and δ(T), by Lemma D1; the sign of a column cancels in V_nl, as h is a multiple of the identity on the two. ∎
So it is the **same χ for the rows of the projectors, for v, and for the density**. The local part of two equal atoms is a function of |G| times 2c(m) and fulfils (S) by Lemma D1. The Hartree part is a
function of |G| times the density coefficient s_m. So (S) holds for v if it holds for s. It is a condition on the trial density, and the reader makes it true by construction (section 3).
For the inversion χ = 1, so (S) contains v_{−m} = v_m. (S) does not make v real: with v also i·v fulfils it. Here the coefficients v_m are real by construction, since
the integers of the file and the factors of the local and the Hartree part are. Real and even together make H(k) a real symmetric matrix.

## 2. Stars, and which of them must vanish

**The signs are consistent.** χ_{TT'}(m) = χ_T(m) χ_{T'}(mT). *Proof.* Apply Lemma D1 twice. If c(m) ≠ 0, compare the two forms of c(mTT'); if c(m) = 0,
then d(m) ≠ 0, and compare d, where δ(TT') = δ(T)δ(T') cancels. ∎ So a solution of (S) is fixed on a star by its value at one member, and any value
is allowed there exactly if χ_T(m) = 1 for every T with mT = m. Otherwise the star has to vanish; we say that symmetry **kills** it.

**Lemma D2.** The star of m is killed exactly if σ(m) ≡ 2 mod 4 and a component of m is 0.

*Proof.* Let mT = m. If c(m) ≠ 0, Lemma D1 gives χ_T(m) = 1, and nothing is killed. c(m) = 0 means σ ≡ 2 mod 4; then d(m) ≠ 0 and χ_T(m) = δ(T). If m_i = 0, the
change of sign of this component alone keeps m and has δ = −1: killed. If no component is 0, the product of the components of mT is δ(T) times that of m and also
equal to it, so δ(T) = 1: not killed. ∎ (A component 0 makes all of them even, and then σ mod 4 is the same on the whole star.)

Examples. 200, 420 and 222: each has c = 0. 200 and 420 are killed. **222 is not killed**: two spherical atoms give 0 there, but
the symmetry allows a density, and s and v may be nonzero on 222. So "s = 0 where the structure factor is 0" is the wrong test for diamond; it would forbid 222, 622, 442, 644 and others. This agrees with the hand check in the task.
If v fulfils (S), so does its square under convolution, because χ_T is a character: (v²)_{mT} = χ_T(m)(v²)_m.

## 3. One number for each star

The representative of a star is its member with m₁ ≥ m₂ ≥ m₃ ≥ 0. A file gives one integer for each representative, and the other members follow:

> s_m = ε(m) s_rep,   ε(m) = (−1)^{(Σ_{i∈E}|m_i|)/2},   E = {i: m_i < 0} if that set has an even number of elements, otherwise its complement.

This is (S): m arises from the representative by a permutation, which has χ = 1, and then by the changes of sign at the negative components. ε(m) is a fixed number for every m, by this formula.
On a killed star the sign χ_T of an operation T that takes the representative to m is not fixed by m: two such T can have opposite signs. There the integer has to be 0. So an integer vector that is 0 on the killed stars
gives one set of coefficients s with (S), and from it, with the model, the cutoff, v₀ = 0 and the rounding fixed, the program makes one v. (S) alone does not single out a v.

## 4. The two columns and the norm of what is left out

The GTH-PADE table of carbon with four valence electrons has one s projector, F(q) its transform, and h > 0. One column for each atom has entries z_±(G) = Ω^{−1/2} F(|k+G|) e^{∓iG·r₁}. The
columns (z₊ + z₋)/√2 and i(z₊ − z₋)/√2 are C(G) = √(2/Ω) F c and S(G) = √(2/Ω) F d. This is a unitary change of the two columns, constant in k, and h is a multiple of 1. So
V_nl(k) = h(CCᵀ + SSᵀ), with the same C₂ as for the columns of the atoms (Theorem 1 of the projector note).

**The Gram matrix over all rows.** Write the Gram matrix of z₊, z₋ over all G as 1 + X. By Lemma 1' of the projector note |X₁₁|, |X₂₂| ≤ s₁ (an atom and its own images) and
|X₁₂| ≤ s₂ (the two atoms), for every k. In the columns C, S the diagonal entries of X become (X₁₁ + X₂₂)/2 ± Re X₁₂, and the other one has modulus at most |X₁₁ − X₂₂|/2 + |Im X₁₂|.
So each entry of the Gram matrix of C, S is that of the identity up to s₁ + s₂. With R the finite rows kept, ‖(V₊)_QQ‖ is the largest eigenvalue of h(Gram − RᵀR) with the true Gram matrix. The program
has a 2 × 2 matrix of balls that contains this one, and returns a level above its largest eigenvalue. No row is left out. This is the argument of the argon check; the new part is the change of columns.

## 5. The tail of the local part, with C2

For |m|² = n > 0, in Ry,

    V_m = (2/Ω) e^{−gn} [ −4πZ/(u²n) + (2π)^{3/2} r³ (C1 + 3C2 − C2 u²r² n) ] · 2c(m),      g = u²r²/2.

**Lemma D3.** Let Z > 0, C2 ≥ 0 and C1 + 3C2 ≤ 0 (for carbon C1 + 3C2 = −4.828…). Let f(n) be the modulus of the factor before 2c(m), M(n) = 2(2√n + 1)², and let
ρ = e^{−g}((N+1)/N)² < 1. Then, for n₀ < N,

    Σ_{|m|²>n₀} |V_m| ≤ Σ_{n₀<n≤N} 2M(n)f(n) + 2M(N+1)f(N+1)/(1 − ρ).

*Proof.* The three terms in the bracket have one sign, so f(n) = (2/Ω)e^{−gn}(A/n + B + Dn) with A, B, D ≥ 0. From n to n+1 the bracket grows at most by the factor (n+1)/n: A/n falls, B stays, Dn grows by
exactly that. There are at most M(n) integer triples with |m|² = n: m₁ and m₂ lie in [−√n, √n], and m₃ is ± one number. And M(n+1)/M(n) ≤ (n+1)/n. So from n to n+1 the product
M f grows at most by e^{−g}((n+1)/n)², which falls with n and is at most ρ for n ≥ N; the terms after N+1 are bounded by a geometric series. |2c| ≤ 2. ∎

In argon C2 = 0 and one factor (n+1)/n is enough. With C2 ≠ 0 that proof does not hold: the term C2 u²r²n grows.
