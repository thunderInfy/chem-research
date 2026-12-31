# N occupied bands over the whole zone, on any lattice: the inequalities a checker needs

2026-12-29. The certificate of [rhf-local-psp.md](rhf-local-psp.md) ("the helium note") is for one occupied band on the fcc lattice with a cubic
grid. The next crystal, hcp helium, has N = 2 bands and an m1 × m1 × m3 grid. Here are the bounds for N bands and a general lattice, each with its
proof, from which a zone checker can be written. The checker is now in [`experiments/rhfnband`](../experiments/rhfnband/); the full run on hcp helium has been
done, and the certified energy of that model is in section 11. (Until that run this note said that there was no full run and no energy.)

Labels: **[proven]** the proof is complete here, given what it cites; **[assumed]** a hypothesis that a checker or another proof must supply;
**[tested]** by [`tests/test_nband_zone.py`](../tests/test_nband_zone.py); **[estimate]** a float number that nothing certifies. A primed number is
an equation of [rhf-kgrid-3d.md](rhf-kgrid-3d.md) ("the grid note"). (6N), (7N) and (8N) are in [rhf-block-kpoint.md](rhf-block-kpoint.md)
("the block note").

**Second reading.** A second reader, a language model of another family, has gone through the note. It worked from the statements before it looked at the proofs, and its verdict was "sound with corrections". We derived each correction again before we made it; they are listed at the end. *Not checked by that reader:* the strip (section 6), which was
open then, the strip conditions in section 9, the float gain over six k-points in section 7.4, and the estimates of CPU time. The strip and section 9 were read later, again by a language model of another family. What it found, and how blind that reading was, is in section 10.

**Result.** Everything carries over to N bands and to any lattice, for local potentials. The final enclosure (Z27) holds under (A0) to (A3) and the conditions (C1) to (C7) of section 6 at one point of each orbit. A checker can test all of them. (A4), the statement (S) about the strip, is
no longer assumed: section 6 proves it from (C1) to (C7), and "conditional on (S)" in sections 1.3, 7 and 8 means these conditions. The symmetry has to be exact and to map the grid to itself (section 1.3). The proofs of the grid note use the cubic lattice only through a cell
volume, a covering radius, a complete list of short vectors, and the fact that the symmetries are orthogonal and map lattice and grid to
themselves. One bound gets sharper: Fourier coefficients that the symmetry forces to 0 may be left out of c_w (section 7.4). For hcp this makes c_w about 1.9 to
2.6 times smaller [estimate], and brings the cost estimate for hcp from 3.9 to 3.3 CPU h with the same fine list of directions, and to 3.6 CPU h with the list a checker would use (section 10) [estimate].

## 1. Conventions and assumptions

### 1.1 Lattice and units

Λ is the lattice of the crystal with basis a_1, a_2, a_3, Λ* its reciprocal lattice with basis b_1, b_2, b_3, and a_i·b_j = 2π δ_ij. Ω is the
volume of the cell. A wave vector is a row z of three reciprocal coordinates: K = G + k has z = z_1 b_1 + z_2 b_2 + z_3 b_3, with G integer. For
a unit u > 0 let

    |K|² = u z A z',      A = (b_i·b_j / u).      (Z1)

**Units.** Lengths in bohr, energies in Ry, so T_K = |K|² in Ry. *Scaled* means: energies divided by u, wave vectors divided by √u. In
scaled units T_K = z A z' again without a factor. From here on |K|² = z A z' is scaled. A real vector R is scaled by √u the other way, so that k·R does not
change. With A⁻¹ the scaled length of R = n_1 a_1 + n_2 a_2 + n_3 a_3 is

    |R|² = 4π² n A⁻¹ n'.      (Z2)

The volume of a cell of Λ* is V_r = √(det A), and that of Λ is (2π)³/V_r, both scaled.

| quantity | unit | scaled value |
|---|---|---|
| H, M, W, a level, the product c w, mu, nu, U, g, b, t, δ, e, l, ubar, Y, tau_o, A_f, R_box, D, τ | Ry | value / u |
| a, rel, beta, η·\|R\| | none | the same |
| k, h, η, R_1 | Ry^{1/2} | value / √u |
| kappa = 8π/(Ωu), with \|G\|² scaled | Ry | kappa / u |
| c_w | Ry^{−1/2} | value · √u |
| a test function w with the norm (1)', and the number c in front of it | Ry^{1/2} | value / √u |
| dual norm, alpha, B | Ry^{1/2} | value / √u |

*The row for w.* (1)' reads sum |G|² |w_G|² ≤ kappa with |G|² scaled, so w² goes like kappa. Dividing such a w by u would turn the bound 1 into 1/u, which is 4 for u = 1/4 [tested]. The product c w is a potential and is divided by u, and c c_w has no unit.

All formulas of sections 3 to 8 hold with every quantity at its scaled value, kappa included. (Z11), (Z12), (Z19) and (Z27) then hold in Ry too, since both sides have the same unit. **A checker must not
mix the two:** either everything is scaled and the final sum is multiplied by u, or A_f, B and alpha are converted before the sum.

### 1.2 hcp

u = 4π²/a² with a² = 27.38 bohr², c/a = √(8/3), a_1 and a_2 at 120°, a_3 perpendicular to them. Then u = 1.4419, Ω = √2 a³ = 202.61, and

    z A z' = (4/3)(z_1² + z_1 z_2 + z_2²) + (3/8) z_3²,      n A⁻¹ n' = n_1² − n_1 n_2 + n_2² + (8/3) n_3²,      (Z3)
    det A = 1/2,     V_r = 1/√2.

*Proof.* b_1 and b_2 have length² (4/3) u and angle 60°, and |b_3|² = u a²/c² = (3/8) u. The product of the two matrices is 1. ∎ [tested]

The atoms are at ±(1/3, 2/3, 1/4). There are 24 operations (S, s): an integer matrix S and a flag s ∈ {0, 1} for the half translation a_3/2. They act by

    f(G S) = (−1)^{s G_3} f(G)      (Z4)

on the Fourier coefficients of every function with the symmetry. This is `GROUP` in [`kpoint.py`](../experiments/rhfhcp/kpoint.py), derived in
[hcp-helium-kpoint.md](hcp-helium-kpoint.md). Each S satisfies S A S' = A and is block diagonal, an integer 2 × 2 block and ±1 [tested]. If
G S = G and s G_3 is odd for some operation, then f(G) = 0. We call these G *forced zeros*. (0, 0, ±1) is one, and it is the shortest vector of Λ*.

**Other crystals.** The text below needs a finite group of space-group operations g: x → an isometry with a translation, taken modulo Λ. Each gives an integer matrix S_g with
S_g A S_g' = A and Λ* S_g = Λ*, and phases χ_g(G) of modulus 1 with f(G S_g) = χ_g(G) f(G) for the external potential and rho. The phases must be the *characters of the translations*. For all g, h and all G, H in Λ*

    χ_g(G − H) = χ_g(G) conj(χ_g(H)),      χ_gh(G) = χ_g(G) χ_h(G S_g).      (Z4a)

*Why the first is needed.* W acts by differences, its matrix element from H to G is W_{G−H}. The map x(G) → χ_g(G) x(G), moved to G S_g, turns this element into χ_g(G) conj(χ_g(H)) W_{G−H}, and the element at (G S_g, H S_g) is χ_g(G − H) W_{G−H}. So the map
carries H(k) to H(k S_g), up to a common phase, because of the first condition. The second makes the maps a group and is used for the forced zeros in (Z24). A forced zero is then a G with G S_g = G and χ_g(G) ≠ 1 for some g.

*A group of isometries with phases that leaves the potential unchanged is not enough [proven].* Take the simple cubic Λ*, S = 1, and the sign −1 at ±2e_1 only, +1 elsewhere. With itself this is a group, and it fixes W if W_{±e_1} = v and all else is 0. It would make 2e_1 a
forced zero. But at k = 0 the lowest state has the density of one spin 3v²/2 + O(v³) at 2e_1, in units with |e_1|² = 1. The first condition fails, as χ(e_1 − (−e_1)) = −1.

*The signs of hcp satisfy both [proven, tested].* (−1)^{s G_3} is a character of G_3. S keeps the parity of G_3, and the flags add modulo 2 in a product.

### 1.3 The operator, the grid and what is assumed

rho is the input density: real, with the symmetry, finitely many Fourier coefficients, rho_0 = 2N. H(k) = T + W on ℓ²(k + Λ*), T_K = |K|², and W is the
multiplication by the external plus the Hartree potential of rho, a finite sum as in the helium note. The dropped tail of the external
potential has norm at most τ. H_rat is H with rational coefficients, and |H − H_rat| ≤ δ.

The grid is d + L modulo Λ*, where L is the set of all (j_1/m_1, j_2/m_2, j_3/m_3) with integer j, and d is a fixed vector. < > is the mean over it, with equal weights. The aliasing
argument of section 7.2 allows any d. The symmetry does not. Our grid is the unmoved one, d = 0.

[assumed], for the operations in use:

- **(A0)** The symmetry is exact. The operations in use are a finite list of integer matrices S with det S = ±1, each with its phases of modulus 1. The list contains the identity and is closed under products, phases included; inverses follow, as the list is finite. Each S keeps the length of every wave vector,

      S A S' = A      exactly, for the very A that defines T_K and D_ε.      (Z4d)

  Each operation satisfies (Z4a) and leaves the retained external potential and rho unchanged, hence W. And it maps the grid to itself:

      L S = L      and      d S − d ∈ L.      (Z4b)

[assumed], at every grid point k_0 (or, given (A0), at one from each orbit):

- **(A1)** a T − b ≤ H(k_0) for each pair (a, b) in use, 0 < a < 1, as forms on the full space, not for a cut matrix. By (3)' it is enough to prove it at k = 0.
  This needs W to be a multiplication by a function: for periodic v, |∇|v|| ≤ |(∇ + ik)v| almost everywhere, ⟨W⟩ depends on |v| only, and 1 − a > 0, so the form at k and v is at least the one at 0 and |v|. With projectors this does not follow, and (A1) must be proven at each k_0.
- **(A2)** exactly N levels of H(k_0) are ≤ U and the others are ≥ nu, with U < nu. One U and one nu hold for the whole grid. The tools are the gap condition of the block note, (7N) and (8N), applied to H_rat.
- **(A3)** N integer real columns X(k_0) in finitely many plane waves, Γ = X'X > 0, and numbers l ≤ sum of the N lowest levels, ubar ≥ Tr(Γ⁻¹ X'HX). These come from (6N) for H_rat, and
  each contains Nδ on its own side.
- **(A4)** the statement (S) of section 6, for one real number mu with U < mu < nu, the same at all k. It is needed for the parameters of each use: those of (Z18) with rel = 0, and those of (Z19) with rel > 0.

X in (A2) and (A3) is the same matrix. Section 9 lists what a checker has to test for (A0) to (A3).

**(Z4d) must be tested, the rest does not imply it [proven, tested].** Take A = diag(1, 2, 1), the group of the identity and the exchange of the axes 1 and 2 with all phases 1, and a W that is the same at the six unit vectors. The group law, (Z4a), (Z4b), the invariance of W and the count of the orbits are all in order, but T_K is not kept, and H(k) and H(kS) have different levels.
With W_G = −1/2 there and the grid 4 × 4 × 4 the lowest levels at k and kS differ by up to 0.14, and a mean over one point of each orbit can be 0.026 above the mean over the grid (scaled, in floats, for a matrix of 125 waves). An enclosure built on such orbits can be false, and no other test shows it.

*If A is not rational.* A common irrational factor goes into the unit u. Otherwise write A = sum_i γ_i A_i with rational symmetric A_i and real γ_i, and test S A_i S' = A_i for each i. This is sufficient, and also necessary if the γ_i are linearly independent over ℚ. A rounded A must not take the place of A in this test. If no such form is
at hand, the checker refuses the symmetry and uses every grid point, with 𝒵 = ∅. This settles the symmetry only: T_K then needs proven bounds as well.

**(Z4b) for hcp [proven, tested].** For the 24 operations it holds exactly if m_1 = m_2 and

    m_1 d_1,  m_1 d_2  and  2 m_3 d_3   are integers.      (Z4c)

*Proof.* The threefold rotation has a last row and column of the unit matrix, and it does not map (1/m_1)ℤ × (1/m_2)ℤ to itself unless m_1 = m_2. With m_1 = m_2 the block form gives L S = L. Let p be the plane part of d and L_p that of L. The planar block R of the rotation has
det(R − 1) = 3, so p(R − 1) ∈ L_p gives 3p ∈ L_p. The operation that reverses the plane only gives 2p ∈ L_p. So p ∈ L_p. The one that reverses the third direction gives 2d_3 ∈ (1/m_3)ℤ. Conversely, with (Z4c) d S − d is in L for each S, by the block form. ∎

So the unmoved grid is allowed and so is a half step along 3, d = (0, 0, 1/(2m_3)). A quarter step along 3 is refused. (A0) then lets one k from each orbit stand for the orbit, with the number of its distinct points as weight. **The checker must prove that the orbits
partition the grid:** each distinct image is a grid point modulo Λ*, no point occurs in two orbits, and the weights add up to m_1 m_2 m_3. A correct sum of the weights alone does not show this.

## 2. Covering radii

A number c *covers* a lattice if every point of space has a lattice point within c. If c covers it, every point of the Voronoi cell of
a lattice point p is within c of p. The proofs need only such an upper bound. The smallest one is the covering radius.

**Any lattice [proven].** Let p_1, p_2, p_3 be a basis and p_i° its Gram–Schmidt vectors. Then c² = ¼(|p_1°|² + |p_2°|² + |p_3°|²) covers it.      (Z5)

*Proof.* Subtract a multiple of p_3 so that the component along p_3° is at most ½|p_3°|. Then the same with p_2 and p_1, which do not change the
components already treated. ∎

**hcp [proven].** The smallest covering radii are

    Λ*:                                     c²   = 4/9 + 3/32 = 155/288,      (Z6)
    the lattice of the grid, b_i/m_i:       h²   = 4/(9 m_1²) + 3/(32 m_3²),      (Z7)
    the lattice m_1 a_1, m_1 a_2, m_3 a_3:  c_m² = 4π² (m_1²/3 + 2 m_3²/3).      (Z8)

*Proof.* Each lattice is an orthogonal product of a hexagonal lattice in the plane and a line lattice. Squared distances add, and so do their maxima. The plane is tiled by
equilateral triangles of side p with lattice points as corners. No point of a triangle is farther than its centre from the nearest corner, and the centre is at p/√3 from the nearest lattice point. On the line the largest distance is half the period. Here p² = 4/3, 4/(3 m_1²), 4π² m_1², and the periods squared are 3/8, 3/(8 m_3²),
4π² (8/3) m_3². ∎ [tested, in rational arithmetic]

(Z7) and (Z8) use m_1 = m_2. For the full group of hcp (Z4b) forces this, through the threefold rotation (section 1.3, proof of (Z4c)). With a subgroup that allows m_1 ≠ m_2, use (Z5) for the actual lattices b_i/m_i and m_i a_i.

So every real k is within h of a grid point. For fcc in the units of the grid note A = (3, −1, −1; −1, 3, −1; −1, −1, 3), V_r = 4 and c² = 5/4. In units of a_0/2 the
real lattice has volume 2 and covering radius 1. [tested]

## 3. The density of a trial state

**Formula [proven].** Let P~ be the orthogonal projector on the span of the columns x_1, …, x_N of X. Then P~ = X Γ⁻¹ X', and the density 2 P~(r, r), with 2 for spin, has the coefficients

    rho~_G = 2 sum_{i,j} (Γ⁻¹)_{ij} sum_K x_i(K+G) x_j(K),      rho~_0 = 2N.      (Z9)

*Proof.* X Γ⁻¹ X' is symmetric, its square is itself, and its range is that of X. The coefficient G of the density is 2 Tr(e^{−iG·r} P~), and e^{−iG·r} takes
the plane wave K + G to K. So it is 2 sum_K P~(K+G, K). For G = 0 this is 2 Tr(Γ⁻¹Γ) = 2N. ∎ [tested for N = 2 and 4 against orthonormal columns; with
the diagonal of Γ in place of Γ the test fails, though rho~_0 is right]

*Real and even.* Put c_ij(G) = sum_K x_i(K+G) x_j(K). The x are real, so rho~ is real. K → K − G gives c_ij(−G) = c_ji(G), and Γ⁻¹ is symmetric, so rho~_{−G} = rho~_G. For the
same reason

    rho~_G = 2 sum_i (Γ⁻¹)_ii c_ii(G) + 2 sum_{i<j} (Γ⁻¹)_ij (c_ij(G) + c_ij(−G)).      (Z10)

These are N(N+1)/2 integer convolutions. With Γ⁻¹ = adj Γ / det Γ everything is an integer over one denominator det Γ. rho~_0 = 2N exactly is a
good check in a checker, but as the test shows it does not detect a wrong Γ⁻¹.

**Averaging [proven, given (A0)].** Let (S, s) be an operation. The image of the trial state at k is a trial state at k S, which is a grid point by (Z4b). Its density has the coefficients (−1)^{s G_3} rho~_G at G S. So the
mean over all operations, called rho~ again,

- is what one gets with the images as trial states at all points of the orbit, also when some operations fix k (then with the mean of several images at each point);
- needs only the signs in (Z4), although the images themselves have complex phases when k_3 is not an integer;
- is 0 at every forced zero.

*Proof.* Write a wave as n + k with n integer, and k S = k' + q with k' the grid point in the list and q ∈ Λ*. The entry x(n) goes to the index n S + q at k', with the phase e^{iπ s (n_3 + k_3)}. In (Z9) two indices enter by their difference only. So q drops out, the phases of n + G and n combine to
e^{iπ s G_3} = (−1)^{s G_3}, and Γ does not change.

*Stabiliser.* If ν operations fix k modulo Λ*, each distinct point of the orbit is reached by ν operations. The mean over all operations is the mean of the ν images at each point, then the mean over the points with equal weights. Section 4 holds for each image, which is a trial state, hence for their mean, which
need not be one. *One* image, picked at such a point, is not enough: at k = 0 one column with the entries 1, 1 at 0 and (0, 0, 1) has rho~ = 1 at (0, 0, 1), and the mean over the operations is 0 there.

At a forced zero G let g fix G with the sign −1. The sum over the operations does not change when g is put in front of each, and it changes its sign. So it is 0. ∎ [tested]

**Dual norm.** For real f with coefficients f_G, the norm (1)' is |f|² = kappa sum_{G≠0} |f_G|²/|G|². The operations keep |G| and |f_G|, so the
norm of the mean is at most the mean of the norms.

**Cutoff and rounding [proven].** Let 𝒮 be a finite set of orbits that contains the support of rho. Let r^ be rho~ on 𝒮, rounded once per orbit to
a multiple of 2^{−60} and carried over the orbit with the signs of (Z4), 0 at forced zeros. Then

    |rho~ − rho|  ≤  ( |r^ − rho|² + F² )^{1/2} + 2^{−61} ( kappa sum_{0≠G∈𝒮} 1/|G|² )^{1/2},      (Z11)
    F = < F_k >,    F_k² = kappa sum_{G ∉ 𝒮} |rho~_{k,G}|² / |G|².

*Proof.* The parts on 𝒮 and off 𝒮 are orthogonal. On 𝒮 the rounding changes each coefficient by at most 2^{−61}; use the triangle inequality. Off 𝒮 the norm
of a mean is at most the mean of the norms. ∎

(Z11) is for real columns, signs ±1 and rounding to the *nearest* multiple, as for hcp. With complex phases the averaged coefficients are complex, and 2^{−61} must be replaced by a proven bound on the error in *modulus* of each coefficient. Rounding the two components to the nearest multiple of
q gives q/√2 and not q/2. An example where the printed form fails: χ(G) = i^{G_1} with the reflection of coordinate 1, one column with entries 1, 2 at 0 and e_1. The mean is (2/5)(1 − i) at e_1, each component is off by 2q/5 for q = 2^{−60}, and the error is 1.13 times what (Z11) allows [tested]. For complex columns (Z9) and (Z10)
need the complex conjugates too.

*G = 0* is left out of the norm and of both sums in (Z11). The constant coefficient is 2N for rho~ and for rho, as the trial projector has trace N, so 0 may be put in 𝒮 or left out of both sides.

F_k² is kappa times an exact finite sum of rational numbers, and F_k is its root, rounded up. The sum is finite because the waves of X are finitely many, so rho~_{k,G} = 0 unless G is a difference of two of them. **The sum over i, j in (Z9) must be done
before the square.** A sum of squares over the pairs i, j is not a bound. F may also be replaced by <F_k²>^{1/2}, which is larger.

## 4. The error of the trial states

At a grid point put mu' = (nu + U)/2 and g = (nu − U)/2. For one pair (a, b) of (A1) and one t > 0 let

    M' = mu' + b,   Y = (g + M')/a,   beta = (Y + t)/g,   tau_o = (M' − g)/a + t,   e = ubar − l.

c_w is the constant of (4)' at this t: ‖(T+t)^{−1/2} w (T+t)^{−1/2}‖_HS ≤ c_w at the grid point, for every w in the class 𝒲 of section 7.4 (the reduced c_w, if the forced zeros are left out).

**(9)' for N bands [proven].** Let P be the projector on the N lowest levels at the grid point and Q = P~ − P. For every w in 𝒲, |2 Tr(wQ)| ≤ alpha_k. Given (A0), and with rho~ averaged as in section 3, the mean densities satisfy

    |rho~ − rho_P,grid|  ≤  alpha = < alpha_k >,      alpha_k = 2 c_w ( beta e + 2 sqrt(beta tau_o e) ).      (Z12)

*Proof.* Write J = |H − mu'| and 1−P = P⊥.

*Step 1.* Tr Q = 0, so e ≥ Tr(HP~) − Tr(HP) = Tr((H − mu')Q). Since H − mu' = J(P⊥ − P),

    e ≥ Tr(J P⊥QP⊥) − Tr(J PQP).

P⊥QP⊥ = P⊥P~P⊥ ≥ 0 and −PQP = P(1 − P~)P ≥ 0. So both terms are ≥ 0, and with |Q|_d := P⊥QP⊥ − PQP ≥ 0 we have Tr(J |Q|_d) ≤ e.

*Step 2, T + t ≤ beta J.* By (A1) aT ≤ H + b = (H − mu') + M' ≤ J + M'. For a unit vector put X = ⟨J⟩ ≥ g. Then ⟨T + t⟩/X ≤ ((X + M')/a + t)/X. This decreases in X, because
M' + at ≥ 0, and at X = g it is beta. *Why M' + at ≥ 0:* by (A1) H + b ≥ 0, and H has a level ≤ U = mu' − g. So M' − g ≥ 0. In particular M' ≥ g > 0 and tau_o ≥ t > 0.

*Step 3, T + t ≤ tau_o on ran P.* There H ≤ mu' − g, so a⟨T⟩ ≤ M' − g.

*Step 4, diagonal blocks.* With w~ = (T+t)^{−1/2} w (T+t)^{−1/2}, an operator norm at most c_w,
|Tr(w (P⊥QP⊥ + PQP))| ≤ c_w Tr((T+t)|Q|_d) ≤ c_w beta Tr(J|Q|_d) ≤ c_w beta e.

*Step 5, off-diagonal blocks.* Let Z = P⊥P~P. The two blocks are Z and Z*, and w is self-adjoint, so they give 2 Re Tr(wZ). As P~PP~ ≤ P~, ZZ* ≤ P⊥P~P⊥ = P⊥QP⊥, and Tr(Z*JZ) ≤ e by step 1. So
‖(T+t)^{1/2}Z‖_HS² ≤ beta e. Further Z = ZP and ‖P(T+t)^{1/2}‖² ≤ tau_o in the *operator* norm by step 3. Hence
‖(T+t)^{1/2} Z (T+t)^{1/2}‖_HS ≤ sqrt(beta e tau_o), and |2 Re Tr(wZ)| ≤ 2 c_w sqrt(beta tau_o e) by Cauchy–Schwarz in the HS norm.

*Step 6.* Spin gives the outer 2. The images under the operations are trial states at grid points, by (Z4b), and w is symmetric, so they satisfy the same bound. So does the mean: |Σ conj(f_G) w_G| ≤ alpha for f = rho~ − rho_P,grid and each w in 𝒲. Only now take the supremum over w. It is |f| because f has the
symmetry (section 7.4). The single trial states need not have it. ∎ [tested on random matrices, N = 1, 2, 4, against the
worst w; without the square root the inequality fails]

**No N appears, as we expected [proven].** The place where one could enter is ‖P(T+t)^{1/2}‖. Its HS norm would bring √N; the operator norm does not. N is hidden
only in e, the error of a sum of N levels.

**mu' is not the common mu [proven].** The proof uses the levels at this one grid point only, and mu' only has to lie between the N lowest and the
others. So U, nu, a, b, t may even differ from one grid point to the next here. This is not so in sections 7 and 8.

Since e → alpha_k is concave, alpha ≤ 2c_w(beta <e> + 2 sqrt(beta tau_o <e>)) if the constants are common. The mean in (Z12) is the smaller number. The sharper form (10)' is not treated here.

## 5. All directions from finitely many

For a real vector ε write ε_i = b_i·ε (scaled). Then K·ε = z_1 ε_1 + z_2 ε_2 + z_3 ε_3, and

    |ε|² = (ε_1, ε_2, ε_3) A⁻¹ (ε_1, ε_2, ε_3)'.      (Z13)

So D·ε has rational entries if the ε_i *and* the wave coordinates z_i = n_i + k_i are rational, hence the shift d of the grid too. Another operator that is linear in ε needs rational coefficient matrices. Below ε is identified with (ε_1, ε_2, ε_3).

**Triangles [proven].** Let v_1, …, v_q ∈ ℚ³, and let 𝒯 be a nonempty finite list of ordered triples of them such that

- **(T1)** 𝒯 is not empty, and for each triple (p, q, r) of 𝒯 and each of its directed edges (p,q), (q,r), (r,p), the reversed edge belongs to a triple of 𝒯;
- **(T2)** det(p, q, r) > 0 for each triple;
- **(T3)** the solution n of n·p = n·q = n·r = 1 satisfies n A n' ≤ 1.

Then every ε with |ε| ≤ 1 is c_1 p + c_2 q + c_3 r for some triple, with c_i ≥ 0 and c_1 + c_2 + c_3 ≤ 1.      (Z14)

*Proof.* *The cones cover space.* Let C be the union of the cones {c_1 p + c_2 q + c_3 r : c_i ≥ 0}, cut with the unit sphere. C is closed and has interior points. Take a point of C that is
not on a ray of a v_i. If it is inside a cone, C contains a neighbourhood. Otherwise it is αp + βq with α, β > 0 for some edge (p, q) of a triple (p, q, r). By
(T1) there is a triple with the edge (q, p) and a third vertex r'. By (T2) det(p, q, r) > 0 and det(p, q, r') < 0, so r and r' are on different sides of the plane of p and q. The two cones
together contain a neighbourhood. So C is open and closed in the sphere without finitely many points. This set is connected, so C contains it. C is closed, so it is the whole sphere.

*The coefficients.* For ε = c_1 p + c_2 q + c_3 r the sum of the c_i is n·ε ≤ (n A n')^{1/2} (ε A⁻¹ ε')^{1/2} ≤ 1. ∎

**Use [proven].** Let Q(ε) = ε_1 Q_1 + ε_2 Q_2 + ε_3 Q_3 with self-adjoint matrices Q_i, and P_0 ≥ 0. If P_0 + Q(v_i) ≥ 0 at each vertex, then P_0 + Q(ε) ≥ 0 for all |ε| ≤ 1.      (Z15)

*Proof.* P_0 + Q(ε) = sum c_i (P_0 + Q(v_i)) + (1 − sum c_i) P_0. ∎

P_0 ≥ 0 is used because the sum of the c_i may be less than 1. It need not be tested: it follows from (T1) to (T3) and the hypothesis at *all* vertices. *Proof.* −v_1 lies in one of the cones, so v_1 + sum c_i v_i = 0 with c_i ≥ 0. Divide by 1 + sum c_i. Then 0 is a mean of vertices with
weights ≥ 0, and the same mean of the inequalities P_0 + Q(v_i) ≥ 0 is P_0 ≥ 0. ∎ If with v also −v is a vertex, as for hcp below, then |Q(ε)| ≤ max_i |Q(v_i)| in norm. For a ball of radius η use η v_i.

**The list for hcp [proven, in rational arithmetic; tested].** Six vectors and their negatives, v_{−i} = −v_i:

    8 v_1 = (6, 0, 5)       8 v_2 = (0, 6, 5)       8 v_3 = (−6, −6, 5)
    8 v_4 = (−10, 0, 1)     8 v_5 = (0, −10, 1)     8 v_6 = (10, 10, 1)      (Z16)

Twenty triples: the ten below, and for each (p, q, r) also (−p, −r, −q).

| triples | n of the first | n A n' |
|---|---|---|
| (1, 2, 3) | (0, 0, 8/5) | 24/25 |
| (1, 6, 2), (1, 3, 5), (2, 4, 3) | (16, 16, 56)/47 | 2200/2209 |
| (1, 5, −4), (1, −4, 6), (2, −5, 4), (2, 6, −5), (3, 4, −6), (3, −6, 5) | (30, −26, 20)/35 | 3634/3675 |

(T1) and (T2) are read off. (T3) is the last column. By (Z3) |v_i|² = 77/48 for all i, so |v_i| < 1.2666. The
threefold rotation (ε_1, ε_2, ε_3) → (−ε_2, ε_1 − ε_2, ε_3) permutes the list. It is an icosahedron, slightly deformed to have small
rational vertices. The regular one would need length 1.2584 [estimate], so little is lost. The test shows that the list is refused with one triple left out, with all vertices
shortened by 1 %, and for the fcc metric. A list with more vertices is possible, with length nearer to 1 and more matrices to test.

The vertices need not lie on the surface of a scaled cube. A cut of that surface into triangles is one way to get (T1) and (T2).

## 6. The strip

Section 7 uses one statement about the operator off the real axis:

**(S) [proven below, given the conditions (C1) to (C7) at every grid point].** Fix η > 0, rel ≥ 0, t > 0 and a real mu. For every grid point k_0, all real x with |x| ≤ h, all real y with |y| ≤ η, every w as in section 7.4 and every
complex c with |c| c_w ≤ rel, the operator H(k_0 + x + iy) + c w has no spectrum on Re z = mu and exactly N eigenvalues, with algebraic multiplicity, to the left of it.

This is the lemma of [direct-strip.md](direct-strip.md) in block form: exact N × N matrices, columns X that need not be orthonormal, finitely many directions. The proof is written out again, because it is shorter here. **It is for local potentials only.** There are no projectors, so the
numbers d1 and r of that lemma are 0. With a nonlocal potential the conditions below are not sufficient.

### 6.1 The conditions at one k_0

*Common to the whole grid:* h (an upper bound of the covering radius (Z7)), η, rel, t, mu and c_w. *Free at each k_0:* the columns X with Γ = X'X, δ, nu, a pair (a, b), and the numbers σ, ω, r_1', r_1, r_2. Everything is scaled (section 1.1) and rational. *Rational* concerns the numbers that enter the finite tests: the exact c_w of (Z22) need not be rational, and a proven rational upper bound takes its place. With rel = 0 only c = 0 occurs, and no value of c_w enters. Put v = η² and M = X'H_rat X.
T is the diagonal matrix of the T_K, and for ε ∈ ℚ³ D_ε is the diagonal matrix of K·ε = z_1ε_1 + z_2ε_2 + z_3ε_3 (section 5). Let

    α_1 = σa − h/ω − rel,        α_0 = (1 − σ) nu − σb − mu − v − hω − rel t,      (Z28)

    P_0(v') = (mu + v' − h² − δ) Γ − M − rel X'(T + t)X,      (Z29)

    N_ε = 2 X'D_ε X,      Y_ε = D_ε X − X Γ⁻¹ X'D_ε X,      W_ε = 4 Y_ε' 𝒦⁻¹ Y_ε,      (Z30)

with a diagonal matrix 𝒦 that has 0 < 𝒦_K ≤ α_0 + α_1 T_K at each wave K of X. Let v_1, …, v_q be the vertices of a list with (T1) to (T3). The conditions are

- **(C1)** Γ > 0, δ ≥ |H − H_rat|, ω > 0, 0 ≤ σ ≤ 1, and mu < nu;
- **(C2)** aT − b ≤ H(k_0) on the full space, with 0 < a < 1;
- **(C3)** ⟨q, H(k_0) q⟩ ≥ nu |q|² for each q in the form domain orthogonal to ran X, *for this X*;
- **(C4)** α_1 ≥ 0 and α_0 > 0;
- **(C5)** P_0(0) > 0;
- **(C6)** r_1' P_0(0) ± N_{v_i} ≥ 0 for all i, and h r_1' < 1;
- **(C7)** r_1 P_0(v) ± N_{v_i} ≥ 0 and r_2 P_0(v) − W_{v_i} ≥ 0 for all i, and h r_1 + v r_2 < 1.

The matrices in (C5) to (C7) are N × N, symmetric and rational. *This is for real X and real Fourier coefficients of W,* as for hcp with the origin midway between the two atoms. If a coefficient is not real, the matrices are Hermitian, ' is the conjugate transpose, and each inequality is one for complex vectors, also in the tests behind (C2) and (C3). The proof
in 6.2 is the same. Testing only the real part, or only real vectors, is not enough: [[1, 1.1i], [−1.1i, 1]] has the real part 1 and the eigenvalue −0.1. If with v_i also −v_i is in the list, one of the two is enough, since N_{−ε} = −N_ε and W_{−ε} = W_ε. (T1) to (T3) must still be tested for the full list.

**What belongs to H and what to H_rat.** δ enters in three places, once in each:

| place | for H | tested with H_rat |
|---|---|---|
| (C2) | b | aT − b_rat ≤ H_rat gives b = b_rat + δ |
| (C3) | nu | the middle statement of (7N), with (8N), for nu + δ |
| (Z29) | X'HX ≤ M + δΓ | −δΓ in P_0 |

b and nu in (Z28) are those of H, so α_0 has no further δ. N_ε, Y_ε and W_ε contain only T and X, so they have none.

**(C3) must come from (7N) for the same X as in (Z29) and (Z30).** The proof splits a function into its part in ran X and the rest. A bound on level N + 1 alone says nothing about ⟨H⟩ on that rest (example in section 9).

**Bounds in place of exact numbers.** An upper bound may be used for h, δ and b and a lower bound for nu. Every inequality into which the number enters as a given then gets harder. The statements about the number itself, δ ≥ |H − H_rat|, (C2) and (C3), get easier, but they stay true, and this is all the proof needs. In 𝒦 a *lower* bound of T_K may be used, for instance the lower edge of a shell of T. The shells then need one N × N sum each. This is valid because α_1 ≥ 0. With α_1 < 0
the lower edge would give a 𝒦_K that is too large, and α_0 + α_1T would not even be positive on the full space. Y_ε has no entries outside the waves of X, so 𝒦 is needed only there. In (Z29) an *upper* bound of T would be the valid side.

*Not needed as conditions:* P_0(v) > 0 follows from (C5), as vΓ ≥ 0. r_1', r_1, r_2 ≥ 0 follow from the inequalities with both signs and from W ≥ 0. At v' = 0 there is no term W.

### 6.2 Proof of (S)

Fix k_0, x, y, w, c as in (S), and |y|² = v' = θv with 0 ≤ θ ≤ 1. H(k_0 + x + iy) = H + 2(x + iy)·D + |x|² − |y|² + 2i x·y with H = H(k_0) and D the wave vector at k_0. Its domain is that of T, for all x and y: W and c w are bounded, and 2(x + iy)·D is T-bounded with relative bound 0. So the operator is closed on the domain of T and has compact resolvent, and its adjoint has the same domain.

*The term c w.* w has finitely many coefficients, so c w is a bounded operator, |c w| ≤ |c| sum_G |w_G|. w is real, so its adjoint is c̄ w. This makes it harmless for the domain and for closedness, and enters no number. The bound that counts is (4)' at the grid point k_0, with the c_w of (Z22) or (Z24), for w in 𝒲:

    |⟨f, c w g⟩|  ≤  |c| c_w |(T+t)^{1/2} f| |(T+t)^{1/2} g|  ≤  rel |(T+t)^{1/2} f| |(T+t)^{1/2} g|.      (Z31)

So the c_w that limits the disk of c is the same that gives rel, the reduced one if the class is 𝒲.

*Step 1, an identity.* Let P~ = XΓ⁻¹X' be the orthogonal projector on ran X, p = P~f = Xξ with ξ ∈ ℂ^N, q = f − p, and Jf = q − p. J is unitary. Let Re z = mu. For f in the domain also p and q are in it, and

    Re⟨Jf, (H(k_0+x+iy) + c w − z) f⟩  =  ⟨q, A q⟩ − ⟨p, A p⟩ − 2 Im⟨q, 2(y·D) p⟩ + Re⟨Jf, c w f⟩,      A = H − mu + 2x·D + |x|² − v'.      (Z32)

*Proof.* The operator without c w is A + iB with symmetric A and B = 2y·D + 2x·y − Im z. ⟨q, Ap⟩ − ⟨p, Aq⟩ is imaginary. The real part of i(⟨q,Bq⟩ − ⟨p,Bp⟩ + ⟨q,Bp⟩ − ⟨p,Bq⟩) is −2 Im⟨q,Bp⟩, and the constants in B drop out as q ⊥ p. ∎

With F = ⟨p,(T+t)p⟩ + ⟨q,(T+t)q⟩ and s = 2 Re⟨q,(T+t)p⟩, (Z31) gives |⟨Jf, c w f⟩| ≤ rel ((F − s)(F + s))^{1/2} ≤ rel F. So this term is shared between q and p, and no mixed part is left.

*Step 2, the part of q.* By (C2) and (C3), with weights σ and 1 − σ, ⟨q,Hq⟩ ≥ σ(a⟨q,Tq⟩ − b|q|²) + (1−σ) nu|q|². Further |2⟨q, x·D q⟩| ≤ 2h|q| |T^{1/2}q| ≤ h⟨q,(T/ω + ω)q⟩, |x|² ≥ 0, and v' ≤ v. So

    ⟨q, A q⟩ − rel⟨q,(T+t)q⟩  ≥  ⟨q, (α_0 + α_1T) q⟩.      (Z33)

By (C4) the right side is ≥ α_0|q|². We keep v and not v' in α_0. Then the right side does not depend on y.

*Step 3, the part of p.* X'HX ≤ M + δΓ and |x|² ≤ h². So −⟨p,Ap⟩ − rel⟨p,(T+t)p⟩ ≥ ξ*( P_0(v') − 2X'(x·D)X )ξ.

*Step 4, the mixed term.* The part of (y·D)Xξ orthogonal to ran X is Y_yξ, and it lives on the waves of X. By Cauchy–Schwarz and 2αβ ≤ α² + β²

    |2 Im⟨q, 2(y·D)p⟩| = |2 Im⟨q, 2Y_yξ⟩|  ≤  ⟨q,(α_0 + α_1T)q⟩ + ξ* 4Y_y'(α_0 + α_1T)⁻¹Y_y ξ  ≤  ⟨q,(α_0 + α_1T)q⟩ + ξ*W_yξ.      (Z34)

*Step 5, all directions.* (T1) to (T3) make the cones over the triangles cover ℝ³, and by (Z14) every |ε| ≤ 1 is sum c_i v_i with three vertices, c_i ≥ 0, sum c_i ≤ 1.

- N_ε is linear in ε. (Z15), with r_1'P_0(0) and then with r_1P_0(v) in the place of its P_0, gives ±N_ε ≤ r_1'P_0(0) and ±N_ε ≤ r_1P_0(v).
- W_ε is *quadratic* in ε, and (Z15) does not apply to it. But W_ε ≤ r_2P_0(v) says that the matrix B(ε) = 2𝒦^{−1/2}Y_εP_0(v)^{−1/2} has norm ≤ √r_2, and B is linear in ε. So |B(ε)| ≤ sum c_i|B(v_i)| ≤ √r_2, hence W_ε ≤ r_2P_0(v). The roots are in the proof only, no checker computes them.

Now take x = hε and y = (θv)^{1/2}ε'. Then 2X'(x·D)X = hN_ε and W_y = θvW_{ε'}.

*Step 6, the sum.* P_0(θv) = (1−θ)P_0(0) + θP_0(v). Write hN_ε = (1−θ)hN_ε + θhN_ε and use the first bound for the first part and the second for the second. By steps 1 to 5 the left side of (Z32) is at least

    ξ*[ (1−θ)(1 − h r_1') P_0(0) + θ(1 − h r_1 − v r_2) P_0(v) ]ξ.      (Z35)

By (C5) to (C7) this is ≥ κ_0|p|² with a κ_0 > 0 that does not depend on x, y, w, c, z. What is missing is |q|². In (Z34) use (1−κ')(α_0 + α_1T) in place of α_0 + α_1T, with a small κ' > 0. Then κ'α_0|q|² is left over and W_y is divided by 1 − κ', which the strict inequality h r_1 + v r_2 < 1 allows. So there is
κ_1 > 0 with

    Re⟨Jf, (H(k_0+x+iy) + c w − z) f⟩  ≥  κ_1|f|²      for all z with Re z = mu.      (Z36)

*Step 7, no spectrum on the line.* |Jf| = |f|, so |(H(k_0+x+iy) + c w − z)f| ≥ κ_1|f|. The operator is closed, hence injective with closed range. Its adjoint is H(k_0+x−iy) + c̄w − z̄, of the same kind with −y and c̄, so it is injective too. So z is not in the spectrum.

*Step 8, the count.* At x = y = c = 0: by (C5) M + δΓ < mu Γ, since h² and rel only subtract. So ⟨H⟩ < mu on ran X, which has dimension N by Γ > 0, and at least N levels lie below mu. By (C3) and mu < nu at most N do. Now move (x, y, c) to (τx, τy, τc), 0 ≤ τ ≤ 1. The hypotheses hold for each τ. The eigenvalues with
Re ≤ mu stay in the box (Z17) for the pair (a, b) of this k_0. That box is available, because (C4) and σ ≤ 1 give a − rel ≥ σa − rel ≥ h/ω > 0. Here h > 0 is used, which holds for every finite grid. (For h = 0 the same follows from σ < 1: at σ = 1, α_0 > 0 would give mu + b < 0, but the unit vectors of ran X have −b ≤ ⟨H⟩ < mu.) The resolvent is compact and depends on τ continuously in norm. So the Riesz projector over a rectangle around the box, with its right side on Re z = mu, is continuous in τ, and its rank is
constant. It is N at τ = 0. ∎

**From one k_0 to its orbit [proven, given (A0)].** It is enough to test (C1) to (C7) at one point of each orbit. The map of section 1.2 carries H(k_0 + ζ) + c w to H(k_0S + ζS) + c w, because w in 𝒲 has the signs (Z4) as W has. It is linear in ζ, so it holds for complex ζ, and S keeps |x| and |y|. Moving k_0S by a vector of Λ* only renames the waves.

### 6.3 Against the lemma, and what the list costs

*Same numbers [proven, tested].* Take XΓ^{−1/2} for X, ω = √u and δ = 0. Then P_0(v') becomes the P_0 of the lemma. The least r_1' and r_1 valid for all |ε| ≤ 1 are the suprema of |P_0^{−1/2}X'(ε·2D)XP_0^{−1/2}| at 0 and v, and the least r_2 is that of |𝒦^{−1/2}(1−P~)(ε·2D)XP_0^{−1/2}|². So the block form loses nothing by itself.

*The list loses something.* The conditions are tested at vertices with |v_i| > 1. If ℓ is the largest |v_i|, the least r_1' and r_1 grow by at most the factor ℓ and r_2 by at most ℓ². For (Z16) these are 1.27 and 1.61. **The cost estimates use a list with ℓ < 1.005, so a checker should not use (Z16) for the strip.** For N = 2 more vertices are cheap: each needs
three tests of a 2 × 2 matrix.

*A finer list [proven, in rational arithmetic; tested].* Cut each triangle of (Z16) into four at the middles of its edges and push the vertices to one length. Do this twice, with the length 1.024 at the end, and round the coordinates to multiples of 1/48. This gives 162 vertices and 320 triples that satisfy (T1) to (T3), closed under ε → −ε, with ℓ < 1.0383.
How a list was found does not matter. Only the three tests do, and they must be made for the rounded vertices.

### 6.4 mu

**What each family needs.** *Energy* are the parameters of (Z18), with rel = 0, and *density* those of (Z19), with rel > 0.

| use | what is needed of mu |
|---|---|
| (Z25), the energy as a minimum | one mu for **all** k_0, at y = 0 and c = 0 only: (C1) to (C6) with rel = 0, without (C7) |
| (Z18), f analytic on the strip | (C1) to (C7) with rel = 0 at each k_0, with a mu(k_0) |
| (Z19), analytic in k and c | (C1) to (C7) with rel > 0 at each k_0, with a mu(k_0) |

*Why a mu(k_0) would do for analyticity [proven].* Neither (S) nor (Z27) uses this paragraph: both have one common mu. Fix w in 𝒲.

- *One k_0.* Let f_c(k) be the sum of the N eigenvalues of H(k) + c w to the left of mu(k_0). The conditions still hold for slightly larger h, η and rel: those that must be strict are strict, and the others (α_1 ≥ 0, the upper bound on 𝒦, the r inequalities) can be kept by raising ω, r_1', r_1, r_2 and lowering 𝒦 a little. Raising ω gives room in α_1 because h > 0, as for every finite grid. So f_c is
analytic in (k, c) on an open set O(k_0) = {k_0 + x + iy}, with x in a ball, y in a ball and c in a disk, the last two centred at 0.
- *Two of them.* If O(k_0) and O(k_1) meet, the intersection is a product again: the common part of two balls of real k, times the smaller ball in y, times the smaller disk in c. It is convex, hence connected, and it contains an open piece of the real points {y = 0, c real}, as the balls in y and c are centred at 0.
- *At these real points* H(k) + c w is self-adjoint, because w is a real bounded function (𝒲 is the class of section 7.4: real, finitely many coefficients) and c is real. So its eigenvalues are real, and by (S) at k_0 and at k_1 exactly N of them lie to the left of mu(k_0), and exactly N to the left of mu(k_1). Both sums are therefore the sum of the
N lowest levels, and they agree.
- *Everywhere else.* The difference of the two sums is analytic on the intersection and vanishes on an open piece of the real points. There all its derivatives in (k, c) are 0, so it is 0 on the whole connected set.

So the local functions fit together to one f_c. y = 0 and c = 0 alone would not be enough, since that says nothing about how the sums depend on c. For rel = 0 the same argument runs in k alone. For the box take the largest mu(k_0): it bounds Re ω for all k_0, and the centre stays common.

**What we require.** (S) has one mu at every k_0, and section 7.2 has the same mu for both families. So (C1) to (C7) are to be tested with one mu for all k_0, once with rel = 0 and once with rel > 0. *This is stricter than the proof needs* in two ways: (C7) with one mu, and the mu of the energy in the density family. We keep it because it is one number and one statement (S).
What it costs is in section 10.

### 6.5 The box of section 7.1

Lemma 2 of direct-strip.md with d1 = r = 0 has A = a − rel and B = b + η² + rel t. A is the a' of (Z17), and mu + B is its M + η² + rel t. The two boxes are the same, term by term, so (Z17) stands as it is. For section 7.2 it needs one pair (a, b) with a > rel for the whole grid, which satisfies (A1) at every k_0. The pair of (C2) may be another one, and
may change with k_0. Each pair only has to be a true lower bound where it is used.

### 6.6 What this settles

(S) is proven from (C1) to (C7), so the assumption (A4) of section 1.3 is now a consequence of tests: **(Z27) holds if (A0) to (A3) hold, if U < mu < nu is tested with one mu for the whole grid, and if (C1) to (C7) hold at one k_0 of each orbit with this mu, for the parameters of (Z18) and for those of (Z19).** All parameters (h, δ, a, b, nu, c_w, η, rel, t and the lists) must be certified as in section 9; the conditions with uncertified numbers prove nothing. (C2) and (C3) have the finite tests of section 9, the rest are finitely many rational inequalities.
When this section was written no crystal had been checked, and whether hcp helium could meet the conditions on an affordable grid was an estimate (section 10). The checker has since found
them to hold for hcp helium at all 336 orbits of the 21 × 21 × 13 grid (section 11).

## 7. The k-grid

### 7.1 The box

**(6)' for a general lattice [proven].** Assume (A1), |x| ≤ h, |y| ≤ η, w in the class 𝒲 of section 7.4, |c| c_w ≤ rel, and put a' = a − rel > 0, M = mu + b and R_1 = (h + sqrt(h² + a'(M + η² + rel t)))/a'. Every eigenvalue ω of H(k_0 + x + iy) + c w with Re ω ≤ mu satisfies

    −b − η² − rel t − h²/a'  ≤  Re ω  ≤  mu,      |Im ω|  ≤  2ηR_1 + 2hη + rel(R_1² + t).      (Z17)

R_box is half the diagonal of this rectangle.

*Proof.* Let u be a unit eigenvector and K = ⟨T⟩ at k_0. H(k_0 + ζ) = H(k_0) + 2ζ·D + ζ·ζ with D the wave vector at k_0. By (4)' |c⟨w⟩| ≤ rel(K + t). |⟨D⟩| ≤ √K, and Re ζ·ζ ≥ −η². So
mu ≥ Re ω ≥ aK − b − 2h√K − η² − rel(K + t). This gives √K ≤ R_1, and the least value of a'K − 2h√K is −h²/a'. The imaginary part is 2y·⟨D⟩ + 2x·y + Im(c⟨w⟩). ∎

*Where the lattice enters:* only through h. c_w is needed at grid points only, and neither the eigenvector nor x + iy needs a symmetry. The box is for one eigenvalue, so N does not enter. We use the **same** rectangle at all k and c of one use, because its centre must drop out below. So a, b, t, η, rel and mu are common to the grid.

### 7.2 Aliasing

Let Λ_m be the lattice with basis m_1 a_1, m_2 a_2, m_3 a_3, and S(η) = sum over 0 ≠ R ∈ Λ_m of e^{−η|R|}. Let f(k) be the sum of the N lowest levels of H(k), and P(k) their projector.

**(7)' and (8)' [proven, given (S)].**

    |<f> − ∫f|  ≤  A_f = N R_box(η_F) S(η_F),      with rel = 0,      (Z18)
    |<Tr(wP)> − ∫Tr(wP)|  ≤  B = (c_w/rel) N R_box(η_B) S(η_B),      with rel > 0,      (Z19)

for every w in the class 𝒲 of section 7.4. ∫ is the mean over the zone. Each has its own η, a, b, t; the mu is the same. Given (A0), (Z19) says that the dual norm of the density of one spin has a grid error of at most B. rel = 0 gives no statement (Z19), since Cauchy's estimate needs a disk.

*Proof.* Let f_c(k) be the sum of the N eigenvalues of H(k) + c w to the left of mu. Every real k is within h of a grid point, so by (S) f_c is defined for all k = x + iy with |y| ≤ η. Take a rectangle with its right side on Re z = mu and the other sides just outside the box of (Z17). There is no spectrum on its
boundary, and the N eigenvalues are inside. With H_c = H(k) + c w put

    P_c = (1/2πi) ∮ (z − H_c)⁻¹ dz,      f_c = Tr(H_c P_c) = Tr( (1/2πi) ∮ z (z − H_c)⁻¹ dz ).

P_c is a projector of rank N, not orthogonal in general, and its own trace is only the number N. The trace is taken *after* the integration, of an operator of rank at most N. So f_c is analytic in k and in c, also where levels inside the box cross.

The levels at k + G are those at k, for G ∈ Λ*. So f_c is periodic, f_c(k) = sum_{R∈Λ} f_c^(R) e^{ik·R}, and f_c^(R) is the mean of f_c(k) e^{−ik·R} over the zone. At k = x + iy the factor has modulus e^{y·R}. So for R ≠ 0 shift the contour to **x − iη R/|R|**, where it is e^{−η|R|}. The faces of the cell cancel by periodicity. A constant has no
coefficient at R ≠ 0, so subtract N times the centre of the box. This gives |f_c^(R)| ≤ N R_box e^{−η|R|}. [tested on a model with two levels; with the shift to x + iη R/|R| the integrand is not bounded by this]

The mean of e^{ik·R} over the grid, R = sum n_i a_i, is 0 unless m_i divides n_i for each i, that is unless R ∈ Λ_m. Then it has modulus 1, also for a moved grid. This proves (Z18), with c = 0.

d/dc f_c at c = 0 is Tr(wP) + Tr(HP'), with P' the derivative of P_c at 0. From P_c² = P_c, PP'P = 0 and (1−P)P'(1−P) = 0, so P' is off-diagonal. H commutes with P, so Tr(HP') = 0 and the derivative is Tr(wP(k)). The coefficient f_c^(R) is analytic for |c| < rel/c_w and bounded there, so Cauchy's estimate gives |d/dc f_c^(R)| ≤ (c_w/rel) N R_box e^{−η|R|} at c = 0. Sum over Λ_m. ∎

*Where the lattice enters:* only the aliasing lattice. For the cubic grid Λ_m = mΛ, and m could be put into the exponent. For m_1 ≠ m_3 it cannot. The bound is the same for every w, so no sum over G is needed, as in the grid note. The factor N comes from the N eigenvalues, each in the box.

### 7.3 The tail of S

**(14)' for a general lattice [proven].** Let 𝓛 be any lattice with cell volume V, covered by c. For η > 0 and r ≥ c, with ρ = r − c,

    sum_{R∈𝓛, |R| > r} e^{−η|R|}  ≤  (4π/V) e^{ηc} ∫_ρ^∞ x² e^{−ηx} dx  =  (4π/V) e^{η(c−ρ)} (ρ²/η + 2ρ/η² + 2/η³).      (Z20)

*Proof.* For y in the Voronoi cell of R, |R| ≥ |y| − c and |y| ≥ |R| − c > ρ. So e^{−η|R|} ≤ e^{ηc} e^{−η|y|} on the cell. The cells are disjoint, have volume V and lie in |y| > ρ. Integrate. ∎

*What was cubic:* V = 2 and c = 1, in units of a_0/2. With these (Z20) is (14)', with the factor 2π. For hcp and Λ_m

    V_m = (2π)³ √2 m_1² m_3,     c_m of (Z8),     |R|² = 4π² (m_1²(n_1² − n_1n_2 + n_2²) + (8/3) m_3² n_3²).      (Z21)

V_m, c_m and |R|² are written here for m_1 = m_2, see the sentence after (Z8); the code (`Grid` in `experiments/rhfnband/zone.py`) computes all three for general m_1, m_2, m_3.

The rest is an explicit sum over 0 < |R| ≤ r. As n_1² − n_1n_2 + n_2² ≥ (3/4) n_i² for i = 1, 2, the list is complete if it runs over |n_1|, |n_2| ≤ r/(√3 π m_1) and |n_3| ≤ (r/2πm_3)(3/8)^{1/2}. This is for m_1 = m_2; the general range is below. V may be replaced by a lower bound and
c by an upper bound: the right side of (Z20) is e^{ηc}∫_{r−c}, which grows with c. [tested against direct sums, for fcc and for hcp with (1, 1) and (41, 24): twice the volume or c = 0 fails]

**The range for m_1 ≠ m_2 [proven].** With x_i = m_i n_i, (Z2) and (Z3) give |R|² = 4π² (x_1² − x_1x_2 + x_2² + (8/3) x_3²). As x_1² − x_1x_2 + x_2² = (3/4) x_1² + (x_2 − x_1/2)², and the same with 1 and 2 exchanged,
|R| ≤ r implies

    |n_1| ≤ r/(√3 π m_1),      |n_2| ≤ r/(√3 π m_2),      |n_3| ≤ (r/2πm_3)(3/8)^{1/2},

each with its own m_i. The formula above with m_1 for both is complete when m_1 ≤ m_2, and can miss points n_2 when m_1 > m_2. For any lattice and Q = (m_i m_k (A⁻¹)_ik), Cauchy–Schwarz gives |n_i| ≤ (r/2π) ((Q⁻¹)_ii)^{1/2}, which is the
same range for hcp. *The code does not use the formula for m_1 = m_2.* `points` and `count` in `zone.py` take each range from (Q⁻¹)_ii of the Q in use, with a margin, and compare two counts. For hcp the grid test (Z4b) refuses m_1 ≠ m_2 anyway.

### 7.4 c_w

**The class 𝒲.** It consists of the real functions w with finitely many Fourier coefficients, w_0 = 0, sum_G |G|² |w_G|² ≤ kappa as in (1)', and the symmetry (Z4). So w_G = 0 at the forced zeros.

**Which w [proven, given (A0)].** In (Z12) and (Z19) it is enough to take w in 𝒲.

*Proof.* The norms wanted are those of rho~ − rho_P,grid and rho_P,grid − rho_P. All three densities have the symmetry: rho~ by averaging, rho_P because W has it, and rho_P,grid because W has it *and the grid is invariant*, (Z4b): the operation carries P(k) to P(k S), and both points are in the grid. For such a
difference f, and w̄ the mean of w over the operations, Σ conj(f_G) w_G = Σ conj(f_G) w̄_G, and the norm of w̄ is at most that of w. So the supremum in (1)' is the same over symmetric w. Finitely many coefficients are enough by density. ∎

**Where the class is used.** (4)' with the reduced c_w of (Z22) holds for every real w with finitely many coefficients, w_0 = 0 and the norm (1)' that vanishes on 𝒵, also if it lacks the other relations of (Z4). For a w that does not vanish on 𝒵 it can fail. We use it for w in 𝒲 only, because in 𝒲 each single w is carried to itself by the operations, which the step from one k_0 to
its orbit in 6.2 uses. It stands in four places:

| place | what is used |
|---|---|
| (Z12) | the bound for each trial state and each w in 𝒲; the supremum over w after the averaging |
| (Z17) | (4)' at real grid points, for w in 𝒲 |
| (S) | every w in 𝒲 and **every** complex c in the disk \|c\| ≤ rel/c_w, with this same reduced c_w |
| (Z19) | Cauchy's estimate on that disk, for each w in 𝒲 |

For a given rel the disk is *larger* than with the c_w of all G. A strip that was proven only for |c| ≤ rel/c_w with the larger c_w is not enough. With all w in place of 𝒲, take 𝒵 = ∅ everywhere, in (S) too.

**A moved grid can break this [proven].** Take the grid of one point k = (1/4, 0, 1/4), which violates (Z4c), N = 2, a constant rho, and W = λV with, for the six (h, j) with h² + hj + j² = 1,

    V_{h,j,±2} = 1,      V_{h,j,±1} = ±σ,      σ = 1 if h + 2j ≡ 1 mod 3, else −1,

and 0 elsewhere. V satisfies (Z4). At this k the two lowest free levels are simple and apart from the rest (41/384 and 113/384, then 257/384), and perturbation theory to second order gives the density of one spin at the forced zero (0, 0, 1),

    −0.7309 λ² + O(λ³),      and the opposite sign at (−1/4, 0, 1/4)      [the coefficient tested in rational arithmetic].

So for small λ > 0 rho_P,grid does not have the symmetry. The averaged rho~ is 0 at (0, 0, 1). As the trial states get better, e and alpha go to 0 and |rho~ − rho_P,grid| does not, so (Z12) is false there. This is an example against (Z12) without (A0). It does not touch (Z27), and it is no statement about a gap in the whole zone.

*For a moved grid* one can put the averaged Π rho_P,grid in the place of rho_P,grid, Π being the mean over the operations, and rho~ = Π of the trial mean over **all** grid points. Then (Z12) and (Z19) hold for the averaged differences, because Π is a projection, orthogonal for (1)', and Π rho_P = rho_P. Or one uses only the operations that satisfy (Z4b), with
their own forced zeros.

Let 𝒵 be the set of forced zeros and L_k(G) = sum_{K∈k+Λ*} 1/((|K|² + t)(|K+G|² + t)). For w in 𝒲 the squared HS norm in (4)' is sum_G |w_G|² L_k(G). So (4)' holds with

    c_w² = kappa · max over grid points k and 0 ≠ G ∉ 𝒵 of L_k(G)/|G|².      (Z22)

Every place in the table above uses this one number. A larger number is allowed as well, if it is used in all of them.

**(12)' for a general lattice [proven].** Let c cover Λ*, k real, G ∈ Λ*, c' = c + |G| and s = r − 2c − |G| > 0. Then

    sum_{K∈k+Λ*, |K| > r} 1/((|K|² + t)(|K+G|² + t))  ≤  (4π/V_r) (1/s + c'/s² + c'²/(3s³)).      (Z23)

*Proof.* Drop t. For y in the Voronoi cell of K (that of the lattice moved by k), |K| ≥ |y| − c ≥ |y| − c' and |K+G| ≥ |y| − c'. Further |y| > r − c = s + c' > c'. So the term is at most (|y| − c')^{−4} on the cell. The cells lie in |y| > r − c. So the
sum is at most (4π/V_r) ∫_{r−c}^∞ x²(x − c')^{−4} dx = (4π/V_r) ∫_s^∞ (v + c')² v^{−4} dv. ∎

*What was cubic:* V_r = 4, which gave π, and c = √5/2. In Ry the factor is 1/u² more, and the |K|, |G|, r, s stay scaled. [tested for fcc and hcp; twice the volume fails]

**(13)' for a general lattice [proven].** Let U_k(G) be the finite sum over |K| ≤ r plus the right side of (Z23). Let g_0 > 0 and let 𝒢 be a list such that every G with 0 < |G|² < g_0 and G ∉ 𝒵 is in 𝒢 ∪ −𝒢. For one k from each orbit put

    c_k² = kappa · max( max_{G∈𝒢} U_k(G)/|G|²,  U_k(0)/g_0 ).      (Z24)

Then c_w = max_k c_k is an upper bound of the c_w of (Z22), so (4)' holds with it for w in 𝒲. G = 0 is not in 𝒢. If 𝒢 is empty the second term stands alone. The condition s > 0 of (Z23) is needed for each G in 𝒢 and for G = 0.

*Proof.* L_k is the infinite sum, and U_k(G) ≥ L_k(G). For |G|² ≥ g_0, L_k(G) ≤ L_k(0) by Cauchy–Schwarz over K. For the others L_k(−G) = L_k(G) by K → K + G (the finite sum over |K| ≤ r alone need not be even). For another point k' = kS + G' of the orbit, L_{k'}(G) = L_{kS}(G) = L_k(G S⁻¹), because S keeps |·| and
K → K S⁻¹ maps kS + Λ* onto k + Λ*. As G runs over all G ∉ 𝒵, so does G S⁻¹: let S = S_g and let h fix H = G S_g⁻¹ with χ_h(H) ≠ 1. Then g⁻¹hg fixes G, and by (Z4a) its phase there is χ_{g⁻¹}(G) χ_h(H) χ_g(H) = χ_h(H), because χ_{g⁻¹}(G) χ_g(H) = 1. So H ∈ 𝒵 only if G ∈ 𝒵. ∎

*What was cubic:* the list, its bound 8, and the completeness by |G|² mod 8. The symmetry step uses S A S' = A, Λ* S = Λ* and 𝒵 S = 𝒵. *For hcp* g_0 = 4 is possible: z_1² + z_1z_2 + z_2² ≥ (3/4)z_i², so
|G|² < 4 gives |z_1|, |z_2| < 2 and |z_3| < 3.27. In this box there are 36 vectors with 0 < |G|² < 4, 18 up to sign [tested]:

| \|G\|² | 3/8 | 4/3 | 3/2 | 41/24 | 17/6 | 27/8 |
|---|---|---|---|---|---|---|
| for example | (0,0,1) | (1,0,0) | (0,0,2) | (1,0,1) | (1,0,2) | (0,0,3) |
| vectors | 2 | 6 | 2 | 12 | 12 | 2 |
| forced zero | yes | no | no | no | no | yes |

So 16 pairs ±G remain, with |G|² ≥ 4/3 in place of 3/8.

**What this gains [estimate].** The largest L_k(G)/|G|² over six k-points, by plain float sums without the tail:

| t (scaled) | all G | without forced zeros | ratio of c_w |
|---|---|---|---|
| 0.1 | 162.7 | 24.6 | 2.57 |
| 0.5 | 50.3 | 12.0 | 2.04 |
| 1 | 34.3 | 8.9 | 1.96 |
| 3 | 19.1 | 5.2 | 1.91 |

alpha and B are proportional to c_w. The estimate of 22 CPU-hours in [hcp-helium-kpoint.md](hcp-helium-kpoint.md) used the maximum over all G. What the reduced c_w does to the grid is in section 10 [estimate]. How much the cutoffs shrink has not been computed.

## 8. The sum

Let E_inf be the energy per cell of the infinite crystal in reduced Hartree–Fock, the infimum over 0 ≤ γ_k ≤ 1 with ∫Tr γ_k = N, two electrons in each
orbital, as in section 1 of the grid note. D(f, f) = |f|². The infimum is over measurable k → γ_k. Where the kinetic energy is infinite, E(γ) = +∞, because the other terms are bounded below, and there is nothing to prove.

**(2)' for N bands [proven].** If there is one real mu such that at every real k exactly N levels of H(k) lie below mu and none equals mu, then, without the tail τ,

    2∫f − ½D(rho, rho)  ≤  E_inf  ≤  2∫f − ½D(rho, rho) + ½|rho_P − rho|².      (Z25)

*Proof.* The Hartree potential of rho is linear in rho, so for each admissible γ with density rho_γ

    E(γ) = 2∫Tr(H γ_k) − ½D(rho, rho) + ½|rho_γ − rho|².      (Z26)

∫Tr(Hγ_k) = mu N + ∫Tr((H(k) − mu)γ_k) ≥ mu N + ∫Tr((H(k) − mu)P(k)) = ∫f. The last term of (Z26) is ≥ 0. This is the lower bound, and γ = P is the upper one. P(k) is admissible: it is continuous in k because no level meets mu, and its kinetic energy is bounded uniformly in k, because its levels are below mu and W is bounded. ∎

**Why one mu for all k [proven].** The constraint fixes only the integral of Tr γ_k. With a mu(k) that depends on k, the term ∫mu(k) Tr γ_k would not be the same for all γ. The bands of two k-points can then overlap in energy, and moving
electrons from one k to the other may lower the energy. A gap at each k is not enough. *Example:* two k-points of equal weight with the levels 0, 1 and 2, 3, N = 1, and no density term. One electron pair at each point costs 2·(0 + 2)/2 = 2, both pairs at the first point cost 2·(0 + 1)/2 = 1.

What the minimisation needs is a *global order*: no occupied level at any k is above an empty level at any other. One common mu is sufficient for it, and (S) asks for one anyway. It need not be the middle of a gap. Therefore U < mu < nu with one mu for the whole grid. (S) with c = 0 and y = 0 carries it from the grid to every real k.

**The result [proven, given (A0) to (A4)], so conditional on (S), which section 6 proves from (C1) to (C7).** (S) is needed for the parameters of A_f with rel = 0 and for those of B with rel > 0.

    2<l> − 2A_f − ½D(rho, rho) − 2Nτ  ≤  E_inf  ≤  2<ubar> + 2A_f − ½D(rho, rho) + ½( |rho~ − rho| + alpha + 2B )² + 2Nτ,      (Z27)

    width = 2<e> + 4A_f + ½( |rho~ − rho| + alpha + 2B )² + 4Nτ.

*Proof.* l ≤ f ≤ ubar at each grid point (the trace of H over a trial space is at least the sum of the N lowest levels), and (Z18) for the integral. For the density rho_P − rho = (rho_P − rho_P,grid) + (rho_P,grid − rho~) + (rho~ − rho). The norms are at most 2B by (Z19), with the 2 for spin, alpha by (Z12), and
(Z11). *The tail:* leaving out a potential of norm ≤ τ changes E(γ) by at most τ times the number of electrons 2N, for each γ, hence also the infimum. ∎

**The factors, in one place.**

| term | N | 2 |
|---|---|---|
| l, ubar, e | sums of N levels; ±Nδ is inside | the 2 of 2<l> is spin |
| A_f | factor N inside | spin outside: 2A_f, and 4A_f in the width |
| B | factor N inside | spin outside: 2B |
| alpha | none | spin is **inside** alpha; the inner 2 is for two off-diagonal blocks |
| rho~ | rho~_0 = 2N | spin inside |
| tail | 2N electrons | 2Nτ on each side, 4Nτ of width: 8τ for hcp |

(Z27) is in Ry. With scaled numbers from sections 4 and 7 multiply A_f, e, l, ubar and D by u, and |·|, alpha and B by √u (section 1.1).

For N = 1, V_r = 4, c² = 5/4 and 𝒵 = ∅ all this is (11)' with the tail of the helium note, also conditional on (S).

## 9. What a checker must enforce

**For (A1) to (A3), at one k.** One system of units, H_rat with |H − H_rat| ≤ δ, M_rat = X'H_rat X. The equations are those of the block note.

| condition | why | from |
|---|---|---|
| each lower form with the δ on the right side. Proven for H with b: use b + δ for H_rat in (8N). Proven for H_rat with b_rat: use b = b_rat + δ for H, in (A1), (C2), (Z17) and section 4 | the two operators differ by up to δ, in either direction | section 5, "From H_rat to H" |
| Γ > 0 | dim ran X = N | gap condition, section 2 |
| (U − δ)Γ − M_rat ≥ 0 | N levels of H are ≤ U | gap condition with section 5 |
| nu + δ in (7N), (8N) and (6N) for H_rat, and in (8N) the bound ε on the rounding of the matrix besides | the other levels of H are ≥ nu | section 5; section 3, "Rounding" |
| c > 0 in front of XX' | the first arrow | (7N) |
| F ≥ E, a > 0, and aT_K − b − nu > 0 for each wave with E < T_K ≤ F and aF − b − nu > 0, with the b and nu in use (nu with δ and ε). aE − b − nu > 0 implies all of these, but is not needed | otherwise a term that is subtracted may count as a gain | (8N) |
| S_1 − λ ≥ 0, with λ, on the complete lists T_K ≤ E and E < T_K ≤ F | this is the hypothesis of (7N) in the full space | (8N) |
| ⟨y, H_rat y⟩ ≥ (nu + δ)\|y\|² for y ⊥ ran X, for the *same* X as in (6N) | see below | middle statement of (7N), used in (6N) |
| sΓ − M_rat ≥ 0, 0 ≤ σ ≤ 1, A_K > 0 for all K | the order of the levels, and the mean of two lower bounds | (6N) |
| l = l_rat − Nδ, ubar = Tr(Γ⁻¹M_rat) + Nδ | N levels move by at most δ each, and \|Tr(P~(H − H_rat))\| ≤ Nδ | section 5 |
| C Γ = 1 exactly, for the inverse C used in (Z9), in ubar and in (Z30) | rho~_0 = 2N does not detect a wrong inverse | section 3 |

*A bound on level N + 1 alone is not enough for (6N).* H = diag(0, 2) has second level 2. For X = (cos θ, sin θ)' the unit vector orthogonal to it has ⟨H⟩ = 2cos²θ < 2.

**For the strip, at one k_0 of each orbit.** The conditions (C1) to (C7) of section 6, twice: with rel = 0 for (Z18) and with rel > 0 for (Z19). The sign is the one the proof needs. "Strict" means that equality must be refused.

| condition | sign | what goes wrong without it |
|---|---|---|
| Γ > 0 | strict | ran X has fewer than N dimensions, the count fails |
| ω > 0, 0 ≤ σ ≤ 1 | strict; not strict | (Z33) is no mean of two lower bounds |
| mu < nu | strict | more than N levels may lie left of mu |
| (C2) and (C3) for H, so with b_rat + δ and nu + δ | not strict | (Z33) |
| (C3) for the X of (Z29) and (Z30) | – | the part q is not controlled |
| α_1 ≥ 0 | not strict | 𝒦 is not positive on the full space, and shells at their lower edge are not a bound |
| α_0 > 0 | strict | the same, and no distance from the line |
| P_0(0) > 0, with −δΓ, −h²Γ and −rel X'(T + t)X in it | strict | fewer than N levels left of mu |
| 0 < 𝒦_K ≤ α_0 + α_1T_K at every wave of X | strict; not strict | W is too small |
| r_1'P_0(0) ± N ≥ 0, r_1P_0(v) ± N ≥ 0, r_2P_0(v) − W ≥ 0 at every vertex, or at one of each pair ±v_i of a closed list | not strict | a direction is not covered |
| h r_1' < 1 and h r_1 + v r_2 < 1, with v = η² | strict | spectrum on the line |

*If H_rat does not have the symmetry exactly,* go from H_rat to H first, and only then from one k to its orbit.

**The checker refuses**

- a list of operations that is not a finite group of integer matrices with det ±1, the identity in it and phases of modulus 1, or an S with S A S' ≠ A for the very A of T_K and D_ε, tested exactly as in section 1.3 (Z4d);
- a grid, a shift or a list of operations that violates (Z4b); for hcp with the 24 operations m_1 ≠ m_2 or a shift that violates (Z4c);
- a list of operations without x → −x (matrix −1, no translation, no phase). With the exact symmetry it gives rho_{−G} = rho_G and W_{−G} = W_G, so a real potential and a real symmetric H(k), which (S) and the density use;
- signs or phases that violate (Z4a), or a rho or a retained potential without the exact symmetry;
- an orbit with an image that is not in the grid modulo Λ*, two orbits with a common point, a weight that is not the number of *distinct* images over m_1 m_2 m_3, or a total number of points that is not m_1 m_2 m_3. The same point several times within the list of the images is normal;
- another X in the count than in l, ubar and the density;
- mu, η, rel, t, h or c_w that differ between k-points within one use of (Z17) to (Z19), or a mu that is not the same in both uses, or U ≥ mu or mu ≥ nu at some k;
- a pair (a, b) for the box (Z17) that differs between k-points within one use, or that is not proven at each of them. The pair in (C2), and σ, ω, nu, r_1', r_1, r_2 there, may differ;
- any of the conditions in the two tables above not proven, or proven for only one of the two families rel = 0 and rel > 0;
- a nonlocal potential: section 6 is for local ones;
- a W or rho with a Fourier coefficient that is not real, in the version with real symmetric matrices (section 6.1);
- an X without exactly N columns, or a rho with rho_0 ≠ 2N for the same N;
- a W that is not computed from the same external potential and the same rho as D(rho, rho), with the same kappa and Ω;
- a matrix C in the place of Γ⁻¹ with C Γ ≠ 1;
- a list of triples that is empty or fails (T1), one with det ≤ 0 or n A n' > 1, or a vertex of the list at which (C6) or (C7) was not tested. The vertices in (T1) to (T3) and in (C6), (C7) are the same rounded ones;
- in (Z11), an 𝒮 that is not a union of whole orbits or does not contain the support of rho; an F_k that does not run over *every* difference G ∉ 𝒮 of two waves of X; the sum over i, j done after the square; a rounding of the coefficients without its term in the bound;
- an l_rat whose residual H_rat X − XΛ' in (6N) leaves out a wave: it has entries also outside the waves of X;
- in section 4, the strip's mu in the place of mu' = (nu + U)/2, or a g that is not (nu − U)/2 with the U and nu of (A2);
- a finite sum that is not complete: |K| ≤ r in (Z24), 0 < |R| ≤ r before (Z20). A missing term makes the bound too small, and nothing else shows it;
- a τ, h, c, c_m, δ, 1/V or 1/V_r that is a rounded value and not a proven upper bound (π and the square roots enter here), or a c_w that is not a proven positive upper bound at this t for all grid points;
- a claimed bound rounded to the wrong side: l and nu may only be rounded down, ubar, U and b only up. The threshold tested for H_rat must be at least the claimed nu plus δ. Rounding it up is safe, rounding it down only if the claimed nu is lowered with it. In the same way the tested U − δ may only be rounded down;
- an η in (Z18) or (Z19) that is larger than the one for which (S) was tested, or two different η in R_box and S(η);
- in (Z27), a final sum not rounded outwards, or a wrong side for D = D(rho, rho): −½D stands at both ends, so the lower end needs an upper bound of D and the upper end a lower bound;
- t ≤ 0, η ≤ 0, rel < 0, rel ≥ a, rel = 0 in (Z19), r < c_m in (Z20), s ≤ 0 in (Z23) for some G in 𝒢 or for G = 0, or a list 𝒢 that is not proven complete below g_0;
- a forced zero left out of 𝒢 when rho, the operations, the grid or the averaging of rho~ do not have that symmetry exactly;
- a proof of (S) for a class of w that does not contain 𝒲, or for a smaller disk than |c| ≤ rel/c_w with the c_w in use (section 7.4);
- scaled and unscaled numbers in one sum;
- a pair (a, b) with a ≤ 0 or a ≥ 1, in any of its uses: (C2), the box (Z17), section 4. a < 1 is what carries (A1) from k = 0 to every k. In (Z17) also rel ≥ a;
- in (Z12), a pair that is not proven, or a c_w that is proven at another t than the t of beta and tau_o. Section 4 has its own pair and its own t; they may be those of a strip family, but then they are proven as such;
- a root or an exponential rounded down where the bound grows with it: (beta tau_o e)^{1/2} in (Z12), the roots in (Z11), in R_1 and R_box of (Z17) and in c_w (Z22), (Z24), e^{−η|R|} in S(η) (so |R| down in the exponent), e^{η(c−ρ)} in (Z20);
- numbers m_1, m_2, m_3 that are not positive integers, or that differ between the list of k-points, h (Z7), c_m (Z8), V_m and Λ_m (Z21). For (Z13) to be exact z and the shift d are rational;
- a mean with an orbit twice, with one missing, or with a result that belongs to another rho, grid or list of parameters; different weights in <l>, <ubar>, <e>, <alpha_k>, <F_k> and in the averaged rho~: (Z11), (Z25) to (Z27) use one and the same average;
- e = ubar − l < 0 or g = (nu − U)/2 ≤ 0 in (Z12). A negative e is a contradiction between two proven numbers and must not be set to 0;
- a c_w that is the maximum over some of the orbits only: c_w in (Z22) is the maximum over the whole grid, and (Z12), (C1) to (C7) and (Z17) to (Z19) use it at each k. If the value is claimed beforehand, each k has to prove c_k ≤ c_w at the t in use (Z24);
- a |K|² in the lists of waves that is not z A z' with the A of D_ε (Z13);
- a rho~ averaged only over the images of k and not over all operations with their signs: for a k with a stabiliser, vectors computed in floats have its symmetry only approximately (Z11).

Some of these are stricter than the mathematics. For example, another X in the count would do if the statement on the complement of ran X were proven for the trial X as well.

## 10. Open, and least certain

1. (S) is proven from (C1) to (C7) in section 6. A language model of another family has read the strip and section 9. It was asked to work from the statements first, but it says itself that its first search showed it parts of the proofs, so the reading was only partly blind; it did not run our tests. It found no wrong factor or inequality in (Z28) to (Z36), and (S) stands. It did find that section 9,
   taken as the list for a checker, lacked the test (Z4d), with an example of a false enclosure, and smaller gaps. We checked each point and corrected it here. *The corrections have not been read by anyone else.* When this was written no crystal had been checked against the conditions; hcp helium now has been (section 11). Projectors are not covered. A language model of another family has also read the program, `experiments/rhfnband`, before the full run: it found no false bound, but it did not run a full certificate.
2. The gain of section 7.4 is new and matters for the cost. The second reader confirmed it, under the conditions that are now (A0) and the table of section 7.4. It makes (S) harder in one respect: for the same rel the disk of c is larger.
3. The gain is a float number. The cost below depends on it, on a density from a 4 × 4 × 3 grid, and on times per k-point measured on a shared machine.

**Cost of hcp helium with the reduced c_w [estimate].** All of this is in floats, for a width of at most 1e-3 Ry per cell. η is in 1/bohr.

| c_w | list of directions | mu | grid | orbits | CPU h, central (low to high) |
|---|---|---|---|---|---|
| all G | ℓ < 1.005 | one per k_0 | 22 × 22 × 13 | 364 | 3.9 (3.3 to 6.8) |
| reduced | ℓ < 1.005 | one for all | 20 × 20 × 13 | 308 | 3.3 (2.8 to 5.8) |
| reduced | the 162 vertices of 6.3, ℓ < 1.0383 | one for all | 21 × 21 × 13 | 336 | **3.6** (central case only) |

**The cost of the statement in this note is the last row, 3.6 CPU h.** The first two rows use the fine list of `estimate.py`, which has not been tested in rational arithmetic; (S) as a checker would test it needs a list like the one of 6.3. The last row is the cheaper of the two ratios m3/m1 that the plan asks for: the other one ends at 21 × 21 × 14, 384 orbits and 4.1 CPU h. Other shapes were not tried with this list, so a cheaper grid is possible.

*The gain* is the step from the first row to the second. c_w is about half as large, and the width depends on it through 2B, which falls roughly exponentially with the grid. So the factor of 2 is worth only two steps in m1. In the second row the density term is 87 % of the width, and 4A_f is 1.0e-4 of 8.8e-4 Ry. We tried 21 grids m1 × m1 × m3 with 240 to 305 orbits
and an h at most 12 % larger, with a free mu, and none fits.

*All orbits.* At rel = 0 the smallest strip over the 308 orbits, K and H is η = 0.1250, at k = (0.1, 0.35, 0.077). With the rel used it is 0.1149, at (0.2, 0.3, 0.077). Both are at most 0.5 % below the smallest one of the 12 points that the estimate had used, and the grid stays.

*One mu* for all k_0 and both families, as (S) asks, costs nothing here: mu = 0.141 Ry gives the same grid as a free mu. On the real k-points of this grid any mu from −0.080 to 0.385 Ry will do for rel = 0, and from −0.068 to 0.359 with the rel used. The lower end comes from (0.25, 0.3, 0), the upper one from Γ.

*(Z16) is too coarse.* With its 12 vertices the strip at 20 × 20 × 13 is 0.0987 in place of 0.1250. 4A_f alone is then about 1.5e-3 Ry, so this grid does not fit. The cost with (Z16) was not computed.

*Not covered:* for the last row the strip was computed at the k_0 of the 20 × 20 × 13 grid, and c_w is the largest over the orbits of 20 × 20 × 13 and 22 × 22 × 13. Numbers and plan: [`results-reduced.toml`](../experiments/rhfstrip/results-reduced.toml), [`PLAN-reduced.md`](../experiments/rhfstrip/PLAN-reduced.md).

**The checker on this grid, 29 December 2026.** Everything down to "What was chosen" is about the first version of `make.py`. With its starting values for 21 × 21 × 13 the checker *refuses* hcp: at (5, 5, 1) the density strip is 1.0043, and (C7) asks for less than 1. No energy was computed.

- *Time [measured].* 46.7, 48.9 and 49.4 CPU s for the three k-points (0, 3, 2), (5, 5, 1) and (2, 9, 4), at most 673 MB each; 66 and 151 CPU s for the two pairs (a, b), at most 1.5 GB. The machine was shared.
- *Full run [estimated].* 336 × 48.3 s + 217 s = **4.6 CPU h**, in place of 3.6. With 2 jobs that is 2.3 h on free cores. On the shared machine our runs took about 2.7 times as long as that, so 6 to 7 h.
- *c_w [float, all orbits].* The largest c_k at t = 1 Ry is 0.8202 (scaled), at Γ; the smallest is 0.8150. In Ry this is 0.683, the value used for the table above. The certificate measured here claims 1.4067, which is allowed but 1.7 times too large: that version of `make.py` computed its own κ and got it 2.88 times too large. This is repaired since commit 985410f, where `make.py` takes κ from the crystal, and the claim is 0.8284. The κ of the checker was always the one of section 1.
- *Strip [float, all orbits].* Over the 336 orbits, with a smaller trial basis that gives values about 0.6 % too high near the maximum: energy min 0.406, median 0.882, max 0.984; density min 0.405, median 0.901, max 1.010. With the full basis the two maxima, both at (5, 5, 1), are 0.979 and 1.004, and the density strip is at or above 1 at three orbits.
- *What we suggested then [estimated], and did not choose.* The η of the density, from 0.115 to 0.112, and that of the energy, from 0.1232 to 0.122 (1/bohr). The strips at (5, 5, 1) are then 0.956 and 0.961 [measured, in the checker]. This only fits the width if the box of (Z17) uses the pair with a = 0.3 in place of a = 0.7 (A_f and B fall by a factor of 3.5) and c_w is claimed at 0.8284.
  The width is then about 7e-4 Ry per cell, without the mismatch |rho~ − rho|, which only a run gives. With the values of that `make.py` it would be about 6.5e-3, if the strip held.
- *What was chosen.* Both η stay at 0.1232 and 0.115 (1/bohr). The rel of the density goes from 0.0036152 to 0.0030, and the pair with a = 0.3 is used three times: for the box of the energy, for the box of the density and for the trial. c_w is claimed at 0.8284.
  - Width [float estimate, nothing proven; printed by `make.py`]: 4A_f = 7.22e-5 Ry, 2B = 0.0203 √Ry, alpha = 0.0116 √Ry, together **5.8e-4 Ry** per cell. It takes ubar − l = 1.93e-7 Ry per k-point, the mean of three values measured on another grid; with the largest of them, 2.09e-7 Ry, it is 5.95e-4. |rho~ − rho| and tau are left out, and both add to it. With a = 0.7 three times it would be 4.4e-3.
  - Strip [float estimate, all 336 orbits, smaller trial basis]: energy at most 0.98401, at (5, 5, 1); density at most 0.98343, at (5, 5, 2). The ten orbits with the largest strips, again with the full basis [float estimate]: at most 0.9788 and 0.9781, at the same two points. No orbit reaches 1.
  - The largest c_k is 0.8202 at Γ [float estimate], as before.
  - These lines were written before the full run of the checker on this certificate. It has been done since and ended with PROVEN: section 11.

Details: the end of [`PLAN-reduced.md`](../experiments/rhfstrip/PLAN-reduced.md).

## 11. The energy of hcp helium

### 11.1 The statement

**[proven, given everything in 11.2]** For the model in 11.2, the reduced Hartree–Fock energy per primitive cell (two He atoms, four electrons), in the limit of the full zone, satisfies

    −2.81189987  ≤  E  ≤  −2.81131410 Ry.

The width is 0.5858 mRy per cell, or 0.293 mRy = 4.0 meV per atom. The decimals are rounded outward from the exact ends that the checker printed,

    [ −106230573391085456874439/37778931862957161709568,  −1699335104069932351594533/604462909807314587353088 ] Ry.

An attack on this result found no false bound, but it recomputed only 4 of the 338 rows of the log (details: 11.6). Since then we have computed all 338 again in one run, with the repaired checker and an empty log. The interval and the result of every task are the same (11.4).

This is a statement about a model and not about the real crystal. It is not a total energy either: two constants are left out (11.2).

Code: `experiments/rhfnband/check.py`, the version with sha256 `de60105dfb6ab8e8f84eba96f718df0b9f569dd418a901eca857a8aa93229f10`. Its output and a table with one line per task are in [`experiments/rhfnband/runs/hcp-21-21-13-one-run`](../experiments/rhfnband/runs/hcp-21-21-13-one-run/). The older run, with the code of commit d435edb, and the certificate of both are in [`experiments/rhfnband/runs/hcp-21-21-13`](../experiments/rhfnband/runs/hcp-21-21-13/).

### 11.2 What it rests on

**What the program prints as assumed:**

- the model: reduced Hartree–Fock (no exchange, no correlation), a local pseudopotential, clamped nuclei, without the G = 0 terms;
- the energy is that of states with the period of the lattice, per cell, in the limit of the full zone;
- the theorem (Z27) of this note, whose hypothesis (S) is proven in section 6. The proofs are on paper and not formally verified. Section 10 says who has read them;
- numpy's integer arithmetic, python-flint and Python. The versions were Python 3.12.15, numpy 2.5.5 and python-flint 0.9.0. scipy 1.18.1 supplies trial vectors, which are not trusted. With these versions we get the key that each output shows, for the older run with the code of d435edb;
- every result taken from a log was computed by this program. The key and the checksums find damage and mixed runs, not a forgery. The run in one go took none, so for it this assumes nothing. The older run took 4 of its 338 results from its log (11.4).

**What the program does not print.** The number also depends on:

- *The crystal* (`crystal.hcp`, and `A2` in `experiments/rhfhcp/kpoint.py`): hcp with a² = 27.38 bohr², so a = 5.23259 bohr, and the ideal c/a = √(8/3), so c = 8.54478 bohr. The atoms are at ±(1/3, 2/3, 1/4) in units of the lattice vectors. Ω = 202.612 bohr³ per cell. The geometry is chosen, not relaxed.
- *The potential* (`HELIUM` in `experiments/rhfpsp/kpoint.py`): the local part of the GTH pseudopotential of He with 2 electrons, Z = 2, r_loc = 0.2 bohr, C1 = −9.11202340 Ha, C2 = 1.69836797 Ha. It has no nonlocal part. The formula and the source are in section 1 of [rhf-local-psp.md](rhf-local-psp.md). It was fitted for LDA and is used here without exchange and correlation.
- *Two constants that are left out.* One is the ion–ion (Ewald) energy. The other is what remains of the pseudopotential as G → 0, about −0.00027 Ry per cell [float]. Neither depends on the state. Both must be added before the number is compared with a total energy.
- *The unit.* One scaled unit is u = 4π²/a² = 1.44187062 Ry.

### 11.3 Where the width comes from

The parts of (Z27), from the scaled numbers at the end of the output times u:

| part | mRy per cell | share |
|---|---|---|
| 2(<ubar> − <l>), the trial states and the lower bounds of the levels | 0.0004 | 0.1 % |
| 4A_f, the k-grid error of the band energy | 0.0722 | 12.3 % |
| ½(\|rho~ − rho\| + alpha + 2B)², the density | 0.5032 | 85.9 % |
| 4Nτ = 8τ, the tail of the potential | 0.0100 | 1.7 % |
| **sum** | **0.5858** | |

The sum agrees with the difference of the exact ends to 1e-8 mRy, which is what the printed digits of l and ubar allow, and to 1e-12 mRy with the exact fractions of the log. The ball of D and the final rounding are smaller than that. Inside the square, 2B² (the k-grid error of the density) gives 0.2054 mRy, alpha²/2 (the trial states) gives 0.0654, the cross term 2B·alpha 0.2318, and
everything with the mismatch |rho~ − rho| 0.0006. A narrower interval needs a smaller B, so a finer grid, and a smaller alpha, so a larger trial basis.

### 11.4 How it was run

It was run twice. The next four paragraphs are about the older run, of 29 December 2026; the last one is about the run in one go, whose record we use now.

There were 338 tasks: 336 k-points, one from each orbit of the grid, and two pairs (a, b). Summed from the log, they took 15 724 CPU s = 4.37 CPU h, against the 4.6 estimated in section 10. From start to end it was 3 h 8 min on 29 December 2026, with at most 1.5 GB per process.

**The run was resumed.** An earlier call of the same run computed the pair "low", a second one the k-points 288, 289 and 0, among them the two with the largest strips. The last call took these 4 results from the log and computed the other 334. All 338 rows carry the same key.

So, given the assumptions, the interval rests on the log too, for these 4 results (192 of the 15 724 CPU s). They were later computed again with our code and came out identical (11.6) [tested]. The checker has been repaired since: it says PROVEN only if every pair and k-point was computed in the same run. For a run like this one it would give the interval as UNKNOWN, with exit code 1. The stored output is that of the version at d435edb.

The largest ubar − l is 2.10e-7 Ry, at k 318 = (6/21, 6/21, 3/13); our own limit for going on with the run was 5e-7, which is not a condition of the theorem. The largest strips are 0.97880 for the energy, at k 288 = (5/21, 5/21, 1/13), and 0.97810 for the density, at k 289 = (5/21, 5/21, 2/13). (C7) asks for less than 1.

**The run in one go.** On 31 December 2026 we ran the repaired checker on the same certificate, with an empty log and one process. It computed all 338 results itself and printed PROVEN. It took 15 538 CPU s = 4.3 CPU h, about 7.0 h from start to end on a shared machine. Both ends are the same exact fractions as before, and so is the result of each of the 338 tasks, compared exactly in the two logs [tested]. So the interval does not rest on a log any more. The two runs share the certificate, the libraries and nearly all of the code, so the second is no independent check.

### 11.5 Comparison with DFTK [tested]

The plane-wave code DFTK, on the same model in floats, gives −2.8118584 Ry per cell on 8×8×5 at 350 Ha, with an estimated error of 4e-7 Ry ([`experiments/rhfnband/dftk`](../experiments/rhfnband/dftk/)). This is inside the interval, 0.041 mRy above the lower end and 0.544 mRy below the upper one. It is a test and not a proof: the error of the DFTK number is an estimate, not a bound.
The comparison cannot see an error in our ends that is smaller than those two distances.

*Which number came first:* a first DFTK number, −2.811858 Ry from smaller runs, was public before our interval was read or passed on, and the workers that made it did not see the log. The combined run that gives the number above was made after the interval was known, with the script and settings fixed before; it moved the first number by −1.3e-7 Ry. And: we looked at the raw log twice before the first DFTK number existed. At 13:50 UTC we saw the first 160 characters of five rows, that is the lower bound b of the pair, and l at k 288, 289, 0 and 1.
At 14:49 UTC we saw l and ubar at k 100, 101 and 102. No sum was formed and nothing was passed on.

*The levels [tested]:* DFTK's sums of the two lowest levels at (0, 0, 0), (0, 3, 2), (2, 9, 4) and (5, 5, 1) lie above our [l, ubar], by 1.06e-6 to 1.35e-6 Ry, with an estimated error below 1e-7. This is no contradiction: l and ubar are for the H of the fixed rho (section 1.3), DFTK's sums for its own self-consistent density, and a level moves to first order with the density. With our rho put into DFTK, without a self-consistent step, all four sums at 350 Ha lie in [l, ubar], as written down before the run. They are only 4.5e-9 Ry below ubar, and the last cutoff step, 300 to 350 Ha, still lowered them by 1.1e-7 to 1.4e-7 Ry; l is 1.6e-7 to 2.0e-7 Ry below them. These are floats and four of 338 points ([numbers](../experiments/rhfnband/dftk/README.md)).

### 11.6 The attack

A language model of another family got copies of the code, the certificate, the density, the notes and the log, and the task to refute the result. Its verdict was "no false bound found". [The report](../experiments/rhfnband/runs/hcp-21-21-13/attack.md) and [the prompt](../experiments/rhfnband/runs/hcp-21-21-13/attack-prompt.md) are in the folder of the run. This is not a proof.

- *Recomputed with its own code:* the orbits and weights, every part of (Z27) from the logged rows, and both ends. They agree with ours to 5e-24 Ry, and ours lie outside.
- *Recomputed with our code:* 4 of the 338 rows, the same four that were computed first. They came out identical.
- *In floats [tested]:* the two lowest levels at five k-points, whose sums lie in [l, ubar]. At (5, 5, 1) and (5, 5, 2), 1928 complex shifts each, without a level on the line Re = mu. A self-consistent energy of its own, −2.811858 ± 0.000015 Ry; this is an estimate, and it started from our density.
- *Not done:* 334 rows were not recomputed in the attack; we did that later, with our own code (11.4). The strip condition (S) was not proven independently. FLINT and Python were not examined. And no log can show which program wrote it.

**What it found against the checker** (commit d435edb):

- *Two rows for one task.* With `--resume` the checker accepts two different rows with valid checksums for the same task, and the first one wins. On a copy with such a row put first, it printed PROVEN for [−2.82025627, −2.81967194] Ry, which does not even overlap with our interval.
- *One altered row.* A single changed row with a new checksum is enough too: with ubar replaced by l at one k-point the verdict was still PROVEN, with a slightly lower upper end. The log is trusted, and the program says so.
- *Rounding of the printed parts.* The scaled lines before the verdict (l, error, B, D and so on) are printed with ordinary rounding, in part inward. They are approximate and are no bounds. The two ends in Ry are rounded outward.
- *What the output leaves out:* the geometry, the parameters of the potential and the Ewald energy. They are in 11.2.

The first point does not touch this run. Our log has 338 rows, exactly one per task. `rows.py` in the folder of the run tests this, together with the key and every checksum; its core is

    rows = [json.loads(line) for line in data.splitlines()]
    count = Counter(tuple(row["task"]) for row in rows)
    wanted = {("pair", "low"), ("pair", "high")} | {("k", i) for i in range(len(orbits))}
    need(len(rows) == 338 and set(count) == wanted and set(count.values()) == {1}, "not one row per task")

and on our log it prints "338 rows, one per task, one key, all checksums right; 15724.055 CPU s". The second point stays for the older run, which used its log. It does not touch the run in one go, which used none; whoever does not trust its output has to run the program again. In the checker it is repaired since 31 December 2026: a changed row with a new checksum is still not found, but an interval with rows from a log is given as UNKNOWN and no longer as PROVEN. The logs are not in git; their sha256 and sizes are in the README files of the two folders. The first and fourth points are repaired in the checker since then. The third is repaired by a label: the scaled lines are still rounded to nearest, and the output now says that they are approximate and no bounds. The attack was on the older run, at d435edb.

## Changes to this note

**Added after the run in one go, 31 December 2026:** in 11.1, 11.2, 11.4 and 11.6, that all 338 results were computed again in one run, and that this is the record we use. No formula and no number of the result changed.

**Added on 31 December 2026:** in 11.2, 11.4 and 11.6, what it means that the last call took 4 results from the log, and that the repaired checker would answer UNKNOWN for such a run. No formula and no number changed.

**Added after the full run, 29 December 2026:** section 11, and in section 7.3 the range of n for m_1 ≠ m_2. The introduction and sections 6.6 and 10 said that no crystal had been checked and that there was no energy; they now say when that was true. No formula from (Z1) to (Z36) changed.

**Added on 29 December 2026**, after the second reading: section 6 (it was an open slot), (Z28) to (Z36), and in section 9 the strip conditions and four refusals that the text used without listing them: C Γ = 1, the hypotheses of (Z11), the completeness of the finite sums, and proven upper bounds in place of rounded values.

**Corrected on 29 December 2026**, after the second reading. (Z1) to (Z27) have the same factors as before. What changed:

- *Conditions that were missing.* The invariance of the grid, now (A0) with (Z4b) and (Z4c). The earlier version allowed any shift of the grid, and with a shift that breaks the symmetry (Z12) with the reduced c_w can be false (example in section 7.4). Our unmoved grid was and is allowed. The class of w is spelled out for each place where c_w is used.
- *A claim that was too wide.* "Any crystal" with arbitrary phases; the phases must satisfy (Z4a). (Z11) is for real columns, signs and nearest rounding.
- *Errors in the text.* The scaling of a w with the norm (1)' in the table of units; the sign of the shift in the proof of (Z18) and (Z19), which does not change the bound, and the Riesz integral there, which lacked the factor z.
- *Section 9* now lists every condition of (6N), (7N) and (8N) that a checker has to test, and how to test the orbits.
- *Wording.* Points with a stabiliser, rational wave coordinates in section 5, P_0 ≥ 0 in (Z15), (Z24) as an upper bound, and what one common mu is needed for.

**Corrected on 29 December 2026**, after the reading of the strip. No factor and no inequality in (Z1) to (Z36) changed.

- *A condition that was missing in (A0) and section 9:* S A S' = A, now (Z4d), with the group law. Section 1.2 had it for hcp and as a property of space groups, but nothing told a checker to test it. The 24 operations of hcp satisfy it.
- *Errors in section 9.* The δ in the lower form was given for one direction only. "nu + δ rounded up" was refused, though it is the safe side.
- *Gaps in section 9.* Real coefficients, the sides of the rounding, one N, one source for W and D, the full residual, the mu' of section 4, the empty list of triples.
- *Wording.* What gets harder with a bound in place of a number (6.1), h > 0 (6.2, 6.4), certified parameters (6.6), and for which w the reduced c_w holds (7.4).
- *Added when the checker was written* (`experiments/rhfnband/conditions.md`): nine lines at the end of the list in section 9, from "a pair (a, b) with a ≤ 0 or a ≥ 1" to "a rho~ averaged only over the images of k". Sections 1 to 8 use these conditions, but the list did not name them.
- *Added after the reading of the checker:* the line on x → −x in section 9. The text used it (real symmetric matrices, rho_{−G} = rho_G), but no condition asked for it. hcp, sc and fcc with our origins satisfy it.
- *Corrected after a second reading of the checker:* the line on F ≥ E in section 9 asked for aE − b − nu > 0. (8N) divides only by aT_K − b − nu with T_K > E, and by its lower bound aF − b − nu above F. The checker tests these numbers.

**Clarified on 29 December 2026**, after another reading of the checker. No formula and no number changed. Said explicitly now: (Z7) and (Z8) use m_1 = m_2 (section 2); why (A1) at k = 0 is enough, and that it needs a local potential (1.3); what "rational" means for c_w (6.1); G = 0 and the root in (Z11) (section 3);
the class of γ and why P is in it (section 8); why the domain is that of T (6.2). The introduction no longer says that there is no checker.
