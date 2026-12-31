# The gap route with n bands and projectors: the energy checker

`energy.py` takes trial data and prints an interval for the energy per primitive cell of a crystal in one stated model: **the restricted
Hartree-Fock energy functional without exchange and without correlation, GTH pseudopotential, one volume, all k of the zone.** Every
interval below is for this model and no other. For fcc argon (a = 10.04 bohr, one atom, 8 electrons, 4 bands, two s projectors and one p
projector) the interval rests on one thing that is **ASSUMED, not proved here: λ₅(H(k)) ≥ β' for all k**. Proving it is the business of the
gap check (Lemma 7), a separate program. For helium the gap is proved by `../gaproute/check.py`, which is called.

The mathematics is Propositions 1 and 3 of [`notes/gap-route-general.md`](../../notes/gap-route-general.md) and Theorems 1 and 2 of
[`notes/gap-route-projectors.md`](../../notes/gap-route-projectors.md). Energies in Ry per cell. "Proved" means proved by the program under the
[assumptions](#what-an-interval-rests-on); every other number is marked as a float.

<!-- RESULTS -->

## What is computed

H_ν(k) = H(k) − ν with one level ν for the whole zone, U(k) the trial frame (4 columns for argon), S = U\*U, M_ν = U\*H_νU, F = S − 1, X any matrix
polynomial. β = β' − e − ν > 0 and M_ν ≤ −μ < 0 are tested. With δ = β + μ/(1+ε), R = ⟨‖H_νU − UX‖²⟩, q = ⟨‖F‖²⟩ and

    B₀ = 2νn + 2⟨Tr[(1−F)M_ν]⟩ − ½|s|²

the energy lies in

    [ B₀ − 2m̄q/(1−ε) − 2R/(δ(1−ε)) − 2nτ − 2ne ,  B₀ + 2m̄q/(1−ε) + ½(a + 2c_K q)² + 2nτ + 2ne ].

|S − 1| ≤ ε, |M_ν| ≤ m̄, τ ≥ Σ|θ_G| (rounding of v and its tail), a ≥ |σ − s|_h, e as below. n is the number of bands; the number of atoms enters only in
the structure factor.

**ν hardly matters.** Moving ν up by t lowers β by t and raises μ by t(1 ± ε), so δ = β + μ/(1+ε) moves by O(εt).

### The rule for e

V_nl = P h P\*, and the program uses P^ h P^\*, where P^ is the Taylor polynomial P~ of total degree d about W/2 on the rows |G| ≤ K_p, zero on the
others, with every coefficient rounded to an integer times 2⁻⁵⁶.

**Claim.** If |(P − P~)h^{1/2}| ≤ δ_P and |(P~ − P^)h^{1/2}| ≤ η, then |P h P\* − P^ h P^\*| ≤ e := (δ_P + η)(2|Ph^{1/2}| + δ_P + η).
*Proof.* h ≥ 0 for argon (tested by `bounds.py`), so B = Ph^{1/2} and D = (P − P^)h^{1/2} exist and |D| ≤ δ_P + η. P^h^{1/2} = B − D, and
BB\* − (B−D)(B−D)\* = BD\* + DB\* − DD\*, of norm ≤ |D|(2|B| + |D|). ∎

Then |⟨Tr (V_nl − P^hP^\*)γ⟩| ≤ ne for every γ with 0 ≤ γ ≤ 1 and mean trace n, so with two spins the energies of the two models differ by at most 2ne
(Proposition 3), and this is charged at each end. h^{1/2} is never formed: η uses |Ah^{1/2}| ≤ |A|_F |h|^{1/2}, and h enters the products as an enclosure of
its exact entries. δ_P and |Ph^{1/2}| are computed by calling `../gaproute_projectors/bounds.py`; no number of the note is typed in.

At d = 9, K_p = 28: δ_P = 2.5517e-12, η = 2.442e-13, |Ph^{1/2}| ≤ 4.5778, e = 2.5598e-11 Ry, so 4ne = 4.10e-10 Ry for the two ends together. The projector
note has 4ne ≤ 3.8e-10; it does not count η, which is the difference.
e is a crude bound: in the small cases of the tests it is 32 to 75 times the largest sampled |V_nl − P^hP^\*| (a float).

### Degrees

Let U have degree m in one of the coordinates u, v, w of the cube (for argon 8, 6, 4).

- The map to a wedge is k = u((1−v)a + v((1−w)b + wc)): degree 1 in each of u, v, w separately. So a polynomial of total degree d in k has degree ≤ d in
  each. The hcp prism map has degree 1 in each too.
- H(k) = |k+G|² + v + P^hP^\* has degree b = max(2, 2d), with d = 0 for helium. S has 2m, **M has 2m + b**, and 2m + b + 1 Chebyshev points determine it.
- X is taken of degree ≤ 2m + 2: the Chebyshev coefficients of M_ν up to there, rounded to floats, which are then exact data. Any X is allowed.
- HU has m + b and UX has 3m + 2, so ‖H_νU − UX‖² has degree **max(6m + 4, 2m + 2b)**. The others are lower: Tr(2−S)M_ν has 4m + b, which is at most the
  mean of 6m and 2m + 2b; |S−1|² and the density have 4m.
- The Jacobian adds 2, 1, 0 in u, v, w (6u²v for a tetrahedron) and 1, 0, 0 (2u) for the hcp prism.
- N Gauss points are exact up to degree 2N − 1, so N = ⌊(degree + Jacobian)/2⌋ + 1.

At 8-6-4 and d = 9: 28 × 25 × 23 Gauss points and 35 × 31 × 27 Chebyshev points on each wedge. The rule of the note, 3m + 4 or m + 2d + 2, is the same
with the Jacobian's 2 in every coordinate: 28 × 26 × 24. For helium this program takes 3m + 3 where the note has 3m + 4, in the coordinates without Jacobian or
with one power of it; the interval is the same to 3e-16.
The tests take a random frame, and find that one point more gives an overlapping ball and one point fewer in any coordinate a disjoint one; the same for the
degree of M.

### Symmetry

The zone integral over the wedges stands for the whole zone if H(kT) is H(k) up to a permutation of the rows. For hcp the characters χ of s and v
are computed and compared as in `core.py`. For argon `nonlocal_symmetry` tests the hypotheses of the general note: one atom, at the origin; χ = 1 for v
and s under each operation; the inversion among the operations; h symmetric, zero between s and p, and a multiple of 1 on the three p columns.

## Functions: imported, copied, written

Nothing in `../gaproute/` was changed.

- **Imported from `../gaproute/core.py`:** `lattice`, `group`, `structure`, `exact_structure`, `characters`, `same_as_star`, `coulomb`, `shares`, `wedge_point`,
  `jacobian`, `momenta`, `chebyshev`, `Box`, `Convolver`, `gram`, `grams`, `small_forms`, `Frame`, `to_mat`, `widen`, and the rounding helpers.
- **Imported from `../gaproute/check.py`:** `gap` (helium only), `squares`, `transform`, `along`, `residual_square`, `frobenius`, `identity`, `root`, `ends`,
  `decimal`, `guess`, `field`, `load`, `save`, `shuffle`, `unshuffle`.
- **Imported from `../gaproute_projectors/bounds.py`:** the wedges, channels and h, `near_part`, `tail`, `norm2`.
- **Copied and changed:** `radial`, `tail`, `potential` (from `core.py`: the ion is an argument); `density_distance` (from `check.py`: the sum over the group in two
  halves, see [below](#remarks-on-the-older-programs)); `read` and `check` (bands for atoms, ν, e, β').
- **Written:** `nonlocal_symmetry`, `degrees`, `gauss_orders`, `Store`, `at_points`, `top_level`, `frame_bounds`, `trial_x`, `integrals`; all of `taylor.py`,
  `direct.py`, `make_argon.py`. `frame_bounds` and `integrals` follow the functions of the same purpose in `check.py`, for n × n matrices.

## What an interval rests on

1. **Argon: λ₅(H(k)) ≥ β' for all k, assumed.** The program prints this with each argon interval, together with the sha256 of the trial density from which H is
   built, so that the gap check can be compared.
2. Theorems A and B with Lemmas 1 to 5, Propositions 1 and 3, and Theorem 2 with Lemma 4 of the projector note: paper proofs.
3. The bounds of the next section, which are in no note.
4. python-flint/Arb encloses; Python integers are exact; int64 and float64 operations of the machine are as specified (IEEE 754, rounding to nearest, no
   flush to zero); the FFT is a guess which `core.py` checks.
5. The files in the directory `--state` were written by this program. They are parts of the computation and are not checked again.

The trial file (columns, frames, density) is not in this list.

## Bounds that are in the code and in no note

None of them has been read by a second person yet. The interval is not called a certificate before that.

| bound | where the proof is |
|---|---|
| \|V_nl − P^hP^\*\| ≤ e | above; `taylor.operator_error` |
| η: error of the Taylor coefficients from float products and from the rounding to 2⁻⁵⁶, and its sum over the monomials | `taylor.table`, `taylor.nearest` |
| float operations in η itself: a float sum of at most 10⁶ squares is within the factor 1.01 | `taylor.table`: the factor is stated in a comment; (1 + 2⁻⁵³)^(10⁶) − 1 < 2e-10 |
| the recursion for the Taylor coefficients of y^j exp(−y²/2), evaluated in balls | `taylor.taylor_1d` |
| ⟨P^ column, v\*u⟩ moves by at most ω\|P^ column\| when v\*u is rounded to 2⁻ᵂ, ω = 2^(−W−1)√rows | `taylor.overlaps` |
| Tr U\*H²U and M with the projectors: 2 Tr(P^\*H_loc U)ᵀh y + Tr yᵀh(P^\*P^)h y, y = P^\*U | `taylor.forms`: algebra |
| Tr U\*(H−ν)²U = Tr U\*H²U − 2ν Tr M + ν² Tr S | `energy.at_points`: algebra |
| largest eigenvalue of an n × n ball matrix: x − A positive definite because all pivots of the elimination are positive balls | `energy.top_level` |
| the largest eigenvalue between the points of the grid of angles: (h²/8) Σ\|j\|²\|C_q\| | `energy.frame_bounds` |
| Σ\|V_G\| beyond the trial density for any r_loc, Z, C₁, C₂, with a tested ratio of the shells | `energy.tail` |
| the integer sums over the group in two halves do not wrap | `energy.density_distance` |
| the counts of Gauss and Chebyshev points | [Degrees](#degrees) |
| a stored ball that is read back contains the ball that was stored | `energy.unpack` |

## Remarks on the older programs

- `density_distance` of `../gaproute/check.py` refuses every argon file with "the density is too large for its integers": its guard asks for (order of the group) ·
  (number of electrons / 2) · 2⁵⁶ < 2⁶³, and 48 · 4 · 2⁵⁶ is larger. The guard is right, and helium is not affected (48 · 1 and 24 · 2 fit). It is a
  limit of that program, not an error in it.
- `../gaproute/check.py` mixes bands and atoms in the places named in the general note; for both helium crystals the two numbers agree, so its results stand.

## Commands

    uv run pytest -q tests/test_gaproute_bands.py -n 2 --dist loadgroup        # 28 tests, about 3 minutes on a loaded machine

    # hcp helium, all of main's trial data: 10 to 12 minutes, 2.6 GB
    uv run python -u experiments/gaproute_bands/energy.py experiments/gaproute/certificates/hcp.xz --state DIR --record OUT.json
    uv run python -u experiments/gaproute_bands/energy.py experiments/gaproute/certificates/hcp.xz --nu 1/40 --state DIR --record OUT.json

    # argon: density and columns in floats, the trial file, the interval
    uv run python -u experiments/argon_float/scf.py run ar 21 21 8
    uv run python -u experiments/argon_float/frame.py columns ar-21-21-8 19 160 4
    uv run python -u experiments/gaproute_bands/make_argon.py scratch-argon/ar-21-21-8.npz scratch-argon/columns-ar-21-21-8-19-160-4.npz \
        scratch-argon/ar-19-80-864.xz --columns 80 --degrees 8-6-4
    uv run python -u experiments/gaproute_bands/energy.py scratch-argon/ar-19-80-864.xz --gap 0.642345 --nu 0.576 \
        --state scratch-argon/state --record experiments/gaproute_bands/results/ar-coarse.json

An interrupted run continues from `--state`: one file for each value of u of the Chebyshev and Gauss grids of each wedge.
