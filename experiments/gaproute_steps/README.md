# The later steps of the gap route, against a program written from the definitions

[`experiments/gaproute_operator`](../gaproute_operator/README.md) compares the operator of the gap route (V_G, h_G, the tail) with a second program.
This folder does the same for what `check.py` computes after it: the matrices S, M and N, the zone integrals, the energy B₀, the symmetry, the
density and its distance, the Schur complement W(k) and the loss of the mesh. An error in one of these formulas would pass the checker unseen.
**On small random inputs everything agrees, for both crystals** [tested]. This is a comparison of two programs, not a proof.

    uv run python experiments/gaproute_steps/compare.py            # both crystals, about 40 s in 2 processes; exit code 1 on a disagreement
    uv run python experiments/gaproute_steps/compare.py --faults   # changed copies in memory, about 40 s; exit code 1 if one is not reported
    python3 -B experiments/gaproute_steps/steps_from_definition.py # the second program's own tests

`tests/test_gaproute_steps.py` runs both with the same inputs and the same changed copies.

## The second program

`steps_from_definition.py`: gpt-6.3-astra, high effort, in a closed folder, 1 January 2027, 10:31 to 10:39 UTC, web search off.

- **It got** the question below, as text. It was told that its results would be compared with a program that it was not given.
- **It did not get** `core.py`, `check.py`, our notes, or any number that we computed. The log of the session names no path outside the folder.

The file is unchanged. `steps_from_definition.py.clean.json` holds its hash (sha256 f6c531f1…), and `compare.py` refuses another file. Do not repair
or tidy it. Its own tests pass here: "All checks passed", exit code 0.

It computes with fractions and 80 decimal digits, without enclosures. `compare.py` blocks mpmath for it, so it uses `decimal` everywhere.
If its caller has set `decimal` to more than 80 digits, it takes those. `compare.py` therefore calls its Schur complement at 80 digits, the
same as for the thresholds; otherwise a vector exactly on an edge can fall inside (a test covers this).

**The question.** Given are the two crystals (lattice vectors, atoms), h_G = 8π/(Ω|G|²), and as finite tables an even v and s, the numbers u_j(G) and a frame
c(x,y,z) of polynomials on each wedge. Write U = 𝒰c(k), H(k) = |G+k|² + v∗, F = U\*U − 1. Compute:

1. HU, and S = U\*U, M = U\*HU, N = (HU)\*HU at a point of a wedge.
2. The means of Tr(1−F)M, ‖F‖² and ‖HU − UM‖² over each wedge and over the zone, with the shares of the wedges, and B₀ = 2⟨Tr(1−F)M⟩ − ‖s‖_h²/2.
3. The isometries of the lattice, each with the sign character that the crystal gives it.
4. The density of 2⟨U(1−F)U\*⟩, its mean over these operations, its distance to s in ‖·‖_h, and Σh_G over 0 < |G| ≤ 2K.
5. x_G = min |G+k|² over the convex hull of given points k (as a lower bound: |G|² + 2 min G·k), the sets P (x_G < X_far), J (x_G < X_near) and I = P∖J, and
   b = Σ|v_G|, c_Q = X_far − b − β, E = (v²)_PP − v_PP², A and B, the blocks of H − β − E/c_Q on I×I and I×J with |G+k|² lowered to x_G on I, and
   W(k) = (H(k) − β − E/c_Q + TTᵀ/2)_JJ − B\*A⁻¹B.
6. For a mesh on each wedge, the exact maximum over its cells of Σt_i|k_i − k|², k = Σt_i k_i.
7. The lowest levels of H(k) in a finite set of plane waves.

The wedges and the formulas of item 5 were given as definitions. The shares, the operations and the characters were to be found.

## How the conventions are translated

No factor was put in to make the two agree. Each relation follows from a definition:

| ours | second program | reason |
|---|---|---|
| \|G\|² = κ g M gᵀ, κ = π²·(4/54.76) or π²/(6·27.38) | \|G\|²/π² = g D gᵀ | rows g in the same basis b; D = 4·Gram(a)⁻¹, because b·a = 2π |
| cube t ∈ [−1,1]³, Chebyshev products | x = (1+t)/2, monomials | `core.wedge_point`; T_{n+1} = 2tT_n − T_{n−1} with t = 2x−1, expanded in fractions |
| X = κ·far, κ·near with integers | X in Ry | the same numbers, computed with 80 digits, so a vector on the edge is on it in both; both sets are open (<) |
| x_G over the corners of all wedges, top faces included | x_G over given points | the same corners are given |
| K² = κ·nmax, the longest plane wave | K²/π² | definition of K |
| character 1 or 2 | e with sign (−1)^(g·e) | 1 is e = (0,0,0), 2 is e = (0,0,1) |
| density as integers, `total` and `mean` | σ_G | σ = 2·total·2⁻⁵⁶: spin; mean over the group: 2·mean·2⁻⁵⁶/order, because `mean` is the sum over the operations |
| T_J: cos and sin of 2π(G·atom), floats | rational rows | the floats are taken as exact fractions; the lemma allows any T |

Two of ours are not the quantity itself but a bound, and the excess is compared with its named reason:

- **a ≥ ‖σ−s‖_h** is ‖σ'−s‖_h + c_K η with the rounded σ' and its error η per vector, so the excess is between 0 and 2c_K η.
- **W** uses an approximate solution X₀ of AX = B. So exact − ours is between 0 and ‖B − AX₀‖²/floor, as a matrix, after the loss is added back.

## What was compared

Three inputs for each crystal, from fixed seeds: v and s on 10 to 64 vectors G ≠ 0, 3 to 15 plane waves, 2 to 4 columns u_j, and frames of low degree
that are neither symmetric nor orthonormal. Input 1 goes through the real `core.potential`, v = V + h s. Inputs 2 and 3 have a random even v and s without the symmetry of the crystal.
`check.check()` and `check.gap()` are called as they are, and their matrices are read in memory.

The sizes show that nothing is hidden in rounding: zone mean of ‖F‖² 0.011 to 0.15, of ‖HU−UM‖² 0.16 to 3.4, ‖σ−s‖_h 0.19 to 0.49, Hartree term of B₀ −0.014
to −0.12 Ry. Run of 1 January 2027; "difference" is the largest |ours − second|, "radius" the largest radius of our ball, with the proved rounding bound where ours is an integer.
For c_K and the levels it is the difference that we allow:

| | fcc: numbers | difference | radius | hcp: numbers | difference | radius |
|---|---|---|---|---|---|---|
| v∗u_j | 1100 | 1.7e-18 | 1.7e-18 | 838 | 1.7e-18 | 1.7e-18 |
| HU at points | 1700 | 2.6e-18 | 3.1e-18 | 1004 | 2.4e-18 | 3.5e-18 |
| S at points | 12 | 0 | 0 | 24 | 0 | 0 |
| M at points | 12 | 2.7e-18 | 6.8e-17 | 24 | 2.0e-18 | 6.4e-17 |
| N at points | 12 | 7.7e-18 | 5.0e-16 | 18 | 7.0e-18 | 6.8e-16 |
| shares of the wedges | 9 | 0 | exact | 3 | 0 | exact |
| Tr(1−F)M, each wedge | 9 | 1.7e-18 | 6.6e-17 | 3 | 2.3e-18 | 1.0e-16 |
| ‖F‖², each wedge | 9 | 8.4e-38 | 1.6e-37 | 3 | 8.3e-38 | 1.9e-37 |
| ‖HU−UM‖², each wedge | 9 | 6.2e-18 | 1.2e-15 | 3 | 2.6e-18 | 9.2e-16 |
| Tr(1−F)M, zone | 3 | 1.4e-18 | 4.1e-17 | 3 | 2.3e-18 | 1.0e-16 |
| ‖F‖², zone | 3 | 5.7e-38 | 1.1e-37 | 3 | 8.3e-38 | 1.9e-37 |
| ‖HU−UM‖², zone | 3 | 4.9e-18 | 6.9e-16 | 3 | 2.6e-18 | 9.2e-16 |
| B₀ | 3 | 2.7e-18 | 8.1e-17 | 3 | 4.6e-18 | 2.1e-16 |
| operations with characters | 3 × 48 | equal | exact | 3 × 24 | equal | exact |
| density, and its mean over the group | 183 each | 8.6e-14 | 4.2e-13 | 95 each | 1.0e-13 | 5.2e-13 |
| c_K | 3 | 5.7e-38 | 1e-25 | 3 | 5.4e-38 | 1e-25 |
| sets P, J, I | 88 | equal | exact | 192 | equal | exact |
| b | 3 | 0 | exact | 3 | 0 | exact |
| c_Q | 3 | 6.5e-38 | 1.0e-37 | 3 | 6.5e-38 | 8.8e-38 |
| E | 998 | 0 | exact | 5016 | 0 | exact |
| A | 274 | 7.0e-38 | 1.1e-37 | 1419 | 1.5e-37 | 2.3e-37 |
| B | 248 | 4.6e-39 | 1.2e-38 | 1237 | 2.3e-38 | 3.4e-38 |
| levels (floats, for orientation) | 72 | 2.0e-15 | 1e-12 | 68 | 6.7e-16 | 1e-12 |

The bounds:

| | fcc | hcp |
|---|---|---|
| a − ‖σ−s‖_h, largest; explained by rounding | 7.3e-13; 1.5e-12 | 8.6e-13; 1.7e-12 |
| entries of W compared | 1124 | 3369 |
| exact W − ours, largest entry; explained by ‖B − AX₀‖²/floor and the radii | 1.0e-30; 1.0e-30 | 7.2e-30; 7.2e-30 |
| points of the mesh, equal to the corners of the second program's cells | 270 | 144 |
| loss of the mesh / exact maximum | 1.5 for each wedge and m = 1, 2, 3, 5 | 1.275, 1.305, 1.226, 1.210 for (m, m_z) = (1,1), (2,3), (3,2), (5,3) |

- **The exact W − ours** is positive semidefinite within the radii, at a mesh point of each wedge, at Γ and at a point that is not in the mesh.
- **The loss** is above the exact maximum. It equals the estimate of the [note](../../notes/gap-route.md), computed from the longest edges of the second program's cells,
  to 4e-40: on a simplex in d dimensions Σt_i|k_i − k|² ≤ d/(2(d+1))·(longest edge)², and on a segment h²/4.
- **The bounds of (H2) and (H3)** hold at all points where S and M were compared. They were computed on a coarser grid than in a real run, and only compared with values at points.

## Can it fail?

`--faults` changes one line of a fresh copy of `core.py` or `check.py` in memory and compares again with one input. Every change is reported by the item it belongs to.
The numbers are the first report, ours − second:

| change | reported by | fcc | hcp |
|---|---|---|---|
| 1−F replaced by 1 in the integrals | Tr(1−F)M, each wedge | 6.9e-2 | −4.1e-1 |
| 1−F replaced by 1 in the density | density | 9.9e-2 | −3.2e-1 |
| the ½ of the Hartree term dropped | B₀ | −1.2e-1 | −2.0e-2 |
| shares of two wedges exchanged | shares | −1.3e-1 | – |
| one character flipped | operations with characters | – | sets differ |
| v∗u cut off at the sphere of u | N | −3.7e-3 | −2.0e-2 |
| E not divided by c_Q | A | 1.0e-3 | 3.1e-3 |
| one sign in B | B | −2.3e-3 | −7.0e-2 |
| one vector less in J | sets | 13 for 14 | 30 for 31 |
| J with the vectors on its edge | sets | 22 for 14 | 33 for 31 |
| P with the vectors on its edge | sets | 44 for 30 | 76 for 68 |
| the ½ of TTᵀ dropped | W (lowest eigenvalue of exact − ours) | −2.0 | −2.25 |
| the loss not subtracted | W (the same) | −8.4e-2 | −6.2e-2 |
| the loss divided by 2 | loss against the exact maximum | 0.169 for 0.225 | 0.124 for 0.194 |
| X_near and X_far exchanged | `check.py` itself: it refuses the sets P and J | refused | refused |

Two of these were not reported as they should be at first. The changes of P and J now run on input 1, where the sets are larger; on input 2 a vector less
in J only made `check.py` refuse. And the flipped character was missed, because for random v we had given `check.py` the characters; now they come from
the program under test. X_near and X_far lie exactly at the x_G of some vector, so both edges are tested.

## What this does not cover

- **What was given to both.** The wedges and the formulas for W, x_G, E and c_Q were definitions for the second program. An error in them is in both. So is an error in the two crystal settings. For the wedges this is now excluded by other means: [`wedges.py`](../gaproute/wedges.py) certifies in exact arithmetic that they and their images fill the zone. The formula for W has no such certificate, but a test of our own
  ([`tests/test_gaproute_lemma6.py`](../../tests/test_gaproute_lemma6.py)) compares it with the operator, on small matrices. In exact fractions f∗Wf is the minimum of the form
  of H − β + ½TT∗ over f_I and f_Q where every estimate of Lemma 6 is an equality, and is never above it in 48 cases with any X. For both crystals, with small random v, W of
  `check.gap()` is the W written from the text of the lemma, and where W ≥ 0 at most n levels of H(k) in a large finite box are below β, which is necessary only. Of 15 errors
  made on purpose in the formula, each is reported by a comparison with the operator. The proof of the lemma is the note's; the test does not replace it.
- **The lemmas and Theorems A and B.** Both programs compute the same quantities; that these bound the energy is proved in the note and, apart from the test of the formula for W above, checked by reading only.
- **The last lines of `check.check()`.** The second program was not asked how B₀, q, R, δ, a and c_K are put together into the two ends. Our own test does that
  ([`tests/test_gaproute_ends.py`](../../tests/test_gaproute_ends.py)): `check.check()` runs as it is on chosen numbers, three sets per crystal, and its two ends are compared with
  Theorems A and B in exact fractions. They lie outside the exact ends by at most 1.2e-37, and for inputs with a radius they contain the ends of all 1624 corners tried. Of 47
  errors made on purpose in a copy, all are reported for fcc and 33 for hcp; the other 14 are about several wedges or their shares, and hcp has one wedge of share 1. The same
  team wrote this test and the program. It says nothing about the numbers that go in, so what is said above of the wedges, the formula of W, and the lemmas and theorems themselves is unchanged.
- **Sizes of the certificates.** The inputs are small and random. An error that appears only with many plane waves or large integers would not show here.
- **The mesh of a real run.** W was compared at a few points, with its test for positivity switched off, because W of a random input need not be positive. The test that the
  middle block A is above its floor did run.
- **Enclosures.** The second program has none. Where the table says that its value lies in our ball, 1e-60 is allowed for its rounding.
- **The tail τ.** It is 0 in inputs 2 and 3, and no item here uses it.
- **Two intermediate results that `check.py` does not form.** It has no HU, so we put HU together from its v∗u_j. And it uses N through its trace only; the entries of N come from
  the trace for sums of bands.

Two things we noticed, neither an error for the certificates. For hcp a v with very few vectors can fit both characters of an operation; `core.py` then takes the first. And
`check.gap()` refuses an input whose P is too wide for the box in which it squares v.
