# Conditions of the enclosure (Z27) and where each is enforced

Equations: `notes/nband-zone.md`. One row for every hypothesis of (Z27): the two tables of section 9, the lines of
"The checker refuses", and the conditions that the proofs of sections 1 to 8 use without section 9 saying so
(marked **+**). *Function*: the code that tests it and raises `NotProven` with the tag in the first column.
*Holds*: the test in `tests/test_rhfnband.py` in which it is met. *Forgery*: the test with an input that breaks it.

"By design" = no input can break it, with the reason; there is then no forgery. "Imported" = proven in
`rhfhcp/kpoint.py` or `rhfblock/kpoint.py`; we call it and test that a forgery comes back refused.

## 1. Symmetry, grid, orbits: (A0)

| Tag | Condition | Function | Holds | Forgery |
|---|---|---|---|---|
| Z4d | S A S' = A exactly, for the very A of T_K and D_ε | `crystal.Crystal` | `test_crystals` | `test_forged_operations`: A = diag(1,2,1), axes 1, 2 exchanged |
| Z4d-A | **+** the T_K of the imported wave list is z A z' with this A | `crystal.Crystal.kinetic` | `test_crystals` | `test_forged_metric`: c/a changed in A only |
| group | operations: finite group, det ±1, identity with sign +1, no repeats, closed | `crystal.Crystal` | `test_crystals` | `test_forged_operations`: one operation dropped; a zero matrix; no identity |
| Z4a | phases: χ_g(G) = (−1)^{f·G}, so a character for each g by design; χ_gh(G) = χ_g(G) χ_h(G S_g) for all G as an identity mod 2 | `crystal.Crystal` | `test_crystals` | `test_forged_operations`: the sign of one operation flipped |
| Z4b | Λ S = Λ and dS − d ∈ Λ for the grid (m, shift d) | `zone.Grid` | `test_grid` | `test_forged_grid`: m1 ≠ m2 |
| Z4c | for hcp: m1 d1, m1 d2, 2 m3 d3 integers (this is Z4b for the 24 operations) | `zone.Grid` | `test_grid` | `test_forged_grid`: one point (1/4, 0, 1/4) |
| sym-W | rho and W have the exact symmetry, forced zeros included | stored per orbit, by design; `crystal.symmetric` tests the table that is used | `test_potential` | `test_forged_potential`: one coefficient of an orbit; one at a forced zero |
| real-W | every Fourier coefficient of W is real | rationals in the file, `W` an integer array: `crystal.symmetric` tests dtype | `test_potential` | `test_forged_potential`: complex table |
| orbit-1 | the images of a listed k are in the grid mod Λ* | `zone.Grid.orbits` | `test_grid` | `test_forged_orbits`: point off the grid |
| orbit-2 | no two listed orbits share a point | `zone.Grid.orbits` | `test_grid` | `test_forged_orbits`: an orbit twice, as its image |
| orbit-3 | weight = number of distinct images | `zone.Grid.orbits` | `test_grid` | `test_forged_orbits`: one orbit missing, its weight given to another |
| orbit-4 | total = m1 m2 m3, all points covered | `zone.Grid.orbits` | `test_grid` | `test_forged_orbits`: one orbit missing |
| grid | **+** one m for the k-points, h (Z7), c_m (Z8), V_m, Λ_m (Z21); one d | by design: all are attributes of one `Grid` computed from its m | `test_radii` | no input for it |
| grid+ | **+** m_i ≥ 1 integers, z and d rational (finite grid; (Z13) is exact) | `zone.Grid` | `test_grid` | `test_forged_grid`: m = 0; d as a float |

## 2. The columns X and the density

| Tag | Condition | Function | Holds | Forgery |
|---|---|---|---|---|
| X-one | one X for the count, l, ubar, the density and the strip | by design: `check.one_k` makes one read-only array and hands that object on; ubar is recomputed from it (X-two) | `test_toy_end_to_end` | `test_forged_columns`: density from another X |
| X-two | ubar of the imported code agrees with Tr(C M) from our convolutions | `zone.cross_check` | `test_toy_end_to_end` | same test |
| X-N | X has N columns, int64, real; rho_0 = 2N | `zone.columns` | `test_density` | `test_forged_columns`: N−1 columns; complex |
| gram | Γ > 0 | imported `is_positive_definite` / `inverse` | `test_definite` | `test_forged_columns`: two equal columns |
| inverse | C Γ = 1 exactly | `zone.density` | `test_density` | `test_forged_inverse`: C + a trace-free error, rho~_0 = 2N still holds |
| Z11-S | the set 𝒮 is a union of whole orbits, and contains supp rho | `zone.Cutoff` (a ball in \|G\|² by design; the support is tested) | `test_density` | `test_forged_cutoff`: ball smaller than supp rho |
| Z11-F | F_k over every difference of two waves of X outside 𝒮, the sum over i, j before the square | `zone.density` (full convolutions; count of differences) | `test_density` against a direct double sum | `test_forged_far`: tail cut at a second radius gives F below the direct sum |
| Z11-r | the rounding 2^−60 has its own term | `zone.Mean.distance` | `test_density` | `test_forged_far`: without the term an exact case is violated |
| Z11-g | **+** rho~ is averaged over ALL operations with signs, not over the orbit of k only | `zone.fold` | `test_density` | `test_forged_far`: the unfolded values are not symmetric, refused |
| D-same | D, W, strip and count: the same rho, external potential, kappa, Ω | by design: one `Potential` object holds all of them | `test_potential` | no input for it |
| local | potential local | by design: the imported potentials have no nonlocal part | – | no input for it |
| scale | scaled and unscaled quantities not mixed | names (`_ry`), all of `zone`, `strip` in scaled units | `test_scaling`: the same operator with u → 4u | the same test |

## 3. The k-point proof: (A1) to (A3)

| Tag | Condition | Function | Holds | Forgery |
|---|---|---|---|---|
| A1 | a T − b ≤ H at k = 0, for every pair used | imported `kinetic` | smoke run; toy: `check.floor_of` | `test_forged_pair`: b below the proven one |
| a<1 | **+** 0 < a < 1 for EVERY pair; it carries (A1) from k = 0 to all k | `check.Certificate` | `test_certificate` | `test_forged_pair`: a = 1 |
| pairs | **+** the pair of section 4, of the box (energy, density) and of (C2) are named separately, each taken from the proven list | `check.Certificate` | `test_certificate` | `test_forged_pair`: name of a pair that is not in the list |
| 6N | residual on ALL waves it reaches, also outside X | imported `block.products` | `test_residual`: against a dense matrix | `test_residual`: without the outer waves the count is wrong |
| 7N/8N | exactly N levels below nu: U side and nu side, c > 0, F ≥ E, aE − b − nu > 0, complete lists, matrix rounding | imported `block.check`; **c ≥ 1 is ours** (`check.Certificate`), the import takes c = 0 | `test_toy_end_to_end` | `test_forged_count`: nu above level N+1; U below level N; c = 0 |
| l, ubar | l = l_rat − Nδ, ubar = Tr(Γ^−1 M_rat) + Nδ | imported `block.check` | `test_toy_end_to_end` | `test_forged_count`: δ = 0 in the potential only for l is not possible; see `test_sides` |
| delta | forms for H enter for H_rat with b + δ, forms for H_rat enter for H with b_rat + δ; threshold nu + δ up, U − δ down | imported `block.check` (b, nu, U); `kinetic` returns b with δ | `test_sides` | `test_sides`: large δ, count refused where it passes with δ = 0 |
| ratio | U ≥ every upper level at every k; one U, nu for all k (stricter than needed) | `block.check` with the U of the certificate | `test_toy_end_to_end` | `test_forged_count` |

## 4. alpha_k: section 4, (Z12)

| Tag | Condition | Function | Holds | Forgery |
|---|---|---|---|---|
| mu' | mu' = (nu + U)/2, g = (nu − U)/2 from the U, nu of (A2), not the strip's mu | `zone.alpha`: arguments are U, nu; mu is not an argument | `test_alpha` | by design; `test_alpha` shows that mu in its place gives a smaller, false number |
| g>0 | **+** g > 0 | `zone.alpha` | `test_alpha` | `test_forged_alpha`: U = nu |
| e≥0 | **+** e = ubar − l ≥ 0; a negative e is a contradiction, not clipped | `zone.alpha` | `test_alpha` | `test_forged_alpha`: l > ubar |
| t-4 | **+** its own t > 0, and c_w at THAT t | certificate field `trial` with its own t and claim; `zone.claim` looks c_w up by t | `test_alpha` | `test_forged_alpha`: t without a claim |
| up-4 | **+** the root rounded up | `zone.alpha` (`up`) | `test_sides` | `test_sides` |

## 5. c_w: (Z22) to (Z24)

| Tag | Condition | Function | Holds | Forgery |
|---|---|---|---|---|
| Z24 | c_k ≤ c_w at every orbit for the claimed c_w, at the same t; one failure makes all UNKNOWN **+** | `zone.weight` | `test_weight` against the frozen fcc code | `test_forged_weight`: claim 1.0001 below |
| Z24-0 | 𝒢 has, up to sign, every G with 0 < \|G\|² < g_0; bound U_k(0)/g_0 for the rest | `zone.short` (complete list with a count) | `test_weight` (hcp: 36, 18, 16) | `test_forged_weight`: one vector taken out |
| Z24-1 | a forced zero left out only with exact symmetry | `zone.short` takes the zeros from the tested `Crystal` | `test_weight` | row Z4a: other signs are refused |
| Z23 | s = r − 2c − \|G\| > 0 | `zone.weight` | `test_weight` | `test_forged_weight`: r too small |
| t>0 | t > 0 | `check.Certificate`, `zone.weight` | `test_weight` | `test_forged_weight`: t = 0 |
| class | the c_w of (Z24) serves (Z12), (Z17), (S), (Z19) on the whole disk \|c\| ≤ rel/c_w: all of them only use potentials of the class 𝒲 of section 7.4 | no code: an argument of the note; the class needs rows 1 | – | `test_forged_operations` |

## 6. The strip: (C1) to (C7), at one k and for one family

Everything in `strip.strip`, for rel = 0 and rel > 0, with exact rationals.

| Tag | Condition | Strict? | Holds | Forgery |
|---|---|---|---|---|
| C1-gram | Γ > 0 | > | `test_strip_*` | row "gram" |
| C1-sigma | ω > 0, 0 ≤ σ ≤ 1 | >, ≥ | " | `test_forged_strip`: ω = 0; σ = 1.1 |
| C1-mu | mu < nu; **and** U < mu | > | " | `test_forged_strip`: mu = nu; mu = U |
| C1-delta | δ ≥ \|H − H_rat\|, enters (Z29) | ≥ | " | `test_forged_strip`: attained in δ |
| C2 | a T − b ≤ H, 0 < a < 1 | ≥ | " | row A1 |
| C3 | ⟨q,Hq⟩ ≥ nu \|q\|², same X | ≥ | " | rows 7N/8N, X-one |
| C4-1 | α_1 ≥ 0 | ≥ | " | `test_forged_strip`: ω small |
| C4-0 | α_0 > 0 | > | " | `test_forged_strip`: mu near nu |
| C4-K | 0 < 𝒦_K ≤ α_0 + α_1 T_K at every wave of X | both | by design (𝒦 is α_0 + α_1 × lower edge of the shell, rounded down) | `test_forged_strip`: attained in the Schur term |
| C5 | P_0(0) > 0 with −δΓ, −h²Γ, −rel X'(T+t)X | > | " | `test_forged_strip`: attained in h² and in rel |
| C6 | r_1' P_0(0) ± N_v ≥ 0 at every vertex | ≥ | " | `test_attained`: inside, on it, 1.0001 outside |
| C6-h | h r_1' < 1 | > | " | `test_forged_strip` |
| C7-1 | r_1 P_0(v) ± N_v ≥ 0, v = η² | ≥ | " | `test_attained` |
| C7-2 | r_2 P_0(v) − W_v ≥ 0 | ≥ | " | `test_attained` |
| C7-h | h r_1 + v r_2 < 1 | > | " | `test_forged_strip` |
| semidef | "≥ 0" of exact matrices, singular ones accepted | – | `test_definite` against exact minors | `test_definite` |
| Z13 | the polar coordinates ε A^−1 ε' and Σ z_i ε_i with the same A | by design: D_ε is Σ z_i ε_i, A only enters T1 to T3 | `test_forms` | row Z4d |
| vertex | the vertices of (C6), (C7) are those of (T1) to (T3) | by design: one tuple in a `Polytope`; one of ±v is tested only if −v is in the list | `test_polytope` | no input for it |
| T0 | the list of triples is not empty | `zone.Polytope` | `test_polytope` | `test_forged_polytope`: empty |
| T1 | every directed edge has its reverse | `zone.Polytope` | " | one triple missing |
| T2 | det > 0 | `zone.Polytope` | " | one triple reversed together with its neighbours; det = 0 |
| T3 | n A n' ≤ 1 for each face | `zone.Polytope` | " | one vertex shortened by 1/1000 at a tight face |
| rel | rel ≥ 0, a − rel > 0 | `strip.strip`, `zone.box` | " | `test_forged_box`: rel = a |
| both | both families at every orbit | `check.one_k` makes both; the log needs both | `test_toy_end_to_end` | `test_forged_log`: one family missing |

## 7. Box, aliasing, tails: (Z17) to (Z21)

| Tag | Condition | Function | Holds | Forgery |
|---|---|---|---|---|
| one-mu | one mu for all k and both families, U < mu < nu | by design: one field; `strip.strip` tests U < mu < nu | `test_certificate` | row C1-mu |
| one-eta | one η per family in R_box, S and (C7) | by design: one field each | `test_certificate` | `test_forged_certificate`: a second eta field is refused |
| one-rel | one rel, t for (C5), the box, c_w and B | by design: one field each | `test_certificate` | `test_forged_alpha`: c_w claimed at another t |
| box-pair | the pair of (Z17) proven at every k | one pair, proven at k = 0, a < 1 carries it | `test_certificate` | row a<1 |
| Z17 | a − rel > 0, the roots up **+** | `zone.box` | `test_box` against the frozen fcc code | `test_forged_box` |
| Z19 | rel > 0 for the density | `zone.aliasing` | `test_box` | `test_forged_box`: rel = 0 |
| η>0 | η > 0 | `zone.aliasing` | `test_box` | `test_forged_box`: η = 0 |
| Z20 | r ≥ c_m; \|R\| down in e^{−η\|R\|}, e^{η(c−ρ)} up **+** | `zone.aliasing` | `test_box` | `test_forged_box`: r < c_m |
| count-R | the list 0 < \|R\| ≤ r is complete | `zone.complete` (second count, line by line) | `test_lists` | `test_forged_lists`: a wave missing |
| count-K | the lists \|K\|² ≤ r² are complete | `zone.complete`; imported `check_list` | `test_lists` | `test_forged_lists`: a wave missing, one doubled |
| up | τ, h, c, c_m, δ, 1/V, 1/V_r, c_w upper bounds | `zone.up` at each line | `test_radii`, `test_sides` | `test_sides` |

## 8. The mean and the enclosure (Z25) to (Z27)

| Tag | Condition | Function | Holds | Forgery |
|---|---|---|---|---|
| D-side | lower end with D from above, upper end with D from below | `zone.enclosure` | `test_enclosure` | `test_enclosure`: sides exchanged, a true value falls out |
| out | (Z27) rounded outwards | `zone.enclosure` | `test_enclosure` | `test_enclosure` |
| once | **+** each orbit exactly once in the mean, none missing, the SAME weights in l, ubar, alpha, F, rho~ | `check.mean`: one loop over the orbits of `Grid` | `test_toy_end_to_end` | `test_forged_log`: a line missing; a line for another k |
| bound | **+** a result of another certificate, rho or code version is refused | `check.Log` | `test_log` | `test_forged_log`: other key; one digit changed |
| order | **+** U < mu < nu and l ≤ ubar for the numbers read back, all finite and in range | `check.result` | `test_log` | `test_forged_log`: l = 10^9, NaN |

## 9. Files

| Tag | Condition | Function | Forgery |
|---|---|---|---|
| hash | the hash is that of the bytes compiled, for every imported module | `load.Loader` | `test_loader`: a file changed after reading; a module not in the list |
| cert | unknown, missing, mistyped, doubled fields refused; numbers are exact strings | `check.Certificate` | `test_forged_certificate` |
| log | one writer, torn last line cut, not taken over without `--resume`, doubled names refused | `check.Log` | `test_forged_log` |

## Not enforced

Listed at the end of the work; see the last section of this file when the code is complete.
