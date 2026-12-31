# Conditions of the enclosure (Z27) and where each is enforced

Equations: `notes/nband-zone.md`. One row for every hypothesis of (Z27): the two tables of section 9, the lines of
"The checker refuses", and the conditions that the proofs of sections 1 to 8 use without section 9 saying so
(marked **+**; section 9 has them now). *Function*: the code that tests it and raises `NotProven` with the tag in the first
column. *Holds*: the test in `tests/test_rhfnband.py` in which it is met. *Forgery*: the test with an input that breaks it.

"By design" = no input can break it, with the reason; there is then no forgery. "Imported" = proven in
`rhfhcp/kpoint.py` or `rhfblock/kpoint.py`; we call it and test that a forgery comes back refused, with the message of
that code. "The toy" is one band in a simple cubic crystal with a self-consistent density on a 6×6×6 grid, run through the command line.

What is NOT enforced is listed at the end.

## 1. Symmetry, grid, orbits: (A0)

| Tag | Condition | Function | Holds | Forgery |
|---|---|---|---|---|
| Z4d | S A S' = A exactly, for the very A of T_K and D_ε | `Crystal.check_isometry` | `test_crystals` | `test_forged_metric`: A = diag(1,2,1), axes 1, 2 exchanged; all other tests of the crystal pass |
| Z4d-A | **+** A is symmetric and positive, and the T_K of the imported wave list is z A z' with this A | `Crystal.check_metric`, `Crystal.kinetic` | `test_crystals` | `test_forged_metric`: c/a changed in A only; A not symmetric; A not positive |
| group | operations: finite group, det ±1, identity, no repeats, closed | `Crystal.check_group` | `test_crystals` | `test_forged_operations`: one operation dropped; no identity; one twice; a zero matrix |
| Z4a | phases: χ_g(G) = (−1)^{f·G}, so a character for each g by design; χ_gh(G) = χ_g(G) χ_h(G S_g) for all G as an identity mod 2; the identity has no sign | `Crystal.check_signs` | `test_crystals` | `test_forged_operations`: the sign of one operation changed |
| even | **+** x → −x is an operation, without translation or phase, so W_{−G} = W_G and rho_{−G} = rho_G: V is real, H(k) is real symmetric | `Crystal.check_inversion`; with row sym-W it covers W (every vector is tested) and rho (one value per orbit; G and −G are one orbit with one sign) | `test_crystals`, `test_every_table_is_even` | `test_forged_inversion`: groups without −1 (identity only; the 24 rotations of the cube) with a W changed at G and not at −G, which has every symmetry of the group; −1 with a sign |
| Z4b | L S = L and dS − d ∈ L for the grid (m, shift d), L = (1/m_1)Z × (1/m_2)Z × (1/m_3)Z | `zone.Grid` | `test_grid` | `test_forged_grid`: m1 ≠ m2. `test_forged_certificate`: a shift |
| Z4c | for hcp: m1 d1, m1 d2, 2 m3 d3 integers; this is Z4b for the 24 operations, and the message names both | `zone.Grid` | `test_grid` | `test_forged_grid`: one point (1/4, 0, 1/4) |
| sym-W | rho and W have the exact symmetry, forced zeros included | W: `Crystal.symmetric` tests the table that is used. rho: one value per orbit; `zone.Cutoff` refuses a forced zero | `test_potential_and_its_forgeries` | same test: one coefficient of an orbit; one at a forced zero; a vector missing or doubled. `test_forged_cutoff`: rho at a forced zero |
| real-W | every Fourier coefficient of W is real | rationals in the file; `Crystal.symmetric` tests the table | `test_potential_and_its_forgeries` | same test: a complex table; a float table |
| orbit-1 | the images of a listed k are in the grid mod Λ* | `zone.Grid.images`, `zone.Grid.orbits` | `test_grid` | by design after Z4b (points are integer triples), tested once more. `test_forged_orbits`: a point with two integers |
| orbit-2 | no two listed orbits share a point | `zone.Grid.orbits` | `test_grid` | `test_forged_orbits`: an orbit twice, as its image; k = 0 moved by a reciprocal lattice vector |
| orbit-3 | weight = number of distinct images | `zone.Grid.orbits` | `test_grid` | `test_forged_orbits`: one orbit missing, its weight given to another |
| orbit-4 | total = m1 m2 m3, all points covered | `zone.Grid.orbits` | `test_grid` | `test_forged_orbits`, `test_forged_certificate`: one orbit missing |
| grid | **+** one m for the k-points, h (Z7), c_m (Z8), V_m, Λ_m (Z21); one d | by design: all are attributes of one `Grid` computed from its m | `test_radii` | no input for it |
| grid+ | **+** m_i ≥ 1 integers, z and d rational (finite grid; (Z13) is exact) | `zone.Grid` | `test_grid` | `test_forged_grid`: m = 0; m < 0; m or d a float |

The d of a certificate and of `zone.Grid` is in mesh steps, k_i = (n_i + d_i)/m_i. The d of the note, which the conditions in rows Z4b and Z4c use, is d_i/m_i.

## 2. The columns X and the density

| Tag | Condition | Function | Holds | Forgery |
|---|---|---|---|---|
| X-one | one X for the count, l, ubar, the density and the strip | by design: `check.one_k` makes one read-only array and hands that object on. The next row and C3 test it | `test_toy_end_to_end` | rows X-two, C3 |
| X-two | ubar of the imported code agrees with Tr(C M) from our convolutions | `check.cross_check` | `test_cross_check` | same test: ubar 2^−49 too high; 2^−80 too low |
| X-N | X has N columns, int64, real; rho_0 = 2N | `zone.columns`, `zone.density`, `check.one_k`; `check.Job` compares N of the model and the certificate once at the start | `test_density` | `test_forged_columns`: N−1, N+1 columns; complex; float; a row missing. `test_forged_size_of_columns`: an entry −2^63. `test_wrong_number_of_bands_with_a_complete_log`. `test_forged_point`, `test_forged_count`: inside `check.one_k` |
| gram | Γ > 0 | imported `gram`; again in `strip.Point` (C1-gram) | `test_definite` | `test_forged_count`: two equal columns ("Gram"). `test_forged_strip_point` |
| inverse | C Γ = 1 exactly | `zone.check_inverse` for the density, `strip.Point` for the strip | `test_density` | `test_forged_inverse`: C + E with Tr EΓ = 0, so rho~_0 = 2N still holds. `test_forged_strip_point`: one entry off by 10^−12 |
| Z11-S | the set 𝒮 is a union of whole orbits, and contains supp rho | `zone.Cutoff` (a ball in \|G\|² by design; the support is tested) | `test_density` | `test_forged_cutoff`: ball smaller than supp rho; a coefficient not at the representative of its orbit |
| Z11-F | F_k over every difference of two waves of X outside 𝒮, the sum over i, j before the square | by design: `zone.density` makes the full convolutions | `test_density` against a direct double sum | no input for it. `test_density` shows that a tail cut at a second radius is too small |
| Z11-r | the rounding to 2^−60 has its own term. Values are rounded per k and orbit and then averaged: still ≤ 2^−61 | `zone.distance` | `test_density` | `test_distance`: without the term the bound is false for coefficients that lost 0.99 · 2^−61 |
| Z11-g | **+** rho~ is averaged over ALL operations with signs, not over the orbit of k only | by design: `zone.Cutoff.fold` keeps one value per orbit of G | `test_density` against the signed mean over each orbit | no input for it. A value ≠ 0 at a forced zero that comes from the log: row "order" |
| D-same | D, W, strip and count: the same rho, external potential, kappa, Ω | by design: one `Potential` object holds all of them | `test_known_zone_integral` | no input for it |
| local | potential local | by design: the imported potentials have no nonlocal part | – | no input for it |
| scale | scaled and unscaled quantities not mixed | by design: names (`_ry`); `zone` and `strip` are scaled throughout; `check.in_ry` converts for the import | `test_scaling`: A_f and B in Ry at two lattice constants against the frozen code; `test_known_zone_integral` | no input for it |

## 3. The k-point proof: (A1) to (A3)

| Tag | Condition | Function | Holds | Forgery |
|---|---|---|---|---|
| A1 | a T − b ≤ H at k = 0, for every pair used | `check.floor_of`: imported `kinetic` ("blocks", hcp), or b ≥ Σ\|W\| ("norm", any crystal); `check.result` asks for all pairs | "norm": `test_toy_end_to_end`. "blocks": the smoke run only | `test_forged_pair`: b 10^−6 below the proven one; "blocks" for another crystal. `test_forged_results`: a pair missing; b larger than claimed |
| a<1 | **+** 0 < a < 1 for EVERY pair; it carries (A1) from k = 0 to all k | `check.Certificate`; again in `zone.alpha` and `strip.strip` (C2) | `test_toy_end_to_end` | `test_forged_certificate`, `test_forged_alpha`, `test_forged_strip`: a = 1; a = 0 |
| pairs | **+** the pair of section 4, of the box (energy, density) and of (C2) are named separately, each taken from the proven list. One pair may serve several uses | `check.Certificate`, `strip.strip` | `test_toy_end_to_end` | `test_forged_certificate`: a name not in the list. `test_forged_strip`: an index not in the list |
| 6N | residual on ALL waves it reaches, also outside X | imported `products`, `excess`, `quadratic` | `test_residual_reaches_outside_the_trial_waves` against a dense product | no input for it. The same test shows that without the outer waves l lies above the true sum |
| 7N/8N | exactly N levels below nu: U side and nu side, F ≥ E, complete lists, matrix rounding; aK − b − shift > 0 at each wave E < K ≤ F and at K = F, shift ≥ nu | imported `block.check`. It does not test aE − b − nu > 0, which is enough but not needed. c ≥ 1 is ours (`check.Certificate`, 1 ≤ c ≤ 4): the import takes c = 0 | `test_four_bands_against_four_points` | `test_forged_count`, `test_forged_point`: nu above level N+1; level N+1 in place of level N; U below level N. `test_forged_certificate`: c = 0; F < E |
| l, ubar | l = l_rat − Nδ, ubar = Tr(Γ^−1 M_rat) + Nδ | imported `block.check`; ubar also by X-two | `test_one_band_against_the_frozen_checker`, `test_four_bands_against_four_points` | `test_cross_check` for ubar. For l none: no input reaches it |
| delta | forms for H enter for H_rat with b + δ, forms for H_rat enter for H with b_rat + δ; threshold nu + δ up, U − δ down | imported `block.check` (b, nu, U); `kinetic` returns b with δ; `strip.Point.P0` | `test_forms` | `test_forms`, `test_attained`: δ too large for (C5) |
| ratio | U ≥ every upper level at every k; one U, nu for all k (stricter than needed) | `block.check` with the U of the certificate; `check.read_row` | `test_toy_end_to_end` | `test_forged_point`: U below the level. `test_forged_results`: ubar > N U |

## 4. alpha_k: section 4, (Z12)

| Tag | Condition | Function | Holds | Forgery |
|---|---|---|---|---|
| mu' | mu' = (nu + U)/2, g = (nu − U)/2 from the U, nu of (A2), not the strip's mu | by design: `zone.alpha` takes U and nu, mu is not an argument; the strip takes the mu of the certificate and never sees mu' | `test_alpha` | no input for it. `test_forged_point` asserts that both families have the certificate's mu and that mu' differs |
| g>0 | **+** g > 0 | `zone.alpha` | `test_alpha` | `test_forged_alpha`: U = nu |
| e>=0 | **+** e = ubar − l ≥ 0; a negative e is a contradiction, not clipped | `zone.alpha`; for the two ends of (Z27) `zone.enclosure` | `test_alpha` | `test_forged_alpha`: l > ubar. `test_sides`: an empty enclosure |
| Z12 | **+** beta ≥ 0 and tau_o ≥ 0 under the root | `zone.alpha` | `test_alpha` | `test_forged_alpha`: U far below −b |
| t-4 | **+** its own t > 0, and c_w at THAT t | field `trial` of the certificate has its own t; `zone.claim` looks c_w up by t | `test_forged_weight` | same test and `test_forged_certificate`: a t without a claim; two claims for one t |
| up-4 | **+** the root rounded up | `zone.alpha` (`zone.root`, `zone.up`) | `test_sides` | by design; row up |

## 5. c_w: (Z22) to (Z24)

| Tag | Condition | Function | Holds | Forgery |
|---|---|---|---|---|
| Z24 | c_k ≤ c_w at every orbit for the claimed c_w, at the same t; one failure makes all UNKNOWN **+** | `zone.weight`; `check.read_row` for what the log gives back | `test_weight` against the frozen fcc code | `test_forged_weight`: claim 1.0001 below. `test_forged_point`. `test_forged_results`: c above the claim; c at another t |
| Z24-0 | 𝒢 has, up to sign, every G with 0 < \|G\|² < g_0; bound U_k(0)/g_0 for the rest | `zone.short` | `test_forged_weight` (hcp: 16 pairs after the forced zeros) | same test: one vector missing; one too long; a forced zero in the list |
| Z24-1 | a forced zero left out only with exact symmetry | by design: `zone.short` takes the zeros from the tested `Crystal` | `test_forged_weight` | rows Z4a, sym-W |
| Z23 | s = r − 2c − \|G\| > 0 for every G in 𝒢, and for G = 0 | `zone.weight` | `test_weight` | `test_forged_weight`: r too small; r just below 2c with an empty 𝒢, so that only G = 0 fails |
| t>0 | t > 0 | `check.Certificate`, `zone.weight`, `zone.aliasing`, `zone.alpha`, `strip.strip` | `test_weight` | `test_forged_weight`, `test_forged_box`, `test_forged_alpha`, `test_forged_strip`, `test_forged_certificate`: t = 0 |
| class | the c_w of (Z24) serves (Z12), (Z17), (S), (Z19) on the whole disk \|c\| ≤ rel/c_w: all of them only use potentials of the class 𝒲 of section 7.4 | no code: an argument of the note, which needs section 1 of this file | – | none, see "Not enforced" |

## 6. The strip: (C1) to (C7), at one k and for one family

`strip.Point` tests what does not depend on the family (C1-gram, C1-delta ≥ 0, C3, inverse), `strip.strip` the rest, for
rel = 0 and rel > 0, with exact rationals. Where *Holds* has no name it is `test_strip_against_the_operator`: random
models, the claim compared with the spectrum of the non-Hermitian matrices. In `test_attained` a level reaches the edge of
what (C5) allows: accepted at 1.0001 times the exact margin, refused on it and at 1/1.0001.

| Tag | Condition | Strict? | Holds | Forgery |
|---|---|---|---|---|
| C1-gram | Γ > 0 | > | | `test_forged_strip_point`: two equal columns |
| C1-sigma | ω > 0, 0 ≤ σ ≤ 1 | >, ≥ | | `test_forged_strip`: ω = 0; σ = 1.1; σ = −0.1 |
| C1-mu | mu < nu; **and** U < mu | > | | `test_forged_strip`: mu = nu; mu = U. `test_forged_certificate` |
| C1-delta | δ ≥ \|H − H_rat\|, enters (Z29) | ≥ | | `test_forged_strip`: δ < 0. `test_attained`: decided in δ. That δ is large enough is proven by the imported `Potential` |
| C2 | a T − b ≤ H, 0 < a < 1 | ≥ | | `test_forged_strip`: a = 1; a = 0. For the form itself: row A1 |
| C3 | ⟨q,Hq⟩ ≥ nu \|q\|², same X | ≥ | | `test_forged_strip_point`: nu proven for other columns; for one column less. For nu itself: row 7N/8N |
| C4-1 | α_1 ≥ 0 | ≥ | | `test_forged_strip`: rel = a; σ = 0 |
| C4-0 | α_0 > 0 | > | | `test_forged_strip`: σ = 1 |
| C4-K | α_0 + α_1 T_K > 0 at every wave of X; its reciprocal rounded UP to 2^−60, wave by wave, no shells | > | `test_attained_size_of_the_strip` | the sign follows from C4-1 and C4-0. `test_attained_schur`: a model that only the Schur term refuses |
| C5 | P_0(0) > 0 with −δΓ, −h²Γ, −rel X'(T+t)X | > | | `test_attained`: decided in h², in δ, in rel. `test_forged_strip`: mu too low |
| C6 | r_1' P_0(0) ± N_v ≥ 0 at every vertex | ≥ | `test_attained_size_of_the_strip`: the smallest r_1' itself | same test: divided by 1.0001 |
| C6-h | h r_1' < 1 | > | | `test_forged_strip`: = 1 exactly |
| C7-1 | r_1 P_0(v) ± N_v ≥ 0, v = η² | ≥ | `test_attained_size_of_the_strip`: the smallest r_1 itself | same test: divided by 1.0001 |
| C7-2 | r_2 P_0(v) − W_v ≥ 0 | ≥ | `test_attained_size_of_the_strip`: the smallest r_2, times 1 + 10^−12 | same test: divided by 1.0001 |
| C7-h | h r_1 + v r_2 < 1 | > | | `test_forged_strip`: = 1 exactly. `test_attained_schur`. `test_forged_results`: 1 read back from the log |
| semidef | "≥ 0" of exact matrices, singular ones accepted; the imported test is strict, so this one is ours | – | `test_definite` against exact minors | `test_definite`: indefinite ones; a matrix that is not symmetric |

The directions and what belongs to them:

| Tag | Condition | Function | Holds | Forgery |
|---|---|---|---|---|
| Z13 | the polar coordinates ε A^−1 ε' and Σ z_i ε_i with the same A | by design: D_ε is Σ z_i ε_i, A only enters T1 to T3 | `test_strip_against_the_operator` | row Z4d |
| vertex | the vertices of (C6), (C7) are those of (T1) to (T3) | by design: one tuple in a `Polytope`; one of ±v is tested only if −v is in the list | `test_polytope` | no input for it |
| T0 | the list of triples is not empty; no vertex twice or unused | `zone.Polytope` | `test_polytope` | `test_forged_polytope`: empty; a vertex twice; one in no triple; a triple of two |
| T1 | every directed edge has its reverse | `zone.Polytope` | `test_polytope` | `test_forged_polytope`: one triple missing; one reversed |
| T2 | det > 0 | `zone.Polytope` | `test_polytope` | `test_forged_polytope`: all triples reversed |
| T3 | n A n' ≤ 1 for each face | `zone.Polytope` | `test_polytope` | `test_forged_polytope`: all vertices halved; one vertex of a tight octahedron shortened by 1/1000 |
| rel | rel ≥ 0, h > 0. (a − rel > 0 is row Z17, in the strip C4-1) | `strip.strip`, `zone.box` | `test_box` | `test_forged_box`, `test_forged_strip`: rel < 0; h = 0 |
| both | both families at every orbit | `check.one_k` makes both, `check.read_row` asks for both | `test_toy_end_to_end` | `test_forged_results`: one family missing |

## 7. Box, aliasing, tails: (Z17) to (Z21)

| Tag | Condition | Function | Holds | Forgery |
|---|---|---|---|---|
| one-mu | one mu for all k and both families, U < mu < nu | by design: one field | `test_toy_end_to_end` | `test_forged_certificate`: a second mu field (tag cert); row C1-mu |
| one-eta | one η per family in R_box, S and (C7) | by design: one field each | `test_toy_end_to_end` | `test_forged_certificate`: a second η field (tag cert) |
| one-rel | one rel, t for (C5), the box, c_w and B | by design: one field each | `test_toy_end_to_end` | `test_forged_certificate`: a rel next to c_w; a rel for the energy (tag cert) |
| box-pair | the pair of (Z17) proven at every k | by design: one pair, proven at k = 0, and a < 1 carries it to all k | `test_toy_end_to_end` | rows A1, a<1 |
| Z17 | a − rel > 0, mu not below the box, the roots up **+** | `zone.box`, `check.Certificate` | `test_box` against the spectra of small matrices | `test_forged_box`: rel = a; rel > a; mu too low. `test_forged_certificate`: rel > a |
| Z18 | rel = 0 for the energy | `zone.aliasing` | `test_scaling` against the frozen fcc code; `test_aliasing_counts_the_bands` for the factor N | `test_forged_box`: rel > 0 without a c_w |
| Z19 | rel > 0 for the density | `zone.aliasing`, `check.Certificate` | `test_scaling` against the frozen fcc code; `test_aliasing_counts_the_bands` for the factor N | `test_forged_box`, `test_forged_certificate`: rel = 0 |
| eta>0 | η > 0 | `zone.lattice_sum`, `check.Certificate` | `test_lattice_sum_against_a_direct_sum` | `test_forged_box`, `test_forged_certificate`: η = 0; η < 0 |
| Z20 | r ≥ c_m; \|R\| down in e^{−η\|R\|}, e^{η(c−ρ)} up **+** | `zone.lattice_sum` | `test_lattice_sum_against_a_direct_sum` | `test_forged_box`: r < c_m |
| count-R | the list 0 < \|R\| ≤ r is complete | `zone.complete` in `zone.lattice_sum`: a second count, line by line | `test_lists` | `test_forged_lists`: a vector missing |
| count-K | the lists \|K\|² ≤ r² are complete | `zone.complete` | `test_lists` | `test_forged_lists`: a wave missing; one doubled; one wrong |
| up | τ, h, c, c_m, δ, 1/V, 1/V_r, c_w upper bounds | by design: `zone.up` at each line; it refuses a number that is not finite | `test_radii`, `test_sides` | `test_sides`: 1/0; NaN |

## 8. The mean and the enclosure (Z25) to (Z27)

| Tag | Condition | Function | Holds | Forgery |
|---|---|---|---|---|
| D-side | lower end with D from above, upper end with D from below | `zone.enclosure` takes the interval of D | `test_enclosure`, `test_ends_of_the_enclosure_are_attained` | `test_sides`: the two ends of D exchanged |
| out | (Z27) rounded outwards | by design: `zone.down`, `zone.up` | `test_enclosure` | row up |
| once | **+** each orbit exactly once in the mean, none missing, the SAME weights in l, ubar, alpha, F, rho~ | `check.mean`: one loop over the orbits of `Grid`; `check.read_row` compares k, with the types of the numbers | `test_weights_enter_every_mean` | `test_forged_results`: a result missing; one twice; two exchanged; k with `true` for 1 |
| bound | **+** a result of another certificate, rho or code version is not used, nor a line whose task, result, time or memory has another type | `check.Log`: the key and a seal in every line; such lines are counted, reported and computed again | `test_log` | `test_log`: another key; one number changed. `test_key_binds_what_was_read`. `test_log_rows_of_other_types_are_not_used` |
| fresh | **+** PROVEN only if this run computed every pair and every k-point. With results from a log the interval is given as UNKNOWN, with their number, and the exit code is 1. `--only` gives UNKNOWN and 1; a task named twice, or in two spellings, is one task | `check.main` | `test_toy_end_to_end`, `test_the_origin_of_the_results_is_printed` | `test_an_energy_from_a_log_is_not_called_proven`: every k-point changed and sealed again. `test_a_task_named_twice_is_one_task` |
| log | **+** one result per task: two lines with the right key and seal and different results for one task give no enclosure, whatever their order. The file is not changed and the lock is released. The same result twice is accepted | `check.Log.keep`, called when a log is read and before a line is written; `check.work` passes a refusal in a thread on to `main` and ends the processes | `test_no_contradiction` | `test_contradicting_log`: the second line first, in the middle, next to the true one, last. `test_contradiction_in_add`. `test_contradiction_in_a_thread`. `test_contradicting_log_on_the_command_line` |
| order | **+** N min(−b) ≤ l ≤ ubar ≤ N U, 0 ≤ F ≤ 100, \|rho~\| ≤ 2N, 0 at the forced zeros, for the numbers read back | `check.read_row` | `test_toy_end_to_end` | `test_forged_results`: l > ubar; l = −1000; ubar > N U; F < 0; F > 100; rho~ > 2N; rho~ ≠ 0 at a forced zero |

## 9. Files

| Tag | Condition | Function | Forgery |
|---|---|---|---|
| hash | the hash is that of the bytes compiled, for every module of ours that runs. `rhf1k/estimate3d.py`, which an untrusted estimate loads and the solver never calls, is replaced by an empty module | `load.Loader` | `test_loader`: a file changed after reading; a module not in the list. `test_key_binds_what_was_read` |
| cert | unknown, missing, mistyped, doubled fields refused; numbers are exact strings. Also in a result read back | `check.Certificate`, `check.read_row` | `test_forged_certificate`, `test_forged_results`, `test_an_empty_result_in_the_log` |
| – | a name from outside (file, argument, pair, message of a worker) is printed with everything unprintable escaped, so it cannot begin a line | `check.shown` | `test_names_from_outside_are_escaped`, `test_arguments_are_escaped`, `test_names_in_the_certificate_are_escaped`, `test_answers_of_a_worker_are_escaped` |
| – | the log: one writer, torn last line cut, not taken over without `--resume`, doubled names not accepted. The messages have no tag of a condition: "use --resume", "in use by another run" | `check.Log` | `test_log` |

## Not enforced

No code tests the following. Whoever uses a result has to accept them or check them elsewhere.

1. **The model.** Reduced Hartree-Fock (no exchange, no correlation), the pseudopotential, G = 0 dropped, states with the
   period of the lattice. The checker prints this, and before it the crystal, the potential and the constants that are left
   out; it cannot compare it with real helium.
2. **The mathematics of the note:** that the conditions above imply (Z27), and in particular the row "class". The tests
   compare with exact spectra of small models. That is evidence, not a proof.
3. **The imported proofs:** (6N) to (8N), δ and the tail of the hcp potential, (A1) by blocks. We test them from outside, on
   helium in the fcc and sc cells. (A1) by blocks exists for hcp only; in this stage only the smoke run used it from here. The
   hcp tail uses the covering radius √5/2, which is larger than that of the lattice, so the bound holds.
4. **A forged log.** The seal finds damage and mixed runs. It does not stop someone who computes it again: numbers read back
   are tested for range and order, not proven a second time. A false line beside the true one is refused (row "log"), a false line
   alone is not seen. So an interval with results from a log is not called PROVEN: the checker prints it as UNKNOWN, with the number of
   those results, and says that it rests on the log too (row "fresh"). It still does not find the forgery.
5. **Python, numpy, python-flint and the machine.** Their version numbers are in the key, their code is not. Our int64 sums
   are tested against overflow, the arithmetic itself is trusted.
6. **The claim for c_w, before the full run.** It is a guess until every orbit is done. One orbit above it makes the whole
   result UNKNOWN: this can waste a run, it cannot give a false bound.

## Mutations of (Z27)

Would the tests see a wrong factor? Each change was made alone in a scratch copy of `zone.py` (the last two: `crystal.py`, `zone.py`), and all of
`tests/test_rhfnband.py` (70 tests) was run. Every change is caught. "Independent" are tests whose reference is not (Z27) written again: the exact energy
of a ring of six k-points or of a one-dimensional crystal, by diagonalisation in the test's own code (`ends`: `test_ends_of_the_enclosure_are_attained`;
`tail`: `test_a_large_tail_needs_its_term`; `sampled`: `test_error_of_a_sampled_mean`; `bands`: `test_aliasing_counts_the_bands`; `integral`:
`test_known_zone_integral`). [2], [3] is N. `test_enclosure` compares with numbers worked out by hand from (Z27), at N = 2 and N = 3; `toy` is
`test_toy_end_to_end`, which writes the sum again.

| Mutation in `zone.enclosure`, `zone.aliasing` | Independent tests that fail | By hand, `test_enclosure` | Others |
|---|---|---|---|
| ⟨l⟩ for 2⟨l⟩ | ends [2, 3], tail [2, 3], sampled [2], integral [N = 1, 2] | 2, 3 | sides, toy, forged_results |
| ⟨ubar⟩ for 2⟨ubar⟩ | ends [2, 3], tail [2, 3], sampled [3], integral [N = 1, 2] | 2, 3 | sides, toy |
| A_f for 2A_f | sampled [2, 3] | 2, 3 | – |
| B for 2B | ends [2, 3] | 2, 3 | – |
| D for ½D, lower end | ends [2, 3], tail [2, 3], sampled [2] | 2, 3 | sides, toy |
| D for ½D, upper end | ends [2, 3], tail [2, 3], sampled [2, 3] | 2, 3 | sides, toy, forged_results |
| ( )² for ½( )² | ends [2, 3] | 2, 3 | toy |
| N dropped in A_f | bands | – | – |
| N dropped in B | bands (the ratio 3 only) | – | – |
| 2τ for 2Nτ | tail [2, 3] | 2, 3 | – |
| no τ term | tail [2, 3] | 2, 3 | – |
| N⟨l⟩ for 2⟨l⟩ | ends [3], tail [3], sampled [3], integral [N = 1] | 3 | toy, forged_results |
| N⟨ubar⟩ for 2⟨ubar⟩ | ends [3], tail [3], sampled [3], integral [N = 1] | 3 | toy |
| 2N A_f for 2A_f | sampled [2, 3], integral [N = 2] | 2, 3 | – |
| N²τ for 2Nτ | tail [3] | 3 | – |
| *x → −x not asked for* | `test_forged_inversion` | | |
| *s > 0 tested only for G ≠ 0* | `test_forged_weight` | | |

- N⟨l⟩, N⟨ubar⟩ and N²τ are invisible at N = 2, where N = 2. Only the N = 3 (and N = 1) cases see them.
- `bands`: at N = 1 and N = 3 with equal input, A_f and B stand in the ratio 3, up to the outward rounding. For A_f the test also has a case in
  which A_f without its N is smaller than the true error: 200 copies of one band. With few bands the bound (Z18) is far larger than the error, so no
  small model can miss an N there. For B only the ratio is tested.
