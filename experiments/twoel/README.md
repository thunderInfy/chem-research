# Energy bounds for He, H2+, H2, HeH2+ and HeH+: estimates and checkers

Scripts behind [`notes/two-electron-scoping.md`](../../notes/two-electron-scoping.md). The scripts in the first table estimate; they prove nothing. The checkers in the second table prove (corrected 2026-12-30).
`h2_neumann.py` belongs to [`notes/h2-integrals.md`](../../notes/h2-integrals.md): its numbers are enclosures provided the code is right, but it is not a checker. Hartree units, fixed nuclei.

| script | what it prints | time |
|---|---|---|
| `he.py` | He, Hylleraas functions, 3 to 70 of them: upper bound, variance, Temple and Lehmann-Maehly lower bounds, condition of the overlap matrix | 10 s |
| `h2plus.py` | the levels of H2+ at R = 1.4 bohr from which the a priori bound for H2 is made | 10 s |
| `h2.py [omega ...]` | H2 at R = 1.4 bohr, James-Coolidge functions, 9 to 78 of them: upper bound, variance and two lower bounds, by quasi-Monte Carlo sampling, with standard errors | 35 s |
| `h2_integral.py` | the hardest kind of H2 integral by FLINT's rigorous quadrature, compared with sampling, and the CPU time that a full set would take | 1 to 2 min |
| `h2_neumann.py experiments/twoel/vectors/h2-omega3.json` | H2 at R = 1.4 bohr, one fixed rational trial vector: J = norm/(4π²h⁶) (corrected 2026-12-30: not the norm), energy and the r12-weighted residual as enclosures, from five one-dimensional integrals | 4 to 7 CPU s per vector |
| `h2_singles.py` | 52 single H2 integrals of every kind (cos(mφ)/r12 for m = 0 to 3, r12 to the powers 0 to 4), by `h2_neumann.py` and by sampling | not measured |
| `h2_vectors.py make\|sample\|more [omega ...]` | `make` fits the trial vectors as `h2.py` does and rounds them to 12 decimals; `sample` and `more` compute the same three quantities by sampling, with 16 sets of 2^16 and 16 other sets of 2^18 points | not measured |
| `heh_one.py` | one electron and charges 2, 1 (HeH2+) at two distances: the two lowest levels, float lower bounds, e₀ and ρ for HeH+ | below 1 min |
| `heh_two.py check\|exact\|sample ...` | HeH+ at R = 73/50, 13 to 416 functions: energy, r12-weighted residual and width of the interval; `check` compares with H2 and with 1/r12 switched off | 10 to 90 CPU s per size |
| `heh2plus_find.py 2 1 73/50 OUT.json` | searches the certificate for `heh2plus_check`, for any two charges and R; not trusted | about 1 min |
| `hehp_find.py 7 HEH2PLUS.json OUT.json` | searches the certificate for `hehp_check`: 416 functions for omega = 7, around the given HeH2+ certificate; not trusted | 50 CPU s |
| `hehp_sample.py CERTIFICATE LOG2N SETS` | E and the r12-weighted residual of the vector in such a certificate, by sampling, with standard errors | 4 CPU s for 15 4 |

`heh_one.py` and `heh_two.py` belong to [`notes/hehp-scoping.md`](../../notes/hehp-scoping.md): floats, no proof.

`vectors/h2-omega{2,3,4,5}.json` are the trial vectors made by `h2_vectors.py`, with 9, 20, 42 and 78 functions: the exponent a and the terms (m, n, j, k, p) with exact decimal coefficients.

The trusted checkers and their certificates are in [`src/chemcert/twoel`](../../src/chemcert/twoel), so that they are part of the installed package.

| trusted checker | what it proves | note |
|---|---|---|
| `he_check` with `he-2.json` or `he-3.json` | an interval for the ground state of He or Li+ | [`two-electron-helium.md`](../../notes/two-electron-helium.md) |
| `h2plus_check` with `h2plus-R1.4.json` or `h2plus-R2.0.json` | the lowest even and odd level of H2+, and from them e₀ and ρ for H2 | [`h2plus-exact.md`](../../notes/h2plus-exact.md) |
| `h2_check` with `h2-depth-R1.4.json` | the interval that we quote for the ground state of H2 at R = 7/5, both ends, in about 17 CPU s; with the earlier `h2-R1.4.json` a wider one, in about 15 CPU s; uses `h2plus_check` | [`h2-exact.md`](../../notes/h2-exact.md) |
| `h2_depth_check` with `h2-depth.json` | an interval for the well depth D_e of H2 with fixed nuclei, and one for the distances where the energy is lowest ([`h2-bond-length.md`](../../notes/h2-bond-length.md)), from certificates at 19 distances and the helium atom; 4 to 6 CPU min in several processes; uses `h2_check`, `h2plus_check` and `he_check` | [`h2-well-depth.md`](../../notes/h2-well-depth.md) |
| `heh2plus_check` with `heh2plus-R1.46.json` | the two lowest levels of HeH2+ at R = 73/50, and from them e₀ and ρ for HeH+; uses parts of `h2plus_check` | [`heh2plus-exact.md`](../../notes/heh2plus-exact.md) |
| `hehp_check` with `hehp-R1.46.json`, and `he-2.json` for the reaction | an interval for the ground state of HeH+ at R = 73/50, and for He + H+ -> HeH+ at that R (not the proton affinity), in about 32 CPU s; uses the other four | [`hehp-exact.md`](../../notes/hehp-exact.md) |

Exit codes of the checkers: 0 proven, 1 UNKNOWN, 2 refused, 3 internal error.
`h2-R1.4.json` holds the vector of `vectors/h2-omega5.json` and the H2+ certificate; `h2_find.py` puts them together. The files `h2-depth-R*.json` and `h2plus-depth-R*.json` come from `experiments/h2_depth/find.py`.

Run a checker with `uv run python -m chemcert.twoel.he_check src/chemcert/twoel/certificates/he-2.json` (for H2: `chemcert.twoel.h2_check` and `h2-depth-R1.4.json`), and a program of this folder with `uv run python experiments/twoel/<script>`. All but `h2_depth_check` use one process. The tests are in `tests/test_twoel.py`; those of the checkers in `tests/test_he_check.py`, `test_h2plus_check.py`, `test_h2_check.py`, `test_h2_depth_check.py`, `test_heh2plus_check.py` and `test_hehp_check.py`.

Reference values, used for comparison only (in `he.py` also to pick the eigenvalue and assert that the bounds enclose it, in `h2.py` as the start of an iteration):

- He, −2.90372437703411959831: agrees with the bounds in Nakashima and Nakatsuji, Phys. Rev. Lett. 101, 240406 (2008), https://qcri.or.jp/lab/wp-content/uploads/2011/07/p358.pdf (read December 2026).
- He 2¹S ≥ −2.1655: Bazley, Phys. Rev. 120, 144 (1960), abstract.
- H2 at R = 1.4, −1.174475714220: Sims and Hagstrom, J. Chem. Phys. 124, 094101 (2006), abstract.
- H2+ at R = 2, −1.1026342144949: arXiv:2107.01228.
