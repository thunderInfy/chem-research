# Float estimates for He and H2

Scripts behind [`notes/two-electron-scoping.md`](../../notes/two-electron-scoping.md). They estimate; they prove nothing. Hartree units, fixed nuclei.

| script | what it prints | time |
|---|---|---|
| `he.py` | He, Hylleraas functions, 3 to 70 of them: upper bound, variance, Temple and Lehmann-Maehly lower bounds, condition of the overlap matrix | 10 s |
| `h2plus.py` | the levels of H2+ at R = 1.4 bohr from which the a priori bound for H2 is made | 10 s |
| `h2.py [omega ...]` | H2 at R = 1.4 bohr, James-Coolidge functions, 9 to 78 of them: upper bound, variance and two lower bounds, by quasi-Monte Carlo sampling, with standard errors | 35 s |
| `h2_integral.py` | the hardest kind of H2 integral by FLINT's rigorous quadrature, compared with sampling, and the CPU time that a full set would take | 1 to 2 min |

Run with `uv run python experiments/twoel/<script>`. All use one process. The tests are in `tests/test_twoel.py`.

Reference values, used for comparison only (in `he.py` also to pick the eigenvalue and assert that the bounds enclose it, in `h2.py` as the start of an iteration):

- He, −2.90372437703411959831: agrees with the bounds in Nakashima and Nakatsuji, Phys. Rev. Lett. 101, 240406 (2008), https://qcri.or.jp/lab/wp-content/uploads/2011/07/p358.pdf (read December 2026).
- He 2¹S ≥ −2.1655: Bazley, Phys. Rev. 120, 144 (1960), abstract.
- H2 at R = 1.4, −1.174475714220: Sims and Hagstrom, J. Chem. Phys. 124, 094101 (2006), abstract.
- H2+ at R = 2, −1.1026342144949: arXiv:2107.01228.
