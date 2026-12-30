# The well depth of H2, derived and computed a second time

A language model of another family got the statements behind [`h2-well-depth.md`](../../notes/h2-well-depth.md) and nothing else of ours. It wrote its own proofs and computed its own interval with its own programs:

    0.174473950949 ≤ D_e ≤ 0.174699245288 hartree

This is **its** interval, computed independently. It is not our claim. We ran its programs, but did not check them line by line. Another model read them, tried to refute the interval and found no error: see [below](#a-reading-of-the-programs).
The comparison with our values, and what it does and does not show, is in [section 7 of the note](../../notes/h2-well-depth.md#7-an-independent-derivation).

## Who and how

gpt-6.3-astra at high effort, in the Codex command line program 0.177.3, on 30 December 2026, 15:12 to 15:31 UTC. It worked in a closed folder that held only numpy 2.5.5, scipy 1.18.1 and python-flint 0.9.0. Web search was off, and the log shows no use of the network.

**What it did not see:** our proofs, our programs, our certificates and our numbers. It was told so: "You get the mathematical statements and no proofs, no code and none of our numbers. That is on purpose: we want a derivation that does not follow ours."

**What it was given**, word for word:

> Setting: H2, fixed protons at distance R, hartree and bohr, no relativity. H(R) = -(Lap1+Lap2)/2 - sum over electrons i and nuclei A, B of 1/r_iA + 1/r_iB, + 1/r12 + 1/R, on L2(R^6). E0(R) = inf spec H(R). D_e = -1 - inf over R > 0 of E0(R). e(R) = electronic ground energy of H2+ (without 1/R). E(He) = ground energy of helium.
>
> S1. R^2 E0(R) is concave on (0, inf). Also with 1/r12 replaced by s/r12, 0 < s <= 1.
>
> S2. If L1 <= E0(R1), L2 <= E0(R2), then on [R1, R2] R^2 E0(R) is at least the line through (Ri, Ri^2 Li). What is the minimum of the resulting bound on E0 in every case of signs? May the line be used outside [R1, R2]?
>
> S3. E0(R) >= E(He) + 1/R for every R > 0.
>
> S4. The infimum over functions symmetric under exchange and under inversion of both electrons at the midpoint equals the infimum over all of H1, attained or not.
>
> S5. Let S be that symmetry class, H_s = H0 + s/r12, H0 the Hamiltonian without 1/r12 (1/R included), 0 < s <= 1. Let H0 >= e0, rho a lower bound for the second min-max value of H0 in S, u in S a unit vector in the domain, E_s = <u,H_s u>, tau = integral of r12 |(H_s-E_s)u|^2, finite, a = E_s - e0, v = rho - e0, 0 < a < v. Then E0(R) >= e0 + a^2 (v-a) / (a(v-a) + v tau/s).
>
> S6. If g and o are lower bounds of the lowest even and the lowest odd electronic level of H2+ at this R, then e0 = 2g + 1/R and rho = 1/R + min(g - 1/2, 2o) are allowed in S5. State what you need to know about the H2+ spectrum for this, and whether it holds for EVERY R > 0. This is the step where we would look first for an error: count the two-electron product states in S below rho, with multiplicity, and the essential spectrum.
>
> S7. E0(R) >= 2e(R) + 1/R.
>
> S8. For 0 < w < R/2: e(R) >= -1/2 - 1/(R/2 - w) - pi^2/(32 w^2).
>
> S9. Lower bounds at finitely many R1 < ... < Rn, S2 between them, S3 below R1, and S8 with S7 above Rn give a lower bound for E0 on the whole half line. No R is left out.

For each it was asked for a full proof, a counterexample or the missing hypothesis. Then it was to compute with its own code: the H2+ levels at R = 1.4, 1.45 and 1.6; at the same R a trial function with r12 ("e.g. James-Coolidge type"), its energy, τ and the bound of S5; the chords; and an interval for D_e.
It chose all other distances. The three were ours, and so was the hint at the kind of basis.

## Files

- `reading.md`: its text, unchanged. The only thing left out is the code at the end of its appendix, five blocks, because they are the five programs here. (The whole text has 738 lines, sha256 `5d2bc0e5114b5a0ff53ef124adf827431ec86650d1c327f571aca51a609101f1`.)
- `calc.py`, `ion.py`, `far.py`, `grid.py`, `second.py`: its programs, unchanged. Do not repair or tidy them; a test compares their hashes.
- `rerun/`: what they printed when we ran them.
- `ours.py`, `ours.json`: written by us. Our bounds for H2 and H2+ at the distances that both have, from our certificates.
- `reading-of-the-programs.md`: the verdict of the reader, unchanged. `savec.py`, `mytau.py`, `myion.py`, `myfar.py`, `chord_check.py`: the reader's programs, unchanged. `rerun_reader/`: what they printed when we ran them. Left out: two short tests of how python-flint behaves and of the moments with other parameters, a script that only starts the programs in the reader's folder, and `coef.json`, which `savec.py` writes.

## Run

In an empty directory, with `P` the path of this folder and Python from our locked environment (python-flint 0.9.0, numpy 2.5.5, scipy 1.18.1, CPython 3.12.15). Do not switch off assertions (`-O`): the proof needs them.

    export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
    python $P/calc.py radial              # writes cache2.0_448
    python $P/calc.py gram                # writes g162.npz
    python $P/grid.py 0 > A
    python $P/grid.py 8 > B
    python $P/grid.py rest > C
    python $P/grid.py report A B C > report
    python $P/second.py > check           # floats, a comparison only
    python $P/far.py 3 4 5 6 > far.out    # not in its list; the bound of its section "A further point bound"

    uv run python experiments/h2_independent/ours.py     # from the root of the repository; ours, a few minutes

## Our rerun, 30 December 2026

**No number differs.** `A`, `B`, `C`, `report`, `check` and the two files of integrals are byte for byte those of the first run. That is the same program with the same versions of the packages, so it shows that the result can be repeated, and nothing about its truth.

| step | wall s | CPU s (user) | memory, MB |
|---|---|---|---|
| `calc.py radial` | 9.1 | 7.4 | 50 |
| `calc.py gram` | 11.1 | 9.7 | 291 |
| `grid.py 0` | 7.6 | 5.6 | 146 |
| `grid.py 8` | 7.5 | 5.6 | 146 |
| `grid.py rest` | 2.0 | 0.9 | 87 |
| `grid.py report` | 0.6 | 0.5 | 87 |
| `second.py` | 2.8 | 1.8 | 161 |
| `far.py` | 0.9 | 0.7 | 88 |

Its three intervals have the same lower end, 0.174473950949:

| distances | upper end | width, mHa |
|---|---|---|
| first list | 0.174940545633 | 0.467 |
| and 1.49 | 0.174845364152 | 0.371 |
| and 1.418 | 0.174699245288 | 0.225 |

## A reading of the programs

On 30 December 2026, 17:29 to 17:42 UTC, a Claude model (claude-opus-5-6, medium effort) read the text and the five programs and tried to refute the interval. It worked in a closed folder without web access. It had the text, the programs and their output, and none of our own programs. Its verdict, unchanged, is [`reading-of-the-programs.md`](reading-of-the-programs.md).

**It found no error** in the programs, the proofs or the direction of any rounding. From an empty cache it got `A`, `B`, `C`, `report` and `check` again, byte for byte. Its own numbers have no error bound: they are a test, not a second proof. They say nothing about our programs.

**Its own programs.** `mytau.py` takes only the trial coefficients from `calc.py`. The integral over the angle is written with elliptic integrals, the other four are done with Gauss points; there is no Neumann series and no recursion of moments. `myion.py` finds the H2+ levels by shooting, `myfar.py` the quantities of `far.py` by a small variational calculation, `chord_check.py` the chords in fractions.

In a directory where `calc.py radial` and `calc.py gram` have run, with the same variables as above:

    python $P/savec.py                               # writes coef.json, the trial coefficients
    python $P/mytau.py 1400 36 44 52 > mytau.out     # 1000 R, then the orders
    python $P/mytau.py 1375 52 >> mytau.out
    python $P/mytau.py 2400 44 >> mytau.out
    python $P/myion.py 7/5 11/8 14/5 > myion.out
    python $P/myfar.py > myfar.out
    python $P/chord_check.py $P/rerun/A $P/rerun/B $P/rerun/C > chord_check.out

Our rerun, the same day, on a busy machine; the output is in `rerun_reader/`:

| step | wall s | CPU s (user) | memory, MB |
|---|---|---|---|
| `calc.py radial` | 11.9 | 7.5 | 52 |
| `calc.py gram` | 13.1 | 9.1 | 291 |
| `savec.py` | 0.9 | 0.6 | 77 |
| `mytau.py`, R = 1.4, orders 36, 44, 52 | 57.2 | 32.0 | 462 |
| `mytau.py`, R = 1.375, order 52 | 39.6 | 18.5 | 461 |
| `mytau.py`, R = 2.4, order 44 | 14.2 | 10.5 | 307 |
| `myion.py`, three distances | 141.7 | 65.7 | 29 |
| `myfar.py` | 0.9 | 0.4 | 56 |
| `chord_check.py` | 0.1 | 0.0 | 13 |

**No difference from the tables of the verdict**: all digits printed there come out again. `mytau.py` runs each order with two maps of the corners (its third column, 2 or 3), and the verdict shows the second. The differences from the values that `grid.py` prints, the larger one of the two maps:

| R | order | norm | E | τ | τ, relative |
|---|---|---|---|---|---|
| 1.4 | 36 | 9.9·10⁻¹² | 8.5·10⁻¹¹ | 3.2·10⁻¹⁰ | 1.3·10⁻⁵ |
| 1.4 | 44 | 8.3·10⁻¹⁴ | 3.3·10⁻¹³ | 1.4·10⁻¹² | 5.5·10⁻⁸ |
| 1.4 | 52 | 5.1·10⁻¹⁵ | 1.6·10⁻¹⁴ | 1.1·10⁻¹⁵ | 4.5·10⁻¹¹ |
| 1.375 | 52 | 5.1·10⁻¹⁵ | 1.4·10⁻¹⁴ | 1.2·10⁻¹⁵ | 5.0·10⁻¹¹ |
| 2.4 | 44 | 1.4·10⁻¹² | 2.4·10⁻¹² | 5.5·10⁻¹² | 4.9·10⁻⁸ |

At 2.4 the relative difference in τ is about that at 1.4 with the same order, which points to the quadrature. Order 52 was not run there.
The H2+ levels at 1.4 and 1.375 lie between the bounds that `grid.py` prints, which are at most 5·10⁻¹⁷ apart. No output has the levels at 2.8; we ran `ion.py` there, and they fit in the same way. The chords and the three upper ends come out the same. The bound of `far.py` comes out at most 1.7·10⁻⁹ higher at its five distances, because `myfar.py` leaves out the small term d₀/r∗.

**What it criticises in the text and the programs.** None of it changes a digit. We left the originals as they are.

1. The text has the proofs of S1 to S9, but not the statements. H_s, e₀, a, v, ρ and the range of s are not defined there. They are above, under "What it was given".
2. `second.py` is called an independent quadrature. That is too strong: it takes the basis, the exchange, the optimisation and the polynomial algebra from `calc.py`, and only the integrals are done anew. It is also coarse: at its best order τ is off by 0.47 % and E by 1.1·10⁻⁶. The text does not mention the results at order 16.
3. The two ends, R < 0.35 and R > 40, are only in the text, in no program. The reader checked them by hand and in fractions.
4. Two remarks have no program and no output: the test of degree five with about 1.84·10⁻⁴, and the larger errors of equal grids that are not split. Neither is used in the proof.
5. "Save the five Python blocks": there are none in `reading.md`, because we took them out; they are the program files. `rerun/far.out` comes from a command that its list does not have; it is in ours.
6. "Proven" means: given that FLINT, python-flint and the compiled libraries are right. The text says this only later. The assertions are part of the proof, so `-O` would void it. A wrong file in the cache would be trusted: start in an empty directory.

**Not checked by the reader:** the source code of FLINT and python-flint; E and τ by its own route at the other 13 of the 16 distances with S5; g and o to many digits at other distances than the three; the double radial moments by a method outside `calc.py`. It read the proofs by hand.
