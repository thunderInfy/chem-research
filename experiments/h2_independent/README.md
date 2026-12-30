# The well depth of H2, derived and computed a second time

A language model of another family got the statements behind [`h2-well-depth.md`](../../notes/h2-well-depth.md) and nothing else of ours. It wrote its own proofs and computed its own interval with its own programs:

    0.174473950949 ≤ D_e ≤ 0.174699245288 hartree

This is **its** interval, computed independently. It is not our claim, and no one but us has looked at its programs; we ran them, but did not check them line by line.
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
