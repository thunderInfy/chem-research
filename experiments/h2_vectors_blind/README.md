# Four H2 vectors, computed a second time without our values

A language model of another family computed ⟨u,u⟩, E, τ, the two H2+ levels g and o, and the bound L for four of the certificates behind [`h2-well-depth.md`](../../notes/h2-well-depth.md): R = 1.375, 1.4, 1.425 and 1.5. It did not know our values. All 20 numbers lie inside the enclosures of our checkers, and its four L, rounded down to nine decimals, are our bounds.
The table, and what this check does not cover, is in [section 6 of the note](../../notes/h2-well-depth.md#6-tests-and-limits). Nine more vectors are in [`h2_vectors_blind_2/`](../h2_vectors_blind_2/README.md).

    uv run python experiments/h2_vectors_blind/compare.py            # from stored numbers, 1 s; exit code 1 on a mismatch
    uv run python experiments/h2_vectors_blind/compare.py --ours     # runs our checkers on the four certificates first, minutes

## Who and how

gpt-6.3-astra at high effort, in the Codex command line program 0.177.3, on 30 December 2026, 17:20 to 17:29 UTC. It worked in a closed folder with numpy, scipy and python-flint. Web search was off, and the log shows no use of the network and no path outside the folder.

- **It got** the four certificates, that is, the vectors, and the definitions of u, H, E, τ, g, o, e₀, ρ, α, v and L. The formula for L and the chord inequality were given too; it did not derive them.
- **It did not get** our values, our programs or our notes. It was told so: "You do not get our values, our program or our notes. That is on purpose: we compare afterwards."

## Files

- `reading.md`: its text, unchanged. Only the code of the five blocks in its appendix is left out, because these are the five programs here; their headings are still there. (The whole text has 710 lines, sha256 `d780c6673c4cb8393894964e026c1a0178e745a192c34c17accf49ddeb1d7842`.)
- `solve.py` (the integrals), `ion.py` (H2+), `report.py` (the main program), `cross.py` (⟨u,u⟩ and E at 1.4 by another route), `fd.py` (Hu by finite differences): its programs, unchanged. Do not repair or tidy them; a test compares their hashes.
- `rerun/`: what they printed when we ran them.
- `compare.py`, `ours.json`: written by us. The comparison, and our enclosures for the same four certificates.

## Run its programs

In an empty directory, with `P` the path of this folder, `C` that of `src/chemcert/twoel/certificates`, and Python from our locked environment (python-flint 0.9.0, numpy 2.5.5, scipy 1.18.1, CPython 3.12.15). The shell block in its text is for its own folder; it is not needed here.

    export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
    cp $C/h2-depth-R1.375.json $C/h2-depth-R1.4.json $C/h2-depth-R1.425.json $C/h2-depth-R1.5.json .
    python $P/report.py > report          # the one that matters
    python $P/ion.py > ion
    python $P/cross.py > cross
    python $P/fd.py > fd

and then, from the root of the repository, `compare.py` with the path of the new `report`.

| program | wall s | CPU s (user) | memory, MB |
|---|---|---|---|
| `report.py` | 55.8 | 43.5 | 58 |
| `ion.py` | 0.8 | 0.6 | 31 |
| `cross.py` | 1.9 | 1.5 | 40 |
| `fd.py` | 1.5 | 1.1 | 31 |

This is our rerun of 30 December 2026, on a busy machine. It gives the numbers in the first table of its text, digit for digit.

## What `compare.py` asks

1. Its balls for ⟨u,u⟩, E and τ lie inside our enclosures. Ours are printed to 20 decimals, so they are 10⁻²⁰ wide, and a smaller error would not be seen. τ is about 5·10⁻⁶, so for τ that is 15 digits.
2. Its balls for g and o lie inside ours, which are wider: at most 1.2·10⁻⁸ for g and 4·10⁻⁷ for o.
3. Its L is not below ours and less than 10⁻⁹ above. It should be a little above, because it uses g itself where we use a lower bound of g. It is above by 3 to 5·10⁻¹⁰, which includes our rounding.
4. The first table of its text has the rounded values of the rerun, and `ours.json` belongs to the committed certificates.
