# Nine more H2 vectors, computed a second time without our values

A language model of another family computed ⟨u,u⟩, E_s, τ, the two H2+ levels g and o, and the bound L for nine of the certificates behind [`h2-well-depth.md`](../../notes/h2-well-depth.md): R = 0.9, 1.2, 1.3, 1.35, 1.6 and 2 with s = 1, and R = 4, 5 and 6 with s = 11/20, 7/25 and 7/50. It did not know our values. All 45 numbers lie inside the enclosures of our checkers, and none of its nine L is below our bound.
Its numbers are **estimates** with convergence tests, not enclosures. The table, and what this check does not cover, is in [section 6 of the note](../../notes/h2-well-depth.md#6-tests-and-limits). The first four vectors are in [`h2_vectors_blind/`](../h2_vectors_blind/README.md).

    uv run python experiments/h2_vectors_blind_2/compare.py            # from stored numbers, 1 s; exit code 1 on a mismatch
    uv run python experiments/h2_vectors_blind_2/compare.py --ours     # runs our checkers on the nine certificates first, minutes

## Who and how

gpt-6.3-astra at high effort, in the Codex command line program 0.177.3, on 30 December 2026, 20:34 to 20:45 UTC. It worked in a closed folder with numpy, scipy and python-flint. Web search was off, and the log shows no path outside the folder.

- **It got** the nine certificates, that is, the vectors, and the definitions of u, H_s, E_s, τ, g, o, e₀, ρ and L. The formula for L was given; it did not derive it.
- **It did not get** our values, our programs or our notes.

## Files

- `reading.md`: its text, unchanged. Only the code of the five blocks in its appendix is left out, because these are the five programs here; their headings are still there. (The whole text has 704 lines, sha256 `c1b1b06535ca7d4fc8231b5e90daeffc76c5cc0f3ffa236790b1d8c2e6302762`.)
- `main.py` (the integrals), `levels.py` (H2+), `results.py` (L and the table), `points.py` (Hu by finite differences, R = 4 and 1.2), `second.py` (E_s and τ at R = 5 by another route): its programs, unchanged. Do not repair or tidy them; a test compares their hashes.
- `rerun/values`, `levels`, `results`, `points`, `second`: what they printed when we ran them.
- `compare.py`, `ours.json`: written by us. The comparison, and our enclosures for the same nine certificates.
- `loose_tau.py`, `division.py`, `rerun/loose_tau`, `rerun/division`: written by us. Why our own bound at R = 0.9 is 2·10⁻⁶ Ha too low; see below.

## Run its programs

In an empty directory, with `P` the path of this folder, `C` that of `src/chemcert/twoel/certificates`, and Python from our locked environment (python-flint 0.9.0, numpy 2.5.5, scipy 1.18.1, CPython 3.12.15). The programs look for the certificates under the same relative path as in our repository, and `results.py` reads the files `values` and `levels`.

    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    mkdir -p src/chemcert/twoel/certificates
    cp $C/h2-depth-R*.json src/chemcert/twoel/certificates
    python $P/main.py > values            # these two matter
    python $P/levels.py > levels
    python $P/results.py > results
    python $P/points.py > points
    python $P/second.py > second

and then, from the root of the repository, `compare.py` with the path of that directory.

| program | wall s | CPU s (user) | memory, MB |
|---|---|---|---|
| `main.py` | 42.5 | 41.6 | 63 |
| `levels.py` | 7.7 | 7.5 | 91 |
| `results.py` | 0.1 | 0.1 | 28 |
| `points.py` | 2.5 | 2.4 | 31 |
| `second.py` | 41.7 | 21.0 | 102 |

This is our rerun of 30 and 31 December 2026, on a busy machine. It gives the numbers in the first table of its text, digit for digit. The output of `results.py`, `points.py` and `second.py` is also that in the log of the session, but for the column of times.

## What `compare.py` asks

All in exact fractions.

1. Its ⟨u,u⟩, E_s, τ, g and o lie inside our enclosures. We take them from the output of its programs, which has 60 digits and more. The table in its text has 17, and our enclosures of ⟨u,u⟩ and E_s are 10⁻²⁰ wide, so a rounded value can lie outside.
2. Its L lies in the interval that our enclosures of E_s, τ, g and o give. L falls when τ grows and rises with g and o, so the two ends come from the ends of the enclosures. L is computed here from its numbers with the formula it was given.
3. Our printed bound is not above the lower end of that interval, and less than 10⁻⁹ below it, which is the rounding to nine decimals. At R = 0.9 we allow 6·10⁻⁹, for the reason below.
4. The first table of its text has the rounded values of the rerun, and `ours.json` belongs to the committed certificates.

The rule for the first four vectors, "its L is less than 10⁻⁹ above ours", fails at R = 0.9 and 6. In both cases the cause is the width of our own enclosures:

| R | its L − our bound | from our τ | from our g | from our o | rounding and division |
|---|---|---|---|---|---|
| 0.9 | 2.07·10⁻⁶ | 2.06·10⁻⁶ | 1·10⁻¹⁰ | 0 | 5.5·10⁻⁹ |
| 6 | 2.45·10⁻⁹ | 3·10⁻¹⁹ | 1.79·10⁻⁹ | 2.2·10⁻¹⁰ | 4.4·10⁻¹⁰ |

**R = 6.** Our enclosure of g is 3.3·10⁻⁹ wide, and its g is near the upper end. L uses e₀ = 2g + 1/R.

**R = 0.9.** Our τ is only known to lie in [1.36998·10⁻⁵, 1.44967·10⁻⁵]. At the other distances it is known to 10⁻²⁰. `h2_check.py` ends its quadrature at x₁ = 1 + exp(5) and bounds the rest (`ends`). For the integral of r (Hu)² this bound is 3.2·10⁻⁴ at R = 0.9, where the exponent of the vector is only 18/25, and 6·10⁻³⁶ at R = 1.2, where it is 24/25. `loose_tau.py` changes that end in its own process:

| R | end of the quadrature | bits | τ | L ≥ |
|---|---|---|---|---|
| 0.9 | 1 + exp(5) | 256 | 1.36998·10⁻⁵ to 1.44967·10⁻⁵ | −1.0837175880 |
| 0.9 | 1 + exp(5) | 384 | the same digits | the same |
| 0.9 | 1 + exp(6) | 256 | 1.409822895354537·10⁻⁵, to 10⁻²⁰ | −1.0837155200 |

So it is not rounding. With exp(6) the bound is the blind L, −1.08371551943, rounded down. Our bound −1.083717588 is true, but 2·10⁻⁶ Ha lower than this vector allows. We keep it.
A part of this, 5.2·10⁻⁹, is lost in one division: FLINT uses coarser bounds when the divisor has a relative half width above about 10⁻⁶ (`division.py`; more bits do not help). This too only lowers the bound.
