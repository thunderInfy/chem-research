# The operator of the gap route, against a program written from the definition

An error in the operator of [`experiments/gaproute`](../gaproute/README.md) (a constant of V, a factor of the Hartree term) passes its checker
unseen. So a language model of another family wrote the potential V_G, the Coulomb factor and a bound for the tail of V a second time, from
the written definition and without our code. `compare.py` compares the two at every reciprocal vector that the full certificates use.
**Everything agrees** [tested]. This is a comparison of two programs, not a proof.

    uv run python experiments/gaproute_operator/compare.py            # both crystals, 1 to 2 minutes; exit code 1 on a disagreement
    uv run python experiments/gaproute_operator/compare.py --faults   # changed copies in memory; exit code 1 if one is not reported
    uv run python experiments/gaproute_operator/operator_from_definition.py       # the second program's own tests

## The second program

`operator_from_definition.py`: gpt-6.3-astra, high effort, in a closed folder, 31 December 2026, 15:25 to 15:31 UTC, web search off.

- **It got** the list of functions to write and one file: the text of (C) from our `theorems.md`, constants included, and the settings of the two
  crystals with their cell volumes.
- **It did not get** `core.py`, `check.py`, the rest of our notes, or any coefficient or tail that we computed. The log of the session names no path outside the folder.

The file is unchanged, and `operator_from_definition.py.clean.json` holds its hash; `compare.py` refuses another file. Do not repair or tidy it.

It has two kinds of arithmetic, python-flint and integer intervals of its own. The session had no python-flint, so that path had not run before.
Both pass the program's own tests here: "All self-tests passed.", once after "Integer intervals at 192 bits passed rational arithmetic, sqrt, pi
and exp checks" and once after "Using python-flint at 192 bits". `compare.py` uses the integer intervals, with python-flint blocked for this
module only, and `core.py` on FLINT at 128 bits. The ends of all intervals are compared as exact fractions.

## The Coulomb factor

`coulomb` in `core.py` is 8π/(Ω|G|²). By definition (C) of [`theorems.md`](../../notes/theorems.md), D(f,f) = (8π/Ω) Σ_{G≠0} |f_G|²/|G|², and the
Hartree potential of a density σ has the coefficients (8π/Ω) σ_G/|G|². So the same number h_G is the weight in ‖f‖_h² = D(f,f) and the factor in
v_G = V_G + h_G s_G, and `core.py` uses it for both. The second program's `coulomb` is the weight of |f_G|² in D. Its author was not told what our
h is and says so. The two are the same quantity by (C); no factor was put in to make them agree.

## What was compared

Run of 31 December 2026, with `core.py` as on main (it is not changed here). N is the integer norm of `core.py`, proportional to |G|².

| | fcc | hcp |
|---|---|---|
| v is used up to N = (\|G\| ≤ 40) | 2219 | 26632 |
| V is used up to N = (\|G\| about 56, the finite part of the tail) | 4294 | 51519 |
| the Coulomb factor is used up to N = (\|G\| about 74 and 72) | 7584 | 86276 |
| vectors G ≠ 0 for V | 294,716 | 589,344 |
| vectors G ≠ 0 for the Coulomb factor | 691,522 | 1,276,970 |
| different N, for V and for the Coulomb factor | 1433, 2530 | 5870, 9887 |
| vectors where V is exactly 0 in the second program | 0 | 98,260 |
| largest width of V, `core.py` and second program | 2.3e-38, 1.1e-57 | 2.2e-38, 1.1e-57 |
| largest width of the Coulomb factor | 8.0e-39, 4.2e-58 | 1.4e-38, 8.4e-58 |
| digits in common at the worst vector, V and Coulomb factor | 35.4, 37.1 | 35.5, 37.2 |
| integers v of the certificate compared | 109,842 | 218,952 |
| largest \|v − (V + h s)\|, in units of 2⁻⁵⁶ (at most 0.5) | 0.499979 | 0.499997 |

- **Vectors:** the two sets are equal, and so are the norms |G|²/π², as fractions.
- **V and the Coulomb factor:** the intervals overlap everywhere, the zeros of the hcp structure factor included.
- **Classes:** both programs compute V_G and h_G from the norm and an index of the structure factor only; this is our reading of the two. Each vector is
  put into its class (norm and index, in both programs) in exact integers, one by one. The intervals are compared once per class, at its first vector.
- **v:** the last two rows use V and h of the second program and the s of the certificate.

**The tail.** The bound for Σ|V_G| over the vectors beyond the inner cutoff, N = 2219 for fcc and 26632 for hcp. The second program's finite sum up to
|G| about 64 is a lower bound for the true sum. In brackets, the relative difference from that sum:

| | fcc | hcp |
|---|---|---|
| finite sum to \|G\| about 64 | 1.794923397284640e-11 | 2.353588278580674e-11 |
| finite sum to \|G\| about 56 | 1.794923397284137e-11 (−2.8e-13) | 2.353588278580046e-11 (−2.7e-13) |
| `core.py`, bound from \|G\| about 56 | 1.794923397342219e-11 (+3.2e-11) | 2.353588278692291e-11 (+4.7e-11) |
| second program, bound from \|G\| about 56 | 1.794923397318189e-11 (+1.9e-11) | 2.353588278614458e-11 (+1.4e-11) |
| second program, bound from \|G\| about 64 | (+3.7e-20) | (+2.8e-20) |

So the bound of `core.py` is above the sum, and by very little. The last shell inside the cutoff (N = 2219 with 576 vectors, N = 26628 with 288) belongs to v
and not to the tail in both programs: no vector is missed or counted twice. τ, which is this tail plus the rounding errors of v, is 1.832286e-11 for
fcc and 2.427940e-11 for hcp, and not below the value from the second program, which has the same seven digits.

## Can it fail?

`--faults` changes a copy of one program in memory and compares again, at the vectors of v. Each change is reported, whichever program has it:

| change | reports, fcc | reports, hcp |
|---|---|---|
| C₂ = 1.69836798 instead of …97 | 741 | 6254 |
| `core.py`: sign of one of the 12 structure factors | – | 1071 |
| second program: sign at the one vector (1,0,1) | – | 2 |
| one Coulomb factor times 1 + 10⁻¹² | 1 | 2 |
| the vector (1,1,1) left out | 1 | 1 |

`tests/test_gaproute_operator.py` runs these at N ≤ 200, and also a tail that leaves out some shells and one integer v off by one unit. It makes the
comparison itself with the small certificates (v up to |G| = 20 and 18, the tail and its vectors to 56 as above), because the full one is too
slow for the tests. The full numbers are from the run above.

## What this does not cover

- **The definition.** Both programs start from the same text, with the same constants and the same two crystal settings. An error there is in both.
- **What `check.py` does with the numbers** after they are computed: the products v∗𝒰, the Gram matrices, the density, the gap, the interval.
  All but the last are compared on small inputs in [`experiments/gaproute_steps`](../gaproute_steps/README.md).
- **The bound beyond |G| about 56 as a proof.** We compare two bounds with a longer sum; the argument for the vectors beyond is in
  [the note](../../notes/gap-route.md#6-what-is-evaluated-and-where-rounding-enters), and only reading tests it.
- **Other cutoffs.** The table holds for the two certificates in the repo.
