# Two proved ends for the rHF energy of sodium, no gap assumed

Statements, proofs and results: [`notes/no-gap-sodium.md`](../../notes/no-gap-sodium.md). The proofs were read only by us. rHF sodium is a model, not the metal.

**0.33470478 ≤ E ≤ 0.33574131 Ry per cell** at L = 32, width 1.037 mRy, without the ion-ion and G → 0 constants.

## Run

From the root of the repository. One thread is enough, and it is what we used:

```
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
uv run python experiments/nogap_sodium/make_sigma.py                 # floats; writes sigma.json (saved here)
uv run python experiments/nogap_sodium/certificate.py 8 --window --record experiments/nogap_sodium/results/L8.json
uv run python experiments/nogap_sodium/losses.py                     # the tables of the note, from results/
uv run python experiments/nogap_sodium/losses.py --split 8           # where the residual loss comes from (floats)
uv run pytest -q tests/test_nogap_sodium.py
```

`certificate.py L` takes any grid L. Options: `--cut` (block, Ry; 40), `--eta` (share of V_nl given up; 1/100000), `--sigma FILE`, `--record FILE`, `--window` (also the bound of R\*R and the trace by Lemma 3). It prints PROVED with both ends, the losses and the assumptions, or UNKNOWN with the reason.

It resumes: every finished orbit is a line in `cache/nogap-sodium/<L>-<hash>.jsonl` (not committed). The hash covers the input and the programs, so an edited program starts again.

CPU time with `--window`, one thread: 3, 7, 25, 125 and 821 s for L = 2, 4, 8, 16, 32 (3, 8, 29, 145, 897 orbits), at most 0.2 GiB. About 0.6 s per orbit go to the levels, the rest to `--window`. These five runs are in `results/`.

Python 3.12.15, numpy 2.5.5, scipy 1.18.1, python-flint 0.9.0, on a shared AMD EPYC 7B12.

## Files

- `make_sigma.py` → `sigma.json`: the comparison density, one integer · 2⁻⁴⁸ per star, exactly one electron. Floats; any symmetric density is allowed.
- `sodium.py`: the model in exact numbers and balls, the cut potential and τ, orbits, overlaps of the projectors, and the test at one k (Proposition 1).
- `residual.py`: the bound of R\*R and the trace by Lemma 3.
- `certificate.py`: all orbits, occupations, density, ν, both ends.
- `losses.py`: the tables.
- `results/L*.json`: the records, with the levels at every orbit, the hashes of the programs and of σ. `tests/test_nogap_sodium.py` makes the ends again from them.

## Used from elsewhere, by import

- `gaproute_bands/gap_floats.py` (matrices with an error radius, the Cholesky test), `gap_lemma7.py` (the leak (v²)_PP − v_PP²), `gap_model.py` (stars, form factors, potential). The last imports `gaproute/check.py` and `gaproute/core.py`, of which nothing is used here; the program hashes in the records do not cover these two;
- `gaproute_projectors/bounds.py` (enclosed Cholesky factor, top eigenvalue);
- `nogap_curvature/curvature.py` (overlaps of the projectors; the proof of C₂ ≤ 1.38603, repeated at each start);
- `nogap_float/nogap.py`: only in `make_sigma.py` and in the tests, as the program to compare with.

## Know before you use it

- The bound of R\*R is the second way here. The main way is Lemma 7 of the general note with one Cholesky test per point, because it gives the count of Theorem 2 too. Both share the leak and that test.
- A block of 20 Ry is too small with the default η: UNKNOWN. 40 Ry works.
- The width is the error of constant cells, about 1/L². A larger block does not help.
