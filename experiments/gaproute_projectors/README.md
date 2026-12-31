# Projector bounds for argon by the gap route

Two numbers that a certificate of fcc argon needs, with the proofs in [`notes/gap-route-projectors.md`](../../notes/gap-route-projectors.md):
the curvature C₂ of the nonlocal potential, and the error e of its Taylor polynomials with the Gaussian tail. This is not a checker of
a crystal: it evaluates two theorems for one set of parameters.

| file | what |
|---|---|
| `bounds.py` | both bounds in ball arithmetic (python-flint, 192 bits), and the tables of the note |
| `record.json` | its output; numbers are decimals rounded up |
| `samples.py` | direct evaluation at sampled k, ξ and f in 80-bit floats; shares no formula of the proof, and encloses nothing |
| `samples-degree.json`, `samples-sphere.json` | its two outputs, with the ratios bound / largest sample |
| `../../tests/test_gaproute_projectors.py` | the bounds against samples, errors made on purpose, the records |

    uv run python experiments/gaproute_projectors/bounds.py --write             # 1 CPU s
    uv run python experiments/gaproute_projectors/samples.py degree --write     # 40 CPU s
    uv run python experiments/gaproute_projectors/samples.py sphere --write     # 45 CPU s
    uv run pytest -q tests/test_gaproute_projectors.py

`largest at a corner` and `largest at random k` are norms, so the largest value over all f on the waves used; `random k and f` is one f.
80-bit floats need a machine where `numpy.longdouble` has them (x86); elsewhere the samples at d = 12 are below the rounding.

**What is trusted:** the proofs of the note (no second reader yet), `bounds.py`, and FLINT. The parameters are those of
[`../rhfnonlocal/estimate.py`](../rhfnonlocal/estimate.py); a test compares them and the operator PhP\*.
