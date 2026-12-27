# band1: certified eigenvalue bounds for a fixed periodic Schrödinger operator

`mu_low <= lambda_j(k) <= mu_high` for `H = |k+G|^2 + V` with finitely many Fourier
coefficients `V_G`, on the full infinite-dimensional space. The proof, results and
limits are in [notes/dft-scoping.md](../../notes/dft-scoping.md).

```
uv run experiments/band1/make.py                                    # produce (under 2 min)
uv run experiments/band1/check.py experiments/band1/certificates/*.json   # check (about 2 min)
uv run experiments/band1/test_band1.py                              # test (about 30 s)
uv run experiments/band1/compare.py                                 # independent float comparison
```

Without `si-ecut100.json` the check takes about 10 s.

## Certificate

| field | meaning |
|---|---|
| `model` | exact inputs, all as strings; printed by the checker |
| `precision_bits` | Arb working precision (53 to 4096) |
| `claims` | `k`, `j`, `mu_low`, `mu_high`, `ecut`. Mathieu: energies as in the DLMF equation. Silicon: energies in Ry, `k` and `ecut` in units of 2π/a and (2π/a)² |
| `gaps` | `lambda_j(k) - lambda_j'(k')` between two claims, by interval subtraction |

`description` and `assumptions` are labels. The checker does not read them; it
prints its own list of assumptions.

A certificate is about the model printed in it. If someone changes a form factor
and also widens or moves the bounds so that they are true, it is a valid
certificate for a different model, and the checker will say `VERIFIED`. Compare the
printed model with the one you care about.

## What you trust when `check.py` says VERIFIED

- the proof in section 1 of the note;
- `check.py` itself (about 300 lines), which builds the matrices from `model`;
- python-flint 0.9.0 and FLINT: exact rationals and Arb ball arithmetic;
- CPython (integers, `fractions`, `json`, `multiprocessing`) and the hardware.

Not trusted: `make.py`, numpy, mpmath, any eigensolver, any float.

## Sources of the inputs

- Silicon form factors (V3 = -0.21, V8 = 0.04, V11 = 0.08 Ry) and a = 5.43 Å:
  Cohen and Bergstresser (1966), Phys. Rev. 141, 789, Table I. Read on 2026-12-27 from
  <https://dreyer-research-group.github.io/Teaching/Phys555_Fall2022/Homework6/Cohen_Bergstresser1966.pdf>.
- Bohr radius 0.529177210544 Å: CODATA 2022. The paper gives no value; ours is a
  model input like the others.
- Reference values: `scipy.special.mathieu_a`, `mathieu_b` (SciPy 1.18.1).
