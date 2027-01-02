# Weights in the local condition: does any weight work for diamond or silicon?

Floats at small cutoffs; nothing here is a proof. Theory: `notes/lda-lower-bound.md`. Density and Hamiltonian: `../lda_modified_gap/study.py`
(exchange only, no correlation, GTH-PADE pseudopotentials, full zone replaced by a k-grid).

`weights.py` tests condition (D): for every occupied band i and every k,
Q[H − ε_i − (8/9) c λ_i r^(−2/3) ρ_λ]Q ≥ 0 with ρ_λ = 2 mean Σ|u_i|²/λ_i and free weights λ_ik(x) > 0. Written with the potentials
U_ik = (8/9) c λ_ik r^(−2/3) ρ_λ it is a convex problem with one number F as its value: some weight works if F ≤ 1 and none if F > 1.
The program prints an upper bound of F (weights found) and a lower bound (from the dual problem, valid for every weight), both for the
discretised crystal. So a failure is not only a search that found nothing.

## Expectation, written before the first run on a crystal

- Helium and argon pass, since they already pass without weights.
- Diamond: fails with λ = 1 (the run without weights gave −0.343 Ry); with the best weights F near 1, more likely below than above.
- Silicon: F above 1, more likely than not.

For the global tests with layers (`layers.py`), also written before the first run on a crystal:

- The crude test Φ_x(t) ≥ c t^(4/3) fails for diamond and silicon; argon is doubtful.
- In the finer test the second-order condition (D), with the shares that are left for it, decides, and not the layer bounds (E) and (H).

## Result: condition (D) with the full gap, k = 8/9

Lowest eigenvalue of (D) in Ry (positive: the condition holds), lattice-periodic competitors only, meshes 4³:

| crystal | λ = 1 | λ = direct gap of the band | best weights | F |
|---|---|---|---|---|
| diamond, 15 Ry | −0.291 | +0.129 | +0.189 | 0.485 to 0.488 |
| silicon, 10 Ry | −0.240 | −0.072 | +0.056 | 0.695 to 0.699 |

So a weight exists for both. For diamond the weight "direct gap of the band at that k" is already enough; for silicon none of the three simple
weights is, and the optimised one is. This is better than the expectation for silicon (F above 1), which was wrong. (D) is the second-order part
of a local condition. Alone it says nothing about the global minimum.

## Sources

- **Silicon pseudopotential.** Entry `Si GTH-PADE-q4` of the CP2K file `data/GTH_POTENTIALS` (branch master, header "Last update
  02.04.2024"), https://raw.githubusercontent.com/cp2k/cp2k/master/data/GTH_POTENTIALS, read 2027-01-02. The C and Ar entries there agree with
  the numbers already used in this repository.
- **Silicon lattice constant.** 5.431020511 Å (22.5 °C, vacuum), CODATA 2022, https://physics.nist.gov/cgi-bin/cuu/Value?asil, read 2027-01-02.
- Diamond, argon, helium: `../gaproute_general/README.md`, `../rhfnonlocal/PLAN.md`.
