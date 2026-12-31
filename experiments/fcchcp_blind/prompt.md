# Which of two crystals has the lower energy? Derive bounds and compute them from scratch

/work holds `pkgs/` (numpy, scipy, python-flint for the system Python 3.12; run with OMP_NUM_THREADS=1 PYTHONPATH=/work/pkgs python3). No web.
Somebody else has an answer to this question. You do not get it, nor their method, on purpose: we compare afterwards. If a definition below is ambiguous or looks wrong, say so and state your reading.

## The model
L is a lattice in R^3 with cell volume W, L* its reciprocal lattice (G.x in 2 pi Z for x in L), B its Brillouin zone, "mean_k" the mean over k in B. The cell has n atoms at t_1..t_n and N = n electron pairs. Energies in Ry, lengths in bohr.

**Potential.** V(x) = sum over G in L*, G != 0, of V_G e^{iG.x}, with q = |G| r and

    V_G = (2/W) e^{-q^2/2} [ -4 pi Z/|G|^2 + (2 pi)^{3/2} r^3 (C1 + C2 (3 - q^2)) ] * sum_j e^{-i G.t_j},
    Z = 2, r = 0.2, C1 = -9.11202340, C2 = 1.69836797.

**States.** g = (g_k), k in B, measurable, self-adjoint on L^2(R^3/L), 0 <= g_k <= 1, mean_k Tr g_k = N. Density rho(x) = 2 mean_k g_k(x,x), so its integral over the cell is 2N. Note: the number of electrons is fixed only in the mean over k.

**Energy.** With f_G = integral over the cell of f e^{-iG.x},

    E(g) = 2 mean_k Tr[(-i grad + k)^2 g_k] + integral_cell V rho + (4 pi/W) sum_{G != 0} |rho_G|^2/|G|^2,     E(crystal) = inf over all states g.

No exchange, no correlation. "All k in B" is meant: a finite k-grid is an approximation whose error you must deal with.

**Ion-ion energy.** Z^2 point charges Z in a uniform compensating background: I(crystal) in Ha per cell, the usual Ewald energy; 2I in Ry.

**The two crystals**
- fcc: basis 3.7 (0,1,1), 3.7 (1,0,1), 3.7 (1,1,0); one atom at 0; N = 1.
- hcp: a1, a2 of length a at 120 degrees, a3 of length c perpendicular to both, a^2 = 27.38, c^2/a^2 = 8/3; atoms at +-(a1/3 + 2 a2/3 + a3/4); N = 2.
The volume per atom is the same, so the constants left out above (the G -> 0 limit of the pseudopotential) are the same per atom.

**The number asked for:** d = e(fcc) - e(hcp), where e = (E + 2I)/n in Ry per atom.

## Tasks, in this order
1. **Estimate.** E(fcc), E(hcp), I(fcc), I(hcp) and d in floats, converged in plane-wave cutoff, k-grid and self-consistency. Give an uncertainty for each of these three separately. Wanted: 0.1 micro-Ry per atom in d or better.
2. **Two-sided bounds, your own derivation.** For each crystal find a lower and an upper bound of E, valid for the infimum over all states and all of B, as tight as you can. Write a proof for each step: what bounds E from below when the density is not exactly self-consistent; the finite plane-wave basis; the finite k-grid; the fact that pairs may be distributed unevenly over k. Choose your own route for the k-grid error. If the obvious one is too crude to be useful, say how crude in numbers, then try a better one.
3. **Evaluate your bounds.** Floats are allowed, but say exactly which quantities you did not enclose and how large their rounding or convergence error can be. An inequality that a proof needs at every k must be checked in a way that covers every k, not only the grid; if you only sampled it, say "sampled".
4. **Verdict.** From your bounds and I: is d > 0 proved (apart from rounding), d < 0 proved, or undecided? "Undecided" is a full answer; then say which of the four one-sided errors is too large and by what factor. Do not adjust anything to reach a sign.

If time runs short, a good lower bound for fcc and a good upper bound for hcp, and the reverse pair, are worth more than polish. Report what is finished.

## Checks you must do
(a) the energy of one simple state (for example one real-space function repeated in both crystals) evaluated by two different routes; (b) fcc also in a cell with three layers and three atoms, against the primitive cell; (c) convergence in every numerical parameter; (d) each bound against your own estimate of task 1: is it on the right side, and how far away?

## Limits
One process, single runs of at most 20 minutes, at most 2.5 hours in total (shared machine), at most 3 GB of memory. Save intermediate results to files.
If you find an error of your own on the way, say what it was and what noticed it. Do not fill gaps with guesses.

## Output
/work/reading.md: first a table (each number, its uncertainty or its status: proved on paper + floats / sampled / estimate), then the verdict, the derivations with proofs, the checks, what you did not do, and the code as an appendix, complete enough to rerun. Write a first version of the file as soon as task 1 is done and update it as you go.
