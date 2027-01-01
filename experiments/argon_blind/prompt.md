# The energy of a model crystal, from the definition alone

/work holds `pkgs/` (numpy, scipy, python-flint for the system Python 3.12; run with OMP_NUM_THREADS=1 PYTHONPATH=/work/pkgs python3 -u). No web.
Somebody else has an answer to this question. You do not get it, nor their method, on purpose: we compare afterwards. If a definition below is ambiguous or looks wrong, say so and state your reading.

## The model
L is the fcc lattice with cubic lattice constant a = 10.04 bohr (primitive vectors (a/2)(0,1,1), (a/2)(1,0,1), (a/2)(1,1,0)), W = a^3/4 the cell volume, L* the reciprocal lattice,
B the Brillouin zone, "mean_k" the mean over k in B. One atom per cell, at 0, with 8 valence electrons, so N = 4 doubly occupied bands.

**Pseudopotential**, given in real space and in HARTREE (GTH form). Local part, Z = 8, s = 0.4 bohr, C1 = -7.1:

    u(r) = -(Z/r) erf( r/(sqrt(2) s) ) + C1 exp( -r^2/(2 s^2) ).

Nonlocal part: sum over l, m, i, j of |p_i^{lm}> h^l_{ij} <p_j^{lm}|, with p_i^{lm}(x) = R_i^l(r) Y_lm(x/r), Y_lm real and orthonormal on the sphere, and

    R_i^l(r) = sqrt(2) r^{l+2(i-1)} exp( -r^2/(2 r_l^2) ) / ( r_l^{l+(4i-1)/2} sqrt(Gamma(l+(4i-1)/2)) ),     integral_0^inf R^2 r^2 dr = 1,
    l = 0: r_0 = 0.31738081, h_11 = 10.24948699, h_12 = h_21 = -2.16984522, h_22 = 5.60251627;      l = 1: r_1 = 0.35161921, h_11 = 4.97880101 (i = j = 1 only).

The crystal has the sum of these over all lattice translates. Derive the plane-wave matrix elements yourself.

**Energy.** From here on in RYDBERG (1 Ha = 2 Ry; the kinetic operator is -Laplacian). States g = (g_k), k in B, self-adjoint on L^2(R^3/L), 0 <= g_k <= 1, mean_k Tr g_k = N.
Density rho(x) = 2 mean_k g_k(x,x). With f_G = integral over the cell of f e^{-iG.x}, V the periodic sum of the local parts with its G = 0 Fourier coefficient set to zero, and V_nl(k) the nonlocal part at k,

    E(g) = 2 mean_k Tr[ ((-i grad + k)^2 + V_nl(k)) g_k ] + integral_cell V rho + (4 pi/W) sum_{G != 0} |rho_G|^2/|G|^2,      E = inf over all states g.

No exchange, no correlation. No ion-ion energy and no G = 0 constants: both are left out on purpose. "All k in B" is meant: a finite k-grid is an approximation whose error you must estimate.

**The numbers asked for:** E in Ry per primitive cell, and, for the self-consistent operator H(k) = (-i grad + k)^2 + V + V_Hartree + V_nl(k) (both potentials with zero G = 0 part),
the largest value of the 4th level and the smallest value of the 5th level over ALL k in B, with the k where each is found.

## Tasks, in this order
1. **E in floats**, converged in plane-wave cutoff, k-grid and self-consistency, with a separate uncertainty for each of the three. Wanted: 1e-8 Ry or better in E; 1e-6 Ry needs little, so get that first and write it down.
   The core of the potential is hard, so the cutoff matters: show the convergence, and say what rule you use if you extrapolate. Use the crystal's symmetry to save k-points, and check it (b).
2. **The two levels** over the whole zone, by search and refinement, with uncertainties. State plainly that a search is not a proof.
3. **A one-sided argument of your own.** E is a convex functional of g. Show with proof what the energy of a state that is not exactly self-consistent bounds, from above and from below, and evaluate both as far as you
   can. Say exactly which step is proved on paper, which is evaluated in floats, and which is only sampled in k. If time runs out, skip this task and say so.

## Checks you must do
(a) the Fourier form of each part of the pseudopotential against numerical integration of the real-space form at several |G|; (b) the energy of one fixed k-grid with and without the use of symmetry;
(c) the energy of one simple state (any explicit one) by two different routes; (d) the sum of band energies minus the double counting against the direct sum of the terms of E; (e) convergence in every numerical parameter.

## Limits
One process, one thread, single runs of at most 20 minutes, at most 2.5 hours in total (shared machine), at most 3 GB of memory. Save intermediate results to files.
If you find an error of your own on the way, say what it was and what noticed it. Do not fill gaps with guesses. Do not use remembered literature values for this crystal.

## Output
/work/reading.md: first a table (each number, its uncertainty, its status: proved on paper + floats / sampled / estimate), then the derivations, the convergence tables, the checks, what you did not do, and the code as an
appendix, complete enough to rerun. Write a first version of the file as soon as you have E to 1e-6 and update it as you go.
