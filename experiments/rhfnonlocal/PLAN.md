# Plan: do the rHF bounds survive nonlocal projectors, and is fcc argon affordable?

Written 2026-12-28, before any number of k-points or CPU hours was computed. Changes go at the end, dated.

## Question
(A) Which of the bounds of `notes/rhf-kgrid-3d.md`, `rhf-local-psp.md`, `rhf-block-kpoint.md` hold for H(k) = |k+G|² + W + V_nl(k)?
(B) Can the rHF energy per cell of one named crystal be enclosed to 1e-3 Ry in at most 20 CPU h? Paper and floats only; nothing here is a certificate.

## Crystal
fcc argon, one atom per cell, N = 4 pairs, **a = 10.04 bohr**. Peterson, Batchelder and Simmons, Phys. Rev. 150, 703 (1966), abstract (read; not the
paper): 5.30017(8) kxu at 0 K, which is 5.311 Å or 10.037 bohr with 1.00208 Å per kxu (that factor is from memory). Rounded to 10.04.

GTH-PADE-q8 in Hartree. Read in the CP2K file `GTH_POTENTIALS` (master, fetched 2026-12-28) and in Table I of Hartwigsen, Goedecker and Hutter
(arXiv:cond-mat/9803286): the same numbers to the six decimals of the paper; h12 of the file equals the paper's formula −½√(3/5) h22.

| | r | matrix h |
|---|---|---|
| local | 0.4 | C1 = −7.1 |
| s | 0.31738081 | 10.24948699, −2.16984522; 5.60251627 |
| p | 0.35161921 | 4.97880101 |

det h(s) = 52.7 > 0, so both channels are positive definite, with the off-diagonal element. In Ry the matrices are twice these.

## What had been seen before this plan
DFTK, rHF, 4³ grid: argon has a gap of 0.262 Ry at 40 Ry and 0.263 at 80 Ry, direct at Γ, between 0.511 and 0.774; bottom of band 1 at −0.541. Helium has 0.72.
Neon (150 Ry, 2³, one run): gap 0.26, so not wider in rHF, a potential with r = 0.19, and two indefinite channels (h22 < 0; the p element is −9e-5).
Silicon (30 Ry, 4³, warm occupations): band 5 at X lies 0.05 Ry below band 4 at Γ, no gap at all in rHF: every bound here fails on it. So argon stays: it is
the closed-shell case with h ≥ 0, and no candidate with a wider gap is known to us. We do not change the crystal after this point.

## Limits
- Go: width ≤ 1e-3 Ry per cell at a central estimate ≤ 20 CPU h. 20 to 100 CPU h is reported as such and is not a go.
- "The bounds survive" without that is a no-go.

## Low, central, high
As in `../rhfscreen/PLAN.md`: low puts nu at the bottom of band N+1, takes b as computed, half the time, no loss from the trial vectors; central puts nu 0.01 Ry
lower and b 1% higher, with time and loss as found; high puts nu 0.02 lower, b 5% higher, twice the time.
**Time per k-point:** the pieces are timed on argon with our own code, projectors included, and central multiplies them by 38/24, the ratio of measured to
estimated time for hcp helium. The proof of (3)' for hcp helium is with a second reader; it is used for the cost of (3)' only (0.06 CPU h there).

## Order of work
1. Derive the bounds. First the strip in complex k; test every new inequality in floats with random k and s, and with cases built to break it.
2. Extend the estimator by the projectors. It must first give back helium: m between 36 and 42 for 1e-3 Ry, 3 CPU h.
3. Argon ground state with DFTK, cutoff and k-grid converged to 1e-3 Ry in the gap; our own levels at Γ, X, L and one general k to within 1e-4 Ry of DFTK's.
4. Constants, smallest grid, CPU hours. b with and without V_nl.
5. Price of the nonlocal term: projectors off in the same crystal (own ground state). If that closes the gap or changes the filling, the fair comparison is the
   same W, levels and gap with only the new terms at zero. Separately: argon's constants with helium's gap.
6. Time of a zone checker per orbit, and the parts of it that do not exist.

## What we expect
A no-go, by a factor of ten or more. The strip is about g / (2√Y) with Y = (g + mu + b)/a; argon has 0.37 times helium's g and a larger Y, so the grid must be two to
three times finer in 1/bohr, and each k-point has twice the pairs in 2.5 times the volume. We expect the bounds themselves to survive for h ≥ 0, with one extra term in
the strip, and that term to be small next to the kinetic one. The trap is b without V_nl: the local part alone is about −46 Ry at the nucleus.

## Changes

**2026-12-28, after the first cost numbers.**
- *A second way to bound the step in k.* The first run bounded the kinetic and the nonlocal part of H(k+ζ) − H(k) one by one: strip 0.0194, 408 CPU h central. Having seen that, we
  bounded them together: strip 0.0272, 156 CPU h. The headline uses the better one, and both are in the note. Neither is a go.
- *b(a) at 160 Ry instead of 80.* The 80 Ry values are up to 0.4% lower for a ≤ 0.4, 5% at 0.5 and more above.
- *Cutoffs.* 280 Ry for the trial vectors, because 200 Ry loses 7.9e-6 Ry per cell and 280 Ry 7e-8. The count was timed at the general k with 20 Ry; Γ needs about 40 Ry and is dearer.
- *Projectors off.* Our own ground state without them did not converge. In argon's own W the four levels without V_nl lie elsewhere (−13.2 and three times −3.07 Ry) and the gap is 2.9 Ry.
  So the fair comparison named in step 5 is used: same W, gap and b, only the new terms at zero.
- *Added, not planned:* b carried from a coarse mesh (needed once the diamagnetic step had failed), and the widest strip the method could reach.
