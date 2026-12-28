# Plan: which crystal with N > 1 bands is affordable for a certified rHF energy?

2026-12-28, written before any number of a new crystal was computed. Later changes stand at the end, dated.
Everything here is a float estimate. No proof, no certificate, no checker. "None of them" is a valid result.

## Question and limits

Reduced Hartree-Fock (rHF), local pseudopotential, N occupied bands. What would a certificate with the k-grid error in it cost?

- **go**: some k-grid gives an estimated width <= 1e-3 Ry per cell at <= 20 CPU h for the check, central estimate.
- **no-go**: otherwise. Between 20 and 100 CPU h we say so separately.
- If the low or the high estimate falls on the other side, that is said beside the verdict.

These limits do not move.

## Which elements

The method needs a pseudopotential without a nonlocal projector. We scanned the whole CP2K file `GTH_POTENTIALS`
(https://raw.githubusercontent.com/cp2k/cp2k/master/data/GTH_POTENTIALS, branch master, read 2026-12-28): 435 entries, 19 of them without
projectors, and these are only **H (q1), He (q2), Li (q3) and Be (q4)**. Li-q1 and Be-q2 have projectors, and so has every element from B on. The text came
through an extractor that announced 189,978 characters and gave a file of 168,219 bytes. All eight functional sections are there and the
last one ends at Cl, but the difference is not explained. We use the PADE (LDA) entries, as for helium and LiH.

So Li and Be bring their 1s level, and b(a) has to cover it. That is half of what ruined LiH. No fourth candidate has Li or Be.

## Candidates

Volumes and lengths in bohr. hcp has the ideal c/a = sqrt(8/3).

| | crystal | N | cell | volume |
|---|---|---|---|---|
| 1 | He, hcp, density of our fcc helium (a = 7.4) | 2 | a = 7.4/sqrt(2) = 5.2326 | 202.61 |
| 2a | H2, Pa3, ambient volume | 4 | a = 10.102 | 1030.9 |
| 2b | H2, Pa3, half that volume | 4 | a = 8.018 | 515.5 |
| 3 | H2, hcp, axes along c, volume per molecule of 2a. **A model, not an observed structure** | 2 | from the volume | 515.5 |
| 4 | the same at half the volume | 2 | from the volume | 257.7 |

Why 4: it uses the only covalent bond the pseudopotentials leave us, it has the smallest cell of all H2 crystals here, and with 2b it shows what compression does to the gap. It
is a model as well.

Sources:
- Bond length 0.7414 Å (r_e of the free molecule), NIST CCCBDB, release 22, https://cccbdb.nist.gov/expgeom2x.asp?casno=1333740: read. Kept fixed under pressure.
- Volume 23.00 cm3/mol at zero pressure, Ishmaev et al., Sov. Phys. JETP 57, 228 (1983): read in part, the text layer of the scan is damaged. This is
  **hcp para-hydrogen**. We found no page that gives the lattice constant of the Pa3 phase, so 2a is Pa3 *at that volume*. We expect the true one to differ by 1 to 2 %.
- Half the volume is about 12 kbar by the equation of state in the same paper, as we read its damaged exponents.

Positions, with the origin at an inversion centre. Pa3: molecules on the fcc sites (0,0,0), (0,1/2,1/2), (1/2,0,1/2), (1/2,1/2,0) with one
<111> axis direction each. Which site gets which direction is fixed by requiring the 24 operations of Pa3. hcp: sites at +-(1/3, 2/3, 1/4), so the origin lies midway between them.

## How each input is computed, and what would make us distrust it

One program, `estimate.py`, for a general lattice. The bounds (reach, box, alpha, energy and density part) are imported from
`../rhf1k/estimate3d.py` through `../rhflih/estimate.py` and not copied.

| input | how | distrust it if |
|---|---|---|
| structure | symmetry operations found by search over integer matrices that keep the metric and the atoms | not 24 operations; the structure factor has an imaginary part above 1e-12 (wrong origin): the program stops |
| energy, levels | plane waves, self-consistent on a 2x2x2 or 4x4x4 grid | our helium numbers do not come back; an independent code differs by more than 1e-4 Ry per cell in energy or 5e-4 Ry in a level (DFTK) |
| gap | occupied top and next bottom on a finer grid, at fixed density | it moves by more than 5 % (stage 1), or 0.005 Ry (stage 2), with grid or cutoff |
| b(a) | lowest level at k = 0 with kinetic factor 1 - a, raised by 1 % | the last cutoff step moves it by more than 1 % |
| c_w | lattice sum with integral tail, **largest over the k of a 2x2x2 grid**, not only k = 0 | helium at k = 0 does not come back |
| k-grid | m x m x m3, covering radius from Voronoi cells, aliasing lattice (m a1, m a2, m3 a3), orbits by Burnside's lemma | fcc helium does not come back |
| loss <u - l> | the proven block form (6N) of `notes/rhf-block-kpoint.md`: one sigma, top Ritz value | |
| count | the proven form (8N), one common integer c, product made in blocks | margin not positive at the k where level N + 1 is lowest |
| time per k | stage 1: scaled from the two measurements below. Stage 2: measured at the real n and far cutoff | |

**c_w and k.** The estimators for helium and LiH take c_w at k = 0. On paper that need not be the largest: for k = -G/2 two terms 1/(|G|²/4 + t)² replace two terms
1/(t (|G|² + t)), and the first is larger once t is above |G|²/8 or so. In large cells |G| is small and this matters more. The certificate takes the maximum over the grid, so we do too.

**Time, stage 1.** Count: 60 CPU s at n = 1150, 34,400 far waves (`notes/rhf-block-kpoint.md`), scaled as n² times far waves, E = 20 Ry and F = 300 Ry. The rest: 40 CPU s
there for N = 4 and 405 bohr³, scaled as N times volume. Both were measured on a loaded machine.

**Memory.** n times far waves is computed before each count. No integer list longer than 2000 columns at a time.

**Test of the generalisation.** fcc helium through the new code, before any candidate: largest strip 0.0711 to 1 %, c_w at k = 0 to 0.5 %, b(a) to 0.5 %, 1661 orbits at m = 40, smallest m between 36 and 42, width at 40 between 3.5e-4 and 6e-4.
Then LiH through the new code: energy to 1e-6 Ry and levels to 1e-5 Ry of `../rhflih/results.toml`, which agreed with DFTK. That tests several atoms and several bands.

**Independent code.** DFTK is planned, but the Julia command was refused in this session when we tried it. If it stays refused we compare with PySCF
(Gaussian basis, same pseudopotential, Hartree term only) and say that DFTK was not run. That is weaker: a Gaussian basis has an error of its own, we expect some 1e-3 Ry, so the
tolerance is then 0.01 Ry for the gap and the width of the occupied bands.

## Low, central, high

As for LiH. Low: nu at the bottom of band N + 1, b as computed, half the time, no loss. Central: nu 0.01 Ry lower, b + 1 %, the time and loss as found.
High: nu 0.02 Ry lower, b + 5 %, twice the time.

## Stages

1. The table for all five: gap (indirect, direct, where), lowest level, b(a), strip, operations, rough m, orbits, CPU h. For one candidate the gap at two grids and two cutoffs.
2. The two with the lowest rough cost, even if they are no-go. Also: do levels N and N + 1 stay apart at every k (the count needs that), and does (3)' at k = 0 of
   that cell look affordable? It needs a cutoff above that of the count.

At most about 6 CPU h in all. If that is not enough for two, we stop after one.

## What we expect

- hcp helium: gap within 0.05 Ry of the fcc one (0.71), b(a) nearly the same, m near 45 in the plane, 1500 to 2500 orbits, 10 to 20 CPU s per k, so 5 to 15 CPU h. A go, but physically close to what we have.
- H2: a gap of 0.4 to 0.6 Ry, b(a) at a = 0.5 below that of helium. The time per k decides for Pa3 at ambient volume: 200 CPU s or more, so 20 CPU h buy at most 360 orbits, m near 18. We
  expect a no-go there. The hcp models are the open cases.
- Compression widens the bands, so the gap probably shrinks, while time per k falls by up to 8. Which wins we do not know.

## Later changes

**2026-12-28, after the helium and LiH tests, before any number of a new crystal.**
- The first helium test failed on one number: c_w at t = 0.25 came out 5 % below the reference (0.8898 against 0.9347); every other t agreed to 0.1 %. Both are
  upper bounds. The older code bounds all G beyond the second shell by L_0(0)/|G|², ours only those beyond the 59th vector, which is tighter. With the older cut-off after two shells
  our code gives 0.9347 too. The test now compares that number, at the unchanged tolerance of 0.5 %.
- Stage 1 sets the loss <u - l> to 0, since it is measured in stage 2 only. That favours a go, so a stage 1 number can rule a crystal out but not in.
- The imaginary part of the structure factor is tested at 1e-10, not 1e-12.

**2026-12-28, after stage 1 and the helium constants of stage 2.** Seen: central rough costs of 6.5 (He), 26.8 (hcp H2, half volume), 28.7 (hcp H2), 45.6 and 79.0 CPU h (Pa3, half
and full volume); all gaps of H2 are 0.28 to 0.37 Ry, below the 0.4 to 0.6 we expected.
- Stage 2 takes hcp helium and hcp H2 at half volume. The rule was the lowest rough cost, and the two hcp models of H2 are nearly tied.
- Julia runs after all, so DFTK is the independent code (`dftk.jl`) and PySCF is not needed. Tolerances as above.
- b(a) of helium moves by 0.5 % at a = 0.45 between 200 and 400 Ry, but by 1.3 % at 0.7 and 2.5 % at 0.8. That breaks our 1 % limit for large a. We use
  the 400 Ry values and will say which a the strip uses.

**2026-12-28, after the first stage 2 verdicts.**
- Helium with trial vectors at 600 Ry gives no grid at all: (9)' multiplies the loss of 1.2e-6 until it alone fills the width. We had seen that when we repeated the timing at 700 Ry
  (loss 1.8e-7), which gives the verdict we report. For H2 we ran 600 and 500 Ry, and report the cheaper, 500. The cutoff is free for a certificate to choose.
- Added: the `gaps` command (density on a 6-grid, 300 Ry, bands on a 12-grid), because LiH's gap had moved a lot with the k-grid, and in `verdict` the a that the strip uses.
