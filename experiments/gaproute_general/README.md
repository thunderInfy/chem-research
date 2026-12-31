# Float estimates for the gap route beyond helium

These programs give the numbers of [`notes/gap-route-general.md`](../../notes/gap-route-general.md): how the proof of
[`notes/gap-route.md`](../../notes/gap-route.md) would carry to more bands and to nonlocal potentials, and what it would cost.
**Everything here is floating point. Nothing is an enclosure and nothing here proves a number about a crystal.** The functional is
definition (C) of [`notes/theorems.md`](../../notes/theorems.md) (reduced Hartree-Fock: no exchange, no correlation), with projectors where
the pseudopotential has them.

## Files

| file | what |
|---|---|
| `floats.py` | the five programs `bands`, `cut`, `frame`, `mesh`, `projector`; it builds on `../rhfnonlocal/estimate.py` and `../rhfscreen/estimate.py` |
| `costs.py`, `costs.json` | CPU time, memory and width scaled from the helium records, and the numbers that go in |
| `run.sh` | the commands with which the tables of the note were made |
| `reading.md`, `reading.md.clean.json` | the report on Lemma 7, unchanged, and how that session was run; it is about the note before the corrections |
| `../../tests/test_gaproute_general.py` | helium against T10 with a second cutoff, checks of the parts, Lemma 7 of the note on finite matrices with wrong versions of it, and the degrees of the integrands |

## Commands

    sh experiments/gaproute_general/run.sh bands        # self-consistent field, band edges, indirect gap
    sh experiments/gaproute_general/run.sh cut          # the part of R due to plane waves beyond K
    sh experiments/gaproute_general/run.sh frame        # the part of R due to r columns and to the polynomial degrees
    sh experiments/gaproute_general/run.sh mesh         # number of mesh points for (H1)
    sh experiments/gaproute_general/run.sh projector    # error of the Taylor polynomials of the projectors
    uv run python experiments/gaproute_general/costs.py # the estimates of section 4
    uv run pytest -q tests/test_gaproute_general.py

One line of `run.sh` takes between some seconds and a few minutes, on a busy machine up to about ten. The self-consistent densities are kept in `cache/`, which is not in git.
`frame` prints R and "R inside". The first contains the waves beyond the sphere K of that run, which is small on purpose; `cut` measures that
part for larger K. "R inside" is what the columns and the degrees add.

## Crystals

| name | crystal | volume (bohr³) | bands | potential |
|---|---|---|---|---|
| `he-fcc` | fcc helium of T10, the calibration | 101.306 | 1 | local |
| `h2-hcp-half` | parallel H2 on hcp sites at half the volume, **a model cell, not an observed structure** (`../rhfscreen/`) | 257.735 | 2 | local |
| `lih` | LiH, 4 electrons, rock salt | 115.025 | 2 | local |
| `ar` | fcc argon (`../rhfnonlocal/`) | 253.012 | 4 | s and p projectors |
| `c` | diamond, atoms at ±(1,1,1)a/8, origin at the bond centre | 76.556 | 4 | one s projector |

## The reading

On 31 December 2026, 16:49 to 16:58 UTC, a clean-room Codex session (gpt-6.3-astra, effort high, codex-cli 0.177.3) got the general note, as it is
in commit 174b914, and `notes/gap-route.md`, with the task to check Lemma 7 and what it rests on. One of its 24 tool calls named a path outside
its folder. Its report is `reading.md`, sha256
`4c4e4d03fef058183866168d80cb0507a7660e91a417eb577c6b853052a04aee`.

**Result.** Lemma 7 is sound, and so is Lemma 6' once its hypotheses are written out. The reader tried 6,600 finite cells with 16,200 vertex checks
and 85,800 interior points and found no violation; in 2,000 more cases, in exact fractions, the bounds are attained or nearly so, and the
factor C₂/2 cannot be made smaller in general. We agree with every finding:

| finding | what was done |
|---|---|
| the domain of the forms is missing (item 9) | 𝒟 is defined in section 3, the same for all k; expectations are forms on it; v bounded and self-adjoint |
| the square is completed on an infinite Q (item 9) | the inequality is written out for every w; no minimiser is used |
| J, I, Q disjoint and exhaustive, J ∪ I finite, C₂ ≥ 0, second derivative inside the segments with continuity to the ends (item 9) | in the statements of Lemmas 6' and 7 |
| "C₂ ≤ ‖h‖(…)" is the wrong way round for a number that one chooses (item 11) | "one may take C₂ equal to a uniform upper bound on …" |
| a certificate need not bound those lattice sums (item 12) | said. For argon that formula gives 22.41, 11.7 times too weak; the note points to Theorem 1 of the projector note |
| C₂ is needed on the subspace alone, but for all components of f there | in Lemma 6' and after it |
| one T for a cell is sufficient, not necessary | said, with what the proof uses |
| the affine structure is lost in the general case; constant projectors keep it | said |
| the 2 × 2 example shows different margins, not a false conclusion | said, with the reader's family of four waves, which shows it |

**What it did not cover.** The bounds on the tails of the projectors, C₂ and e_P for a given crystal, and any program. The infinite tail was
treated on paper; samples of finite matrices do not test it. It has not seen the corrected text.

## Sources

- **Carbon and argon parameters.** File `pyscf/pbc/gto/pseudo/gth-pade.dat` of PySCF, a copy of the CP2K table, read on 2026-12-31 at
  <https://raw.githubusercontent.com/pyscf/pyscf/master/pyscf/pbc/gto/pseudo/gth-pade.dat>, entries `C GTH-PADE-q4` and `Ar GTH-PADE-q8`.
  Carbon, in Hartree: r_loc = 0.34883045, C1 = −8.51377110, C2 = 1.22843203; s projector r = 0.30455321, h = 9.52284179; its p channel is
  empty. The table goes back to Hartwigsen, Goedecker and Hutter (1998), arXiv:cond-mat/9803286. We did not see the carbon row in the paper
  itself, because the text we could extract stops before it. Argon was compared with the CP2K file earlier (`notes/nonlocal-scoping.md`).
- **Diamond lattice.** a = 3.566810 Å: Paszkowicz et al. (2010), *Lattice Parameter of Polycrystalline Diamond in the Low-Temperature Range*,
  Acta Physica Polonica A 117, no. 2, <https://przyrbwn.icm.edu.pl/APP/PDF/117/a117z215.pdf>. We read the abstract and the data table: a =
  3.566810(12) + 6.37(41)·10⁻¹⁴ T⁴ Å for 4 to 300 K.
- The other crystals: see `PLAN.md` in `../rhfscreen/` and `../rhfnonlocal/`.
