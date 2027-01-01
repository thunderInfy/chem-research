# Projector bounds for diamond by the gap route

The curvature C₂ of the nonlocal potential, and the error e of its Taylor polynomials, for two carbon atoms per cell. The proofs are in
[`notes/gap-route-projectors-diamond.md`](../../notes/gap-route-projectors-diamond.md). This is not a checker of a crystal: it evaluates
theorems for one set of parameters of a model (reduced Hartree-Fock, GTH-PADE).

| file | what |
|---|---|
| `bounds.py` | both bounds in ball arithmetic (python-flint, 192 bits). It loads a private copy of [`../gaproute_projectors/bounds.py`](../gaproute_projectors/bounds.py) and replaces what depends on the second atom |
| `record.json` | its output; upper bounds are decimals rounded up, lower bounds rounded down |
| `samples.py` | direct evaluation at sampled k, ξ and f in 80-bit floats; shares no formula of the proof, and encloses nothing |
| `samples.json` | its output, with the ratios bound / largest sample |
| `../../tests/test_diamond_projectors.py` | the bounds against samples, errors made on purpose, the record |

    uv run python experiments/diamond_projectors/bounds.py --write
    uv run python experiments/diamond_projectors/samples.py --write
    uv run pytest -q tests/test_diamond_projectors.py

80-bit floats need a machine where `numpy.longdouble` has them (x86).

**What is trusted:** the proofs of the two projector notes, the two `bounds.py`, and FLINT. Nobody but us has read the diamond note or program.

**Parameters.** They are those of [`../gaproute_general/floats.py`](../gaproute_general/README.md), whose README names the sources; a test compares
them. On 1 January 2027 we looked at the entry `C GTH-PADE-q4` again, in the
[CP2K table](https://raw.githubusercontent.com/cp2k/cp2k/master/data/GTH_POTENTIALS) and its
[PySCF copy](https://raw.githubusercontent.com/pyscf/pyscf/master/pyscf/pbc/gto/pseudo/gth-pade.dat) (both branch master), through a tool that
quotes a page. Both have

    2
     0.30455321    1     9.52284179
     0.23267730    0

that is, two channels: l = 0 with radius 0.30455321 and one projector, h = +9.52284179 Hartree; l = 1 with a radius and **no** projector. The
header of the table calls the last numbers "coefficients of the non-local projector functions" and states no sign convention. We read them as
h in V_nl = Σ p h p\*, as for argon, so h > 0 and the potential is repulsive.
