# The curvature constant of GTH projectors, in exact fractions

**Proved: C₂ = 2.04246 for silicon and 1.38603 for sodium, in Ry bohr², for all k and all directions.** C₂ bounds the second derivative of
⟨f, V_nl(k+tξ)f⟩ / |f|² in t. Argon, 1.9124496, is a check against [our older proof](../../notes/gap-route-projectors.md#2-the-curvature).
Statement and proof: [`notes/no-gap-curvature.md`](../../notes/no-gap-curvature.md). Used in [`notes/no-gap-route.md`](../../notes/no-gap-route.md).

    python3 -I experiments/nogap_curvature/curvature.py

Standard library only, a few seconds. It prints one line per crystal with the constant that is proved and a number that is too small at every k. If a
check fails, it raises `Refused`; there is no `assert` in it, so `-O` changes nothing.

**Origin.** The program began as the script at the end of [the blind attack](../nogap_float/attack.md) on the no-gap note, written by another model.
We derived the argument again. Ours are the enumeration of the shells, the bound for the tail, the matrix test, the lower bounds and the choice to raise.

**Inputs.** Radii and h of GTH-PADE Si-q4 and Na-q1, in Hartree, as in `../nogap_float/nogap.py` ([source](../nogap_float/README.md#inputs)); silicon
also as in `../rhfnonlocal/dftk.jl`. Argon as in `../gaproute_projectors/bounds.py`. The tests compare them. Lattice constants: 10.26 bohr, 4.2906 Å, 10.04 bohr.

**Trust.** Python's integers and `fractions`, the 250 lines of the program, and the proof, which nobody outside the team has read in this form.
