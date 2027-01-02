Number: 330

| [Curvature of the nonlocal potential of silicon and sodium](#curvature-of-the-nonlocal-potential-of-silicon-and-sodium) | upper bound of a constant | `nogap_curvature/curvature.py` |

### Curvature of the nonlocal potential of silicon and sodium

- **Names in the code:** none; the program is the kind.
- **Meaning:** For every k, every unit vector ξ and every f, the second derivative of ⟨f, V_nl(k+tξ)f⟩ in t is at most C₂|f|², in Ry bohr². V_nl(k) is the nonlocal part of the GTH-PADE pseudopotential on all plane waves. C₂ = 2.04246 for silicon (q4, a = 10.26 bohr) and 1.38603 for sodium (q1, bcc, a = 4.2906 Å). For argon (q8, a = 10.04 bohr) it is 1.9124496, a check against [our older proof](gap-route-projectors.md#2-the-curvature). The program also proves that 2.042437, 1.38509 and 1.9124495 are too small, at every k and ξ.
- **Answer:** one line per crystal with the constant that is proved and the one that is too small. If a step fails, the program stops with `Refused`, and then nothing is proved for that crystal and those after it.
- **What it does not say:** It gives no energy and no error of an energy. C₂ is one number in the bounds of [the note on crystals without a gap](no-gap-route.md), for example in the width of its Theorem 1. The energies and widths computed there are floats and no program encloses them. The constant belongs to these radii, strengths and lattice constants and to no others.
- **Program:** `experiments/nogap_curvature/curvature.py`; [how to run it](../experiments/nogap_curvature/README.md)
- **Our files:** `experiments/nogap_curvature/curvature.py`
- **Outside packages:** none; integers and fractions of the standard library.
- **What else:** nothing. The inputs are in the program.
- **Proof:** [no-gap-curvature.md](no-gap-curvature.md).
- **Read by:** us only. The program began as a script by a model of another family, at the end of [its attack on the no-gap note](../experiments/nogap_float/attack.md). We derived the argument again and changed the matrix test, the shells, the tail and the lower bounds; nobody outside the team has read this version.
- **Assumptions:** the statement of the note, and Python's integers and fractions. The constants of the pseudopotential are taken as given; the tests compare them with other files of ours.
- **Not printed:** all of the assumptions, and what C₂ means. The output gives the crystal, its shells, the largest allowance and the two numbers.
