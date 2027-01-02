Number: 360

| [Energy of a sodium crystal model, no gap assumed](#energy-of-a-sodium-crystal-model-no-gap-assumed) | interval | `nogap_sodium/certificate.py` |

### Energy of a sodium crystal model, no gap assumed

- **Names in the code:** none; the program is the kind.
- **Meaning:** lower ≤ E ≤ upper, in Ry per primitive cell. E is the infimum of the reduced Hartree-Fock energy of bcc sodium (a = 4.2906 Å, GTH-PADE-q1, one electron per cell, spin-paired), with all plane waves and the whole zone. No gap and no minimiser is assumed. Our run with L = 32 gives 0.33470478 ≤ E ≤ 0.33574131.
- **Answer:** PROVED with both ends and every loss, or UNKNOWN with the reason.
- **What it does not say:** Nothing about real sodium: there is no exchange and no correlation, the nuclei do not move, and the volume is given. E is not the total energy: the ion-ion energy and the finite G = 0 constant of the pseudopotential are left out. The energies on the k-grid that it prints on the way are close to each other, but the interval for E is no narrower than stated. It says nothing about the density, the Fermi level or the bands at other k.
- **Program:** `experiments/nogap_sodium/certificate.py`; [how to run it](../experiments/nogap_sodium/README.md)
- **Our files:** `experiments/nogap_sodium/certificate.py`, `experiments/nogap_sodium/sodium.py`, `experiments/nogap_sodium/residual.py`, `experiments/nogap_curvature/curvature.py`, `experiments/gaproute_bands/gap_floats.py`, `experiments/gaproute_bands/gap_lemma7.py`, `experiments/gaproute_bands/gap_model.py`, `experiments/gaproute_projectors/bounds.py`, `experiments/gaproute/check.py`, `experiments/gaproute/core.py`
- **Search, not trusted:** `experiments/nogap_sodium/make_sigma.py`
- **Outside packages:** `python-flint`, `numpy`, `scipy`
- **What else:** the comparison density `sigma.json`. Its charge and symmetry are checked; any density that passes gives a true interval. Finished orbits are read again from `cache/nogap-sodium/` and believed: delete that folder to compute everything anew. The two files of `experiments/gaproute/` run only because `gap_model.py` imports them; nothing of theirs is used for these numbers, and the program hashes in the records leave them out. The saved records are reports of our runs; the tests form both ends again from the levels in them, and compute one orbit again.
- **Proof:** [no-gap-sodium.md](no-gap-sodium.md), which rests on [no-gap-route.md](no-gap-route.md) (Theorems 1 and 2, Lemmas 3 to 5), [no-gap-curvature.md](no-gap-curvature.md) and Lemma 7 of [gap-route-general.md](gap-route-general.md#3-nonlocal-potential).
- **Read by:** us only. A model of another family attacked the no-gap note once; it has not seen this note or its programs.
- **Assumptions:** printed: the proofs in the three no-gap notes, and the arithmetic of the machine and of Arb.
- **Not printed:** that the constants of the pseudopotential are those of the published table, and that Lemma 7 is used.
