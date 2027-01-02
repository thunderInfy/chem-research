Number: 470

| [Ground state of HeH+ at one distance, and He + H+ -> HeH+](#ground-state-of-heh-at-one-distance-and-he--h---heh) | interval | `chemcert.twoel.hehp_check` |

### Ground state of HeH+ at one distance, and He + H+ -> HeH+

- **Names in the code:** `hehp-1`
- **Meaning:** For two electrons and two fixed nuclei of the charges and at the rational distance R of the certificate, without relativity, the lowest energy lies in the interval given. The repulsion of the nuclei is included. With a certificate for the two-electron atom of the first charge, the energy of the molecule minus that of the atom lies in a second interval.
- **Answer:** an interval, or two, with PROVEN or UNKNOWN. If one of two cannot be proven, neither is given. A certificate that is not of the right form is REFUSED. We have one certificate, for charges 2 and 1 at R = 73/50 bohr.
- **What it does not say:** The second interval is not the measured proton affinity of helium: it holds at one distance, without zero-point energy and without motion of the nuclei. The program does not say at which distance the energy is lowest. UNKNOWN speaks about the vectors and the method, not about the molecule.
- **Program:** `src/chemcert/twoel/hehp_check.py`; [how to run it](hehp-exact.md)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/twoel/hehp_check.py`, `src/chemcert/twoel/h2_check.py`, `src/chemcert/twoel/h2plus_check.py`, `src/chemcert/twoel/heh2plus_check.py`, `src/chemcert/twoel/he_check.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/twoel/hehp_find.py`, `experiments/twoel/heh2plus_find.py`, `experiments/twoel/he_find.py`
- **Outside packages:** `python-flint`
- **Proof:** [hehp-exact.md](hehp-exact.md), which states what differs from [h2-exact.md](h2-exact.md). It uses the weighted bound in [two-electron-scoping.md](two-electron-scoping.md) (section 2), the one-electron bounds in [heh2plus-exact.md](heh2plus-exact.md) and, for the atom, [two-electron-helium.md](two-electron-helium.md).
- **Read by:** a language model (gpt-6.3-astra, high effort), once, on 30 December 2026, in a clean room with the notes, the program with its imports and the certificates. It found no false interval, but a few sentences that were wrong or too strong. Before opening the program it wrote its own quadrature in C++ from Cartesian gradients. For the 416 functions this gives E = −2.97870419657465 and τ = 5.48130753643e-5, against 5.48130738975e-5 from the checker (2.7e-8 relative; the accuracy is empirical, from comparing orders 32, 40 and 48). Two small vectors with odd terms times r12 and r12³ agree to 2.8e-8 in τ as well. Its program is not in the repo, and we did not rerun it. We had not given it [h2-integrals.md](h2-integrals.md), so it derived the factor of Neumann's series again and found the same. It did not see the tests or the search, and did not audit FLINT, He or H2 independently. The corrections after it were reviewed only by us. No person outside the team has read it ([limits](hehp-exact.md#7-what-a-wrong-checker-could-still-pass-and-limits)).
- **Assumptions:** the lines "Assumptions:", printed when the answer is PROVEN: two electrons, nuclei as fixed points, Coulomb forces, no relativity, no radiation; the proofs and the programs, python-flint included, are correct.
- **Not printed:** the textbook theorems that the proof uses (self-adjointness, min-max, positivity of the ground state, the spectral theorem).
