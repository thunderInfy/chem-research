Number: 480

| [An energy of He, Li+, H2 or HeH+ stated by someone else](#an-energy-of-he-li-h2-or-heh-stated-by-someone-else) | verdict | `chemcert.molecule_claim` |

### An energy of He, Li+, H2 or HeH+ stated by someone else

- **Names in the code:** `He`, `Li+`, `H2`, `HeH+`
- **Meaning:** The exact energy without relativity and with fixed point nuclei lies within the stated tolerance of the stated number. It is the total energy of He, Li+, H2 at R = 7/5 bohr or HeH+ at R = 73/50 bohr, or the energy of two hydrogen atoms minus that of H2 at its R, or the energy of HeH+ at its R minus that of He.
- **Answer:** VERIFIED (our interval lies inside the claimed range), REFUTED (the two are disjoint) or UNKNOWN. A claim about another system, distance or model gets no verdict.
- **What it does not say:** An error smaller than our interval can pass; the interval is 0.042 mHa wide for H2, 0.30 mHa for HeH+ and 0.33 mHa for the reaction. REFUTED does not mean that a program has a bug. The energy at 7/5 bohr is not the dissociation energy D_e or D_0, the reaction energy at 73/50 bohr is not the proton affinity of helium, and none of these is a measured energy ([limits](molecule-claims.md#limits)).
- **Program:** `src/chemcert/molecule_claim.py`; [how to run it](molecule-claims.md#example)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/claim.py`, `src/chemcert/molecule_claim.py`, `src/chemcert/outward.py`, `src/chemcert/source.py`, `src/chemcert/twoel/he_check.py`, `src/chemcert/twoel/h2_check.py`, `src/chemcert/twoel/h2plus_check.py`, `src/chemcert/twoel/heh2plus_check.py`, `src/chemcert/twoel/hehp_check.py`
- **Outside packages:** `python-flint`
- **What else:** nothing stored is believed. The interval is recomputed from the certificate in every run. All five checkers are loaded for every claim, but only those that the report names decide it. The reaction needs two certificates, for HeH+ and for He.
- **Proof:** that of [the two-electron atom](#ground-state-of-a-two-electron-atom), of [H2](#ground-state-of-h2-at-one-distance) or of [HeH+ and the reaction](#ground-state-of-heh-at-one-distance-and-he--h---heh). The step to the binding energy is in [molecule-claims.md](molecule-claims.md#the-claim-file).
- **Read by:** as in those three blocks. The step to the binding energy: only us.
- **Assumptions:** printed with every verdict: those of the block concerned; for a claim in eV that 1 Ha = 27.211386245981 eV; for a binding energy that one hydrogen atom has exactly −1/2 Ha in this model, a textbook result that we do not prove.
- **Not printed:** the textbook theorems that the proofs use.
