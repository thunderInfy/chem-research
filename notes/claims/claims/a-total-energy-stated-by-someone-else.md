Number: 110

| [A total energy stated by someone else](#a-total-energy-stated-by-someone-else) | verdict | `chemcert.energy_claim` |

### A total energy stated by someone else

- **Names in the code:** `fcc`, `hcp`
- **Meaning:** The total energy per cell of one of our two helium models (fcc or hcp, reduced Hartree–Fock) lies within the stated tolerance of the stated number.
- **Answer:** VERIFIED (our interval lies inside the claimed range), REFUTED (the two are disjoint) or UNKNOWN. A claim about any other model gets no verdict.
- **What it does not say:** The intervals are 0.51 (fcc) and 0.59 mRy (hcp) per cell wide, so a smaller mistake can pass. It is not about real helium ([limits](energy-claims.md#6-limits)).
- **Program:** `src/chemcert/energy_claim.py`; [how to run it](../README.md#check-a-total-energy)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/claim.py`, `src/chemcert/energy_claim.py`, `src/chemcert/ewald.py`, `src/chemcert/outward.py`, `src/chemcert/source.py`
- **Outside packages:** `python-flint`
- **What else:** the stored intervals in `src/chemcert/crystals/`. **They are not recomputed and their certificates are not opened.** They come from the two blocks "full zone" for fcc and hcp helium, with everything those rest on.
- **Proof:** energy-claims.md, [the Ewald energy](energy-claims.md#2-the-ewald-energy) and [the G → 0 rest](energy-claims.md#3-the-g--0-rest-of-the-potential).
- **Read by:** the proofs of the tails by a second language model, which found no error. No person has refereed them and they are not formally verified.
- **Assumptions:** printed by the function `describe_trust`, with the command that recomputes the interval. The Ewald formula is taken as known.
- **Not printed:** that the stored interval leaves out exactly these two constants ([section 3](energy-claims.md#3-the-g--0-rest-of-the-potential)).
