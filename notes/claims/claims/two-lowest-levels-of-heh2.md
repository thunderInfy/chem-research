Number: 440

| [Two lowest levels of HeH2+](#two-lowest-levels-of-heh2) | interval | `chemcert.twoel.heh2plus_check` |

### Two lowest levels of HeH2+

- **Names in the code:** `heh2plus-1`
- **Meaning:** For one electron and two fixed nuclei of the charges and at the rational distance R of the certificate, without relativity and without the repulsion of the nuclei, the lowest level and the second level lie in the intervals given.
- **Answer:** two intervals, or UNKNOWN for both. A certificate that is not of the right form is REFUSED. The program also prints two numbers that a lower bound for two electrons may use: they are not above the first and the second min-max value, which need not be eigenvalues (spatial functions, not spin copies). We have one certificate, for charges 2 and 1 at R = 73/50 bohr.
- **What it does not say:** This program gives no useful interval for HeH+, which has two electrons: the first of the two numbers is a crude lower bound of its energy, and there is no upper bound. The intervals hold at one distance only. They are not bounds for the molecule in nature.
- **Program:** `src/chemcert/twoel/heh2plus_check.py`; [how to run it](heh2plus-exact.md)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/twoel/heh2plus_check.py`, `src/chemcert/twoel/h2plus_check.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/twoel/heh2plus_find.py`
- **Outside packages:** none
- **Proof:** [heh2plus-exact.md, in the order of the code](heh2plus-exact.md#proof-in-the-order-of-the-code-proven).
- **Read by:** a language model (gpt-6.3-astra, high effort), once, on 30 December 2026, in a clean room with only the proof, the program with the modules it imports, the certificate and the H2+ note. It found no error in the nine steps of the proof or in the bounds, but sentences that were wrong or too broad. It ran the checker; before opening it, it had computed N and H with its own code, and all six entries are equal exactly. Its own bound for B gave slightly sharper lower ends; with the checker's constant all six endpoints agree. It did not see the tests or the search. The corrections after it were reviewed only by us. No person outside the team has read it ([limits](heh2plus-exact.md#limits)).
- **Assumptions:** the constant `ASSUMPTIONS`, printed by the program: fixed point nuclei, no relativity, Coulomb's law.
