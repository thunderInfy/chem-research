Number: 430

| [Two lowest levels of H2+](#two-lowest-levels-of-h2) | interval | `chemcert.twoel.h2plus_check` |

### Two lowest levels of H2+

- **Names in the code:** `h2plus-1`
- **Meaning:** For one electron and two fixed protons at distance R, without relativity and without the repulsion 1/R of the protons, the lowest even level and the lowest odd level lie in the intervals given.
- **Answer:** two intervals, each of which can be UNKNOWN. A certificate that is not of the right form is REFUSED. The program also prints two numbers that a lower bound for H2 may use.
- **What it does not say:** This program does not bound H2 itself; [the next one](#ground-state-of-h2-at-one-distance) does. The bounds are not bounds for the molecule in nature.
- **Program:** `src/chemcert/twoel/h2plus_check.py`; [how to run it](h2plus-exact.md)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/twoel/h2plus_check.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/twoel/h2plus_find.py`
- **Outside packages:** none
- **Proof:** [h2plus-exact.md, in the order of the code](h2plus-exact.md#proof-in-the-order-of-the-code).
- **Read by:** not recorded.
- **Assumptions:** the constant `ASSUMPTIONS`, printed by the program: fixed point nuclei, no relativity, Coulomb's law.
