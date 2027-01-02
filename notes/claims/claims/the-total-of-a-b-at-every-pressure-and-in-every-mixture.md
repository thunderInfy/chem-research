Number: 100

| [The total of A + B at every pressure and in every mixture](#the-total-of-a--b-at-every-pressure-and-in-every-mixture) | VERIFIED or UNKNOWN | `chemcert.collision_total_check` |

### The total of A + B at every pressure and in every mixture

- **Names in the code:** `the total k(T, P, mixture) of all channels of A + B is <= F k_lim at every T in the range, at every pressure and in every mixture. Each plain and PLOG rate counts with its value, and each falloff line with an upper bound: max(0, kinf) for LOW alone, max(0, kinf) max(1, Fcent) for TROE, max(0, kinf d) T^e max(1, B) for SRI, each divided by Kc if the rate is a reverse one from thermo data. For the printed REV rate of a falloff line no such bound is certified here, for its forward rate it is`
- **Meaning:** All reactions of the same two reactants together, falloff lines included, stay below F times their collision rate, whatever the pressure and the mixture. Each falloff line counts with an upper bound of its rate. Pairs with a channel for which no such bound is certified here are listed with the reason and get no verdict.
- **Answer:** VERIFIED or UNKNOWN, never REFUTED: a sum of upper bounds above the limit shows nothing. UNKNOWN can also mean that the certificate gives no bound. The class is called "total at every pressure".
- **Program:** `src/chemcert/collision_total_check.py`; [how to run it](falloff-pressure.md#commands)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/collision_total_check.py`, `src/chemcert/collision_check.py`, `src/chemcert/falloff.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/transport.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/collision_search.py`, `src/chemcert/collision_total.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** [falloff-pressure.md, section 1](falloff-pressure.md#1-the-bounds-on-paper), Propositions 1 and 3.
- **Read by:** the proofs were read four times, and the checker with its falloff code three times, by a language model (gpt-6.3-astra), the checker on 30 December 2026. It found faults each time. In the third reading it could run the checkers, and it found no false verdict for a species with one transport entry and a positive mass. The repairs after it were reviewed only by us ([what happened](#repaired-the-collision-checkers-could-accept-false-certificates-30-december-2026)).
- **Assumptions:** those of the block above, and no negative concentration.
