Number: 90

| [The sum of all rates of A + B against the collision limit](#the-sum-of-all-rates-of-a--b-against-the-collision-limit) | verdict | `chemcert.collision_total_check` |

### The sum of all rates of A + B against the collision limit

- **Names in the code:** `the sum of k over the listed channels of A + B is <= F k_lim at every T in the range and every pressure. A sum with high-pressure limits is about printed constants and not about a pressure: kinf(T) of each falloff line, in reverse the printed REV rate if there is one, otherwise kinf/Kc, and each PLOG line at its highest printed pressure`
- **Meaning:** The sum of k over the listed reactions of the same two reactants is at most F times their collision rate, at every T of the range and every pressure. A sum "with high-pressure limits" is about printed constants, kinf(T) for each falloff line, and not about the total rate at any pressure.
- **Answer:** VERIFIED, REFUTED or UNKNOWN, with a class that says what the sum covers (constant `MEANING`). For an incomplete sum VERIFIED is about the listed reactions only. A pair with a species whose transport entries differ gets no verdict.
- **Program:** `src/chemcert/collision_total_check.py`; [how to run it](collision-limit.md#commands)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/collision_total_check.py`, `src/chemcert/collision_check.py`, `src/chemcert/falloff.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/transport.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/collision_search.py`, `src/chemcert/collision_total.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** [collision-limit.md, all reactions of A + B](collision-limit.md#all-reactions-of-a--b-together) and [PLOG at every pressure](collision-limit.md#plog-rates-at-every-pressure).
- **Read by:** the checker was read three times, on 30 December 2026, by a language model (gpt-6.3-astra). It found faults each time. In the third reading it could run the checkers, and it found no false verdict for a species with one transport entry and a positive mass. The repairs after it were reviewed only by us ([what happened](#repaired-the-collision-checkers-could-accept-false-certificates-30-december-2026)).
- **Assumptions:** printed by the function `assumptions` of the checker: those of the block above. A REFUTED sum is about the temperature of its item only. A REFUTED sum extends to the total at that temperature if the rates left out are defined and not negative there; this is sufficient, not necessary. The checker prints for each REFUTED sum what is left out and whether it extends.
