Number: 70

| [One rate constant against the collision limit](#one-rate-constant-against-the-collision-limit) | verdict | `chemcert.collision_check` |

### One rate constant against the collision limit

- **Names in the code:** `k <= F k_lim at every T in the range; for a falloff line k is its printed high-pressure rate constant kinf(T), in reverse the printed REV rate if there is one, otherwise kinf/Kc`
- **Meaning:** For one direction of a reaction with two reactant molecules, k(T) is at most F times the Lennard-Jones collision rate at every T of the range. **For a falloff line k is the printed kinf(T), not the rate at any pressure**; an earlier version of our text got this wrong ([correction of 29 December 2026](survey.md#correction-29-december-2026-falloff-lines)).
- **Answer:** VERIFIED, REFUTED or UNKNOWN. For PLOG rates it holds at every pressure, given the usual interpolation in ln P.
- **Program:** `src/chemcert/collision_check.py`; [how to run it](../README.md#run-it)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/collision_check.py`, `src/chemcert/falloff.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/transport.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/collision_search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** the head of the checker, and [collision-limit.md](collision-limit.md#method); for falloff, [what is tested](collision-limit.md#falloff-lines-what-is-tested).
- **Read by:** the checker was read three times, on 30 December 2026, by a language model (gpt-6.3-astra). It found faults each time. In the third reading it could run the checkers, and it found no false verdict for a species with one transport entry and a positive mass. The repairs after it were reviewed only by us ([what happened](#repaired-the-collision-checkers-could-accept-false-certificates-30-december-2026)).
- **Transport entries that differ:** a direction with such a reactant is REFUTED or UNKNOWN, never VERIFIED. k_lim is then taken with the largest sigma and the largest eps of all entries, which is an upper bound for every entry and every mix, because Omega falls with T/eps for every T/eps > 0 ([the argument](collision-limit.md#transport-entries-that-differ-only-refuted)). The checker prints all entries and accepts no upper bound of k/k_lim there. This rule is newer than the readings above; only we have reviewed it.
- **Assumptions:** printed by the function `assumptions` of the checker. The main one: k_lim is a model with a fitted collision integral, taken as exact. It is not a law of nature, and a rate above it is not proved impossible.
