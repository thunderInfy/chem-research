Number: 10

| [cp/R of the printed coefficients](#cpr-of-the-printed-coefficients) | verdict | `chemcert.check` |

### cp/R of the printed coefficients

- **Names in the code:** `cp/R>0`, `cp/R>=5/2 as printed`
- **Meaning:** For one species, the heat capacity polynomials with the coefficients exactly as printed are positive (or, for a gas species, at least 5/2) at every T of the stated range.
- **Answer:** VERIFIED, REFUTED or UNKNOWN.
- **Program:** `src/chemcert/check.py`; [how to run it](../README.md#run-it)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** the head of the checker; results in [gri30-thermo.md](gri30-thermo.md#results).
- **Read by:** a language model (gpt-6.3-astra, high effort), twice, on 30 December 2026, each time in a clean room. The first time it had no python-flint, so it did not run the original checker. The second time it ran the repaired one. The first reading found no way to a false verdict on this claim, but gas species that the reader missed without a word and certificates of a wrong form that were accepted. The second found no way to a false verdict on this claim. The repairs were reviewed only by us ([what happened](#repaired-the-thermo-and-detailed-balance-checkers-30-december-2026)).
- **Assumptions:** printed for each claim by the function `assumptions` of the checker. The main ones: Tmid and the range limits are exact as printed; at Tmid both polynomials are tested; 5/2 is the limit for an ideal gas.
