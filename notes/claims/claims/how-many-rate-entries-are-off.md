Number: 50

| [How many rate entries are off](#how-many-rate-entries-are-off) | interval | `chemcert.balance_count_check` |

### How many rate entries are off

- **Names in the code:** `fewest entries to leave out so that kf/kr of all others is within F of some thermodynamic data at T, as printed`, `fewest entries to leave out so that kf/kr of all others is within F of some thermodynamic data at T, compatible`
- **Meaning:** The smallest number of entries to leave out, so that some thermodynamic data bring every other tested entry within F at this one T, lies in the interval given.
- **Answer:** an interval, no verdict. The list of entries behind the upper end is one sufficient set, not "the wrong reactions".
- **Program:** `src/chemcert/balance_count_check.py`; [how to run it](detailed-balance.md#running-the-programs)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/balance_count_check.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/balance_count_search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** the head of the checker, and [detailed-balance.md](detailed-balance.md#how-many-entries-are-off).
- **Read by:** a language model (gpt-6.3-astra, high effort), twice, on 30 December 2026, each time in a clean room. The first time it had no python-flint, so it did not run the original checker. The second time it ran the repaired one. The first reading found counts that were too high within the printed digits, and text of the certificate that could add lines to the output. The second found no wrong count, but options that were tested only in the first record of a certificate. The repairs were reviewed only by us ([what happened](#repaired-the-thermo-and-detailed-balance-checkers-30-december-2026)).
- **Assumptions:** printed by the function `count_assumptions`: those of the block above at one T.
- **Not printed:** the one of the block above.
