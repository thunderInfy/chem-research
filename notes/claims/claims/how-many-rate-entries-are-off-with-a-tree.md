Number: 60

| [How many rate entries are off, with a tree](#how-many-rate-entries-are-off-with-a-tree) | interval | `count1/tree_check.py` |

### How many rate entries are off, with a tree

- **Names in the code:** none of its own; it reads the two names of the block above.
- **Meaning:** The same number, in the interval given. Only the proof of the lower end differs: the certificate splits the problem into cases, "this entry is left out" and "this entry is kept", and bounds each case.
- **Answer:** an interval, no verdict, as above. A prototype.
- **Program:** `experiments/count1/tree_check.py`; [how to run it](detailed-balance.md#how-many-entries-are-off)
- **Our files:** `experiments/count1/tree_check.py`, `src/chemcert/__init__.py`, `src/chemcert/balance_count_check.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/count1/tree_search.py`, `experiments/count1/blocks.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** the head of the checker, and [detailed-balance.md](detailed-balance.md#how-many-entries-are-off).
- **Read by:** a language model (gpt-6.3-astra, high effort), once, on 30 December 2026, in a clean room. It read the proof and the code of the tree, and found both correct. It compared 65,536 generated trees with full enumeration and found no false bound. It did not run the program on real mechanism or thermo files, and it did not run the installed package or the interval library. It did not test sums with negative channels, or values near a boundary. It had two findings about the output: the program did not say which entries the count is over, so a bound for a part of a file could be taken for one of the whole file; and text of a rejected certificate could add a line that looks like a verdict. Both are repaired. The reader saw the version before this repair; the repair was read only by us. Our own tests compare the program with the count over all subsets for small networks and give it damaged certificates.
- **Assumptions:** printed by the function `count_assumptions`: those of the block above.
- **Not printed:** the one of the block above.
