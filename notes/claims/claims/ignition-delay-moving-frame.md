Number: 390

| [Ignition delay, moving frame](#ignition-delay-moving-frame) | interval | `vign1/check_frame.py` |

### Ignition delay, moving frame

- **Names in the code:** none; the program is the kind.
- **Meaning:** The same claim as in the block above, proved in coordinates that follow the solution. This reaches methane with GRI-Mech 3.0. If the output says NOT THE WHOLE MECHANISM, the claim is about the file without the reactions that it lists; both checkers can do this.
- **Answer:** an interval with VERIFIED, or UNKNOWN. There is no REFUTED.
- **Program:** `experiments/vign1/check_frame.py`; [commands](validated-ignition.md#8-commands)
- **Our files:** `experiments/vign1/check_frame.py`, `experiments/vign1/check.py`, `experiments/vign1/reactor.py`, `src/chemcert/__init__.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/outward.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/vign1/certify.py`, `experiments/vign1/search.py`
- **Outside packages:** `python-flint`, `numpy`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above. The hole in the reader was found by an attack on this checker: a forged methane file passed.
- **Proof:** [validated-ignition.md, the same argument in a moving frame](validated-ignition.md#the-same-argument-in-a-moving-frame). That the matrix J in the program is the derivative of f is tested, not proven: [ignition-model.md, section 1.10](ignition-model.md#110-j-is-the-derivative-of-f).
- **Outputs:** the nine methane runs are in the [records](../experiments/vign1/records/README.md), with the hashes of the certificates and of the trusted files.
- **Read by:** us, and a language model of the same family that attacked it. It found no error in the mathematics and one hole, a file that changes between two readings, since repaired. The repairs after the fifth attack have been attacked by nobody else ([the attack](attack-moving-frame.md)). A language model of another family (gpt-6.3-astra) read the proof and the program too. On 1 January 2027 it ran the program on our hydrogen certificate for 1100 K: VERIFIED. It had no methane files ([the reading](theorems-kinetics.md#fifth-reading)).
- **Assumptions:** as in the block above, printed by the same function.
- **Not printed:** NumPy's doubles are trusted: bounds are rounded up with `nextafter`, which needs gradual underflow (no flush to zero). A run that crosses a Tmid is refused ([section 1](validated-ignition.md#1-the-claim-and-what-it-assumes)). The program refuses a start at which the heat capacity of the gas is not positive, and it uses the temperature range of every declared species. The recorded run is older than these two checks; two tests do the same for our cases ([gaps G13 and G15](theorems-kinetics.md#gaps-found)).
