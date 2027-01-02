Number: 380

| [Ignition delay, boxes](#ignition-delay-boxes) | interval | `vign1/check.py` |

### Ignition delay, boxes

- **Names in the code:** none; the program is the kind.
- **Meaning:** For the two files as printed, in an ideal constant-volume reactor from the given initial state, T stays below T0 + rise up to time a and is above it at time b. So the first time at which T reaches T0 + rise lies in [a, b].
- **Answer:** an interval with VERIFIED, or UNKNOWN. There is no REFUTED.
- **What it does not say:** It is about the model, not about the real gas.
- **Program:** `experiments/vign1/check.py`; [commands](validated-ignition.md#8-commands)
- **Our files:** `experiments/vign1/check.py`, `experiments/vign1/reactor.py`, `src/chemcert/__init__.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/outward.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/vign1/search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above. The search also uses the checker's own reactor model.
- **Proof:** [validated-ignition.md, section 2](validated-ignition.md#2-the-argument). That the matrix J in the program is the derivative of f is tested, not proven: [ignition-model.md, section 1.10](ignition-model.md#110-j-is-the-derivative-of-f).
- **Outputs:** the [records](../experiments/vign1/records/README.md) have none of this program alone. They have those of the two programs below, which use its reactor and its input lines.
- **Read by:** "read by us" for the argument; a reader of this checker alone is not recorded.
- **Assumptions:** the lines "Model:" and "Constants:", printed by the function `describe_inputs`: adiabatic, constant volume, ideal gas, mass action, the files exactly as printed.
- **Not printed:** a run that crosses a Tmid is refused ([section 1](validated-ignition.md#1-the-claim-and-what-it-assumes)). The program refuses a start at which the heat capacity of the gas is not positive, and it uses the temperature range of every declared species. The recorded run is older than these two checks; two tests do the same for our cases ([gaps G13 and G15](theorems-kinetics.md#gaps-found)).
