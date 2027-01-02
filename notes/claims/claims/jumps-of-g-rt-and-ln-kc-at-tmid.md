Number: 30

| [Jumps of g/RT and ln Kc at Tmid](#jumps-of-grt-and-ln-kc-at-tmid) | interval | `chemcert.check` |

### Jumps of g/RT and ln Kc at Tmid

- **Names in the code:** `g/RT-jump`, `ln-Kc-jumps`
- **Meaning:** The jump at Tmid of g/RT of a species, or of ln Kc of a reaction, computed with the printed coefficients, lies in the interval given.
- **Answer:** an interval, marked VERIFIED or UNKNOWN. If you give a limit with `--threshold`, also whether the jump exceeds it: YES, NO or UNKNOWN. There is no default limit.
- **Program:** `src/chemcert/check.py`; [how to run it](../README.md#run-it)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** the head of the checker; results in [gri30-thermo.md](gri30-thermo.md#results).
- **Read by:** a language model (gpt-6.3-astra, high effort), twice, on 30 December 2026, each time in a clean room. The first time it had no python-flint, so it did not run the original checker. The second time it ran the repaired one. The first reading found a false count of jumps above the limit, and false or unsupported intervals for ln Kc (a photon, species without a common range). The second found a jump of ln Kc that was VERIFIED for a photon written as a collider, `(+HV)`. The repairs were reviewed only by us ([what happened](#repaired-the-thermo-and-detailed-balance-checkers-30-december-2026)).
- **Assumptions:** printed for each claim by the function `assumptions` of the checker. The main ones: ideal gas for ln Kc, and reactions with their own `REV` rate are left out. A jump of ln Kc is claimed only where every net participant is a gas with thermo data on both sides of that temperature, and not for a reaction with a photon. The checker counts and names what is left out for these reasons.
