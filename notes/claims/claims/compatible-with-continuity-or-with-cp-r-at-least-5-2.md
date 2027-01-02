Number: 20

| [Compatible with continuity, or with cp/R at least 5/2](#compatible-with-continuity-or-with-cpr-at-least-52) | verdict | `chemcert.check` |

### Compatible with continuity, or with cp/R at least 5/2

- **Names in the code:** `compatible with continuity`, `compatible with cp/R>=5/2`
- **Meaning:** Some coefficients that round to the printed digits make cp, h and s all continuous at Tmid (or give cp/R at least 5/2 on the whole range).
- **Answer:** VERIFIED, REFUTED or UNKNOWN.
- **What it does not say:** VERIFIED is not about the printed polynomial itself, which may fail. The two claims do not combine: we have not shown that one set of coefficients does both. REFUTED for continuity means that the file is inconsistent with its own digits, not that the jump is large enough to matter.
- **Program:** `src/chemcert/check.py`; [how to run it](../README.md#run-it)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** the head of the checker; results in [gri30-thermo.md](gri30-thermo.md#results).
- **Read by:** a language model (gpt-6.3-astra, high effort), twice, on 30 December 2026, each time in a clean room. The first time it had no python-flint, so it did not run the original checker. The second time it ran the repaired one. The first reading found no way to a false verdict on this claim, given that the sign of a printed zero is ignored, which was not said. It found valid certificates that are refused. The second found no way to a false verdict on this claim, but one more valid certificate that was refused. The repairs were reviewed only by us ([what happened](#repaired-the-thermo-and-detailed-balance-checkers-30-december-2026)).
- **Assumptions:** printed for each claim by the function `assumptions` of the checker. The main ones: coefficients were rounded to nearest, a zero printed with an exponent is exactly zero, and the sign of a printed zero is ignored. "Flips with wide zeros" means that the search found no refutation once such zeros count as rounded; **the checker does not verify that none exists** ([details](gri30-thermo.md#how-the-verdicts-depend-on-the-assumptions)). YAML files drop trailing zeros, so use the CHEMKIN file here.
