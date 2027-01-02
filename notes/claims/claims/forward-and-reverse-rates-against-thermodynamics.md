Number: 40

| [Forward and reverse rates against thermodynamics](#forward-and-reverse-rates-against-thermodynamics) | verdict | `chemcert.balance_check` |

### Forward and reverse rates against thermodynamics

- **Names in the code:** `kf/kr within F of some thermodynamic data at T, as printed`, `kf/kr within F of some thermodynamic data at every T in the range, as printed`, `kf/kr within F of some thermodynamic data at some T in the range, as printed`, `kf/kr within F of the file's thermo data at T, as printed`, `compatible with kf/kr within F of some thermodynamic data at T`, `compatible with kf/kr within F of some thermodynamic data at every T in the range`, `compatible with kf/kr within F of some thermodynamic data at some T in the range`, `compatible with kf/kr within F of the file's thermo data at T`
- **Meaning:** There is thermodynamic data (or: the mechanism's own thermo file is such data) for which kf/kr of every tested entry is within a factor F of the equilibrium constant, at the stated T, at every T of the range, or at some T of it.
- **Answer:** VERIFIED, REFUTED or UNKNOWN, once with the rate parameters as printed and once for "compatible with", where they may be any values that round to the printed digits.
- **What it does not say:** REFUTED does not mean that the mechanism is wrong: some authors choose measured rates for both directions on purpose. VERIFIED gives one free number per species at each T, not a fit that could be used as thermo data. Reactions whose k depends on pressure (falloff, PLOG) and those without two explicit rates are not tested; the report counts them. An ordinary line with M is tested, since M cancels in kf/kr.
- **Program:** `src/chemcert/balance_check.py`; [how to run it](../README.md#run-it)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/balance_search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** the head of the checker, and [detailed-balance.md](detailed-balance.md#what-is-certified-and-what-is-only-sampled).
- **Read by:** a language model (gpt-6.3-astra, high effort), twice, on 30 December 2026, each time in a clean room. The first time it had no python-flint, so it did not run the original checker. The second time it ran the repaired one. The first reading found false REFUTED answers within the printed digits, and verdicts printed with the F and range of another certificate. The second found no way to a false verdict, but options that were tested only in the first record of a certificate. The repairs were reviewed only by us ([what happened](#repaired-the-thermo-and-detailed-balance-checkers-30-december-2026)).
- **Assumptions:** printed by the function `assumptions` of the checker. The main ones: ideal gas and mass action, and every tested line with integer coefficients is an elementary step. A line with fractional coefficients is tested as formal mass action and named. The tests against the file's own thermo data use the low polynomial at Tmid and concentrations in mol/cm3. Within the printed digits, the rate parameters are chosen anew at each T, and a zero A printed without an exponent stands for an interval.
- **Not printed:** a `REV` line shares the third-body efficiencies of its reaction, so that M cancels in kf/kr ([note](detailed-balance.md#assumptions-that-matter)).
