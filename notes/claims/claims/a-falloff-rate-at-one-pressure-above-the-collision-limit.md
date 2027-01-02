Number: 80

| [A falloff rate at one pressure above the collision limit](#a-falloff-rate-at-one-pressure-above-the-collision-limit) | REFUTED or UNKNOWN | `chemcert.collision_check` |

### A falloff rate at one pressure above the collision limit

- **Names in the code:** `k(T, P) <= F k_lim(T) at every T in the range where k is defined, at each listed pressure of this pure gas. k is the sum over the same lines as for kinf, each with its falloff formula as printed: k = kinf Pr/(1 + Pr) G, Pr = k0 [M]/kinf, G the broadening factor of TROE or SRI, 1 for LOW alone; in reverse the printed REV rate if there is one, without a falloff factor, otherwise k/Kc. [M] is P/(RT) times the efficiency of the gas (1 if none is printed; for a line with (+X) X counts 1 and nothing else does), for a pure ideal gas, also where the real substance has another density or is not a gas. If T** = 0, there are two readings (a term 1, no term), and REFUTED holds for both. REFUTED: this is false, for at the point given k(T, P) > F k_lim(T). UNKNOWN: the certificate supplies no witness, which does not say that there is none. All numbers are taken as printed; what their rounding allows is not tested, because k(T, P) can rise or fall with each of them.`
- **Meaning:** In one pure bath gas (N2 unless you choose another), at the pressures listed, the rate that the falloff formula gives is at most F times the collision rate at every T of the range. This is about the rate itself, not about kinf.
- **Answer:** REFUTED: the certificate names a T and one of the pressures at which the rate is above F times the collision rate. T, P and gas are always printed with it, and for a line with (+X) that X is its only collider. Or UNKNOWN: the certificate supplies no such witness. The search tries 1 and 100 atm unless you choose others. It is never VERIFIED.
- **Program:** `src/chemcert/collision_check.py`; [how to run it](falloff-pressure.md#commands)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/collision_check.py`, `src/chemcert/falloff.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/transport.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/collision_search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** none is needed beyond the evaluation at one point in ball arithmetic. The formulas and their conditions: [falloff-pressure.md](falloff-pressure.md#now-certified).
- **Read by:** the proofs were read four times, and the checker with its falloff code three times, by a language model (gpt-6.3-astra), the checker on 30 December 2026. It found faults each time. In the third reading it could run the checkers, and it found no false verdict for a species with one transport entry and a positive mass. The repairs after it were reviewed only by us ([what happened](#repaired-the-collision-checkers-could-accept-false-certificates-30-december-2026)).
- **Assumptions:** those of the block above, and a pure ideal gas, also at 100 atm, where the real substance has another density or is not a gas.
- **What it does not say:** Digits as printed; what their rounding allows is not tested.
