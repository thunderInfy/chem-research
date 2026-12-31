# How far does a mechanism with fewer reactions move the ignition delay?

Leaving reactions out of a mechanism is usually judged by comparing two numerical runs. Here we bound the difference between the two
models themselves: both delays are enclosed by certificates, and the difference is computed from the two intervals in exact arithmetic.

This is a statement about two models. It says nothing about real methane. "Reduced" means here that reactions are left out by a simple
rule. The result is no published reduced mechanism, and nobody proposed it as a good one.

## 1. The claim, fixed before the run

Sections 1 and 2 were written and committed before any delay was computed for this note.

> d = (tau_reduced - tau_full) / tau_full satisfies |d| <= 1e-3.

We ask this in three cases:

| case | T0 | pressure |
|---|---|---|
| 1 | 1500 K | 1 atm = 101325 Pa |
| 2 | 1500 K | 10 atm = 1013250 Pa |
| 3 | 1800 K | 1 atm = 101325 Pa |

- **Mixture.** CH4 : O2 : N2 = 1 : 2 : 7.52 by moles. Every other species starts at exactly zero.
- **Reactor.** Adiabatic, constant volume, ideal gas, as in [ignition-model.md](ignition-model.md).
- **Delay tau.** The first time at which T = T0 + 400 K.
- **Full mechanism.** GRI-Mech 3.0 as this repository reads it: 53 species, 325 reactions.
- **Reduced mechanism.** The same two files, without every reaction whose net change involves a species that contains N or more than two C
  atoms. A species that stands on both sides with the same coefficient has no net change, so it is a mere collider and does not count.
- **Verdict.** VERIFIED if the whole interval of |d| is at most 1e-3. REFUTED if the whole interval is above 1e-3. UNKNOWN otherwise.
- All three cases are reported, whatever comes out.

**What the rule leaves out.** We listed the reactions before the run. 325 are read, 120 are left out, 205 stay. 106 of the 120 change a species
with N. The other 14 change C3H7 or C3H8, the only species with more than two C atoms. Two reactions with N2 stay, because N2 is only a
collider there: `H+O2+N2<=>HO2+N2` (line 62 of `grimech30.dat`) and `CH2(S)+N2<=>CH2+N2` (line 226). N2 also stays as a third body and in the heat capacity.

**What was known before.** The claim was not made blind for case 1. [validated-ignition.md](validated-ignition.md) already had the certified delay of the
full mechanism in cases 1 and 2, and an unproven delay of the reduced one in case 1, 1.09843e-3 s. This gives d of about -1.6e-3, so we
expect REFUTED there. For cases 2 and 3 we knew no delay of the reduced mechanism, and for case 3 none of the full one.

## 2. From two delays to d

Let tau_full lie in [a, b] and tau_reduced in [c, e], with 0 < a <= b and 0 < c <= e. The quotient tau_reduced / tau_full grows with its
numerator and falls with its denominator. So

    c/b - 1  <=  d  <=  e/a - 1.

The ends are rational numbers, and we compute them exactly. Decimals are printed rounded outward. The two delays are treated as
independent, which can only make the interval wider. |d| lies between the smallest and the largest absolute value on this interval; the smallest is 0 if the interval contains 0.

**What is assumed.**

- Everything that [validated-ignition.md](validated-ignition.md), section 1, assumes for one delay: the files with the stated SHA-256 read as printed, the
  constants, one range of the NASA polynomials for each species, and the trusted programs.
- That the four intervals belong to the problems named above. The checker prints for each certificate which files, which initial state and
  which rule it has checked.
- For the full mechanism in cases 1 and 2 we use the intervals of [validated-ignition.md](validated-ignition.md) and do not check those certificates again.

The rate constants are taken as exact numbers in both models. Their real uncertainty is far larger than the widths here. It
does not enter d as defined, because both models use the same numbers.
