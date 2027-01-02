Number: 410

| [Ignition delay with reactions left out](#ignition-delay-with-reactions-left-out) | verdict | `vign1/reduction_error.py` |

### Ignition delay with reactions left out

- **Names in the code:** none; the program is the kind.
- **Meaning:** |d| ≤ 1e-3 for d = (tau_reduced − tau_full) / tau_full. tau_full is the ignition delay of the block [moving frame](#ignition-delay-moving-frame) for the two files as printed, tau_reduced the delay for the same files without the reactions that a stated rule leaves out, with the same mixture, T0, pressure and rise.
- **Answer:** VERIFIED, REFUTED or UNKNOWN, with an interval of d. REFUTED means that |d| is above 1e-3 on the whole interval. We have six cases, all for one methane mixture and GRI-Mech 3.0. With 120 of 325 reactions left out: REFUTED at 1500 K and 1 atm, REFUTED at 1500 K and 10 atm, VERIFIED at 1800 K and 1 atm ([table](reduction-error.md#4-certificates-and-verdicts)). With only the 106 left out that change a species with N: VERIFIED at the same three points ([table](reduction-error.md#7-the-n-rule-alone-certificates-and-verdicts)).
- **What it does not say:** It compares two models. It does not say that either is close to real methane, or that a mechanism is good or bad. It says nothing about other temperatures, pressures or mixtures, nor which of the reactions left out causes the change, nor anything about another quantity, such as the amount of NO.
- **Program:** `experiments/vign1/reduction_error.py`; [commands](validated-ignition.md#8-commands)
- **Our files:** `experiments/vign1/reduction_error.py`, `src/chemcert/__init__.py`, `src/chemcert/outward.py`, `src/chemcert/source.py`
- **Search, not trusted:** none of its own. The two certificates come from `experiments/vign1/certify.py`.
- **Outside packages:** `python-flint`
- **Rests on:** two outputs of `check_frame.py`, which this program reads as text. It opens no certificate and no mechanism, and it cannot see whether a text was changed or made up. So the verdict also needs every file in the block [moving frame](#ignition-delay-moving-frame), and the two outputs have to be real. The program only checks that both say VERIFIED, that problem and input files are the same, and that reactions are left out in the first and not in the second. The nine outputs that we used are in the [records](../experiments/vign1/records/README.md).
- **Proof:** [reduction-error.md, section 2](reduction-error.md#2-from-two-delays-to-d).
- **Read by:** us, and two language models, once each, on 31 December 2026: an OpenAI model read the argument and computed the three intervals again with its own code, and a Claude model read the input handling of the program. Neither found a wrong verdict, and only we have read the corrections since then. Neither covered the certificates or the reactor equations ([what they covered](reduction-error.md#4-certificates-and-verdicts)). Both came before the three runs with 106 reactions left out, which only we have read. A language model's reading is not a proof check by a person.
- **Assumptions:** those of the block [moving frame](#ignition-delay-moving-frame), and that the two texts are outputs of that checker. The last lines of the output name them.
- **Not printed:** how the two texts were made. The threshold 1e-3 is fixed in the program; the cases were fixed before the runs. With 120 reactions left out, case 1 was not blind ([section 1](reduction-error.md#1-the-claim-fixed-before-the-run)); with 106, none of the three was ([section 6](reduction-error.md#6-the-n-rule-alone-the-claim-fixed-before-the-run)).
