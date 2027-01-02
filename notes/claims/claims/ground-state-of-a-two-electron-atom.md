Number: 420

| [Ground state of a two-electron atom](#ground-state-of-a-two-electron-atom) | interval | `chemcert.twoel.he_check` |

### Ground state of a two-electron atom

- **Names in the code:** `two-electron-atom-1`
- **Meaning:** The lowest energy of two electrons around one fixed point nucleus of charge Z, without relativity, lies in the interval given; so does the ionisation energy that follows from it.
- **Answer:** an interval, with PROVEN or UNKNOWN. A certificate that is not of the right form is REFUSED.
- **What it does not say:** The measured ionisation energy of helium lies outside the interval, because the motion of the nucleus and relativity are left out.
- **Program:** `src/chemcert/twoel/he_check.py`; [how to run it](../experiments/twoel/README.md)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/twoel/he_check.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/twoel/he_find.py`
- **Outside packages:** `python-flint`
- **Proof:** two-electron-helium.md, [the separator](two-electron-helium.md#4-the-separator-ρ--5z²8) and [the two bounds](two-electron-helium.md#5-the-two-bounds).
- **Read by:** no proof assistant, and nobody outside the team has checked the proof ([section 7](two-electron-helium.md#7-what-is-trusted-and-limits)). The "independent reading" that the note reports was made by a language model that saw only the files it was given. It found no error in the bounds and got the same intervals with its own program. It did not run `he_check.py` with python-flint.
- **Assumptions:** the lines "Assumptions:", printed by the function `report` when the answer is PROVEN: a fixed point nucleus, no relativity.
- **Not printed:** the textbook theorems that the proof uses (self-adjointness, the levels of hydrogen, the spectral theorem).
