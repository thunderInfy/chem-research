# Gap conditions for the ground state with LDA exchange: float study

Companion of `notes/lda-lower-bound.md`. Nothing here is a proof.

## Expectation, written before the first run

All in Ry, exchange only, one number nu for all k. "Local margin" is min over k of the lowest level of
Q(H - (8/9) c rho^(1/3))Q minus the top of the occupied bands; "global margin" is the same with a share s of the kinetic
energy and the potential U_s of the note subtracted, and with the price of the occupied states added.

| crystal | gap | local margin | global margin | reason |
|---|---|---|---|---|
| fcc helium | 1.1 to 1.2 | about +0.8, passes | about +0.2, uncertain in sign | the mean of rho^(1/3) is at most 0.27, so the shift is at most 0.35 |
| fcc argon | 0.6 | about +0.2, probably passes | negative | the mean of rho^(1/3) is at most 0.32; the kinetic share costs more than what is left |
| diamond | 0.30 | about -0.3, fails | negative | rho^(1/3) is about 0.45 everywhere, so the shift is about 0.6 |
