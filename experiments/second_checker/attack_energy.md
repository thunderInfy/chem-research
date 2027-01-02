*The report of the clean-room attack on `second_energy.py`, unchanged below this line; sha256 of the original file: 6c4cf5de815d2cccafe8a3012b9327ce0850beb632d6bd295e108c4ff7504f4c. Never hand it to a clean room. Our comments are in `expected.md`, section 6.*

HOLDS: I re-derived every step of `second_energy.py` and attacked it by experiment, and found no way to make it print `PROVED IF GAP` with an interval that does not follow from GAP. Its own tests, however, would miss many serious errors (finding 1).

"By hand" below means derived on paper from SPEC.md and compared with the code. "Run" means executed here. Line numbers refer to `/work/second_energy.py`. My float results are evidence, not proof.

# 1. Findings, most serious first

None of these can make a `PROVED IF GAP` printed by the present code false.

**F1. The program's own tests do not cover the part that produces the answer.** `tests`, l.1204-1212; `point_test`, l.1147-1201; `energy`, l.1217-1270.
- What is wrong: `tests()` handles wedge 0 only. It never calls `energy` or `density`, never compares mu, mbar, the means of Tr[(1-F)M] or the density matrix with anything, and never compares `residual(z,pg).T`. `point_test` rebuilds the residual at a point with its own factor 2 (l.1197-1201), so it says nothing about the `T` that is used. The checks of tau and e repeat the same formulas at higher precision, so a wrong formula passes.
- Failure: in a copy, deleting the residual term (l.1260) gives diamond-a the lower end 10.426859. That is false: a float trial energy for that crystal is 9.9304. No test can notice it. With `B=4*nu+...` (l.1240) the upper end becomes 2.5233, also false and also unnoticed. Section 3 has the full list.
- Printed result false because of it? No. The present lines are right; this concerns later edits and how much "all PASS" is worth.
- Smallest repair: add a check that the upper end is at least an independently computed trial energy, and that the lower end is at most one; compare q, tr, R, |s|^2, a and c_K with a direct quadrature; compare `residual().T` with point values.

**F2. The Taylor centre is written down three times.** `CENTER` l.482; the literals in `geometry` l.494; `rho2=5*m.u2/16` l.519.
- What is wrong: `geometry()` checks the radius about the literal (1/2,1/4,0), not about `CENTER`.
- Failure: with `CENTER=(1/2,1/4,1/4)` in a copy, geometry, all program tests and the whole run pass, while the radius used in e is no longer the one proved.
- Printed result false? No, the three agree today.
- Smallest repair: compute both the radius check and `rho2` from `CENTER`.

**F3. `python3 -OO` loses the result.** l.1314 uses `__doc__.partition`, and `-OO` removes docstrings. Run: all the work is done, then `UNKNOWN AttributeError`, exit 1. This fails safely. Repair: `(__doc__ or '')`. Plain `-O` is harmless: `check` (l.188) is a function, not an `assert`. Run: same interval as without `-O`.

**F4. The UNKNOWN line can contain text from the input file.** `npy` l.234, handler l.1324. A hostile header key gives the line `UNKNOWN KeyError 'PROVED IF GAP'`, exit 1. The program does not claim a proof here, but a plain `grep "PROVED IF GAP"` would be fooled. A newline in the key is escaped, so the text cannot get a line of its own. Repair: print only the exception type, or require callers to match the whole line and exit code 0.

**F5. Cosmetic.** l.1256 prints `mu >=` through the round-up format. The number is already a 15-digit decimal (l.1249), so the value is right. With `--nu 1e5000` the UNKNOWN text is appended to the unfinished `sha256 ...` line.

# 2. The nine questions

| # | Verdict | What was done |
|---|---|---|
| 1 Final formula | HOLDS | By hand: both ends derived independently (below), including signs, spin 2, 8 electrons, cell volume, Hartree constant, Ewald constant, H1-H3 and rounding. Run: float evaluation of every ingredient for argon-a, diamond-a and a third file; trial energies lie below the printed upper ends. |
| 2 Whole zone | HOLDS | By hand: hull degree, rounding loss, pivots, wedge shares, symmetry of columns and stored potential. Run: sampled eps, mu, mbar lie inside the bounds; H_v symmetric over 48 operations at 3 points to 5.7e-14; Bernstein and pivots against fractions. |
| 3 Taylor projectors | HOLDS | By hand: e = dl(2P*+dl), rows outside the cube, both places where 8e enters. Run: exact against Taylor at all wedge vertices, Gamma and 12 random k; the actual error is 16.1 (argon) and 3.5 (diamond) times below e. |
| 4 Outside the finite set | HOLDS | By hand: exact shells up to N, remainder from n+1, no gap at the join, two-atom factor 2, extinctions. Run: partial sums of the actual tail lie below tau for three files. The remainder past the shells rests on the hand derivation. |
| 5 q and residual | HOLDS | By hand: all three Gram blocks, every convolution row, monomial moments. Run: q equal to 15 digits, R equal to within the projector error. |
| 6 Density term | HOLDS | By hand, including S^-1-(1-F)=F^2 S^-1. Run: a and c_K equal to 13 or more digits. For argon-a the trial energy is only 0.0037 below the upper end. |
| 7 Arithmetic | HOLDS | By hand, including exponent ranges. Run: about 1750 rounds of each interval and polynomial operation against exact fractions, no failure. exp's tail term rests on the hand check (section 3). |
| 8 Reader | HOLDS | Run: 83 hostile variants in the reader, none unexpected; 4 of these files through the whole program. |
| 9 Control flow | HOLDS | Run: `-O`, `-OO`, 11 edge values of nu and beta', bad `--threads`. By hand: no path reaches l.1319 after an exception; an empty wedge list cannot come from a file. |

**1, my derivation.** Let A = Ht - nu, B0 = 8 nu + 2 tr[(1-F)M] - |s|^2/2, with zone means throughout.
- Replacing the true potential by v costs at most tau per electron, and the projectors at most e, so 8 tau + 8 e at each end.
- Lower end: completing the square in the density leaves -|s|^2/2 and twice the sum of the four lowest eigenvalues. Replacing S^-1 by 1-F costs 2 mbar q/(1-eps). The residual costs 2R/(delta(1-eps)), with delta = beta + mu/(1+eps) and beta = beta' - e - nu.
- Upper end: the projector on the trial columns is an admissible state. It costs the same 2 mbar q/(1-eps) plus half the squared norm of (trial density - s), at most (a + 2 c_K q)^2/2.
- These are l.1259-1268, and the rounding at each end goes outward.
- H1 follows from GAP because v with its zero tail is itself in (W), then Weyl costs e. H2 and H3 are checked at l.1253-1254, and beta > 0 at l.1305 and l.1253. Nothing else is assumed beyond the model of SPEC section 1 and the software named in the docstring.

**2.** The Bernstein degree is max(shape)-1, checked against the true degree at l.889. The row-sum loss (err+1 per entry) covers coefficient errors and division floors. The pivots prove -M - mu > 0 on the whole hull, not at samples. The shares are 3/8, 3/8, 1/4 with Jacobian 6 p^2 v. v is rounded once per star, so symmetry holds for the stored potential, and X is carried along unchanged.

**3.** Ht contains the Taylor projectors everywhere, with rows outside the cube exactly zero. Those rows are covered by Bt. The same Ht is used in M, in the residual and in the theorem. e is an operator-norm bound uniform in k; it enters as 8e at each end and once in beta.

**4.** Trial columns have finite support, so the residual contains every row that the potential and the projectors can reach. Density coefficients beyond 2K vanish. Those beyond the stored s are included in a (l.956-980).

**5.** The residual is exact for the rounded columns, with intervals for the irrational constants. Means use exact monomial moments, so no quadrature nodes enter the proof (the 8/9 nodes at l.1068 are only a test). The mean of the residual is enough because delta and eps are uniform bounds; the maximum is needed only for eps, mu and mbar.

**6.** F^2 S^-1 in the U frame has trace norm Tr F^2 = q per spin, so each density coefficient moves by at most 2q, with no 1/(1-eps). c_K is summed over the full range N <= 4 nk.

**7.** Largest exponent is 26 for residual squares and below 36 for the hull, against radix 128. None is negative, so packed exponents cannot collide.

# 3. Damaged bounds

Each row is one changed expression in a copy. "Tests" are the program's `tests()` with one of its two sample points removed to save time, so a damage visible only at that point would be missed here. "Input" means a case file or the program's own run-time checks. "Mine" means my experiments in section 4. Intervals are [lower, upper] in Ry. "Nothing" means neither the tests, nor an input, nor my experiments.

## 3a. Noticed by the program

| Damage | Noticed by |
|---|---|
| Hartree constant halved | test: independent local potential |
| sign of the C term in the ion potential | test: independent local potential |
| structure-factor sign dropped | test: independent local potential; H3 also fails |
| atom phase sign (an overall sign, interval unchanged); products rounded inward (interval unchanged) | test: 400-bit repeat |
| argon s2 column with a wrong exponent ([-63.0629,-6.5843], false) | test: 400-bit repeat |
| rows outside the ball dropped from a projector Gram block | test: residual at the point |
| polygram sums only one parity | test: residual at the point |
| sign of the projector part in M; its cross block; kinetic cross term halved | test: M at the point; the last also fails H3 |
| Taylor part A of the projector error dropped (e becomes 5.6e-10) | test: M at the point |
| Poly product error set to 0 (interval unchanged) | test: quadrature sensitivity |
| cross-mean moments wrong | test: quadrature sensitivity |
| non-finite coefficients accepted by the reader | test: malformed cases |
| Bernstein degree too low by 2 | run-time check, l.889 |
| residual projector off-diagonal counted once | argon-a: negative squared residual refused. **On diamond: nothing** |
| residual term with the wrong sign | run-time check lower <= upper, l.1269 |

## 3b. Not reached by any program test: `energy` and `density`

Run on diamond-a; undamaged result [-372.141439, 10.883338].

| Damage | Result | Noticed by |
|---|---|---|
| residual term dropped | lower **10.426859, false** | mine: trial energy 9.9304 |
| residual term halved | lower -180.857 | nothing |
| residual without 1/(1-eps) | lower -287.937 | nothing |
| delta without /(1+eps) | lower -311.723 | nothing |
| beta without -e | lower -372.019 | nothing |
| mu taken as maximum over wedges | lower -370.976 | nothing |
| 8 nu replaced by 4 nu | [-380.50, **2.5233, false**] | mine: trial energy |
| spin factor of tr dropped | [-369.26, 13.76] | mine: B0 |
| abs(s)^2 not halved | upper 10.369989, below this file's trial energy | mine: trial energy |
| abs(s)^2 with the wrong sign | [-371.11, 11.91] | mine: B0 |
| wedge shares exchanged | [-371.587, 10.863] | mine: q, tr |
| orthogonality term halved | [-372.1298, 10.8717] | nothing |
| orthogonality term dropped | [-372.1182, 10.8601] | nothing |
| orthogonality term without 1/(1-eps) | [-372.1363, 10.8782] | nothing |
| mbar from the last wedge only | [-372.1408, 10.8827] | nothing |
| eps from the last wedge only | unchanged (last is largest here) | nothing |
| density term dropped | upper 10.473612, below this file's trial energy | mine: trial energy |
| density term /4 instead of /2 | upper 10.678475, below this file's trial energy | mine: trial energy |
| 2 c_K q dropped | upper 10.855383 | nothing |
| 2 c_K q halved | upper 10.869237 | nothing |
| star multiplicity missing in a | upper 10.529795, below this file's trial energy | mine: trial energy, a |
| sign missing in the density average | upper 12.457157 | mine: a |
| sigma + s instead of sigma - s | upper 14.702021 | mine: a |
| star multiplicity missing in c_K | upper 10.862480 | mine: c_K |
| c_K summed only to K | upper 10.874309 | mine: c_K |
| a over stored coefficients only | unchanged | nothing |
| 8 tau dropped or halved | digits 5-6 after the point | nothing |
| 8 e dropped or halved | digits 5-6 after the point | nothing |
| lower end rounded inward | no visible change | nothing |
| check of eps, mu, beta removed | no visible change | nothing |
| check mu/(1+eps) > e removed | no visible change | nothing |

"Below this file's trial energy" means below 10.827826, the energy of the trial state the bound is supposed to cover, so the formula is wrong. Those numbers are still above 9.9304 and hence not false as bounds on the infimum.

Where the last column says "nothing", the constant rests on the derivation alone. The digits in the docstring's RUN RECORD would differ, but no test compares them.

## 3c. Reached by a full run, passed all program tests

Run on `gen-small.xz` (beta' 3, nu 29/10); undamaged result [-255.121969, 195.013456]. Lines marked N were not run through `tests()`, because its code does not reach that function's result.

| Damage | Result | Noticed by |
|---|---|---|
| tail: exact shells dropped | [-71.477, 11.369] | mine: tail sum |
| tail: one atom instead of two | [-163.30, 103.19] | mine: tail sum |
| tail: remainder past the shells dropped | no change | nothing |
| tail: wrong ratio; count halved; rounding without multiplicity | no change | nothing |
| abs(s)^2 without multiplicity | [-254.125, 196.011] | mine: abs(s)^2 |
| extinction rule off | upper 195.01483 | mine: a |
| residual cross term dropped | lower -419.88 | mine: R |
| residual cross term halved | lower -337.50 | mine: R |
| residual projector off-diagonal counted once (diamond) | digit 9 | nothing |
| moments wrong in v | [-265.57, 184.57] | mine: fractions, tr |
| moments wrong in p | [-260.15, 189.98] | mine: fractions, tr |
| sign of Tr FM (N) | [-255.243, 194.892] | mine: tr |
| density with one spin (N) | upper 195.3187 | mine: a |
| density without 1-F (N) | upper 195.013524 | mine: a |
| sign of the shift in the pivots (N) | lower -191.75 | mine: fractions |
| only 3 of 4 pivots (N) | mu .46702 instead of .46677 | mine: fractions |
| every second Bernstein point skipped (N) | digit 7 of mu, mbar | nothing |
| Bernstein rounding loss 0 (N) | no change | nothing |
| Taylor remainder with a wrong factorial | [-255.118693, 195.013308] | mine: observed error exceeds dl |
| Taylor radius squared halved | [-255.118625, 195.013305] | mine: observed error exceeds dl |
| first-order part of e halved | [-255.120058, 195.013370] | nothing (1.08e-5, still above the observed 6.1e-6) |
| Taylor centre moved | [-255.121972, 195.013456] | nothing; my projector comparison was not run on it |
| image sum halved; images dropped; Bt dropped; far-row radius; one atom in far rows | digits 10 and later | nothing |
| rounding loss in `contract` | no change | nothing |
| `ceilshift` as floor; `lincomb` error 0; cross-mean error 0; root rounded down; STRIDE 16 | no change | mine: fractions, each one |
| exp without its tail | no change | nothing, including my fraction test |
| argon: norm of h by largest diagonal | [-66.033069, -4.731187] | nothing |
| argon: p angular factor 1/(2j+1) | [-66.031558, -4.731240] | nothing |

The last two were run on argon-a; undamaged result [-66.034844, -4.731123].

# 4. Experiments

All commands were run with `nice -n 10`. My scripts and generated files were in `/work/t`, `/work/out` and `/work/hostile`. Case files are abbreviated.

**Program runs, `python3 second_energy.py FILE BETA`**

| Input | Result |
|---|---|
| argon-a 3/5 | PROVED IF GAP, [-66.034844447555287, -4.731123224403278], CPU 54.0 s; agrees with the RUN RECORD |
| diamond-a 21/10 | PROVED IF GAP, [-372.141439165312272, 10.883337552676523], 33.3 s; agrees |
| argon-b 3/5; diamond-b 21/10 | `UNKNOWN ValueError H3 failed on wedge 0`, exit 1, each |
| diamond-a 21/10 `--tests-only` | all PASS, CPU 54.4 s |
| argon-a 3/5 `--tests-only` | all PASS, CPU 108.9 s |
| gen-sharp 9/4 `--nu 11/5` (my better diamond trial columns) | PROVED IF GAP, [-82.756775190716336, 11.334308274411369], 121 s |
| gen-small 3 `--nu 29/10` (65 waves, for damage runs; GAP is not expected to hold) | PROVED IF GAP, [-255.121968751006202, 195.013455823206512], 16 s |
| the same with `-O` | identical interval |
| the same with `-OO` | UNKNOWN AttributeError after all the work, exit 1 |

**Own float evaluation from SPEC.md, `evalfile.py FILE nu beta' nodes`**

| Quantity | argon-a mine / program | diamond-a mine / program |
|---|---|---|
| q | .000179264358786 / .000179264358787 | .005166024597998 / .005166024597999 |
| R | 7.99297231958 / 7.99297227917 | 10.063742001946 / 10.063742397413 |
| B0 | -5.184119544654 / -5.184119345796 | 10.450235354794 / 10.450235531345 |
| a | .94797693808675 / .947976938086750 | .87380841434272 / equal |
| c_K | 2.49223406602677 / 2.492234066026769 | 3.04169919711775 / equal |
| eps, sampled / bound | .030444 / .066387 | .122430 / .220104 |
| mu, sampled / bound | .292493 / .289467 | .076468 / .070133 |
| mbar, sampled / bound | 1.265876 / 1.651020 | 1.640733 / 1.751028 |
| tail, summed / tau | .000227739182 / .000227739201 | .000000422491 / .000000813445 |
| trial energy / upper end | -4.734819148 / -4.731123224 | 10.827825622 / 10.883337553 |

- I used exact projectors and the program uses Taylor ones, hence the small differences in R and B0. They are far inside the 8e allowance (1.7e-4 for diamond). For argon my R is 4e-8 above the program's for this reason.
- gen-sharp: q .000903755559318 (equal), a .00253603839059, B0 9.931561290, tail .113527 against tau .174778, trial energy 9.930443214.
- My first gen-sharp run gave q .000904698 against .000903756. I had used too few nodes; with 7 nodes in v and w the values agree to 15 digits.

**Lower bound in a larger basis, `truth.py`.** Twice the sum of the four lowest eigenvalues minus |s|^2/2, in floats at sampled k: 9.383 from diamond-a, 9.799 from gen-sharp, -6.741 from argon-a. So the diamond infimum is about 9.78 to 9.9304 and argon about -6.74 to -4.7348, inside every printed interval for the two crystals. At the samples the smallest fifth eigenvalue was 2.239 (diamond-a) and .764 (argon-a), so GAP is plausible there. At every sample the residual inequality held with room: at least 9 for both given files (the script stops counting there), 4.386 for gen-sharp.

**Taylor against exact projectors, `taylor.py`.** All wedge vertices, Gamma and 12 random k.

| | argon | diamond |
|---|---|---|
| norm of PhP* - Pt h Pt*, worst / e | 2.811e-6 / 4.532e-5 | 6.146e-6 / 2.155e-5 |
| norm of (P-Pt)h^(1/2), worst / dl | 6.97e-7 / 2.03e-6 | 1.233e-6 / 1.746e-6 |
| P outside the cube / sqrt(Bt) | about 1e-12 / 2.26e-9 | about 1e-14 / 4.6e-11 |

**Arithmetic, `fuzz.py 1 30`.** 1747 rounds each of interval operations (all signs, division, sqrt), polynomial operations and pivots; 176 of Bernstein, 74 of exp, 4 of pi; at 8, 20, 60 and 176 bits; random and badly scaled inputs against fractions. Failures: none. `fuzzmut.py` ran the same test on 14 damaged copies and found 12; it missed exp's tail and the Bernstein loss.

**Hostile files, `hostile.py`.** 83 variants in the section-3 format, 0 unexpected.
- Refused: inf, nan of each kind; missing, extra and repeated members; bytes before or after; a second xz stream; comments; compression; wrong type, byte order or shape; sizes 0, -1, 2^62, -2^63; out-of-range shifts; a nonzero extinct star; exchanged, repeated or sign-changed stars; wrong crystal label; code or repeated keys in headers; stale CRC; name mismatch.
- Accepted with exactly the right decoded values: least denormal, largest double, -0, lower degree, NUL-padded label, 32-byte alignment.
- Whole program: two header-key files and one non-finite file give UNKNOWN. The file with a denormal coefficient gives PROVED IF GAP [-372.151732762919804, 10.883404994276770] under its own sha256. That is a legitimate result for slightly different trial columns.

**Edge arguments, on gen-small with beta' 3 unless stated**

| Arguments | Result |
|---|---|
| nu = -1, nu = 0, beta' = -1, beta' = 0 | UNKNOWN, H3 failed |
| nu = 3, 4, 2.9999999 | UNKNOWN, beta not positive |
| nu = 1e5000; beta' = 1/0 | UNKNOWN, exit 1 |
| beta' = nan, inf; `--threads 3` | refused by argparse, exit 2 |

A beta' too high for GAP is not detected. That is as designed: GAP is the printed assumption. gen-small at beta' 3 is an example, which is why its interval must be read as conditional.

# 5. SPEC.md

I found no wrong statement. The author names five points; I agree with all five.

| Point | My view |
|---|---|
| 4.2 writes Y*B^2Y with Y only in Dom A | Agree. Reading it as (BY)*(BY) repairs it. Harmless here: the columns have finite support. |
| 4.5 needs measurability of a general Vt | Agree, minor. The Vt used is piecewise polynomial. |
| 4.10 and 4.15 define the images only almost everywhere | Agree. Only zone means use them. |
| 4.15 step 2 states lambda_4 < nu for the exact operator, more than H3 for Ht gives | Agree. This is the one with content: mu/(1+eps) > e is needed for that statement, and the program checks it at l.1254. |
| 4.12 uses pointwise Poisson summation without justification | Agree. The Gaussian weight supplies it, as the author says. |

Also checked by hand and found right: 4.4, the losses in 4.8, 4.9, 4.11, the count in P1', 4.13, Theorem 2, Lemma 2T, 2', and the degrees in 4.15.

# 6. Not checked

- GAP itself, and whether the model of SPEC section 1 is the right physics.
- SPEC 4.6, 4.7 and the history in section 6, which the program does not use.
- Python, `lzma`, `zipfile`, `hashlib`, hardware and operating system, which the docstring also assumes.
- Anything as a machine-checked proof: the derivations are by hand and my comparison values are floats at sampled k.
- The tail remainder, exp's tail and the image sums beyond the hand derivation. They are too small to show in any experiment I ran.
- The damaged copies against the second sample point of `tests()`, and the moved-centre copy against my projector comparison.
