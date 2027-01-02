*The report of the clean-room attack on `second_gap.py`, unchanged below this line; sha256 of the original file: db0a035ef74552be66c072353a48ec9850c149d3728fdc9476f38d2ed66ad4c0. Never hand it to a clean room. Our comments are in `expected.md`, section 5.*

HOLDS: I found no way to make `second_gap.py` print PROVED for a false GAP claim; this rests on a hand reading of every proof step plus the runs below, and several small error terms are supported only by derivation and direct comparison, because no test input notices when they are removed.

"Own λ5" means my own floating-point calculation from SPEC.md, sharing no code with the program. It uses a finite plane-wave basis and a finite set of k, so it is an **upper** approximation of the true minimum of λ5. A beta' above it is therefore a false claim, apart from float error. A PROVED below it is consistent with the truth but is not confirmed by it.

## Findings, most serious first

None of these makes a printed PROVED false.

**F1. The supplied inputs do not exercise several of the error terms.**
Location: `mesh.threshold` (1275), `Reduction.__init__` (1070-1071), `Reduction.vertex` (1119-1121).
- I removed one term at a time, with the screen off, and tried false claims slightly above own λ5 on argon-b and diamond-b.
- Not noticed on either file: C2 = 0, C2 halved, Lc = 0, W/tail loss = 0, Taylor loss `pe` = 0, outer projector = 0, outer vR = 0, square loss halved.
- The reason is that the loss of the completed square is larger than these terms. At single k points it puts the bound about 0.001 to 0.027 Ry below own λ5 where the cap is not the limit, and this hides them.
- So agreement of verdicts on these files is no evidence for those terms. Their support is the derivation and the direct comparisons in E5 and E6.
- PROVED false because of it: no. Smallest repair: none to the proof; add direct tests of each term to `selftest`.

**F2. The complement inequality is not exercised either.**
Location: `complement` (1034).
- Deleting the `require(pd(...))` changed no verdict on argon-b (1.0, 1.5) or diamond-b (2.45, 3): all stayed UNKNOWN.
- The inequality is necessary for the proof, and I checked it by hand only.
- PROVED false because of it: no. Repair: add a test with a deliberately insufficient `Z`, which must be refused.

**F3. The result depends on software that is assumed, not proved.**
- This covers NumPy/OpenBLAS products (no Strassen), g++ with the stated flags, CPython and IEEE nearest rounding. The program states this itself.
- No failure found. Repair: none needed.

**F4. Cosmetic.**
- `selftest` needs a dummy second argument: `second_gap.py selftest` exits with a usage error, `second_gap.py selftest 0` works.
- It also opens its files relative to the current directory.

## The nine questions

| # | Verdict | What was done |
|---|---|---|
| 1. Claim as stated | HOLDS | By hand: all constants, V_G, Hartree term, Ha→Ry factor 2, cell-volume factors, projector normalisation, h off-diagonal, signs `eps`, rounding of v, codimension 4 → λ5, sign of every term in `threshold`. By run: stored v agrees with my w0 to 2.3e-16 on all waves of all five files (E6); verdicts agree with own λ5 (E1-E3). |
| 2. Outside the finite block | HOLDS | By hand: `outside`, `tail`, `complement` (edge splitting, affine lower bound of \|k\|² valid for all k of the sector, growth beyond N), the 2ab split giving factor 2 in `s.out` and `s.tail`, alpha ≤ cap enforced. By run: outer projector sum and ion tail against direct sums (E5). The complement inequality itself was checked by hand only (F2). |
| 3. Vertices to cell, cover, symmetry | HOLDS | By hand: common constraints are independent of k; class (W) as a whole is invariant and the full l1 distance is paid, so the **stored** potential need not be symmetric; wedge geometry; `split`. By run: exact volumes add up at each level, 300 random rational points each lie in exactly one of the 192 cells, interpolation term never above 5/(16m²) in 3 random points per cell (E5). |
| 4. Completed square | HOLDS | Derived by hand: L = J − (1/a)(R\*A D⁻¹ A R − J\*S⁻¹J), with S⁻¹ ≥ 1/(1+1e-8) from the Gram defect; this is what the code computes. By run: the bound at single k points never exceeds own λ5 (E4); removing the loss, or doubling S⁻¹, produces false PROVED (E7). |
| 5. C2 and projector sums | HOLDS | By hand: moments, angular averages, lattice sums, C2 = 2(z1+√(z0 z2)), Taylor remainder. By run: sampled values against each bound (E5). |
| 6. Rounding | HOLDS | By hand: interval functions, Ball rules, gamma(n), FFT error count (bound 4096U against about 57·32U), no aliasing, `pd` residual logic. By run: exact fractions, including badly scaled and near-singular input (E6). FMA was not varied; two threads were used only in the one argon-a run. |
| 7. Conversions, overflow, flags | HOLDS | By hand only: conversions are bounded, C++ indices stay below 64³, `-fno-fast-math -ffp-contract=off` is given. |
| 8. Reader | HOLDS | By hand, plus about 30 altered files per crystal (E8). The only altered file accepted was a large but legal density, which is then the file's own claim. |
| 9. Control flow | HOLDS | By hand, plus simulated exceptions and damaged meshes (E9). |

## Experiments

My scripts were in `/work/t`. All ran with one thread except the first argon-a run (`--threads 2`).

**E1. Unmodified program.**

| input | beta' | verdict | own λ5 (ecut 120) |
|---|---|---|---|
| argon-a | 0.6 | PROVED, 192 cells, slack 1/20 | 0.76197 |
| trial-23 | 2.2037 | PROVED, 192 cells, slack 1/1000 | 2.29054 |
| diamond-a | 2.1 | PROVED, 192 cells, slack 1/50 | 2.22580 |
| argon-b | 1.0 | UNKNOWN (screen, X) | 0.88677, claim false |
| diamond-b | 2.45 | UNKNOWN (screen, X) | 2.29362, claim false |

`second_gap.py selftest 0`: passed.

**E2. Screen removed, main proof alone** (`scan.py FILE CAPBETA betas`). Here and in E3 and E7, one preparation is shared by several betas with the cap of the largest; the program's own `mesh` is used.

| input | PROVED | not proved | own λ5 |
|---|---|---|---|
| argon-a | 0.60, 0.70, 0.74, 0.755 | 0.763, 0.77, 0.80 | 0.76197 |
| argon-b | 0.80, 0.86, 0.875 | 0.89, 1.0 | 0.88677 |
| diamond-a | 2.15 | 2.222, 2.2275, 2.25; 2.20 and 2.215 stopped by my 25 s limit | 2.22580 |
| diamond-b | 2.2, 2.27, 2.285 | 2.297, 2.45 | 2.29362 |
| trial-23 | 2.2037, 2.25, 2.27 | 2.285, 2.293 | 2.29054 |

- The unmodified algorithm also proves diamond-a at 2.15 and 2.2 when it is run with beta's own cap.
- diamond-a 2.222 and 2.2275 were first stopped by the time limit; they were refused in a second run (`last.py long`, cap 2.4375).
- No PROVED lies above own λ5. Both false file claims are refused without the screen.

**E3. Random densities, screen off** (`rand.py diamond 1,2,3`; `rand.py argon 1,2`; `rand.py argon 4`). Betas are own minimum −0.12, −0.04, +0.002, +0.05.

| file | own min λ5 | −0.12 | −0.04 | +0.002 | +0.05 |
|---|---|---|---|---|---|
| diamond 1 | 2.20358 | PROVED | PROVED | time limit | refused |
| diamond 2 | 2.21786 | PROVED | time limit | time limit | refused |
| diamond 3 | 1.55707 | PROVED | refused | refused | refused |
| argon 1 | 0.73904 | PROVED | PROVED | refused | refused |
| argon 2 | 0.66118 | PROVED | PROVED | refused | refused |
| argon 4 | 0.79479 | PROVED | PROVED | refused | refused |

"Time limit" is my 10 s limit, so those cases are undecided.

**E4. Bound at single k points** (`point.py`, own ecut 150). Largest alpha with nonnegative fifth eigenvalue of the reduced form, minus own λ5(k). Positive would suggest a violation.

| file | variant | Γ | X | L | (13/16,0,0) | (5/8,3/8,1/8) |
|---|---|---|---|---|---|---|
| diamond-a (cap 2.41) | as written | −0.0271 | −0.0201 | −0.0984 \* | −0.0103 | −0.0691 \* |
| diamond-a | square loss removed | **+0.0049** | **+0.0021** | −0.0984 \* | **+0.0025** | −0.0691 \* |
| argon-b (cap 1.11) | as written | −0.0057 | −0.0009 | −0.0012 | −0.0009 | −0.0640 \* |
| argon-b | square loss removed | **+0.0007** | **+0.0001** | **+0.0001** | **+0.0002** | −0.0640 \* |

- \* Limited by the cap, so not informative.
- Removing outer vR, its factor 2, or the outer projector changes the values by at most 2e-6.

**E5. Analytic bounds against direct values** (`b1.py`, `b2.py`, `z.py`).

| quantity | argon-a: actual / bound | diamond-a: actual / bound |
|---|---|---|
| second derivative of V_nl (sampled) / C2 | 1.9124 / 11.246 | 1.7665 / 4.828 |
| \|Z0\|² | 20.956 / 24.981 | 19.0457 / 19.0479 |
| \|Z1\|² | 1.846678153254474 / 1.846678153254361 | 0.883269 / 0.883475 |
| \|Z2\|² | 0.57079006823 / 0.57079006821 | 0.122888 / 0.122946 |
| outer projector sum | 1.716e-6 / 6.362e-6 | 8.81e-10 / 5.66e-9 |
| Taylor operator error | 1.103e-7 / 3.357e-7 | 3.196e-7 / 6.274e-7 |
| ion tail | 2.277391820615e-4 / 2.277391820635e-4 | 4.224914237617e-7 / 4.224914238e-7 |

- The sampled argon values of \|Z1\|² and \|Z2\|² exceed the bounds by 1.1e-13 and 2.2e-11. I attribute this to my finite-difference derivatives (step 0.01u, binary64), not to the bound, but I did not repeat it in higher precision. It is far below the margin of C2 and could not change a verdict.
- Geometry: 192 cells at m=4; 0 of 300 points uncovered, 0 covered twice; Lc never violated.

**E6. Rounding** (`b1.py`, `b3.py`, `b4.py`, `b5.py`).
- exp and sqrt enclosures: 0 violations in 800 evaluations against 120-digit decimals. π interval width 1.4e-47.
- Ball product, `sumprod`, row scaling, scalar scaling and sum: 120 random cases, scales down to 1e-170 and up to 1e100, with cancellation, against exact fractions. 0 violations; largest error/bound for the two product routines 0.0997.
- `pd`: 300 near-singular matrices, 149 accepted, none of those indefinite in exact arithmetic.
- FFT: error 4.3e-16, bound 7.6e-11, against exact integer convolution (one sparse column with 12 entries, random potential).
- Taylor table against 60-digit decimals: 26460 argon and 10584 diamond entries, largest error 1.9e-17; 2e-13 is allowed.
- Stored v against own w0: largest difference 2.3e-16 on all five files.

**E7. One bound damaged, screen off, false claims** (`damage.py argon-b.xz 1.0 0.8869,0.890`; `damage.py diamond-b.xz 2.45 2.294,2.297`).

| damage | argon-b 0.8869 / 0.890 | diamond-b 2.294 / 2.297 |
|---|---|---|
| none | refused / refused | refused / refused |
| C2=0; C2 halved; Lc=0; W/tail loss=0; pe=0; outer P=0; outer vR=0; square loss halved | refused / refused | refused / refused |
| square loss = 0 | refused / refused | **PROVED** / refused |
| S⁻¹ factor replaced by 2 | **PROVED / PROVED** | **PROVED / PROVED** |
| 5 common constraints instead of 4 | **PROVED / PROVED** | **PROVED / PROVED** |

Complement check removed (`last.py nocompl`): not noticed, see F2.

**E8. Hostile files** (`hostile.py`, reader plus `Model` and `prepare`, both crystals).
- Refused: NaN and inf in c0; s with wrong dtype, shape, transposition or Fortran order; density 2^64−1; nq = −1, 0, 3, 399, 4097, 2^62; big-endian, float or shape-(1,) nq; swapped or unknown crystal; duplicate, extra or missing field; deflated members; extra bytes after the ZIP, after the xz stream or inside s.npy; second xz stream; object array; shift −1 and 35; repeated or swapped stars; nonzero forbidden star; empty file; non-xz file.
- Accepted: the repacked original, and a density just below the limit 2^62.

**E9. Control flow** (`hostile.py`, `meshtest.py`).
- beta' = nan, beta' = 1/0 and a missing file: last line UNKNOWN.
- `run` raising MemoryError, TimeoutError, CalledProcessError or RecursionError: last line UNKNOWN. KeyboardInterrupt and SystemExit leave without printing PROVED.
- Mesh with no wedges or only two wedges: refused ("mesh count"). `pd` always false: refused ("mesh limit").

## SPEC.md: wrong, incomplete or unclear

- 2.1: "nearest" needs a tie rule consistent with inversion. Irrelevant here, because the program certifies one nearest integer per star.
- 4.7: the symmetry reduction through "near one of them" needs a quantitative loss, or the remark that class (W) is mapped into itself. The program uses the latter.
- 4.13: the wording rotates the lattice together with the direction. Harmless, because the sum bound depends only on |R|, but it should be said.
- 4.14: Pt lacks the factor Ω^(-1/2). The program includes it.
- I found no wrong statement in 4.1-4.6 and 4.8-4.13, by reading only.

## Not checked

- ENERGY and everything in SPEC used only for it.
- NumPy, OpenBLAS, LAPACK, g++ and CPython themselves; the compiled machine code; other CPUs; FMA on/off.
- A real failure of g++ (only the exception was simulated) and a real out-of-memory condition.
- Densities with a large weight on waves outside the FFT box. The `omitted` term is 0 on the argon and diamond files and only 8.4e-7 Ry on trial-23, so the runs hardly exercise it; it was checked by hand.
- The complement inequality and the outer vR Gram term at realistic size by an independent calculation (`selftest` covers the latter on two small columns).
- Claims between the largest PROVED and the smallest refused beta in each table, and the cases marked as time limit.
- My λ5 values are floating point, not certified.
