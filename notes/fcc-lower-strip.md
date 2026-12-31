# A certified lower end for fcc helium with the direct strip bound

**Result [certified]: E_inf ≥ −1.40582288 Ry per cell, 1.08 µRy below the float reference.** The target, fixed before any code, was 2 µRy. The bound is for the model described next, not for solid helium. Details are in section 7, limits in section 8, a reading by a second model in section 9.

*Order of the text.* Sections 1 to 3 were written and committed before any code and before any number of this task, sections 4 and 5 before the result was read. Later we only narrowed the first sentence of section 2 to states with the period of the lattice, which is what the proof covers. Section 9 and the repairs it names came last.

The model is that of [`rhf-local-psp.md`](rhf-local-psp.md): fcc helium, a = 7.4 bohr, GTH-PADE local pseudopotential, reduced Hartree-Fock (no exchange, no correlation), one electron pair per cell. It says
nothing about real helium. Ry and bohr. [proven] has a complete proof in our notes, [certified] was accepted by a checker, [tested] is a float comparison, [estimate] a float number that nothing certifies.
Primes mark equations of [`rhf-kgrid-3d.md`](rhf-kgrid-3d.md), (6N) to (8N) those of [`rhf-block-kpoint.md`](rhf-block-kpoint.md), (S) and Lemma 2 those of [`direct-strip.md`](direct-strip.md).

## 1. The target

- Reference: the float energy −1.4058218 Ry per cell ([`fcc-hcp-helium.md`](fcc-hcp-helium.md)). It is no bound.
- **Success: L ≥ −1.4058238 Ry**, 2 µRy below the reference. The estimate is 1.2 µRy.
- If the pilot (6 orbits) projects more than 2 µRy on every grid within 3 CPU h, there is no run.
- L > −1.405821 means that something is wrong.

## 2. From the exact energy to L

E_inf(V) is the infimum of the energy per cell over the states of the infinite crystal that have the period of the lattice and one pair per cell. V^c is V cut at |G| ≤ R, rho the density in the certificate (a finite sum with rational coefficients), H(k) = |k + G|² + V^c + V_rho.
λ₁(k) ≤ λ₂(k) ≤ ... are the levels of H(k). ⟨ ⟩ is the mean over the m³ grid and ∫ the mean over the Brillouin zone.

| | step | source | what the checker computes |
|---|---|---|---|
| 1 | E_inf(V) ≥ E_inf(V^c) − 2τ, τ = Σ_{\|G\|>R} \|V_G\| | rhf-local-psp §2, reduction | τ from above: a direct sum, then (2), which needs (R' − 2c) r_loc ≥ √2 |
| 2 | E_inf(V^c) ≥ inf_γ 2∫Tr[H(k)γ_k] − ½D(rho, rho) | (2)' of rhf-kgrid-3d: D(ρ_γ − rho, ρ_γ − rho) ≥ 0. True for **every** rho of the right charge | ½D from above, an exact rational times a ball for kappa |
| 3 | inf_γ ∫Tr[H(k)γ_k] = ∫λ₁ | (2)', if one mu has exactly one level of H(k) below it at every real k | (S) at v = 0 with **one** mu, at every orbit |
| 4 | ∫λ₁ ≥ ⟨λ₁⟩ − A_f, A_f = R_box Σ_{R≠0} e^{−ηm\|R\|} | (7)' and the corollary of direct-strip | (S) at v = η² and at v = 0 at every orbit, the box of Lemma 2, `shell_sum` with (14)' |
| 5 | λ₁(k₀) ≥ l(k₀) | (6) of rhf-local-psp, with (7) | the frozen `kpoint.check`, once per orbit |
| 6 | ⟨λ₁⟩ = Σ size · λ₁(representative) / m³ | symmetry of V^c + V_rho: 48 operations and G-translations | orbits and sizes against the full list of m³ points |

Together, every term rounded downwards:

    L  =  2⟨l⟩ − 2A_f − ½D(rho, rho) − 2τ   ≤   E_inf(V).

This is the lower side of (10) in rhf-local-psp §8. The rounding δ of the coefficients of H is inside l.

**What is not in it.** The density mismatch, B of (8)', alpha of (9)' and c_w belong to the upper end. In step 2 a wrong rho makes L worse, never false. So rel = 0 throughout. The checker still reports the
mismatch |rho~ − rho|, because it shows how much width step 2 costs: ½|rho~ − rho|² on the grid.

**Step 3 is a condition of its own.** The corollary allows another mu at every k₀, and then there is still one analytic function λ₁ in the strip. It does not exclude a second band below the top of the first one at another k.
Then the infimum in step 3 would be lower than ∫λ₁.

## 3. The hypotheses of the lemma for N = 1 and a local potential

There are no projectors (d₁ = r = 0) and rel = 0. At a grid point k₀ let D = k₀ + G, T = |D|², x the normalised trial vector, Λ = ⟨x, Hx⟩, v either η² or 0, and

    α₁ = σa − h/√u,    α₀ = (1−σ)nu − σb − mu − v − h√u,    P₀ = mu − Λ + v − h²,
    M_ij = 4 Σ_K (D_i − ⟨D_i⟩)(D_j − ⟨D_j⟩)|x_K|² / (α₀ + α₁|D_K|²).

    h |2⟨D⟩| + v λ_max(M)  <  P₀.                                                                                          (S)

This is (S) of direct-strip times P₀: P₀ is a number, sup_e of e·⟨2D⟩ is its length, and Q(2D_j)x has the components 2(D_j − ⟨D_j⟩)x_K. **The sign of v:** minus in α₀, plus in P₀.

| hypothesis | where it is verified | at every orbit? |
|---|---|---|
| H is the Hamiltonian with V^c and this rho, T-form domain, W real, bounded, finite | V^c + V_rho is a finite cosine sum by construction; the rounded coefficients cost δ | same H for all k |
| (3)': aT ≤ H(k) + b | `kinetic` at k = 0, for each pair (a, b) in the certificate. It holds at every k by the diamagnetic inequality. Any other pair is a chord of two of them, and the checker forms b itself from the weight | once for all k |
| x is one normalised vector in the domain of T | a finite integer vector; norms are exact integers | yes |
| (7): ⟨q, Hq⟩ ≥ nu \|q\|² for q ⊥ x | `kpoint.check`: the count (8) with an integer factorisation and its residual, with **the same integer vector x** that enters Λ, ⟨D⟩ and M | yes |
| Λ < mu < nu | balls. Λ from above by `kpoint.check` | yes, for both mu |
| σ ∈ [0, 1], u > 0 | exact rationals | yes |
| α₁ ≥ 0, α₀ > 0, P₀ > 0 | balls, at v = η² and at v = 0 | yes |
| (S) at v = η² | balls. M is summed over shells of T, each with T at its lower edge, which can only enlarge M as α₁ ≥ 0. λ_max(M) < c is proven by the three leading minors of c − M | yes |
| (S) at v = 0 with the same data | the same routine | yes |
| (S) at v = 0 with one mu for all k₀ | the same routine with the common mu; σ, a, u may differ from k to k | yes |
| h is at least the covering radius of the grid | not in the certificate: h = (√5/2)(2π/a)/m is computed from m | once |
| the balls cover all real k | every one of the m³ points is in one listed orbit; an orbit's points have the same levels and the same constants, as the 48 operations are orthogonal and leave V^c and V_rho unchanged | once |
| the levels stay in a fixed box | Lemma 2 with one pair, A = a > 0, mu + b + η² ≥ 0, the largest mu of all orbits | once |

One η is used for all orbits. The other parameters (mu, a, σ, u) come from the certificate and are different at each. A bad choice makes the checker refuse; it cannot make L wrong.

**Every hypothesis can be verified at every k-point, so nothing stops the task here.** (3)' is the only one that is carried from k = 0 to the other k by a proof, not by a computation, as in the energy that is already certified.

**Fail closed.** A comparison of balls that is not decided counts as false. An orbit without an accepted result, a second result for the same orbit or a certificate with an unknown or a doubled field is a refusal.

**Least certain, before the run.** (a) The lemma (S) had a second reading, but it was used only in float estimates until now. (b) Whether the slack in the levels stays at 1.1 µRy with trial vectors up to 600 Ry. (c) The time per orbit with R = 42 instead of 30.

## 4. The checker and the certificate

[`experiments/fcclower/check.py`](../experiments/fcclower/check.py) reads a certificate and trusts none of it. The box for V_G, the inequality (3)', the count (8) and the exact Rayleigh quotients are the frozen routines of
`experiments/rhfpsp/`. This checker has its own (S), box, covering radius, list of orbits and sum for L.

[`certificates/helium-26.json`](../experiments/fcclower/certificates/helium-26.json) (129 kB) holds rho, the grid, the cutoffs, the pairs (a, b), nu, U, the common mu, η, and (mu, a, σ, u) for (S) with the mu of the orbit and (a, σ, u) for (S) with the common one. **It holds no trial vectors.**
As for the energy that is already certified, the checker finds them with a float solver, rounds them to integers, and proves everything about the integers. A bad solver can only cause a refusal or a lower L.

[`make.py`](../experiments/fcclower/make.py) writes the certificate from the density of the earlier run and a float search at every orbit. Nothing in it is trusted.
Its η is 0.99 times the smallest one the search found, 0.14145 at orbit 482, k = (25, 1, 1)/26. For the energy any common mu between −0.078 and 0.446 Ry would do at every orbit by the floats; the certificate has the middle, 0.18388.

## 5. Tests

[tested] [`tests/test_fcclower.py`](../tests/test_fcclower.py), on a small model with a soft potential and a coarse grid unless said otherwise.

- **Against floats.** α₀, α₁, P₀, h|⟨2D⟩|, M and the slack in (S) agree with a dense float calculation and with the estimator of `rhfstrip`, at v = η², at v = 0 and with the common mu. The same at three orbits of the helium certificate,
  with vectors up to 150 Ry. M is never below the float one. The bounds on the levels hold those of a dense diagonalisation, and h is attained at the deepest hole of the grid.
- **Corrupted certificates, all refused:** a wrong common mu or a wrong mu at one orbit, η 10% larger, a missing orbit, a wrong weight, an orbit twice, bad σ, u and a, wrong constants, unknown or doubled fields.
  The first six also on the helium certificate itself: η and the two mu at its tightest orbit, 482, with a vector up to 150 Ry; the orbits before any work is done.
- **A changed coefficient of rho** is not an error, since L is a lower bound for any rho. It lowers L, and the log of the old certificate is not used for the new one. On the small model only.
- **Wrong formulas.** Two waves with one coupling give a case in which (S) is attained: the largest η the checker accepts is where the conclusion of the lemma starts to fail. With the sign of η² flipped in α₀, with half of M, or
  with 2η² in P₀, the checker accepts an η at which the conclusion is false. The same without the shift h|⟨2D⟩| in (S), and without h√u in α₀. The right source refuses each of these cases.
- **The log and the verdicts**, added after the reading (section 9): one result from a log is enough to lose PROVEN, a forged result with a new checksum is never PROVEN, a level above U in the log is refused, two results for one task are refused
  in any order of the names, and the exit code of each verdict. Each failed on the checker before its repair, where the repair changed something.

## 6. The pilot

Six orbits, computed before the rest, among them the tightest one of the float search (482). The rule of section 1 asked for a projection of at most 2 µRy within 3 CPU h.

| orbit | 26 k | CPU s | slack of (S) at v = η² | at v = 0 | at v = 0, common mu | 2(Λ − l), µRy |
|---|---|---|---|---|---|---|
| 0 | (0, 0, 0) | 10.2 | 0.8001 | 1.0000 | 1.0000 | 0.65 |
| 120 | (12, 6, 4) | 9.4 | 0.5399 | 0.9462 | 0.9605 | 0.90 |
| 250 | (16, 10, 2) | 9.2 | 0.3116 | 0.9509 | 0.9593 | 1.09 |
| 370 | (20, 4, 2) | 9.7 | 0.2148 | 0.9540 | 0.9598 | 1.20 |
| 482 | (25, 1, 1) | 9.9 | 0.0348 | 0.9896 | 0.9906 | 1.29 |
| 500 | (26, 4, 4) | 9.9 | 0.0432 | 0.9991 | 0.9992 | 1.31 |

The slack is 1 − (left side)/P₀ in (S). It is a float, printed for us to read; that (S) holds is decided in balls. Projection: E − L = 1.21 µRy with the mean of 2(Λ − l), 1.45 with the largest, in 1.4 CPU h. So the run went ahead.

## 7. The run: the lower end [certified]

    E_inf ≥ −1.40582288 Ry per cell.

The checker printed −1.4058228752, which it had already rounded down. **−1.40582288 Ry** is 1.08 µRy below the reference −1.4058218, and the target was −1.4058238. **Target met.** L is not above −1.405821, the value that would have meant an error.

**Two runs, the same certificate, the same L.** Record: [`experiments/fcclower/runs`](../experiments/fcclower/runs/README.md), with the output, the hashes and a table of all 511 orbits for each.

- *The first run* used the checker before the repairs of section 9. It took 8 results from the log of our own pilot: the 6 orbits of section 6 and the two pairs (a, b). So its output has 505 progress lines for 511 orbits. Today's checker would say UNKNOWN there.
- *The fresh run* used the repaired checker and started with no log. It computed all 511 orbits and both pairs itself and printed −1.4058228752 again. This is the run behind the word certified. All 511 rows of the two tables have the same l, Λ (15 decimals) and slacks (6 decimals). That is what one expects from the same code on the same machine; it is no independent check.

The tables below are those of the first run and hold for both.

**The terms of L**

| term | value, Ry |
|---|---|
| 2⟨l⟩ | −0.30343851 |
| ½D(rho, rho) | 1.1023843 |
| 2A_f | 1.3643e-7 |
| 2τ | 1.6412e-12 |

**Where the gap comes from**

| part | µRy |
|---|---|
| levels, 2⟨Λ − l⟩ | 1.10 |
| zone, 2A_f | 0.14 |
| potential beyond the cutoff, 2τ | 0.000002 |
| sum: from L to 2⟨Λ⟩ − ½D(rho, rho) | 1.24 |

The sum is 0.17 µRy more than the distance to the reference, because it ends at another energy: 2⟨Λ⟩ − ½D(rho, rho) = −1.40582163, with trial vectors up to 600 Ry. Our float energies at 600 Ry give −1.40582166
([`fcc-hcp-helium.md`](fcc-hcp-helium.md), section 3). The reference is that of DFTK at 700 Ry, −1.40582176, with seven decimals [tested].
Almost all of the gap is in the levels. A finer grid could remove only the 0.14.

The density mismatch on the grid is |rho~ − rho| ≤ 1.05e-5, so step 2 costs about 5.5e-5 µRy there. L does not use it.

**The smallest slacks in (S)**

| | slack | orbit | 26 k |
|---|---|---|---|
| **v = η²** | **0.0302** | 496 | (26, 2, 0) |
| v = 0, mu of the orbit | 0.9420 | 234 | (16, 0, 0) |
| v = 0, one common mu | 0.9544 | 270 | (17, 1, 1) |

The smallest of all is 0.0302, at orbit 496. It is small by choice: a larger η makes A_f smaller, so η is 0.99 times the largest one that the float search allowed at its tightest orbit. At 20 of the 511 orbits the slack is below 0.05. The condition of step 3, with the common mu, is far from failing.
The tightest orbit of the search was 482, with slack 0.0348 here. The search compared the largest η of each orbit, with shorter vectors, and not the slack at one η.

**Cost.** First run: 1.43 CPU h with the pilot, of the 3 allowed; 9.60 s per orbit. Peak memory 2.47 GB in the two kinetic tasks, 0.40 GB in the rest. Fresh run: 1.44 CPU h, 9.71 s per orbit, peak memory 2.47 GB.

**Recomputed [tested].** [`tests/test_fcclower_run.py`](../tests/test_fcclower_run.py) computes ½D, 2A_f, 2τ and L again in floats, without code of the checker, from the certificate and the table of the levels. It cannot see whether a level l is right.

## 8. What it gives, what is missing, and the limits

**The interval for fcc.** With the certified upper end from an explicit trial state (14³; [section 10.1 of `explicit-trial-state.md`](explicit-trial-state.md#10-step-a-done-the-certified-upper-bounds-certified))

    −1.40582288  ≤  E_inf  ≤  −1.40580999  Ry per cell,   width 1.29e-5 Ry.

The interval certified before, −1.40586310 to −1.40535577, is 39 times wider. Now the upper end makes most of the width: it is 11.8 µRy above the reference, the lower end 1.08 below.

**fcc against hcp is decided, in this model:** [section 6 of `ion-ion.md`](ion-ion.md#6-results-31-december-2026) puts this lower end together with an upper end for hcp and the ion-ion energies in balls. hcp is lower. When this note was first written that was open, and the plan here asked for the same three things: an upper end for hcp, the ion-ion difference in balls, and a reading of this checker. The reading is in section 9.

**Limits**

- *The model.* Reduced Hartree-Fock without exchange and correlation, a pseudopotential fitted for LDA, fixed nuclei, one density. The ion-ion energy and the G → 0 constant are left out. It is not the energy of solid helium.
- *The states.* Those with the period of the lattice. This note does not prove that no state with a larger period is lower. Lemma S in [theorems.md](theorems.md), section "Crystals", does: in this model, by convexity, a larger period gives the same energy per primitive cell [proof on paper, read by nobody outside the team]. The head of `check.py` said "over all states of the infinite crystal", which was too strong; it is corrected.
- *The record is not a proof.* The bound rests on a run that computed every result itself, and a reader of the repository sees only its output and a table. The log is larger than 20 MB and not in the repository; its checksums find damage, not forgery. Who does not trust the record runs the command in it, about 1.4 CPU h.
- *The software.* Python, numpy's integers, python-flint and FLINT, and the machine.

## 9. A reading by a second model, and the repairs

On 31 December 2026 a language model of another family (OpenAI gpt-6.3-astra, effort high) read the chain of sections 2 and 3 and the checker, once, in a clean room. It had only the files it was given: this note, `direct-strip.md`, `rhf-local-psp.md`, `rhf-kgrid-3d.md`, `check.py` and `make.py` of `fcclower`, the three files of `rhfpsp`, the certificate, and the output and the log of the first run.

**What it recomputed**

- L from the exact energy, again by hand: the cut of the potential, the step to a fixed density, the condition on the occupation, the strip, the grid, the symmetry, and every sign in the sum.
- Every printed term of L from the log, with its own code in fractions and decimals. Its sum rounds down to the printed −1.4058228752.
- The log: 513 checksums right, one key, and each of the 511 orbits and 2 pairs (a, b) of the certificate exactly once.
- The 511 orbits and their sizes, against its own list of all 17,576 points of the 26³ grid.
- The orbit with the smallest slack, (26, 2, 0), with its own program in floats and 25,118 waves: level −0.0889140 Ry, slack 0.03024. The log has 0.030240.
- The lemma (S) on models in one dimension, in floats: no case in which (S) holds and the conclusion fails.

**What it found.** No missing term, and no way to a false bound in a run that computes everything itself. Around the bound it found defects. We reproduced each fault of the program and repaired it, with a test that failed before; the last row is a correction of the text:

| defect | now |
|---|---|
| A result in the log, changed by hand and given a new checksum, was used, and the checker said PROVEN. Its example, a false level at k = 0, makes the "lower bound" +9.97 Ry | PROVEN only if this run computed every result, the two pairs (a, b) included. With results from the log the last line says UNKNOWN, how many there are, and that the bound rests on the log too. A Rayleigh quotient above U in the log is refused |
| Two results for one task passed as different, if the names inside the task had another order. Nothing was counted twice | names are sorted; two results are refused |
| `pilot` ended with exit code 0, though it gives no energy | UNKNOWN and 1 |
| With a refused claim in the certificate, PROVEN for the computed number was followed by UNKNOWN without saying for what | the line of the claim names both numbers |
| The slack was printed without saying what it is | the output says: a float diagnostic, relative, not in Ry, not certified |
| "All states of the infinite crystal" was too strong | states with the period of the lattice, also in the head of `check.py` |

The repairs change what is said about a bound and which results are accepted, not how the bound is computed.

A run with the repaired checker and an empty log gave the same L, −1.4058228752 (section 7).

**What it could not check.** It had no python-flint and no numpy, so it did not run the checker. It did not have `rhf-block-kpoint.md`, nor `rhf3k/check.py`, `rhf3/check.py` and `band1/check.py`, from which the checker takes its exact arithmetic on input; it assumed that they do what their names say. The log does not hold the trial vectors or the factorisations, so it could not check from the log that a level is right; it solved one orbit of 511 itself, in floats. It did not check where the pseudopotential comes from, nor the reference energy.

**A reading is not an independent implementation of the whole.** The reader had our proof and our code in front of it and can miss what we missed. Nobody has written a second checker, no person outside the team has read this, and nobody else has read the repairs.
