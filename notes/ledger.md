# A research ledger: failed approaches, open mathematical questions, negative results

What we tried that did not work, what we closed by a rule fixed beforehand, the mistakes we made and corrected, and what we cannot prove. Nothing here is new: every entry
points to the note or commit where it stands. What holds is in [`claims.md`](claims.md). State of the notes: 30 December 2026.

Labels: [proven] on paper or by a checker, given what the source says it relies on; [checked] by our checker in exact or ball arithmetic; [tested] a comparison in floats;
[estimate] a float number that nothing certifies; [float] a plain float run; [literature] not computed by us; [conjectured] and [open] as they say.

**A "no-go" below is an estimate of cost with our bounds and our programs. None is a proof that the thing is impossible.**
The crystal results are for a model, reduced Hartree-Fock: no exchange, no correlation. "Second reader" is a language model of another family, or a second reader in the team, as the source says. No outside referee has read any proof here.

## 1. Closed or failed

### Crystals: closed by a rule on cost

"Cost rule" means: a proven width of 1e-3 Ry per cell for at most 20 CPU h in the central case. Where a `PLAN.md` is named, it was committed before the numbers.

**1.1 LiH, rock salt.** *Rule:* the cost rule, [`PLAN.md`](../experiments/rhflih/PLAN.md). *Out:* 1.07e5 CPU h, low case 2.7e4, high case 5.0e5 [estimate].
*Why:* the gap is 0.06 Ry (helium 0.72), so the strip of analyticity in k is 24 times narrower and the k-grid 24 times finer per direction. Even with the widest strip our method allows it is 340 CPU h [estimate].
*Reopen:* a k-grid argument that treats the neighbourhood of X apart; not worked out. *Source:* [`lih-scoping.md`](lih-scoping.md), "Width and cost", "What the two improvements would gain".

**1.2 Solid hydrogen, four cases.** *Rule:* the cost rule, [`PLAN.md`](../experiments/rhfscreen/PLAN.md). *Out:* the best one, parallel molecules in hcp at half the volume, 42 CPU h (17 to 97); the others 29, 46 and 79 in a rougher
first stage [estimate]. The first stage gave 26.8 where the second gave 42, so the 29 (hcp at ambient volume) does not beat the 42. *Why:* gaps of 0.28 to 0.37 Ry; compression shortens the cell but also lowers the gap.
*Reopen:* these estimates are older than the direct strip (1.3), which cut hcp helium by 5.6; they were not repeated with it. *Source:* [`crystal-screening.md`](crystal-screening.md), "Stage 1", "Stage 2", "What decides it".

**1.3 hcp helium with the first strip bound; reopened and done.** *Rule:* the cost rule as criterion 3 of [`PLAN.md`](../experiments/rhfhcp/PLAN.md). *Out:* not met, 21.9 CPU h (18.3 to 39.1) [estimate]. A second timing would have given 19.96; the first counts.
*Why:* 37.6 s per k-point where the screening had 24. *Reopened by* a better strip, S = 1 − 2P: estimate 3.9 CPU h, real run 4.37 CPU h with a proven width of 0.586 mRy [checked].
*Source:* [`hcp-helium-kpoint.md`](hcp-helium-kpoint.md), "The new estimate"; [`direct-strip.md`](direct-strip.md) §5; [`nband-zone.md`](nband-zone.md) §11.

**1.4 fcc argon with nonlocal projectors.** *Rule:* the cost rule, [`PLAN.md`](../experiments/rhfnonlocal/PLAN.md). *Out:* 156 CPU h (63 to 367), and that used a bound we have not proven (3.1); with what is proven in form, 408. With the direct strip 40 (17 to 92), still no-go [estimate].
*Why:* the gap is 0.264 Ry, and the Schur step gives away more than half of the strip. *Reopen:* it needs 42 grid points per direction in place of 54, so a better bound and not tuning. The low case, 17, is inside the limit.
*Source:* [`nonlocal-scoping.md`](nonlocal-scoping.md), "Cost for a width of 1e-3 Ry"; [`direct-strip.md`](direct-strip.md) §5.

**1.5 Two fcc model crystals, *rhf-3d* and *wide*.** *Rule:* a proven width of 1e-3 Ry for less than about 2 CPU h and 5 MB; the note states it, and we found no earlier commit that fixes it. *Out:* 24 CPU h and 120 MB; 8 CPU h and 22 MB [estimate].
*Why:* small gap against the width of the occupied bands. For *rhf-3d* even the limit of the method does not meet the bar; for *wide* it would. *Reopen:* sharper lemmas for *wide*; neither was repeated with the direct strip.
*Source:* [`rhf-kgrid-3d.md`](rhf-kgrid-3d.md) §7.

**1.6 Neon and silicon.** *Rule:* none; no cost was worked out. *Out:* neon has a gap of about 0.26 Ry in this model and a harder potential. Silicon has none on the 4³ grid (−0.05 Ry) [float].
*Why:* every bound we have needs a gap. *Reopen:* another model for silicon; for neon a better strip. *Source:* [`nonlocal-scoping.md`](nonlocal-scoping.md), "The estimator and the ground state".

### Crystals: proofs and methods that failed

**1.7 The diamagnetic step with projectors.** Tried: carry the kinetic bound aT ≤ H + b from k = 0 to all k, as for local potentials. *Rule:* none. *Out:* false for argon at a = 0.5: b is 2.07 at Γ and 2.50 at another k [tested].
Dropping the projectors where they are ≥ 0 is valid [proven] but gives b of 14 to 18. *Why:* a nonlocal potential does not commute with |·|, and the local part alone has a level at −13.2 Ry.
*Reopen:* see 3.3. *Source:* [`nonlocal-scoping.md`](nonlocal-scoping.md) §2.

**1.8 One Schur complement for the kinetic bound of hcp helium.** *Rule:* none for this step. *Out:* at a = 0.7 still short by 1.6 Ry with 3971 waves [tested]. *Why:* on the far waves it uses W ≥ −Σ|W_G| = −35.5 Ry.
*Replaced by* a weighted row bound, two trial columns and Temple's inequality. *Source:* [`hcp-helium-kpoint.md`](hcp-helium-kpoint.md), "(3)' at k = 0".

**1.9 Σ|W_G| as the bound on the far waves of helium.** *Rule:* none. *Out:* a dense matrix of about 10,000 waves at more than 1000 k-points [estimate]; the note calls that a no-go by itself. *Why:* the loss at each k must be about 1e-6 Ry, and with this bound only a large matrix gets there.
*Replaced by* bounds (6) and (8). *Source:* [`rhf-local-psp.md`](rhf-local-psp.md) §3.

**1.10 The first full helium run, 36³.** *Rule:* 1e-3 Ry, 4 CPU h, 5 MB; the projection was 5.7e-4 Ry. *Out:* 0.0283 Ry [checked]: true, and 50 times too wide. *Why:* the trial density was wrong (2.1). *Repaired and run again:* 5.07e-4 Ry.
*Source:* [`rhf-local-psp.md`](rhf-local-psp.md) §8, "The 36³ run, and what was wrong".

**1.11 Intervals in k between the grid points, 1D.** *Rule:* none. *Out:* at least 1e4 k-points for 1e-9 [conjectured in the note]; not carried out. *Why:* the loss falls like h or h², while the error of the grid itself falls exponentially.
*Source:* [`rhf-kgrid-1d.md`](rhf-kgrid-1d.md) §2.

**1.12 A Sobolev constant for the density term.** *Rule:* none. *Out:* dropped. *Why:* it needs numerical constants from outside; a Hilbert-Schmidt constant c_w can be computed by the checker. Which of the two is smaller we did not work out.
*Source:* [`rhf-kgrid-3d.md`](rhf-kgrid-3d.md) §2.

**1.13 A coarse list of directions for the strip.** *Rule:* none. *Out:* 0.0987 in place of 0.1250 bohr⁻¹ on the 20 × 20 × 13 grid, k-grid part about 1.5e-3 Ry [estimate]: over the target. *Why:* the polytope around the ball sticks out too far.
*Replaced by* 162 vertices and a 21 × 21 × 13 grid. *Source:* [`nband-zone.md`](nband-zone.md) §10.

**1.14 A ground-state guarantee for LDA or GGA.** *Rule:* none. *Out:* we have none, for any system. *Why:* the functional is not convex, so a trial density gives no lower bound on the minimum. *Reopen:* see 3.9. *Source:* [`dft-scoping.md`](dft-scoping.md) §5.

### Molecules

**1.15 The usual Temple bound for H2.** *Rule:* none for this step. *Out:* not used. *Why:* it needs integrals of 1/r12² with two centres, for which we found no closed form. *Replaced by* a residual weighted with r12.
*Source:* [`two-electron-scoping.md`](two-electron-scoping.md) §4.

**1.16 Gaussians with r12.** *Rule:* the target width of 1.6 mHa. *Out:* not usable, by an estimate on paper: variance 0.0133 Ha² with 510 functions [literature], so a lower bound more than 100 mHa low [estimate]. *Why:* no cusp.
*Source:* [`two-electron-scoping.md`](two-electron-scoping.md) §4.

**1.17 The hydride ion.** *Rule:* none. *Out:* UNKNOWN. *Why:* its energy, −0.5278, lies above our separator −0.625, which comes from the problem without repulsion, so the method says nothing. *Reopen:* a better proven bound on the second level.
*Source:* [`two-electron-helium.md`](two-electron-helium.md) §7.

**1.18 Lehmann-Maehly in place of Temple.** *Rule:* none. *Out:* with one Ritz value below the separator it gives nothing more than Temple [proven]. *Source:* [`two-electron-helium.md`](two-electron-helium.md) §5.

**1.19 The H2 curve from H2+ alone, joined to the bound with full repulsion.** *Rule:* D_e to 1.6 mHa. *Out:* between R = 2.2 and 6.4 neither bound works, and the best chord across falls to −1.51 [float].
*Why:* Temple needs the energy below the separator, and at R = 3 it no longer is. *Replaced by* a repulsion s/r12 with s < 1; the rule was then met. *Source:* [`h2-well-depth.md`](h2-well-depth.md) §3, §4.

**1.20 HeH+: the matrix B in closed form.** *Rule:* none for this step. *Out:* withdrawn. *Why:* one moment of e^(−2pt) log(1 + 2/t)/(1 + t) has no closed form known to us.
*Replaced by* a rational upper bound. Applied to the functions themselves that bound is valid and useless (separator ≤ −5.60 [estimate]); applied to the residuals it works.
*Source:* [`hehp-scoping.md`](hehp-scoping.md) §1; [`heh2plus-exact.md`](heh2plus-exact.md), "The loss in step 5, and the scoping note".

**1.21 HeH2+ at large R with the present separator.** *Rule:* none. *Out:* no trial vector can help [proven]. *Why:* the second level rises above −9/8, the separator of step 1. *Reopen:* another separator. The distance where it starts was not looked for.
*Source:* [`heh2plus-exact.md`](heh2plus-exact.md), "Limits".

**1.22 A verdict on B3LYP for the proton affinity reaction.** *Rule:* the list of methods was fixed before the run. *Out:* never VERIFIED; five cases stay open. *Why:* our interval, 0.33 mHa, is wider than what would decide them. *Reopen:* narrower intervals (3.7).
*Source:* [`hehp-methods.md`](hehp-methods.md), "The three questions", "Limits".

**1.23 Checking published values to 1e-6 hartree.** *Rule:* none. *Out:* all five published values we tried give UNKNOWN at that tolerance [checked]. *Why:* the published values are far better than our intervals, 0.24 to 0.33 mHa.
*Source:* [`molecule-claims.md`](molecule-claims.md), "Published values", "Limits".

**1.24 More distances for the well depth of H2.** *Rule:* a width of at most 0.10 mHa with at most six more distances; met with three, 0.0911 mHa [proven]. *Out:* going on this way; eight more would give about 0.056 [estimate].
*Why:* the bound at R = 1.4 alone leaves 0.0435 mHa of the width, the chord beside it 0.0476, and only the second part shrinks with more distances. *Reopen:* a better function at R = 1.4, needed for anything below about 0.04 mHa. *Source:* [`h2-well-depth.md`](h2-well-depth.md) §3.

**1.25 A bound for H2 at intermediate R from H2+ and one projection.** *Rule:* none. *Out:* valid [proven], not built in. *Why:* it is better than our bounds at R = 4, 5 and 6, by 4, 9 and 16 mHa, and worse by 30 mHa at 3.
The interval would not change, since the lowest chord is elsewhere. It cannot converge to E₀(R) and never exceeds the separator. *Reopen:* if fewer two-electron certificates are wanted. *Source:* [`h2-well-depth.md`](h2-well-depth.md) §7.

## 2. Mistakes we made and corrected

False or too strong statements that stood in a note, a program or a draft. "Effect" says whether a result moved.

### Wrong results and wrong programs

| | What was wrong | How found | Effect | Correction, source |
|---|---|---|---|---|
| 2.1 | The trial density of fcc helium was made with a wrong square of the orbital, and the electron number was then set to 2 by hand, which hid it (it came out as 1.15 to 1.96). The tests could not see it. | The 36³ run was 50 times too wide | The proven interval stayed true. Gap 0.83 → 0.72 Ry, energy −1.4204 → −1.4044 Ry; a table and a "better density" withdrawn | 2907b03, 287cffa, 0e90142; [`rhf-local-psp.md`](rhf-local-psp.md) §8 |
| 2.2 | The k-point checker could wrap in 64 bits. For an operator whose lowest level is ≤ 0 it then returned a lower bound of +1.7e-5. | Second reading | Not reached by our inputs | 9e7a13f, 7c9bf5c, 523ae06; [`rhf-local-psp.md`](rhf-local-psp.md) §7 |
| 2.3 | Options of the same program could replace the matrix or the constants of the proof; printed ends were rounded to nearest and not outward; `python -O` dropped the checks. | Second reading | None on our runs | e87803e, c713cbb, ef61896, 5557a0e; same section |
| 2.4 | With `--resume` the crystal checker accepted two different rows for one task and printed PROVEN for a false interval on a doctored log. | Our attack on our own run | Our log had no such rows | 1270f3f; [`nband-zone.md`](nband-zone.md) §11.6 |
| 2.5 | The H2+ checker decided by rounding whether a second Ritz value lay below the separator when the two were equal, and could return a meaningless bound. | The public test run failed on another machine | None on published results | 0c07137; [`h2plus-exact.md`](h2plus-exact.md), "Tests" |
| 2.6 | The depth checker opened a file twice if it served two bounds. Exchanged in between, one name got bounds that no single file proves. | Second reading | None | f1545b5, 3d7f8e7; [`h2-well-depth.md`](h2-well-depth.md), top |
| 2.7 | Our own search script for hcp helium had a momentum constant 2.88 times too large, so its claimed c_w was 1.7 times too large. | Own check | Allowed, but too large; the claim is now 0.8284 in place of 1.4067 | 985410f; [`nband-zone.md`](nband-zone.md) §10 |
| 2.8 | A float test of the k-grid lemmas showed levels below the proven bottom in five of six models. The cutoff was not converged. | The test itself | None on the lemmas | [`rhf-kgrid-3d.md`](rhf-kgrid-3d.md) §4 |

### Errors in proofs and statements

| | What was wrong | How found | Effect | Correction, source |
|---|---|---|---|---|
| 2.9 | Any shift of the k-grid was allowed. With the reduced constant c_w the statement is then false; there is a counterexample. "Any crystal with arbitrary phases" was too wide too. | Second reading | Conditions added; our crystals meet them | ec3f8c6; [`nband-zone.md`](nband-zone.md) §1.2, §7.4 |
| 2.10 | The condition S A S′ = A was missing in the same proof. Without it a false enclosure is possible, and none of the other tests shows it. | Second reading | Condition and a test added | fcfdb46, 5982172; [`nband-zone.md`](nband-zone.md) §1.3 |
| 2.11 | The same note left out a factor z in a contour integral, had a wrong sign of the shift, wrong units in one table and a wrong lattice in another, and left 17 conditions or points unstated. | Three readings | No proven number moved | 094c23d, c243a46, 0278076; [`nband-zone.md`](nband-zone.md), "Changes to this note" |
| 2.12 | The N-band count was stated without the condition F ≥ E. That is false. | Second reading | The checker had always required it | 3fd01fe, 6fe532a; [`rhf-block-kpoint.md`](rhf-block-kpoint.md) §4 |
| 2.13 | hcp helium: the Temple step had a wrong sign and no condition; the count claimed that level 2 lies below ν′, which was not proven; two Ritz values were rounded the wrong way. | Second reading | No proven number moved | 1742a78, e08adc1; [`hcp-helium-kpoint.md`](hcp-helium-kpoint.md), end |
| 2.14 | The direct strip bound allowed an unbounded perturbation, used a different mu at each k for the energy, and interpolated tables that can lie below the truth. A 2 × 2 example then passes and should not. | Second reading | No grid and no cost moved | 12a41de, 443c90c; [`direct-strip.md`](direct-strip.md) §1 to §4 |
| 2.15 | The k-grid loss was called second order without the condition that there is a gap. | Own check | Statement narrowed | dc94f3e; [`rhf-1d.md`](rhf-1d.md), "Corrections" |
| 2.16 | Our sketch for 3D had five wrong or missing points, among them a Sobolev inequality without its lower-order term. | Own check while writing the proof | Repaired before any result | [`rhf-3d.md`](rhf-3d.md) §2 |
| 2.17 | A change of 2e-4 Ry with the grid was read as the k-grid error of helium. It is probably a cutoff effect [conjectured]. | Own check | Withdrawn | [`rhf-local-psp.md`](rhf-local-psp.md) §3 |
| 2.18 | HeH+ scoping: a "closed form" that does not exist (1.20), a lemma on the third level without the condition of positive charges (charges 1 and −1 are a counterexample), and a bound applied to the wrong vector. **We had written that the note contained no false statement.** | Blind reading, and own work on the program | Route changed; two estimates had been rounded the wrong way | cae8097, 1c8042e, 042802e; [`heh2plus-exact.md`](heh2plus-exact.md), "The loss in step 5, and the scoping note" |
| 2.19 | Two-electron scoping: hypotheses of the weighted bound incomplete; 5/7 rounded up in the separator, the unsafe way; only one of two needed H2+ levels named; a condition of Lehmann-Maehly missing; a false reason why the Neumann series stops. | Second readings | Repaired before the programs | 7db4ff6, 909214c, be98263; [`two-electron-scoping.md`](two-electron-scoping.md) |
| 2.20 | H2: the proof of the series for 1/r12 had a gap where the two electrons have equal ξ. Several sentences were too broad. | Second and blind reading | Gap closed; number unchanged | 55140dc, 0e8ac37, 7a04fd5; [`h2-exact.md`](h2-exact.md) §3 |
| 2.21 | H2 well depth: conditions in the proofs were not stated, and sentences on the program said too much. | Second readings | Number unchanged by the corrections. Three more distances narrowed the interval later (196a06b); neither reading had their certificates | 6935c3f, 68e747c; [`h2-well-depth.md`](h2-well-depth.md) |
| 2.22 | HeH+: wrong or too strong sentences on what the program proves. | Clean-room reading | Number unchanged | c66e663; [`hehp-exact.md`](hehp-exact.md) |
| 2.23 | Tail of the lattice sum for energy claims: we gave 4.6e-4 and 5.3e-3 where 3.9e-4 and 8.4e-4 are right; the first numbers contained rounding of the centre. | Own check | Table only | [`energy-claims.md`](energy-claims.md) §2.4 |

### Tests that could not fail, or were weaker than they looked

| | What was wrong | Source |
|---|---|---|
| 2.24 | "Our interval contains the published helium energy" does not test the separator: with one 0.5 hartree too high the interval gets *narrower* and still contains it. | [`two-electron-helium.md`](two-electron-helium.md) §7 |
| 2.25 | H2+: slack in one step hid two planted errors in the variance on all three of our first vectors. Special vectors now show them (66f28ee). For HeH2+ an error below the slack shows only in a ratio that our own code recorded. | [`h2plus-exact.md`](h2plus-exact.md), [`heh2plus-exact.md`](heh2plus-exact.md), "Tests" |
| 2.26 | The test of the tail in the energy checker would have missed a lost factor of 40. The second test sees a factor of 2, but not one step of the derivation. | [`energy-claims.md`](energy-claims.md) §2.4 |
| 2.27 | The energy check of helium by independent code passed while two of its levels lay 1.9e-8 and 2.3e-8 Ry below our intervals. We noticed only after the comparison was written. Cause: the two densities differ (0956fd6, a3422e4). | [`rhf-local-psp.md`](rhf-local-psp.md) §8, "Compared with DFTK" |
| 2.28 | Still so: a claim that is wrong by less than our interval passes (H2 0.24, HeH+ 0.30 mHa), and a forgotten G → 0 rest of 0.14 to 0.27 mRy gets VERIFIED at a tolerance of 1 mRy. | [`molecule-claims.md`](molecule-claims.md), "Limits"; [`energy-claims.md`](energy-claims.md) §6 |

### Wrong expectations, and priority

| | What was wrong | Source |
|---|---|---|
| 2.29 | Cost of hcp helium: 14 CPU h in the screening, 21.9 with measured times. | [`hcp-helium-kpoint.md`](hcp-helium-kpoint.md) |
| 2.30 | HeH+ methods, list written before the run: r2SCAN had the wrong sign, and the errors of BLYP, SVWN5, B3LYP and the ghost basis were off. He and Li⁺: BLYP expected near 1.6 mHa for the reaction, got at most 0.24 (b59b991, bfb7414). | [`hehp-methods.md`](hehp-methods.md), "What differed from our expectations"; [`two-electron-methods.md`](two-electron-methods.md), "What surprised us" |
| 2.31 | H2+: we expected the odd level above −1/2 at small R. At R = 1/10 it is below −0.5006 [checked]. | [`h2plus-exact.md`](h2plus-exact.md) |
| 2.32 | Priority. We found no false claim of priority in the history. Two things were weaker than they should have been. The helium note stood for a time without a literature search (c214287). The helium atom had in fact been bounded more tightly before us: Shelley, Yang and Tartakovsky (2026) give an interval of 3.0e-7 Ha, about 120 times narrower than ours, by the same inequality with the same separator [literature; we checked the last step of their lemma 5.3 by hand, not their integrals, and did not run their code]. We claim nothing new for helium. And Wang and Yang (2026) had certified the basis limit and rounding for silicon in this model before us, so only the k-grid error is left as ours (7ffe802). | [`prior-art-certified-energies.md`](prior-art-certified-energies.md), "Answer", table C, §4, §5 |

**Known and not repaired.** In the frozen helium checker, `--recompute` creates its new log before it locks it, duplicate names in JSON are accepted, and of two different rows for one task the first wins; each log we made has one row per task ([`rhf-local-psp.md`](rhf-local-psp.md) §8).
A log altered together with its checksum passes as PROVEN: the log is trusted ([`nband-zone.md`](nband-zone.md) §11.6).

## 3. Open mathematical questions

"Belief" is ours: *conjecture* means that we expect it to be true, *don't know* means just that.

### Crystals

**3.1 Joint slope with projectors.** Let D = k₀ + G, T_u = |D|² + u, and E(ζ) the change of the nonlocal potential from k₀ to k₀ + ζ. Is ‖T_u^(−1/2)(2ζ·D + E(ζ))T_u^(−1/2)‖ ≤ |ζ|/√u for all small complex ζ?
*For which u and k₀:* the strip needs it at the grid points k₀ and at u = Y_g = (g + mu + b)/a, for argon about 5.4 Ry [estimate]. The same for all k₀ is a stronger statement.
*Known:* sampled for argon, largest ratio 0.998 [tested]. For arbitrary k₀ a necessary condition is that the diagonal v(q,q) of the projectors does not grow with q at q = √u: on the wave D parallel to ζ with |D| = √u the kinetic part alone reaches |ζ|/√u, and a diagonal element bounds the norm from below.
Argon meets it: v falls at every q sampled, 0.02 to 12 bohr⁻¹, and that one wave gives 0.9906 to 0.992 of |ζ|/√u for u from 0.1 to 8 Ry, and more for larger u (0.9983 at 30) [tested]. So this does not refute the conjecture, and it leaves less than 1% of room. It says nothing on the coupling between different waves. *Why:* argon costs 156 CPU h with it and 408 without in the old bound, 30 and 40 in the new one [estimate]. *Belief:* conjecture for this potential; at each k₀ it should come down to a small matrix.
*Source:* [`nonlocal-scoping.md`](nonlocal-scoping.md) §1; [`direct-strip.md`](direct-strip.md) §5.

**3.2 Second order of the projectors.** Find a proven r with |⟨f, R(ζ)g⟩| ≤ r|ζ|² |(T+u)^½f| |(T+u)^½g| for all complex directions, R the rest after the linear term, and a bound for the waves beyond 22 bohr⁻¹.
*Known:* samples in 12 directions. *Why:* without it no strip for argon is proven. *Belief:* conjecture that a finite r can be proven; we don't know how far above the samples it would land. *Source:* [`direct-strip.md`](direct-strip.md) §5, "Least certain".

**3.3 The kinetic bound at all k with projectors.** For given a < 1, find b with aT ≤ H(k) + b at every k, **close to the smallest one that holds, by a proof that is cheap for all k together**. Some b always exists where h ≥ 0, as for argon: drop V_nl and take b from the local part alone. That gives 14 to 18 Ry in place of 0.7 to 2.5 [estimate] and is useless. *Known:* proof from k = 0 fails (1.7); carrying it from a coarse mesh works and costs 201 CPU h in place of 156 [estimate].
*Why:* argon and every element with projectors. *Belief:* don't know whether there is a cheap proof of a good b. *Source:* [`nonlocal-scoping.md`](nonlocal-scoping.md) §2.

**3.4 How wide is the strip?** Prove a strip near the largest |Im k| at which S = sgn(H − mu) still works. *Known:* argon at Γ 0.063 proven in form against 0.142; *rhf-3d* 0.047 against 0.088 with the older bound; LiH 0.0030 against 0.0197 [estimate].
*Why:* a strip twice as wide needs about half the grid points per direction. *Belief:* some gain is there; more centres than grid points would remove part of the loss, untested. *Source:* [`direct-strip.md`](direct-strip.md) §5; [`rhf-kgrid-3d.md`](rhf-kgrid-3d.md) §6; [`lih-scoping.md`](lih-scoping.md).

**3.5 A sharper density term.** The term for the error of the trial density is 86% of the width for hcp helium and 4.26e-4 of 5.07e-4 Ry for fcc helium. Find a smaller proven bound. *Known:* the true energy lies near the lower end [estimate]; a dual form, (10)′, exists and was not computed for helium.
*Why:* it is most of the width of both helium results. *Belief:* conjecture that much of it is loss. *Source:* [`nband-zone.md`](nband-zone.md) §11; [`rhf-local-psp.md`](rhf-local-psp.md) §8.

**3.6 Small or no gap.** (a) A k-grid bound that treats the neighbourhood of a narrow gap apart; it would decide LiH. (b) A useful proven bound for the full zone of a metal: the strip fails there, and the loss is linear in the density error. *Belief:* (a) conjecture that it helps, not worked out; (b) don't know.
*Source:* [`lih-scoping.md`](lih-scoping.md); [`rhf-kgrid-1d.md`](rhf-kgrid-1d.md) §2; [`rhf-3d.md`](rhf-3d.md) §6.

**Not claimed for the crystals:** that a minimiser on the grid exists or is unique, which the bounds do not need ([`rhf-3d.md`](rhf-3d.md) §6); and that no state which breaks the lattice translation lies lower: such states are outside the class ([`rhf-kgrid-1d.md`](rhf-kgrid-1d.md) §1; [`nband-zone.md`](nband-zone.md) §11.2).

### Molecules

**3.7 A better separator for two electrons.** Prove a higher lower bound on the second level in the symmetry class than the problem without repulsion gives. *Known:* for helium the bound −2.1655 from intermediate problems [literature, read in the abstract]; for H2 a computed value near −0.692 [literature], without a proof known to us. *Why:* with the true second level the H2 interval would be about three times narrower [estimate]; the hydride ion (1.17) is out of reach without one.
*Belief:* conjecture that it can be done for H2; don't know for the hydride ion. *Source:* [`two-electron-scoping.md`](two-electron-scoping.md) §2, §3; [`two-electron-helium.md`](two-electron-helium.md) §7; [`h2-exact.md`](h2-exact.md) §10.

**3.8 A tail bound for HeH+ functions with e^(−b(y₁+y₂)).** With this factor the Neumann series no longer stops. Bound the rest for all m. *Known:* the note expects it to hold for m > 0 and does not work it out. *Why:* functions that follow the charge; about one step less in the basis. *Belief:* conjecture. *Source:* [`hehp-scoping.md`](hehp-scoping.md) §2.

**3.9 A fixed point of LDA near the computed one.** Prove by a Newton-Kantorovich argument that the equations have an exact solution close to the numerical one. *Known:* nothing by us. *Why:* the only guarantee we see for LDA; it would be weaker than a ground-state energy. *Belief:* conjecture. *Source:* [`dft-scoping.md`](dft-scoping.md) §5.

**3.10 The moment in 1.20.** Is there a closed form of ∫₀^∞ e^(−2pt) log(1 + 2/t)/(1 + t) dt in E₁, logarithms and Euler's constant? *Known:* no such form to us. With a = 2p it equals e^a ∫_a^∞ [e^(−b)(log 2b + γ) + e^b E₁(2b)]/b db [proven in the source], and it tends to π²/4 for p → 0. The integral is one-dimensional, so ball arithmetic could enclose the moment if it is ever needed.
*Why:* an exact matrix in place of a bound for HeH2+; not needed now. *Belief:* conjecture: there is no such form, it is of dilogarithm type. We have no proof. *Source:* [`hehp-scoping.md`](hehp-scoping.md) §1.

**3.11 Large R for unequal charges.** Find the R at which the second level of HeH2+ passes −9/8, and a separator that works beyond it. *Known:* it does pass [proven]. *Why:* a proven curve for HeH+ needs every R. *Belief:* don't know the distance. *Source:* [`heh2plus-exact.md`](heh2plus-exact.md), "Limits".

**3.12 The shape of the H2 curve.** Half closed: every R at which E₀(R) is lowest lies in [1.3867, 1.4150] bohr [proven] ([`h2-bond-length.md`](h2-bond-length.md)). Open: prove that there is only one. *Known:* R²E₀(R) is concave [proven]; with bounds at finitely many R that gives the interval for D_e, now 0.0911 mHa wide, and the one for R. Our bounds and concavity also allow a curve that is lowest on a whole interval [proven], so uniqueness needs something else, such as a bound on a derivative; for HeH+ we did not show that the minimum is at R = 73/50. *Why:* the well depth would become a statement about an equilibrium distance. *Belief:* conjecture.
*Source:* [`h2-bond-length.md`](h2-bond-length.md) §2; [`h2-well-depth.md`](h2-well-depth.md) §1; [`molecule-claims.md`](molecule-claims.md), "Limits".

**3.13 A third centre.** Reduce the integrals of the weighted bound with r12 to known ones for three nuclei. *Known:* no such reduction to us. *Why:* every molecule beyond two nuclei. *Belief:* don't know. *Source:* [`h2-exact.md`](h2-exact.md) §10.

### Questions of literature that we could not settle

- *Settled:* lower bounds on the H2 curve older than ours exist. P. Jennings (1967), now read in full, gives them at eight distances, 0.6 to 4 bohr. At R = 1.4 it is −1.214, 39 mHa below the upper bound given there. Nothing is said about the distances between, and rounding and quadrature are not bounded
  ([`prior-art-certified-energies.md`](prior-art-certified-energies.md), table B; [`h2-well-depth.md`](h2-well-depth.md) §5).
- *Open:* whether the concavity of R²E₀(R) was stated for molecules before us. For atoms, in the nuclear charge, it was proved by Rebane (1973) and by Narnhofer and Thirring (1975), as Lieb and Simon (1977) say; we have read neither. We found it stated for no molecule, and we claim no priority (same places).
- What else was not read is listed in [`prior-art-certified-energies.md`](prior-art-certified-energies.md) §5.

## Reaction mechanisms and ignition

To be added.
