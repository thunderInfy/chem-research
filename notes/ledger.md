# A research ledger: failed approaches, open mathematical questions, negative results

What we tried that did not work, what we closed by a rule fixed beforehand, the mistakes we made and corrected, and what we cannot prove. Nothing here is new: every entry
points to the note or commit where it stands. What holds is in [`claims.md`](claims.md). State of the notes: 30 December 2026; what the gap route changed for argon was added on 1 January 2027.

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

**1.4 fcc argon with nonlocal projectors, by the k-grid and the strip; done later by another route.** *Rule:* the cost rule, [`PLAN.md`](../experiments/rhfnonlocal/PLAN.md). *Out:* 156 CPU h (63 to 367), and that used a bound we have not proven (3.1); with what is proven in form, 408. With the direct strip 40 (17 to 92), still no-go [estimate].
*Why:* the gap is 0.264 Ry, and the Schur step gives away more than half of the strip. *Reopen:* it needs 42 grid points per direction in place of 54, so a better bound and not tuning. The low case, 17, is inside the limit.
*Source:* [`nonlocal-scoping.md`](nonlocal-scoping.md), "Cost for a width of 1e-3 Ry"; [`direct-strip.md`](direct-strip.md) §5.
*Afterwards:* the gap route, which has no k-grid and needs no strip, met the rule: a width of at most 9.934e-9 Ry per cell in 1.78 CPU h [checked], for the same model: a = 10.04 bohr, GTH-PADE-q8, no exchange and no correlation, without the Ewald energy and the G = 0 constant, and nothing about real argon.
It also gives a gap of at least 0.1304288 Ry for the operator of the trial density, not for a self-consistent minimiser. The fine run has been read by nobody outside the team. The estimates above still stand for the k-grid route. [T11 of `theorems.md`](theorems.md#11-fcc-argon-by-the-gap-route), [`gaproute_bands`](../experiments/gaproute_bands/README.md).

**1.5 Two fcc model crystals, *rhf-3d* and *wide*.** *Rule:* a proven width of 1e-3 Ry for less than about 2 CPU h and 5 MB; the note states it, and we found no earlier commit that fixes it. *Out:* 24 CPU h and 120 MB; 8 CPU h and 22 MB [estimate].
*Why:* small gap against the width of the occupied bands. For *rhf-3d* even the limit of the method does not meet the bar; for *wide* it would. *Reopen:* sharper lemmas for *wide*; neither was repeated with the direct strip.
*Source:* [`rhf-kgrid-3d.md`](rhf-kgrid-3d.md) §7.

**1.6 Neon and silicon.** *Rule:* none; no cost was worked out. *Out:* neon has a gap of about 0.26 Ry in this model and a harder potential. Silicon has none on the 4³ grid (−0.05 Ry) [float].
*Why:* every bound we have needs a gap. *Reopen:* another model for silicon; for neon a better strip. *Source:* [`nonlocal-scoping.md`](nonlocal-scoping.md), "The estimator and the ground state".
*Afterwards:* the gap route (1.4) needs no strip, but it does need a gap, so silicon stays closed in this model. Neon was neither estimated nor tried with it.

### Crystals: proofs and methods that failed

**1.7 The diamagnetic step with projectors.** Tried: carry the kinetic bound aT ≤ H + b from k = 0 to all k, as for local potentials. *Rule:* none. *Out:* false for argon at a = 0.5: b is 2.07 at Γ and 2.50 at another k [tested].
Dropping the projectors where they are ≥ 0 is valid [proven] but gives b of 14 to 18. *Why:* a nonlocal potential does not commute with |·|, and the local part alone has a level at −13.2 Ry.
*Reopen:* see 3.3. *Source:* [`nonlocal-scoping.md`](nonlocal-scoping.md) §2.
*Afterwards:* the gap route goes round this step. It carries no kinetic bound from one k to all; it bounds how the levels curve between the corners of a cell ([`gap-route-general.md`](gap-route-general.md) §3, Lemmas 6' and 7).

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
| 2.33 | The checker of the gap route accepted a file for hcp helium whose reference density breaks the symmetry that the proof assumes: −(−2⁶³) = −2⁶³ in 64-bit integers, in the program and in its own symmetry test. It printed PROVED for a false interval, with an upper end 0.179 Ry below the energy. | An attack by a second model in a clean room, which could not run it; we ran it | None on our two certificates: their largest value is 1.6e17, against 9.2e18 = 2⁶³. After the repair the exact lower ends are the same; the upper ends moved down by 1.1e-15 Ry because another rounding error is now measured | [`gaproute`](../experiments/gaproute/README.md#the-attack), "The attack" |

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
| 2.30 | HeH+ methods, list written before the run: r2SCAN had the wrong sign, and the errors of BLYP, SVWN5, B3LYP and the ghost basis were off. He and Li⁺: BLYP expected near 1.6 mHa for the reaction, got at most 0.043 with the interval of H2 of 2026-12-31 (b59b991, bfb7414). | [`hehp-methods.md`](hehp-methods.md), "What differed from our expectations"; [`two-electron-methods.md`](two-electron-methods.md), "What surprised us" |
| 2.31 | H2+: we expected the odd level above −1/2 at small R. At R = 1/10 it is below −0.5006 [checked]. | [`h2plus-exact.md`](h2plus-exact.md) |
| 2.32 | Priority. We found no false claim of priority in the history. Two things were weaker than they should have been. The helium note stood for a time without a literature search (c214287). The helium atom had in fact been bounded more tightly before us: Shelley, Yang and Tartakovsky (2026) give an interval of 3.0e-7 Ha, about 120 times narrower than ours, by the same inequality with the same separator [literature; we checked the last step of their lemma 5.3 by hand, not their integrals, and did not run their code]. We claim nothing new for helium. And Wang and Yang (2026) had certified the basis limit and rounding for silicon in this model before us, so only the k-grid error is left as ours (7ffe802). | [`prior-art-certified-energies.md`](prior-art-certified-energies.md), "Answer", table C, §4, §5 |

**Known and not repaired.** In the frozen helium checker, `--recompute` creates its new log before it locks it, duplicate names in JSON are accepted, and of two different rows for one task the first wins; each log we made has one row per task ([`rhf-local-psp.md`](rhf-local-psp.md) §8).
A log altered together with its checksum is not found out. The crystal checker printed PROVEN from such a log; since 31 December 2026 it answers UNKNOWN whenever it used a result from a log ([`nband-zone.md`](nband-zone.md) §11.6).

## 3. Open mathematical questions

"Belief" is ours: *conjecture* means that we expect it to be true, *don't know* means just that.

### Crystals

*Added on 1 January 2027, for 3.1 to 3.4.* The gap route has since given a proven energy interval for the argon model (1.4). It answers none of these four questions; it does not need them. They stay open, and they matter for the k-grid route. Costs of argon named below are costs of that route.

**3.1 Joint slope with projectors.** Let D = k₀ + G, T_u = |D|² + u, and E(ζ) the change of the nonlocal potential from k₀ to k₀ + ζ. Is ‖T_u^(−1/2)(2ζ·D + E(ζ))T_u^(−1/2)‖ ≤ |ζ|/√u for all small complex ζ?
*For which u and k₀:* the strip needs it at the grid points k₀ and at u = Y_g = (g + mu + b)/a, for argon about 5.4 Ry [estimate]. The same for all k₀ is a stronger statement.
*Known:* sampled for argon, largest ratio 0.998 [tested]. For arbitrary k₀ a necessary condition is that the diagonal v(q,q) of the projectors does not grow with q at q = √u: on the wave D parallel to ζ with |D| = √u the kinetic part alone reaches |ζ|/√u, and a diagonal element bounds the norm from below.
Argon meets it: v falls at every q sampled, 0.02 to 12 bohr⁻¹, and that one wave gives 0.9906 to 0.992 of |ζ|/√u for u from 0.1 to 8 Ry, and more for larger u (0.9983 at 30) [tested]. So this does not refute the conjecture, and it leaves less than 1% of room. It says nothing on the coupling between different waves. *Why:* argon costs 156 CPU h with it and 408 without in the old bound, 30 and 40 in the new one [estimate]. *Belief:* conjecture for this potential; at each k₀ it should come down to a small matrix.
*Source:* [`nonlocal-scoping.md`](nonlocal-scoping.md) §1; [`direct-strip.md`](direct-strip.md) §5.

**3.2 Second order of the projectors.** Find a proven r with |⟨f, R(ζ)g⟩| ≤ r|ζ|² |(T+u)^½f| |(T+u)^½g| for all complex directions, R the rest after the linear term, and a bound for the waves beyond 22 bohr⁻¹.
*Known:* samples in 12 directions. *Why:* without it no strip for argon is proven. *Belief:* conjecture that a finite r can be proven; we don't know how far above the samples it would land. *Source:* [`direct-strip.md`](direct-strip.md) §5, "Least certain".
*Near it, and proven since:* for real k the second derivative of the form of V_nl along a line is at most C₂|f|², C₂ about 1.9124 for argon ([`gap-route-projectors.md`](gap-route-projectors.md) §2, Theorem 1). The gap route uses only that. It says nothing on complex directions, so this question is still open.

**3.3 The kinetic bound at all k with projectors.** For given a < 1, find b with aT ≤ H(k) + b at every k, **close to the smallest one that holds, by a proof that is cheap for all k together**. Some b always exists where h ≥ 0, as for argon: drop V_nl and take b from the local part alone. That gives 14 to 18 Ry in place of 0.7 to 2.5 [estimate] and is useless. *Known:* proof from k = 0 fails (1.7); carrying it from a coarse mesh works and costs 201 CPU h in place of 156 [estimate].
*Why:* argon and every element with projectors, on the k-grid route. *Belief:* don't know whether there is a cheap proof of a good b. *Source:* [`nonlocal-scoping.md`](nonlocal-scoping.md) §2.

**3.4 How wide is the strip?** Prove a strip near the largest |Im k| at which S = sgn(H − mu) still works. *Known:* argon at Γ 0.063 proven in form against 0.142; *rhf-3d* 0.047 against 0.088 with the older bound; LiH 0.0030 against 0.0197 [estimate].
*Why:* a strip twice as wide needs about half the grid points per direction. *Belief:* some gain is there; more centres than grid points would remove part of the loss, untested. *Source:* [`direct-strip.md`](direct-strip.md) §5; [`rhf-kgrid-3d.md`](rhf-kgrid-3d.md) §6; [`lih-scoping.md`](lih-scoping.md).

**3.5 A sharper density term.** The term for the error of the trial density is 86% of the width for hcp helium and 4.26e-4 of 5.07e-4 Ry for fcc helium. Find a smaller proven bound. *Known:* the true energy lies near the lower end [estimate]; a dual form, (10)′, exists and was not computed for helium. A second derivation of d = e(fcc) − e(hcp) > 0, up to rounding, by a model of another family, has widths of about 1e-9 Ry (fcc) and 2e-9 Ry (hcp) per cell by another route: proofs on paper, numbers in floats, nothing enclosed ([`fcchcp_blind`](../experiments/fcchcp_blind/README.md)). With that route and rounding enclosed the intervals are now 1.34e-8 Ry (fcc) and 5.05e-8 Ry (hcp) per cell wide ([`gaproute`](../experiments/gaproute/README.md), T10 of [`theorems.md`](theorems.md#10-the-gap-route-both-crystals-in-narrow-intervals)). There the density term is small and the residual of the trial frame makes nearly all of the width. The same holds for the argon model: 1.4e-11 of 9.9e-9 Ry is the density term, and the residual is about 90% ([`gaproute_bands`](../experiments/gaproute_bands/README.md)). Open is a sharper density term for the k-grid route itself.
*Why:* it is most of the width of both helium results. *Belief:* conjecture that much of it is loss. *Source:* [`nband-zone.md`](nband-zone.md) §11; [`rhf-local-psp.md`](rhf-local-psp.md) §8.

**3.6 Small or no gap.** (a) A k-grid bound that treats the neighbourhood of a narrow gap apart; it would decide LiH. (b) A useful proven bound for the full zone of a metal: the strip fails there, and the loss is linear in the density error. *Belief:* (a) conjecture that it helps, not worked out; (b) don't know. For (a): the gap route is estimated at 4.6 CPU h for LiH, from extrapolated degrees, and was not tried ([`gap-route-general.md`](gap-route-general.md) §4) [estimate].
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

Entries here have the letter K. "Survey" means our tests of 13 public mechanisms, [`survey.md`](survey.md). k_lim is the collision limit, F a factor on it. A reader or attacker below is a language model unless the source says otherwise. Nobody outside the team has read any proof or program of this part (K3.10).

### Failed or closed

**K1.1 Methane ignition with bounds in fixed coordinates.** *Rule:* none; closed on cost. *Out:* 26 CPU days for the approximate solution and 14 h for bounds and check [estimate]. The tolerance needed is about 1e-39; the cost is estimated at 1e-40, which changes it by about 5 %.
*Why:* the error bound grows by 1.8e33 where the true growth is 354 [float]. A likely reason is that |J_ij| forgets the sign of couplings that cancel; we did not isolate it. *Replaced by* a frame that moves with the solution (growth 817 in floats), with a certificate at 1 atm and one at 10 atm [checked].
*Reopen:* better code might save a factor of 10 on the 26 days (a guess), not on the 14 h. *Source:* [`validated-ignition.md`](validated-ignition.md) [§3](validated-ignition.md#3-growth-decides-it), [§5](validated-ignition.md#5-larger-mechanisms), [§7](validated-ignition.md#7-verdict).

**K1.2 A norm in place of components.** *Rule:* none. *Out:* the logarithmic norm with the best fixed weights gives a growth of 3.7e64 for hydrogen at 1100 K, where the true one is 4.4e8 [float]. *Why:* one number has to serve all species. *Replaced by* one bound for each component.
*Source:* [`validated-ignition.md`](validated-ignition.md#3-growth-decides-it) §3.

**K1.3 Explicit Taylor steps for methane.** *Rule:* none; closed on cost. *Out:* 47 000 pieces, 39 h for the solution and 7 h for the bounds, at a tolerance of 1e-16; the number of pieces is uncertain by a factor of 2 [estimate].
*Why:* the fastest reaction sets the step, about 2e-8 s, not the solution. *Replaced by* implicit collocation: 132 pieces and 847 s of CPU at a tolerance of 1e-26. *Source:* [`validated-ignition.md`](validated-ignition.md#5-larger-mechanisms) §5.

**K1.4 Moving frames that did not work.** *Rule:* a growth below 1e6 was called worth building, a judgement made before measuring. *Out* for GRI-Mech 3.0 [float]:

| Frame | Growth |
|---|---|
| constant on 1260 equal subintervals | 5e45 |
| eigenvectors | 2e16 |
| polynomials of degree 4 on equal subintervals | 1e133 |
| the same, with subintervals shortened where the frame turns fast (744 of them) | 7.4e4 |
| following the solution exactly | 3400 |

The rule that shortens subintervals was added after the equal ones had failed. *Source:* [`validated-ignition.md`](validated-ignition.md#5-larger-mechanisms) §5.

**K1.5 One measured ignition delay as a test of GRI-Mech 3.0.** *Rule:* four conditions, fixed before the first simulation. *Out:* two of them fail. Measured 477.0 µs (± 20 %), model 375.2 µs [float]. The model misses the window by 1.35 % of the measured delay, and
effects that we do not know add up to 4.9 %; with the 25 % that the paper also states, the model is inside. *Why:* the temperature behind the shock is known to 2 %, and that alone moves the delay by +21.6 or −16.2 %. The cost, 15 CPU h [estimate], was no obstacle.
*Reopen:* a quantity less sensitive to temperature, or a joint claim over many shots with one common temperature error. *Source:* [`measured-delay-scoping.md`](measured-delay-scoping.md) §2, §3.

**K1.6 A jet-stirred reactor as such a test.** *Rule:* four conditions for each measured species and a fifth on cost, fixed before the first simulation. *Out:* no-go for all seven species. *Why:* the chosen point, 1175 K, lies 4 K above the temperature at which the model ignites [float]. The stated ± 5 K covers an almost unreacted and a burnt state,
so no measured mole fraction there tells right from wrong kinetics. *Reopen:* CH4 or CO at φ = 0.5 and 1025 K. We saw that point after the results, so it would be a demonstration and no blind test. It first needs a price for excluding every other steady state in 35 unknowns; we have no method for that.
*Source:* [`jsr-scoping.md`](jsr-scoping.md) §2, §3.

**K1.7 "Below F k_lim at every pressure" for single falloff directions.** *Rule:* none; a judgement on use. *Out:* not built. *Why:* where Fcent ≤ 1 the statement is the one about the printed kinf(T), which we have; and 98.7 % of the directions VERIFIED for kinf pass at F = 1 [estimate].
What was built: a witness at one pressure for single directions, and an upper bound at every pressure for the total of a pair. *Reopen:* only as a by-product. *Source:* [`falloff-pressure.md`](falloff-pressure.md#5-recommendation) §5.

**K1.8 VERIFIED for a species whose transport entries differ.** *Rule:* none. *Out:* the checker only refutes there, or says UNKNOWN. *Why:* a refutation with the largest σ and ε holds for every entry. VERIFIED would need the smallest ones, and we do not do that.
*Source:* [`collision-limit.md`](collision-limit.md#transport-entries-that-differ-only-refuted).

**K1.9 Directions the survey does not compare with k_lim.** The gaps below stay. Numbers are directions on 500 to 2000 K, all 13 mechanisms unless named.

| Reason | Where | Why it stays |
|---|---|---|
| one reactant; three or more | all 13; 10 of 13 | the limit is for two molecules that collide |
| third body | all 13 | no such limit at a finite pressure |
| no reverse in the file | 13 007 of the 16 777 in CRECK | there is nothing to test |
| transport entries differ | CRECK 2783, iso-octane 196, n-heptane 100, JetSurF 86, AramcoMech 48 | K1.8; since 30 December 2026 these can be refuted |
| no transport data | iso-octane 122 | no σ and ε |
| a transport line cannot be read | iso-octane 2 | the only line of IC5H7O is cut short; we do not guess (K2.43) |
| printed A = 0 | iso-octane 179, n-heptane 77 | the files switch a reverse rate off this way |
| no thermo data | JetSurF 3 | the card of HCCOH cannot be read; we do not guess |
| thermo range | none here; on 300 to 2500 K for example AramcoMech 145, JetSurF 19 | we do not extrapolate thermo data |
| other rate form | Galway 2013, 2 | a line with a photon |

*Source:* [`survey.md`](survey.md#not-tested-by-reason), "Not tested, by reason" and "The wider range". One falloff line of JetSurF, 1961, has commas in its TROE numbers. We do not guess them, so the sum over H + o-C6H4 stays incomplete (e27287c, 5402ecd; [`collision-limit.md`](collision-limit.md)).

**K1.10 USC Mech II in the survey.** *Rule:* none. *Out:* not included. *Why:* the server refused the download (HTTP 400). *Reopen:* a copy with a known origin. *Source:* [`survey.md`](survey.md).

### Mistakes we made and corrected

"Effect" says whether a published number or verdict moved. "None" means none that we know of.

**Wrong results and wrong programs: ignition and the reader**

| | What was wrong | How found | Effect | Correction, source |
|---|---|---|---|---|
| K2.1 | The checker read a mechanism file twice, once for the hash and once for the numbers. A file that changes in between got VERIFIED for a mechanism that was not used | Attack on the checker | None on our certificates. The same pattern was in the balance and collision checkers and the survey | a9089c1, 5830745; [`attack-moving-frame.md`](attack-moving-frame.md#findings), finding 1 |
| K2.2 | A coefficient before M was dropped: `0.5m` and `0m` were read as `+m` | Same attack | None; no such line in our files | 3242836; same note, finding 2 |
| K2.3 | **A false VERIFIED through the reader.** A reaction line that starts with SPEC or SPECIES was skipped. A forged methane mechanism got an interval at 1.10020e-3 s, where Cantera gives 3.98468e-6 s [float], 276 times less | Forged certificates | None: all certificates and the survey were checked again, no published number changed | d292e77, c9c9f3b; [`attack-moving-frame.md`](attack-moving-frame.md#forged-methane-certificates) |
| K2.4 | Other lines were misread without a word: a species name that starts with a digit (`1CH2`) taken as a coefficient, LOW given twice, species named REV, LOW or DUP, text after END, long names | Later attacks on the reader | None; no species in our files has such a name | e0efb31; [`attack-moving-frame.md`](attack-moving-frame.md#the-reader-after-the-repair), "The reader after the repair", "The second attack on the reader" |
| K2.5 | **Two wrong reactors from correctly read files.** In `A(+N2(+M))` the named collider was taken as all species; a liquid or solid was taken as an ideal gas | Third attack | None known on our numbers | faaee48, 66d8ec6; [`attack-moving-frame.md`](attack-moving-frame.md#the-third-attack-from-the-reader-to-the-reactor) |
| K2.6 | The balance and collision checkers also took a liquid or solid for a gas | After K2.5 | None: no species of the 13 mechanisms is concerned | 2171581; same section |
| K2.7 | A step of the search could "prove" a false first crossing time when the bound on the temperature rise was not positive | Reading the code | None: the four hydrogen intervals were not affected | 3dddd8e; [`validated-ignition.md`](validated-ignition.md#4-certificates) |
| K2.8 | The step control looked at the defect only at the start of a piece. Between the nodes it was up to about 1e6 times larger | A test with a known solution | All solutions were computed again | [`validated-ignition.md`](validated-ignition.md#5-larger-mechanisms) §5 |
| K2.9 | Our checker rejected our own first methane certificate: its iteration for the bound w did not converge on one subinterval (spectral radius 1.46). No inequality had failed | The first run | None on the claim: a rejection is no verdict on the interval. The repair halves the step; 6 of 1285 parts need it | 4b6caf3, 591ccb1, 93cc376; [`validated-ignition.md`](validated-ignition.md#one-methane-mixture-with-gri-mech-30) |
| K2.10 | The hydrogen intervals and the box numbers in the note were older than a rewrite of the float function that proposes bounds | Making them again | Two intervals became narrower, relative width 6.6e-11 to 4.8e-11 and 1.3e-6 to 1.2e-6; the old ones contain them, so both are right. The default rows did not move. Box numbers fell, 1.45e-8 to 1.13e-8 at r = 1e-2 | 17eb4d4, 4e66de6, test 72f6386; [`validated-ignition.md`](validated-ignition.md#4-certificates) |
| K2.11 | A killed worker process let the checker wait for ever; a huge number in a certificate filled the memory | First attack | None | a429c47, 2eed57f; [`attack-moving-frame.md`](attack-moving-frame.md#findings), finding 3 |

**Wrong results and wrong programs: collision limit, thermo, detailed balance**

"First", "second" and "third reading" are those of the collision checkers on 30 December 2026.

| | What was wrong | How found | Effect | Correction, source |
|---|---|---|---|---|
| K2.12 | The collision checkers could accept a false certificate. Among the causes: a range that starts exactly at a Tmid, a product with the coefficient 0, an undefined left-out reverse rate (A = 0 and no Kc), a PLOG line without a positive sum | First and second reading | No verdict and no class changed when all 13 mechanisms were run again in both ranges | 6899179, d08db31, 6820d19, fbc3a0f; [`claims.md`](claims.md#repaired-the-collision-checkers-could-accept-false-certificates-30-december-2026) |
| K2.13 | **Five sums published as statements about the total without a certificate** (300 to 2500 K; four in AramcoMech 3.0, one in JetSurF 2.0). A left-out reverse rate needs thermo data that end at 2000 K | After the first reading | The statement was withdrawn, then certified at 300 K only. The five were REFUTED before and after; the total was never shown to be below the limit | b576c6e, a3735ae, a9b623f, 277e7d9; same section |
| K2.14 | Entries of one species with equal values and different digits (`5.68`, `5.680`): the first decided what "within digits" means. A name that fits several entries when case is ignored took one of them | Third reading | **One published bound moved, down:** CRECK, 2 C7H7 => C6H5C2H4C6H5 at 300 K, from 4.766 to 4.758 k_lim within digits. Still REFUTED at F = 1 and 2 | 48c9ab8, rerun a3df5c1; same section, [`survey.md`](survey.md) |
| K2.15 | A rate printed as `0.` was dropped from claims within the digits, where it stands for an interval. Balance: false REFUTED and counts too high. Collision: a sum called complete and REFUTED that can be below the limit | Reading of the balance checker; then looked for in the collision checkers | None: no tested rate in the 13 files is such a zero | 0148b6d, fadd853, 8802581; [`claims.md`](claims.md#repaired-a-rate-printed-as-zero-in-the-collision-claims-30-december-2026) |
| K2.16 | **A VERIFIED outside its scope.** `(+HV)` was read as a collider named HV though SPECIES does not list it. Its jump of ln Kc was VERIFIED while the output said that photon reactions are left out | Second reading of the thermo checker | None. Such a line is an error now | 0aab5a8; [`claims.md`](claims.md#repaired-the-thermo-and-detailed-balance-checkers-30-december-2026) |
| K2.17 | Thermo: a count of jumps could use entries nobody had verified; a photon took the data of any record named HV; `species: all` in YAML was read as `a` and `l`. Balance: certificates with different F or range were printed with those of the last one; a pressure without a unit was taken as Pa | First reading of these checkers | None: no verdict, interval or count changed | 7e6abc9, 1ae2e4b, d7468b0; same section |
| K2.18 | The M of the PLOG lines 5544, 5549 and 5559 of AramcoMech was taken as a third body and their reverse left out. The same three were missing in our version of a published method | Comparison with a published list | Three more directions tested, all VERIFIED at F = 1 on 500 to 2000 K. In the comparison 4521 became 4524; the result, 62, did not move | d4c3cc4; [`collision-limit.md`](collision-limit.md#plog-rates-at-every-pressure), [`survey.md`](survey.md#which-of-these-were-known) |
| K2.19 | The float estimate of what Finf changes lost an exponential and took an undefined Finf as 1 | Fifth attack | None: the estimate for the 13 files is the same in every digit | 060ff19; [`attack-moving-frame.md`](attack-moving-frame.md#the-fifth-attack-both-collision-checkers-against-an-independent-implementation) |
| K2.43 | **A verdict from a file that is not clear.** If a species had one transport line that can be read and one of the same name that cannot, the collision checkers used the first and could say VERIFIED or REFUTED. The comment in the code promised that nothing is claimed there. Now such a species has no data, whatever the case of the name, with the reason "a transport line of this name cannot be read" | Noted when this ledger was written | No verdict changed. In the 13 transport files 235 lines are skipped: San Diego 206, FFCM-1 14, JetSurF 14, iso-octane 1, the nine others 0. One begins with the name of a species of its mechanism: line 1713 of iso-octane, IC5H7O, cut short at the end of the file. It is the only line of that species, which had no data before either. Iso-octane was run again in both ranges: the only change is the reason for 2 of the 124 directions without transport data, 5296 and 5298 reverse. The other 12 were not run again: for each of their species the old and the new code look up the same entries | c38c80d; [`claims.md`](claims.md#repaired-the-collision-checkers-could-accept-false-certificates-30-december-2026) |

**Errors in statements**

| | What was wrong | How found | Effect | Correction, source |
|---|---|---|---|---|
| K2.20 | **Falloff lines.** Certificates and notes said "k for P → infinity". Tested was the printed kinf(T); the formula goes to kinf Finf | Fourth attack, by an independent implementation | No verdict changed; the claim did. The certificates of all 13 mechanisms were made again. With Finf one direction, JetSurF 4799 reverse, and its sum would go from 0.9968 to 1.0300 k_lim at 300 K [estimate] | 8e31877, ceb100e, 23f4a7b, c6cd1bd; [`survey.md`](survey.md#correction-29-december-2026-falloff-lines) |
| K2.21 | The corrected claim said "in reverse kinf/Kc" and left out the printed REV rate, which the calculation used | Fifth attack | None: no falloff line in the 13 files has a REV line. Certificates made once more | 5c8ecb4, 01de752; same place |
| K2.22 | **Eight DLR lines misquoted.** Our notes said that DLR prints `TROE/0.5 0 0 0/` on eight tested lines. The file prints 0.5 on four of them (433, 451, 574, 728) and 0.60, 0.36, 0.45, 0.35 on 492, 570, 586, 686. *How it got in:* the sentence entered `survey.md` with ceb100e on 29 December 2026, about half an hour after c6cd1bd, which has a made-up test case with 0.5 and a program that lists where Fcent is undefined and does not print the first number. Later notes repeated it (cead386, 4c88d42). The history does not show whether anybody had looked at all eight lines | A reader who saw only the notes and had not seen the work, 30 December 2026 | No verdict was affected. T*** and T* are 0 on all eight, so Fcent is undefined as printed whatever the first number is; the checkers read the numbers from the file and refuse such a line because of the two zeros | Corrected in [`survey.md`](survey.md#correction-29-december-2026-falloff-lines) and [`falloff-pressure.md`](falloff-pressure.md#correction-30-december-2026-the-troe-numbers-of-eight-dlr-lines). One value stood right in [`survey-sources.md`](survey-sources.md): 0.45 on 586 |
| K2.23 | A sum without falloff lines was called the total "for [M] → 0". Right is P → 0 at fixed T and composition | Third reading | The name of the class changed, no value | [`claims.md`](claims.md#repaired-the-collision-checkers-could-accept-false-certificates-30-december-2026) |
| K2.24 | The tolerance for methane was given as "relative defects of about 1e-40". It is the tolerance of the step control, and about 1e-39 | Reading the derivation again | Cost hardly changes: a factor of 10 in the tolerance changes the step by about 5 %. The no-go stays | acf6c22; [`validated-ignition.md`](validated-ignition.md#3-growth-decides-it) |
| K2.25 | DLR line 611, CH4(+M) = CH3+H(+M): we guessed that "a number or an exponent may be missing". The printed A, 1.445E+40, is a kinf of 2.4e16 times Avogadro's number | Comparison with the sources | The certified ratio did not change; the explanation did. That the authors took it from there is inferred | b240ed5; [`survey-sources.md`](survey-sources.md) §1 |
| K2.26 | GRI-Mech thermo: an early float prototype assumed 9 digits for every coefficient and found 11 species of 38 that fail; with the digits really printed it is 8. Its largest jump was misquoted as CH3O; it is HCCO, 2.90e-6 | Comparison with the certified run | The certified results were never those of the prototype | [`gri30-thermo.md`](gri30-thermo.md#comparison-with-an-earlier-float-prototype) |
| K2.27 | The first draft of the bound for falloff lines did not say that d ≥ 0 and the bracket ≥ 0 are needed, and confused the bracket with the SRI number b | Working out the proof | None; nothing was built on it | 4eba794; [`falloff-pressure.md`](falloff-pressure.md#the-draft-we-started-from) |
| K2.28 | Bounds in the survey tables were rounded to nearest, not outward; a printed interval width was smaller than the difference of its printed ends (1.60e-26, 1.61e-26) | Own check; first attack | Last printed digits only; the stored results are the same | 9ab85ae, d147886 |

**Tests that could not fail, or were weaker than they looked**

| | What was wrong | Source |
|---|---|---|
| K2.29 | An early version of the attack on the ignition checker did not split subintervals and rejected even the unchanged problem. Its rejections showed nothing; discarded | [`attack-moving-frame.md`](attack-moving-frame.md#findings) |
| K2.30 | The 28 forged methane certificates were rejected by our driver, not by a verdict of the checker. On the command line they had none after 100 CPU s | [`attack-moving-frame.md`](attack-moving-frame.md#forged-methane-certificates) |
| K2.31 | Our first comparisons with Cantera had errors of their own: one dropped reactions in which N2 is only a collider, one was off by 49 % in the temperature column | [`validated-ignition.md`](validated-ignition.md), [`attack-moving-frame.md`](attack-moving-frame.md#f-and-j-against-cantera) |
| K2.32 | An entry in the test of the reader's fields could not see the error with zero efficiencies | [`attack-moving-frame.md`](attack-moving-frame.md#the-fourth-attack-independent-implementations) |
| K2.33 | That the hydrogen intervals agree at different settings shows convergence and not correctness: they share one code and one first guess | [`validated-ignition.md`](validated-ignition.md#4-certificates) |
| K2.34 | Agreement of our reader with Cantera's converter in 361 517 comparisons is a test and no proof. Six changes made by hand show that it can fail; the two may share blind spots | [`survey.md`](survey.md#is-the-reader-right-comparison-with-cantera) |
| K2.35 | **The author table computed by a second program:** 56 of 56 rows agree. But it was given our rows, so it cannot show a missed direction; and it was given our choices of input, formulas and constants, so an error there would be in both. The programs of the later runs are not in the repository | [`author-table.md`](author-table.md#recomputed-by-a-second-program), [`recompute`](../experiments/survey1/recompute/README.md) |

**Wrong expectations, and priority**

| | What was wrong | Source |
|---|---|---|
| K2.36 | CRECK, transport entries that differ: 4 single directions expected above k_lim on 500 to 2000 K, 5 found. The fifth, C2H5 + OH => C2H5OH, is a PLOG rate, 1.10 k_lim at 100 atm; the estimate evaluated no PLOG rates | 19a582f; [`collision-limit.md`](collision-limit.md#transport-entries-that-differ-only-refuted) |
| K2.37 | We expected a third of the directions REFUTED for kinf to be above k_lim already at 1 atm; it is 69 % and 71 % in the two ranges. We expected three quarters of the sums to become complete; it is 98 % | [`falloff-pressure.md`](falloff-pressure.md#expectation-against-result) |
| K2.38 | We said that a grid of 300 K misses the pair O + tC4H9. It does find it, 1.2 k_lim at 600 K. In four mechanisms the gain of the whole range is the guarantee, hardly a longer list | 6718f0c; [`collision-limit.md`](collision-limit.md#what-sampling-would-miss) |
| K2.39 | Both scopings chose their point badly: the shortest delay was the shot closest to the edge of its window; the largest conversion pulls towards ignition. We did not change the rules afterwards | [`measured-delay-scoping.md`](measured-delay-scoping.md) §3, [`jsr-scoping.md`](jsr-scoping.md) §3 |
| K2.40 | **Priority, ignition.** The note said "We found no precedent in what we read". After a search it says: the parts of the method are known, the result as a whole we did not find. Interval delays for hydrogen, without a proved bound, are in Morozov, Reviznikov and Gidaspov (2025) | 0d60c24; [`prior-art-ignition.md`](prior-art-ignition.md) |
| K2.41 | **Priority, collision limit.** The question over a whole temperature range is not ours: Chen et al. (2017) take the maximum over a range, for 20 models. All 33 single directions of AramcoMech 3.0 that we refute on 500 to 2000 K are in a published list. We add a proof and a certificate | da60c4a, e28d998; [`prior-art.md`](prior-art.md), [`survey.md`](survey.md#which-of-these-were-known) |
| K2.42 | **Priority, detailed balance.** The cycle conditions and the idea of a smallest correction are known in biochemistry, and partly in catalysis. We do not claim them | [`prior-art.md`](prior-art.md#thermodynamic-consistency-outside-combustion) |

**Known and not repaired.** As far as we know none of these can make a VERIFIED false.

- *Cache of balls, repaired since.* `log_ball` in [`balance_check.py`](../src/chemcert/balance_check.py) kept the first ball it computed for a number, also if a higher precision was asked for later. The ball was valid and only wider, but it could make the checker refuse a good certificate. Repaired on 1 January 2027: it keeps one ball for each number and precision ([`caller-precision.md`](caller-precision.md#the-defects)).
- *Float search for ignition.* Five kinds of extreme rate constants or factors (1e-310 to 1e180) give a wrong or undefined float. The checker does not use these floats; the search then fails and says UNKNOWN ([`validated-ignition.md`](validated-ignition.md#known-limits-of-the-float-search)).
- *Exit codes.* An error of ours that looks like a malformed certificate ends with 1, and so do a few crashes; a process killed from outside can end with any code. None of these is an acceptance ([`claims.md`](claims.md#exit-codes)).

### Open questions

**K3.1 How many entries of n-heptane are off?** Let N be the smallest number of rate entries of LLNL n-heptane 3.1 to leave out so that some thermo data bring every other tested one within a factor F at 1000 K. *Known:* closed for F = 10: N = 80 as printed, 79 within the digits. Open for F = 2: 196 ≤ N ≤ 227 as printed, 196 ≤ N ≤ 222 within the digits [checked, by a prototype checker with a tree; the upper bound 222 by the merged one].
*Why:* it says how much of the mechanism contradicts any thermodynamics at all. The lower bound is a weighted packing of cycles, split into cases by a tree; the upper one is a single set that suffices. At F = 10 better cycles, the tree and a better set closed the gap (it was 67 to 81); at F = 2 we do not know which end is closer to N. *Belief:* don't know.
*Is LLNL iso-octane a second case?* In part. On its 1793 tested entries whose equation is not tested in n-heptane, 108 ≤ N ≤ 140 at F = 2 and 48 ≤ N ≤ 64 at F = 10 as printed, 104 to 138 and 48 to 63 within the digits, and N = 1 at F = 1000 [checked, by the merged checker]. The two sets have no reaction in common, so the lower bounds add: at F = 2 at least 304 of 3807 entries are off over both, 300 within the digits.
*Source:* [`detailed-balance.md`](detailed-balance.md#how-many-entries-are-off), [`count-survey.md`](count-survey.md#iso-octane-without-what-it-shares-with-n-heptane).

**K3.2 Ignition for a neighbourhood.** Prove an interval for the delay that holds for all initial states in a box, or all rate constants in given ranges. *Known:* for rate constants a small part, for hydrogen at 1100 K and 1 atm only: one interval for all mechanisms whose directional rates have constant factors within 1 ± δ, up to δ = 4e-6 [checked]. For methane no certificate; in floats the same method ends near δ = 2e-14. For a box of initial states nothing: only single points, hydrogen at two temperatures and one methane mixture at 1500 K (1 and 10 atm) and 1800 K (1 atm). For another change of the mechanism, 120 of the 325 reactions of GRI-Mech 3.0 left out, the shift of the delay is enclosed at these three methane points: −0.16 %, −0.36 % and −0.042 % [checked] ([`reduction-error.md`](reduction-error.md#4-certificates-and-verdicts)). With only the 106 reactions left out that change a species with N it is −0.00034 %, −0.000091 % and −0.00022 % [checked] ([section 7](reduction-error.md#7-the-n-rule-alone-certificates-and-verdicts)). *Why:* measured conditions and rate constants have errors (K1.5).
What limits it: for methane a relative width of 1e-7 in J costs a factor of 1.2 in the bound, 1e-6 a factor of 4, 1e-5 a factor of 450 [estimate]. *Belief:* for ranges as large as the measured errors, much harder than a point; reasoning, not tested.
*Source:* [`ignition-family.md`](ignition-family.md), [`validated-ignition.md`](validated-ignition.md#5-larger-mechanisms) §5, [`prior-art-ignition.md`](prior-art-ignition.md).

**K3.3 Start temperatures below 1478 K with GRI-Mech 3.0.** *Known:* a run through a Tmid is refused. One species has Tmid 1478 K and most have 1000 K, and there the right-hand side can jump. *Why:* many measured delays start lower. If T' > 0 is proved at the crossing, the two halves can be joined, on paper; it is not built.
*Belief:* we see no obstacle but have not tried. *Source:* [`validated-ignition.md`](validated-ignition.md#5-larger-mechanisms) §1, §5; [`ignition-model.md`](ignition-model.md).

**K3.4 Cost against the number of species.** *Known:* one Jacobian over a box takes 1.3, 25 and 44 ms for 6, 29 and 48 variables; a methane check takes 73 and 66 CPU min. *Why:* mechanisms for larger fuels have hundreds of species. Two sizes with a certificate give no law. Growth near the explosion limits can be much larger; we have not looked.
*Belief:* don't know. *Source:* [`validated-ignition.md`](validated-ignition.md#5-larger-mechanisms) §5, §7.

**K3.5 How far do existing validated integrators get?** *Known:* CAPD reaches the hydrogen crossing at 1100 K and 1 atm in double precision, and its four intervals contain ours. Its runs leave out falloff terms below exp(−10^4), so they are for a slightly different equation. A run with 100 bits at order 30 keeps every term; it crossed too, and its interval lies inside ours. On methane at 1500 K and 1 atm, two runs in double precision with settings fixed in advance did not reach the crossing: the enclosure of T passed 10 K at 82 % of the delay with 48 variables and at 99 % with 29 (2027-01-01).
*Why:* an integrator of others checks our integration; the equations and the mechanism files stay ours. The methane runs neither confirm nor contradict our certificates and say nothing about other settings. Our older estimate of 10 to 400 CPU h for a methane crossing assumed a narrow enclosure, so it is not tested. Other tools, such as VNODE-LP, are not tested. *Belief:* don't know whether CAPD crosses on methane with other settings.
*Source:* [`prior-art-ignition.md`](prior-art-ignition.md#capd-on-the-hydrogen-case), [methane](prior-art-ignition.md#result-of-the-counted-runs).

**K3.6 The total rate of a pair whose transport entries differ.** *Known:* single directions can be refuted for all entries at once; the sum over all reactions of A + B gets no verdict. *Why:* a sum can be above the limit where each listed channel is below. We also did not look for directions above the limit for some entries only.
*Belief:* the argument for one direction should carry over to a refutation; not written down. *Source:* [`collision-limit.md`](collision-limit.md#transport-entries-that-differ-only-refuted).

**K3.7 UNKNOWN totals that a better bound would decide.** *Known:* for the total of A + B at every pressure, 29 pairs are UNKNOWN at F = 1 on 500 to 2000 K and 36 on 300 to 2500 K. The bound can lose a factor of up to 1.40, 2 or 3.795, depending on the form of the line. *Why:* some of these totals may be below the limit.
Bounding the maximum over the reduced pressure piece by piece would close that loss. Pairs with A + B + M are different: that rate grows without limit, so a bound needs a largest pressure. *Belief:* don't know how many would be decided.
*Source:* [`falloff-pressure.md`](falloff-pressure.md#now-certified), "How sharp?", "Now certified".

**K3.8 Large entries without a known cause.** Of the n-heptane entries that are far off at 1000 K, 69 have none of the three traits that we tried as an explanation. *Known:* the count. *Why:* it would tell an author where to look. *Belief:* don't know. *Source:* [`detailed-balance.md`](detailed-balance.md#residuals-of-n-heptane-against-its-own-thermo-file).

**K3.9 Does any of it change a simulation?** *Known:* for the reverse rates of n-heptane, replacing one side or the other moves the delay by at most 14.3 % at 58 conditions, and the size of the inconsistency does not predict the effect [float]. For rates above the collision limit we have not tested it. *Why:* it decides how much a violation matters.
*Belief:* don't know. *Source:* [`ignition-delay.md`](ignition-delay.md); [`collision-limit.md`](collision-limit.md#limits).

**K3.10 What nobody outside the team has read.** All of it: the two arguments for ignition ([§2](validated-ignition.md#2-the-argument)) and the one for a family of mechanisms ([§2 to §4](ignition-family.md#2-elements-and-energy-stay-exact-proven)), the propositions on falloff lines ([§1](falloff-pressure.md#1-the-bounds-on-paper)), the lower bound of K3.1, and every checker and reader. Language models have read or attacked most of them. The argument and the checker for a family of mechanisms were read by a language model of another family. In a first reading it could not run the checker; it found points of wording to correct and no way to a false interval. In a later one it ran the checkers on hydrogen and accepted the theorem for the family. It found two conditions that the programs did not test. They test them now; the recorded runs are older than that, and two tests cover them ([G13 and G15](theorems-kinetics.md#gaps-found)). It had no methane files. The argument for the shift of the delay when reactions are left out ([`reduction-error.md`](reduction-error.md#2-from-two-delays-to-d)), its program and the rule `leave_out` in `check.py` were read once by language models ([what they covered](reduction-error.md#4-certificates-and-verdicts)). Read by us only:
the corrections after the last reading of each; the repairs after the third reading of the collision checkers and after the fifth attack. Not attacked at all: the methane certificate at 10 atm, the one at 1800 K and the six with reactions left out. There is no second checker for the methane certificates.
What the ignition proofs assume and do not check is a list of its own ([`ignition-model.md`](ignition-model.md#part-3-assumed-and-not-checked), part 3). *Source:* [`claims.md`](claims.md), [`attack-moving-frame.md`](attack-moving-frame.md#not-attacked).

**Not claimed.** A verdict here is about the printed numbers of a file. It does not say which of a forward rate, a reverse rate and a thermo card is at fault, nor that a mechanism predicts badly.

**Questions of literature that we could not settle**

- The origin of six printed values in CRECK and AramcoMech, and the temperatures for which four PLOG lines were fitted ([`survey-sources.md`](survey-sources.md), sections 2 to 5).
- That M on both sides of a PLOG line is a label rests on a reported Chemkin run and on Cantera, not on a sentence of the manuals ([`collision-limit.md`](collision-limit.md#limits)).
- Not read: Marcowitz (1973) and Hunger (1971), whose method we know from Eijgenraam's description, and the full papers of Scott and Barton (2010) and Singer and Barton (2006) ([`prior-art-ignition.md`](prior-art-ignition.md#not-read)).
