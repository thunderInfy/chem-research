# What our programs claim, and what you have to trust

<!-- Made from the files in notes/claims/. To add or change a claim, edit those: the head of tools/claims_page.py says how. -->

Work in progress; nothing here is peer reviewed. `tests/test_claims.py` compares this page with the code: the names of the claims, the list of checkers, the files each checker runs, the outside packages and the links. It cannot check whether the sentences are true.

What failed, the mistakes we corrected and the open mathematical questions are in the [research ledger](ledger.md).

## What the answers mean

Most results here are made by two programs. A search finds a certificate, a file of numbers. A checker reads the certificate and decides whether it proves the claim.

- **VERIFIED** (some programs print PROVEN, or "exactly N levels ... PROVEN"): the claim holds under the assumptions listed with it, and the checker accepted the proof.
- **REFUTED**: the claim is false under the same assumptions, and the checker accepted the proof of that. It never means that a mechanism or a method is wrong.
- **UNKNOWN**: neither was proved. It says nothing about the claim. In `vign1`, `twoel` and `rhfnband` it is also the answer to a certificate that proves too little.
- **accepted / REJECTED** are about the certificate, not about the claim. A certificate that says UNKNOWN is accepted with "no claim made". REJECTED means that the certificate does not prove what it says; the claim may still be true.
- **An interval, no verdict**: some programs only bound a number. The answer is the interval. How narrow it is, is for you to judge.

If two of our own checks disagree, that is a failure of ours and not a kind of answer.

"Our files" in each block are all files of ours that the checker runs. An error in any of them could make a false claim pass. The programs for helium crystals can also load files that we do not trust, such as a float eigensolver, into the same process. They are listed separately: their results are checked, but we assume that they do not alter the checker itself. That they need no trust is our reading of the code, not something the test proves. Python and its standard library are trusted everywhere.

**The same reader in search and checker.** For every claim about a chemistry file (the blocks with the line "Shared reader: yes", and `vign1`), search and checker read the file with the same code: `reader.py`, `mechanism.py`, `yaml_reader.py`, `transport.py`. A file that is misread is misread by both, and neither notices. This has happened: the reader dropped, without a remark, a reaction that starts with a species named SPEC or SPECIES. Found and repaired on 29 December 2026; the published certificates were checked again and no verdict changed ([survey](survey.md), [ignition delay](validated-ignition.md#4-certificates)). We compared the reader with Cantera's on the files used ([thermo](gri30-thermo.md#sources), [mechanisms](survey.md#is-the-reader-right-comparison-with-cantera)).

### Exit codes

They differ between programs. An internal error is an exception that the program does not expect, or a package that cannot be imported. It says nothing about the claim. Most programs then end with 3: the last line on stderr is "INTERNAL ERROR, nothing proven: ...", and stdout has no verdict. An answer that cannot be written, for example to a full disk, is an internal error too. Some programs do not catch it. Python then ends them with 1, which is also one of their answers; the table calls this a crash.

| Program | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| `chemcert.check`, `balance_check`, `balance_count_check`, `collision_check`, `collision_total_check`; `count1/tree_check.py` | every certificate accepted, whatever its verdicts | a certificate REJECTED | a file cannot be opened or read; wrong usage | internal error |
| `chemcert.energy_claim` | a verdict was printed, whichever | | the claim cannot be used; wrong usage | internal error, also a record of ours that is missing or rejected |
| `chemcert.molecule_claim` | a verdict was printed, whichever | | the claim cannot be used; wrong usage | internal error, also a certificate of ours that is missing, refused or about another system, or that proves no interval |
| `rhf1/check.py`, `rhf1k/check.py` | all VERIFIED | REFUTED, UNKNOWN or malformed; missing file; no arguments | | internal error |
| `band1`, `rhf3`, `rhf3k`: `check.py` | all VERIFIED | REFUTED, UNKNOWN or malformed; no arguments; crash | | |
| `rhfpsp/check.py` | proven (with `trial` or `--only`: the parts asked for) | not proven, or malformed; crash | wrong usage | |
| `fcclower/check.py` | proven, every result computed in this run, and a claimed E_low VERIFIED | no bound, also with `pilot`; a bound with results from the log (UNKNOWN); a claimed E_low above the bound; missing file; crash | malformed; wrong usage | |
| `rhfnband/check.py` | proven, every pair and k-point computed in this run | no enclosure, also with `--only`; an enclosure with results from the log (UNKNOWN); malformed; missing file | wrong usage | internal error |
| `explicit/check.py` | proven, every orbit computed in this run | no bound, also with `--only`; a bound with results from the log (UNKNOWN); malformed; missing file | wrong usage | internal error |
| `fcchcp/decide.py` | VERIFIED | UNKNOWN | a record refused; missing file; wrong usage | internal error |
| `gaproute/check.py` | proven | not proven, malformed; crash | wrong usage; missing file | |
| `gaproute_bands/energy.py` | an interval was printed; for argon it rests on λ₅(H(k)) ≥ β', which this program assumes (`join.py` proves it) | not proven (UNKNOWN, also for a trial file that is refused); crash | wrong usage; missing file; a record path that is the trial file or cannot be written | |
| `gaproute_bands/join.py` | proven, every cell of the gap check computed in this run; parts of the energy read from a state directory are named | not proven (UNKNOWN, also for a trial file that is refused); crash | wrong usage; missing file; a record path that is the trial file or cannot be written | |
| `gaproute_bands/gap.py` | proven, every cell computed in this run | not proven (UNKNOWN, also for a trial file that is refused), some cells only (PART); missing file; crash | wrong usage | |
| `lda_certificate/residual_bound.py` | the bounds were printed; the one for ω rests on κ and β, which this program assumes | not proved (`NOT PROVED`, also for input that is refused); crash | wrong usage; missing file; a record path that is an input or cannot be written | |
| `nogap_curvature/curvature.py` | every constant proved, and each smaller one shown to be too small | one of them not proved (`Refused`, with a traceback); crash | | |
| `second_checker/second_gap.py` | **PROVED or UNKNOWN**, whichever, also for a file that is missing or refused and after an exception: read the last line; `selftest` passed | | wrong usage | |
| `second_checker/second_energy.py` | an interval was printed (PROVED IF GAP); it rests on λ₅(H(k)) ≥ β', which this program assumes; also `--tests-only`, which prints no interval | UNKNOWN, also for a file that is missing or refused and after an exception | wrong usage | |
| `nogap_sodium/certificate.py` | proven | UNKNOWN, also for a comparison density that is refused; crash | wrong usage | |
| `lda_certificate/margin.py` | proven | not proven (NOT PROVED, with the reason); missing file; crash | wrong usage | |
| `lda_certificate/join.py` | an answer, also UNKNOWN | a record that is refused; missing file; crash | wrong usage | |
| `rhfpsp/kpoint.py` | proven | not proven; wrong usage; crash | | |
| `rhfblock/kpoint.py`, `rhfhcp/kpoint.py` | proven, for every argument | not proven, for at least one argument | wrong usage | internal error |
| `vign1/check.py`, `vign1/check_frame.py`, `vign1/check_family.py` | VERIFIED | UNKNOWN | a file cannot be opened; wrong usage | internal error |
| `vign1/reduction_error.py` | VERIFIED or REFUTED | UNKNOWN | the two texts do not fit together, are not outputs of `check_frame.py` or are not plain ASCII; a file cannot be read; wrong usage | internal error |
| `chemcert.twoel.he_check` | proven, if the report is complete | UNKNOWN | certificate REFUSED; missing file; wrong usage | internal error |
| `chemcert.twoel.h2plus_check` | proven | UNKNOWN | certificate REFUSED; missing file; wrong usage | internal error |
| `chemcert.twoel.heh2plus_check` | proven | UNKNOWN | certificate REFUSED; missing file; wrong usage | internal error |
| `chemcert.twoel.h2_check` | proven, if the report is complete | UNKNOWN | certificate REFUSED; missing file; wrong usage | internal error |
| `chemcert.twoel.h2_depth_check` | proven, if the report is complete | UNKNOWN | list or certificate REFUSED; missing file; wrong usage | internal error, also a process that dies while a result is outstanding |
| `chemcert.twoel.hehp_check` | proven, if the report is complete | UNKNOWN | certificate REFUSED; missing file; wrong usage | internal error |

In the first row, 2 covers a chemistry file that opens but that our reader refuses, for example for a unit it does not support: with the reading options of the certificate the file cannot be used, so the claim is not tested. A certificate that is no JSON, or that was made for another file (its sha256 differs), is REJECTED and gives 1.

So 0 from `chemcert.check` and the others in its row, from `chemcert.energy_claim` or from `chemcert.molecule_claim` does not mean VERIFIED, and 0 from `second_gap.py` does not mean PROVED: read the output. Where the table says "crash", 1 can also be a crash: read the last line. A program that runs out of memory or is killed from outside cannot catch that reliably, so it may end with any other code. In the programs of `chemcert` other than `energy_claim`, `molecule_claim` and the six in `chemcert.twoel`, in the `check.py` of `rhf1`, `rhf1k`, `band1`, `rhf3`, `rhf3k` and `rhfpsp`, and in the three programs of `vign1` that check a certificate, an error of ours that looks like a malformed certificate, for example a `KeyError` while one is checked, is still answered with REJECTED, UNKNOWN or malformed and 1, never with an accepted certificate. `fcclower/check.py` answers such an error with malformed and 2 while it reads the certificate; later it is a crash.

Three more errors of ours do not end with 3. None of them is an acceptance.

- If `chemcert.source` itself cannot be imported, the programs that use it (those of `chemcert` and `vign1`, and `fcchcp/decide.py`) end with 1 and a traceback, without a verdict.
- If a worker process of `rhfnband/check.py` dies at its start with code 1, the answer is UNKNOWN and 1: the program takes it for a worker that could not read the input files.
- In the programs of `chemcert` and `vign1` and in `fcchcp/decide.py`, an `OSError` after the imports that names a file gives 2 with that name, also if the file is not an input. A missing record of ours in `energy_claim` and a missing certificate of ours in `molecule_claim` still give 3.

## Overview

| Claim | Answer | Checker |
|---|---|---|
| [cp/R of the printed coefficients](#cpr-of-the-printed-coefficients) | verdict | `chemcert.check` |
| [Compatible with continuity, or with cp/R at least 5/2](#compatible-with-continuity-or-with-cpr-at-least-52) | verdict | `chemcert.check` |
| [Jumps of g/RT and ln Kc at Tmid](#jumps-of-grt-and-ln-kc-at-tmid) | interval | `chemcert.check` |
| [Forward and reverse rates against thermodynamics](#forward-and-reverse-rates-against-thermodynamics) | verdict | `chemcert.balance_check` |
| [How many rate entries are off](#how-many-rate-entries-are-off) | interval | `chemcert.balance_count_check` |
| [How many rate entries are off, with a tree](#how-many-rate-entries-are-off-with-a-tree) | interval | `count1/tree_check.py` |
| [One rate constant against the collision limit](#one-rate-constant-against-the-collision-limit) | verdict | `chemcert.collision_check` |
| [A falloff rate at one pressure above the collision limit](#a-falloff-rate-at-one-pressure-above-the-collision-limit) | REFUTED or UNKNOWN | `chemcert.collision_check` |
| [The sum of all rates of A + B against the collision limit](#the-sum-of-all-rates-of-a--b-against-the-collision-limit) | verdict | `chemcert.collision_total_check` |
| [The total of A + B at every pressure and in every mixture](#the-total-of-a--b-at-every-pressure-and-in-every-mixture) | VERIFIED or UNKNOWN | `chemcert.collision_total_check` |
| [A total energy stated by someone else](#a-total-energy-stated-by-someone-else) | verdict | `chemcert.energy_claim` |
| [Band energies in a fixed potential](#band-energies-in-a-fixed-potential) | verdict on given bounds | `band1` |
| [Energy of a 1D model on a k-grid](#energy-of-a-1d-model-on-a-k-grid) | verdict on given bounds | `rhf1` |
| [Energy of a 1D model, full zone](#energy-of-a-1d-model-full-zone) | verdict on given bounds | `rhf1k` |
| [Energy of a 3D model on a k-grid](#energy-of-a-3d-model-on-a-k-grid) | verdict on given bounds | `rhf3` |
| [Energy of a 3D model, full zone](#energy-of-a-3d-model-full-zone) | verdict on given bounds | `rhf3k` |
| [Energy of the fcc helium model, full zone](#energy-of-the-fcc-helium-model-full-zone) | verdict on given bounds | `rhfpsp/check.py` |
| [Lower bound of the energy of the fcc helium model](#lower-bound-of-the-energy-of-the-fcc-helium-model) | lower bound | `fcclower` |
| [Lowest level of the fcc helium model at one k-point](#lowest-level-of-the-fcc-helium-model-at-one-k-point) | interval | `rhfpsp/kpoint.py` |
| [Several levels of a helium model at one k-point](#several-levels-of-a-helium-model-at-one-k-point) | count and interval | `rhfblock` |
| [Two levels of the hcp helium model at one k-point](#two-levels-of-the-hcp-helium-model-at-one-k-point) | count and interval | `rhfhcp` |
| [Energy of the hcp helium model, full zone](#energy-of-the-hcp-helium-model-full-zone) | interval | `rhfnband` |
| [Upper bound of the energy of a helium crystal model, full zone](#upper-bound-of-the-energy-of-a-helium-crystal-model-full-zone) | upper bound | `explicit` |
| [hcp against fcc helium in one model](#hcp-against-fcc-helium-in-one-model) | verdict | `fcchcp/decide.py` |
| [Energy of a helium crystal model, narrow interval](#energy-of-a-helium-crystal-model-narrow-interval) | interval | `gaproute` |
| [Energy of a crystal model with n bands, narrow interval](#energy-of-a-crystal-model-with-n-bands-narrow-interval) | interval; for argon under an assumption | `gaproute_bands/energy.py` |
| [Lower bound of the fifth level of an argon crystal model at every k](#lower-bound-of-the-fifth-level-of-an-argon-crystal-model-at-every-k) | lower bound of a level | `gaproute_bands/gap.py` |
| [One argon crystal model, energy interval with the gap proved](#one-argon-crystal-model-energy-interval-with-the-gap-proved) | interval | `gaproute_bands/join.py` |
| [Lower bound of the fifth level of a diamond crystal model at every k](#lower-bound-of-the-fifth-level-of-a-diamond-crystal-model-at-every-k) | lower bound of a level | `diamond_gap/diamond_gap.py` |
| [Energy of a diamond crystal model under an assumption about the gap](#energy-of-a-diamond-crystal-model-under-an-assumption-about-the-gap) | interval under an assumption | `diamond_energy/energy.py` |
| [One diamond crystal model, energy interval with the gap proved](#one-diamond-crystal-model-energy-interval-with-the-gap-proved) | interval | `diamond_energy/join.py` |
| [Residual, energy and coupling of a helium trial state with exchange](#residual-energy-and-coupling-of-a-helium-trial-state-with-exchange) | interval; upper bounds, one of them under an assumption | `lda_certificate/residual_bound.py` |
| [Curvature of the nonlocal potential of silicon and sodium](#curvature-of-the-nonlocal-potential-of-silicon-and-sodium) | upper bound of a constant | `nogap_curvature/curvature.py` |
| [Second checker: the fifth level of an argon or diamond crystal model at every k](#second-checker-the-fifth-level-of-an-argon-or-diamond-crystal-model-at-every-k) | lower bound of a level | `second_checker/second_gap.py` |
| [Second checker: energy of an argon or diamond crystal model under an assumption about the gap](#second-checker-energy-of-an-argon-or-diamond-crystal-model-under-an-assumption-about-the-gap) | interval under an assumption | `second_checker/second_energy.py` |
| [Energy of a sodium crystal model, no gap assumed](#energy-of-a-sodium-crystal-model-no-gap-assumed) | interval | `nogap_sodium/certificate.py` |
| [Condition (1) of the local theorem for a helium trial frame](#condition-1-of-the-local-theorem-for-a-helium-trial-frame) | bounds of an operator | `lda_certificate/margin.py` |
| [A minimiser near a helium trial state with exchange](#a-minimiser-near-a-helium-trial-state-with-exchange) | VERIFIED, UNKNOWN | `lda_certificate/join.py` |
| [Ignition delay, boxes](#ignition-delay-boxes) | interval | `vign1/check.py` |
| [Ignition delay, moving frame](#ignition-delay-moving-frame) | interval | `vign1/check_frame.py` |
| [Ignition delay, a family of mechanisms](#ignition-delay-a-family-of-mechanisms) | interval | `vign1/check_family.py` |
| [Ignition delay with reactions left out](#ignition-delay-with-reactions-left-out) | verdict | `vign1/reduction_error.py` |
| [Ground state of a two-electron atom](#ground-state-of-a-two-electron-atom) | interval | `chemcert.twoel.he_check` |
| [Two lowest levels of H2+](#two-lowest-levels-of-h2) | interval | `chemcert.twoel.h2plus_check` |
| [Two lowest levels of HeH2+](#two-lowest-levels-of-heh2) | interval | `chemcert.twoel.heh2plus_check` |
| [Ground state of H2 at one distance](#ground-state-of-h2-at-one-distance) | interval | `chemcert.twoel.h2_check` |
| [Well depth of H2](#well-depth-of-h2) | interval | `chemcert.twoel.h2_depth_check` |
| [Ground state of HeH+ at one distance, and He + H+ -> HeH+](#ground-state-of-heh-at-one-distance-and-he--h---heh) | interval | `chemcert.twoel.hehp_check` |
| [An energy of He, Li+, H2 or HeH+ stated by someone else](#an-energy-of-he-li-h2-or-heh-stated-by-someone-else) | verdict | `chemcert.molecule_claim` |

Programs that use floats and prove nothing have no block: `chemcert.balance_residuals`, the tables and comparisons in `experiments/survey1`, and the scoping, estimate and simulation programs (`rhflih`, `rhfnonlocal`, `rhfscreen`, `rhfstrip`, `ignition1`, `jsr1`, `meas1`, `priorart2`, and every `estimate.py`, `compare.py`, `twoel/he.py`, `h2.py`, `h2plus.py`, `h2_integral.py`, `h2_singles.py`, `h2_vectors.py`). `twoel/h2_neumann.py` encloses integrals for H2 in ball arithmetic, but it is not a checker and gives no bound for H2 ([h2-integrals.md](h2-integrals.md)). `chemcert.twoel.h2_check` gives one and does not use it. `experiments/survey1/author_table.py` copies bounds that `chemcert.collision_check` accepted; only its bounds and answers at 1000 K are its own, in ball arithmetic with the functions of that checker. For the 55 directions of the base set above 10 k_lim, and for the one more whose transport entries differ (56 together), a second program, in floating point, gives the same values at 1000 K within its rounding, which is a comparison and not a certificate; for the others, above 1 k_lim and not shown above 10 (120 in the base set, 126 with the entries that differ), no second program computed the values at 1000 K ([author-table.md](author-table.md#recomputed-by-a-second-program)).

## Repaired: the collision checkers could accept false certificates (30 December 2026)

Until the repairs of 30 December 2026, `chemcert.collision_check` and `chemcert.collision_total_check` could accept a certificate whose verdict or stated scope is false. The normal search could produce some of these certificates too. This concerns the four collision claims below. If you used an earlier version, run the current checker on your certificates; it needs new ones where the printed claim or assumptions changed.

These are all the faults we know of, in the order in which they were found. The first repair closed these:

- A range that starts exactly at the Tmid of a species. The data that count at that one temperature were not tested, so the answer could be VERIFIED with a rate above the limit there.
- A species with the coefficient 0, as in `H+H=>H+H+0H2`. A line that changes nothing counted in the sum over A + B, which could make the sum falsely VERIFIED or REFUTED.
- A REFUTED sum was said to extend to the total although a left-out rate is not defined on the whole range, or could be negative. Only the signs of the printed numbers were tested.
- A line with rate 0 and no LOW, or with kinf = 0, vanished from the reasons.
- The temperature of a witness was printed rounded.
- Text in a certificate could print a line that looks like a verdict.
- A certificate with repeated keys was accepted, and a temperature of 1e309 ended in a crash.

After it, the repaired checkers still did the following. All of it is repaired now:

- They called the total of A + B VERIFIED or complete although a reverse rate with A = 0 had no equilibrium constant, for example for want of thermo data. The total was then not defined.
- They said that a REFUTED sum extends to the total (`refuted_extends`) over a left-out reverse rate for which our formula does not hold: a species that is not a gas, a line that does not balance, or orders printed with FORD or RORD.
- They accepted a lower bound at a printed PLOG pressure where the rates of one PLOG line do not have a positive sum, so that ln k has no value.
- "REFUTED within digits" takes a zero printed with an exponent (`0e1`) as exact. The printed assumptions did not say so. They do now; the rule is the same. The summary could also count such an item when its verdict was UNKNOWN.
- Two different gas names could look the same in the report of a falloff rate at one pressure.
- A rate without thermo data was said to vanish for P -> 0.
- A valid certificate with a very long node was rejected, a huge coefficient could exhaust the memory, and NaN was accepted in unused fields.

A third reading found the following, repaired since:

- If no transport entry has the exact name of a species, and several names fit it when case is ignored, the checkers used one of them. A within-digits REFUTED could then be false for another of these entries. Now such a species has no transport data.
- If a species has several entries with equal values but different digits (`5.68` and `5.680`), the first one in the file decided what "within digits" means. Now the widest digits count.
- A sum without falloff lines was said to be the total "for [M] -> 0". That is right only for P -> 0 at fixed T and composition. The effective [M] of a line can also vanish at a higher pressure, if the colliders have efficiency 0, and there a PLOG rate has another value.
- A species card with a negative number of atoms could give a negative mass, and still a collision limit.
- The claim about a falloff rate at one pressure was printed as its opposite, `k > F k_lim`, next to the word REFUTED. For a line with (+X) the report named the chosen bath gas and not X.
- An item that gives no bound and says only UNKNOWN was rejected, against the printed assumptions, unless a PLOG line was in it.

Found after that, and repaired since:

- If a species had a transport line that can be read and another of the same name that cannot, the checkers used the first, and could say VERIFIED or REFUTED. Now such a species has no transport data, whatever the case of the name: the other line could be one more entry with other values. A note in the file whose first word is the name of a species has the same effect, so a direction can be left out without need. In the 13 surveyed mechanisms no verdict changed ([ledger.md](ledger.md), K2.43).

**Our published results.** We know of no wrong published verdict. With the repaired checkers we reran, on 30 December 2026, the collision runs of all 13 surveyed mechanisms in both temperature ranges, and the comparisons with other definitions of the limit and with the last printed digit. No verdict and no class changed.

One published statement did change, with the first repair. Our notes said that every REFUTED sum in these runs holds for the total of A + B too. The certificates said so (`refuted_extends`), but the checker had tested only the signs of the printed numbers. After the repair it asked for a proof that every left-out rate is defined and not negative on the whole range. For five REFUTED sums on 300-2500 K there is no such proof, because a left-out reverse rate needs thermo data that end at 2000 K: C4H71-3+HO2, C4H7O2-1+OH, C4H5-N+OH and C4H5-I+HO2 in AramcoMech 3.0, and C5H5+OH in JetSurF 2.0. So, as statements about the total, these five had been published without a certificate; they were not shown to be false. For a short time our notes gave the step to the total as an argument of ours: all five are REFUTED at 300 K, where these data are defined and the left-out rates are positive.

This step is now part of the certificates. A REFUTED sum is about one temperature, so the checker now asks for the proof at that temperature only. It gives it for all five, at 300 K: there the total of A + B exceeds the limit. The certificates say nothing about these totals at other temperatures. Whether a sum is complete, and every VERIFIED, are still decided on the whole range. We compared the certificates of every sum over A + B in all 13 mechanisms and both ranges before and after this change. `refuted_extends` changed from false to true for these five and for 11 sums that are not REFUTED, where it has no meaning. Apart from the texts that explain it, nothing else changed ([survey.md](survey.md), [collision-limit.md](collision-limit.md)).

The repairs after the first changed no value. We compared every sum over A + B before and after them: its class, its lines, what is left out and why, and `refuted_extends`. The surveyed files have no coefficient 0 in an equation. One Tmid lies at the start of a surveyed range: CH2OCH in JetSurF 2.0, at 500 K. The largest of the four reverse rates concerned and their sums is 2.9e-6 of the limit there.

The repairs after the third reading changed one published number. We made the certificates of 9 of the 13 mechanisms with the code before and after them, in both ranges, and compared every value: LLNL and Galway hydrogen, Galway NOx, San Diego, FFCM-1, ethanol, DLR, JetSurF 2.0 and CRECK. No verdict and no bound as printed changed. In CRECK, C7H7 has two entries with different digits. For 2 C7H7 => C6H5C2H4C6H5 at 300 K the lower bound within the digits goes from 4.766 to 4.758 times the limit; it stays REFUTED at F = 1 and 2. The rerun of all 13 mechanisms on commit `6935c3f` ([survey.md](survey.md)) wrote the new number into the result file; it is the only bound that changed there.

**Who has read the checkers.** No person outside the team. A language model (gpt-6.3-astra, high effort) read them three times, on 30 December 2026, each time in a clean room: a session that sees only the files we give it. The first reading led to the first repair. The second had the repaired checkers, the report of the first reading and the changes made after it, and found the faults of the second list. The third could also run the checkers. It found the faults of the third list, and no false verdict for a species with one transport entry and a positive mass. The repairs after it were reviewed only by us.

## Repaired: the thermo and detailed-balance checkers (30 December 2026)

Until the repairs of 30 December 2026, `chemcert.check`, `chemcert.balance_check` and `chemcert.balance_count_check` could print something false for a certificate or an
input made for that purpose, and in some cases for a file that the normal search had handled. If you used an earlier version, run the search and the
checker again: the text of the assumptions changed, so the current checkers refuse old certificates. Each fault below was first reproduced with a test.

Thermo:

- The count of jumps above the limit could come from entries of the certificate that nobody had verified.
- A reaction with a photon (`HV`) took the thermo data of any record named HV, which gave a false jump of ln Kc.
- A jump of ln Kc was VERIFIED where another species of the reaction has no thermo data, or is not a gas.
- In a YAML file, `species: all` was read as the names `a` and `l`. The species then did not count as gases, and the claims about 5/2 were missing without a word.
- Certificates with different limits or rounding rules got one common summary. UNKNOWN jumps were missing from the count without a word.
- Some certificates of a wrong form were accepted (`"00"` as the two ends of an interval, `3.0000000000000001` as a line number).

Detailed balance:

- A duplicate line with A printed as `0.` was dropped, also from the claims within the printed digits, where such a zero stands for an interval. This gave false
  REFUTED answers and counts that were too high.
- Certificates with different F or ranges were all printed with the F and the range of the last one.
- A bare number as `reference-pressure` in a YAML file was taken as Pa, whatever the `units` of the file.
- The count checker printed texts of the certificate as they were, so that a certificate could add lines to the output.
- A species that is not a gas and stands on both sides was not noticed, and a third-body line without any collider was tested.

**Our published results.** No published verdict, interval or count was wrong. With the repaired programs we made and checked again, on 30 December 2026, all
published certificates of these claims: thermo of GRI-Mech 3.0 and h2o2, detailed balance and counts of the surveyed mechanisms. Nothing changed but
the texts. No file concerned has a zero A in a tested entry.

**A second list.** A second reading, of the repaired checkers, found the following. All of it is repaired, and each repair has a test.

- In a CHEMKIN file, `(+HV)` was read as a collider named HV even if SPECIES does not list HV. The reaction then had a VERIFIED jump of ln Kc, while the output said
  that reactions with a photon are left out. Such a line is now an error. If SPECIES lists HV, it is an ordinary collider.
- The options in a certificate for detailed balance or a count (which lines are left out, how the thermo file is read) were tested only in the first record. A later record could say
  `3.0000000000000001` or `true` where a line number belongs. We know of no false verdict from this.
- With truncated digits, a bound that the values approach but do not reach was refused as REFUTED. It is now accepted. Such a record has `equal_to_bound` in place of
  `below_bound_by`, also for cp/R > 0 where cp/R is exactly 0. The checker refuses the old form with a depth of 0.
- Valid files were refused: a continuation card of the elements with a 1 in column 80 (an internal error), and a first species named like `2A` without a line of default temperatures.
- A number with thousands of digits, in a certificate or an input file, ended the program with an internal error. It is now refused.
- In a YAML file, `composition: {H: 1, h: 2}` was read as H = 2. An element given twice is now an error.
- Texts said more than was shown. A message said that a bound fails where the checker could only not certify it, and the output did not say what its two counts of gases are for,
  that a line with non-integer coefficients is tested as formal mass action, or which polynomial is used at Tmid.

The text of the assumptions for detailed balance changed again, so its older certificates are refused once more.

On 30 December 2026 we ran search and checker for all 13 surveyed mechanisms with the code before and after the repairs of this second list, and compared every value of the output.
We ran the thermo claims with both ways of rounding, detailed balance on 500 to 2000 K with factor 2, and its counts at 500, 1000, 1500 and 2000 K with factors 2, 10 and 1000.
Only texts changed: no verdict, number or count. For detailed balance and counts there are certificates to compare for five mechanisms only: LLNL H2, DLR, LLNL n-heptane,
LLNL isooctane and CRECK. Five others (Galway hydrogen, Galway NOx, San Diego, GRI-Mech 3.0 and AramcoMech 3.0) have no reaction to test. For FFCM-1, ethanol and JetSurF 2.0 the
balance programs refuse the thermo file as it stands, before and after. No reaction was left out by an option in this comparison.

The published runs that do leave reactions out are three for LLNL n-heptane: detailed balance without 19 lines, and detailed balance and a count without the placeholder rates.
`tools/recheck.py --all` repeats them. It compares the published numbers of thermo, detailed balance, counts and the collision limit with a new run. With the repaired code all 36 runs
came out the same. The collision checkers in that run did not have the repairs after their third reading yet.

What the checkers still do not decide is listed for [thermo](gri30-thermo.md#what-the-checker-does-not-decide) and for
[detailed balance](detailed-balance.md#what-stays-undecided). In these cases the answer is UNKNOWN or a refusal.

## Repaired: a rate printed as zero in the collision claims (30 December 2026)

`chemcert.collision_total_check` and `chemcert.collision_check` had the fault of the zero A too (first point under detailed balance), for "within digits" only. A zero
printed without an exponent, such as `0.`, stands for an interval and can be negative; one with an exponent, such as `0E0`, is exact. The answers with the numbers as
printed were right.

- A line of A + B with A printed as `0.` was dropped from the sum. In a mechanism made for the test, one line has 1.5 times the limit at 1000 K and a second one is
  `0. 6. 0.`, so its rate can be anything between -0.5 T^6 and 0.5 T^6. The sum was called complete and REFUTED within digits, at least 1.505 times the limit at 900 K. With values that
  round to the printed ones it can be below the limit.
- One rate constant printed as several DUPLICATE lines had the same fault, if one of them has such an A.
- A + B + M with such an A, and such a REV rate on a falloff line, were left out of the sum without a word, and the sum was called complete.

Now such a line counts as any other: it adds nothing to the sum as printed, it is an interval within the digits, and the certificate names it. Only an exact zero is still
dropped. The text of the assumptions did not change. An old certificate that leaves out such a line is refused, because its list of lines is no longer the right one.

**Our published results.** None is concerned. In the 13 surveyed mechanisms no A of a forward, REV or PLOG rate, DUPLICATE lines included, is a zero without an exponent. We counted this twice, with our reader and
with a text search of the files that does not use it. The only zeros have an exponent: 412 REV rates in the heptane mechanism and 658 in the isooctane mechanism.
With the repaired programs we made and checked again, on 30 December 2026, every case of `tools/recheck.py`. All published values came out the same.

## The claims

### cp/R of the printed coefficients

- **Names in the code:** `cp/R>0`, `cp/R>=5/2 as printed`
- **Meaning:** For one species, the heat capacity polynomials with the coefficients exactly as printed are positive (or, for a gas species, at least 5/2) at every T of the stated range.
- **Answer:** VERIFIED, REFUTED or UNKNOWN.
- **Program:** `src/chemcert/check.py`; [how to run it](../README.md#run-it)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** the head of the checker; results in [gri30-thermo.md](gri30-thermo.md#results).
- **Read by:** a language model (gpt-6.3-astra, high effort), twice, on 30 December 2026, each time in a clean room. The first time it had no python-flint, so it did not run the original checker. The second time it ran the repaired one. The first reading found no way to a false verdict on this claim, but gas species that the reader missed without a word and certificates of a wrong form that were accepted. The second found no way to a false verdict on this claim. The repairs were reviewed only by us ([what happened](#repaired-the-thermo-and-detailed-balance-checkers-30-december-2026)).
- **Assumptions:** printed for each claim by the function `assumptions` of the checker. The main ones: Tmid and the range limits are exact as printed; at Tmid both polynomials are tested; 5/2 is the limit for an ideal gas.

### Compatible with continuity, or with cp/R at least 5/2

- **Names in the code:** `compatible with continuity`, `compatible with cp/R>=5/2`
- **Meaning:** Some coefficients that round to the printed digits make cp, h and s all continuous at Tmid (or give cp/R at least 5/2 on the whole range).
- **Answer:** VERIFIED, REFUTED or UNKNOWN.
- **What it does not say:** VERIFIED is not about the printed polynomial itself, which may fail. The two claims do not combine: we have not shown that one set of coefficients does both. REFUTED for continuity means that the file is inconsistent with its own digits, not that the jump is large enough to matter.
- **Program:** `src/chemcert/check.py`; [how to run it](../README.md#run-it)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** the head of the checker; results in [gri30-thermo.md](gri30-thermo.md#results).
- **Read by:** a language model (gpt-6.3-astra, high effort), twice, on 30 December 2026, each time in a clean room. The first time it had no python-flint, so it did not run the original checker. The second time it ran the repaired one. The first reading found no way to a false verdict on this claim, given that the sign of a printed zero is ignored, which was not said. It found valid certificates that are refused. The second found no way to a false verdict on this claim, but one more valid certificate that was refused. The repairs were reviewed only by us ([what happened](#repaired-the-thermo-and-detailed-balance-checkers-30-december-2026)).
- **Assumptions:** printed for each claim by the function `assumptions` of the checker. The main ones: coefficients were rounded to nearest, a zero printed with an exponent is exactly zero, and the sign of a printed zero is ignored. "Flips with wide zeros" means that the search found no refutation once such zeros count as rounded; **the checker does not verify that none exists** ([details](gri30-thermo.md#how-the-verdicts-depend-on-the-assumptions)). YAML files drop trailing zeros, so use the CHEMKIN file here.

### Jumps of g/RT and ln Kc at Tmid

- **Names in the code:** `g/RT-jump`, `ln-Kc-jumps`
- **Meaning:** The jump at Tmid of g/RT of a species, or of ln Kc of a reaction, computed with the printed coefficients, lies in the interval given.
- **Answer:** an interval, marked VERIFIED or UNKNOWN. If you give a limit with `--threshold`, also whether the jump exceeds it: YES, NO or UNKNOWN. There is no default limit.
- **Program:** `src/chemcert/check.py`; [how to run it](../README.md#run-it)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** the head of the checker; results in [gri30-thermo.md](gri30-thermo.md#results).
- **Read by:** a language model (gpt-6.3-astra, high effort), twice, on 30 December 2026, each time in a clean room. The first time it had no python-flint, so it did not run the original checker. The second time it ran the repaired one. The first reading found a false count of jumps above the limit, and false or unsupported intervals for ln Kc (a photon, species without a common range). The second found a jump of ln Kc that was VERIFIED for a photon written as a collider, `(+HV)`. The repairs were reviewed only by us ([what happened](#repaired-the-thermo-and-detailed-balance-checkers-30-december-2026)).
- **Assumptions:** printed for each claim by the function `assumptions` of the checker. The main ones: ideal gas for ln Kc, and reactions with their own `REV` rate are left out. A jump of ln Kc is claimed only where every net participant is a gas with thermo data on both sides of that temperature, and not for a reaction with a photon. The checker counts and names what is left out for these reasons.

### Forward and reverse rates against thermodynamics

- **Names in the code:** `kf/kr within F of some thermodynamic data at T, as printed`, `kf/kr within F of some thermodynamic data at every T in the range, as printed`, `kf/kr within F of some thermodynamic data at some T in the range, as printed`, `kf/kr within F of the file's thermo data at T, as printed`, `compatible with kf/kr within F of some thermodynamic data at T`, `compatible with kf/kr within F of some thermodynamic data at every T in the range`, `compatible with kf/kr within F of some thermodynamic data at some T in the range`, `compatible with kf/kr within F of the file's thermo data at T`
- **Meaning:** There is thermodynamic data (or: the mechanism's own thermo file is such data) for which kf/kr of every tested entry is within a factor F of the equilibrium constant, at the stated T, at every T of the range, or at some T of it.
- **Answer:** VERIFIED, REFUTED or UNKNOWN, once with the rate parameters as printed and once for "compatible with", where they may be any values that round to the printed digits.
- **What it does not say:** REFUTED does not mean that the mechanism is wrong: some authors choose measured rates for both directions on purpose. VERIFIED gives one free number per species at each T, not a fit that could be used as thermo data. Reactions whose k depends on pressure (falloff, PLOG) and those without two explicit rates are not tested; the report counts them. An ordinary line with M is tested, since M cancels in kf/kr.
- **Program:** `src/chemcert/balance_check.py`; [how to run it](../README.md#run-it)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/balance_search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** the head of the checker, and [detailed-balance.md](detailed-balance.md#what-is-certified-and-what-is-only-sampled).
- **Read by:** a language model (gpt-6.3-astra, high effort), twice, on 30 December 2026, each time in a clean room. The first time it had no python-flint, so it did not run the original checker. The second time it ran the repaired one. The first reading found false REFUTED answers within the printed digits, and verdicts printed with the F and range of another certificate. The second found no way to a false verdict, but options that were tested only in the first record of a certificate. The repairs were reviewed only by us ([what happened](#repaired-the-thermo-and-detailed-balance-checkers-30-december-2026)).
- **Assumptions:** printed by the function `assumptions` of the checker. The main ones: ideal gas and mass action, and every tested line with integer coefficients is an elementary step. A line with fractional coefficients is tested as formal mass action and named. The tests against the file's own thermo data use the low polynomial at Tmid and concentrations in mol/cm3. Within the printed digits, the rate parameters are chosen anew at each T, and a zero A printed without an exponent stands for an interval.
- **Not printed:** a `REV` line shares the third-body efficiencies of its reaction, so that M cancels in kf/kr ([note](detailed-balance.md#assumptions-that-matter)).

### How many rate entries are off

- **Names in the code:** `fewest entries to leave out so that kf/kr of all others is within F of some thermodynamic data at T, as printed`, `fewest entries to leave out so that kf/kr of all others is within F of some thermodynamic data at T, compatible`
- **Meaning:** The smallest number of entries to leave out, so that some thermodynamic data bring every other tested entry within F at this one T, lies in the interval given.
- **Answer:** an interval, no verdict. The list of entries behind the upper end is one sufficient set, not "the wrong reactions".
- **Program:** `src/chemcert/balance_count_check.py`; [how to run it](detailed-balance.md#running-the-programs)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/balance_count_check.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/balance_count_search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** the head of the checker, and [detailed-balance.md](detailed-balance.md#how-many-entries-are-off).
- **Read by:** a language model (gpt-6.3-astra, high effort), twice, on 30 December 2026, each time in a clean room. The first time it had no python-flint, so it did not run the original checker. The second time it ran the repaired one. The first reading found counts that were too high within the printed digits, and text of the certificate that could add lines to the output. The second found no wrong count, but options that were tested only in the first record of a certificate. The repairs were reviewed only by us ([what happened](#repaired-the-thermo-and-detailed-balance-checkers-30-december-2026)).
- **Assumptions:** printed by the function `count_assumptions`: those of the block above at one T.
- **Not printed:** the one of the block above.

### How many rate entries are off, with a tree

- **Names in the code:** none of its own; it reads the two names of the block above.
- **Meaning:** The same number, in the interval given. Only the proof of the lower end differs: the certificate splits the problem into cases, "this entry is left out" and "this entry is kept", and bounds each case.
- **Answer:** an interval, no verdict, as above. A prototype.
- **Program:** `experiments/count1/tree_check.py`; [how to run it](detailed-balance.md#how-many-entries-are-off)
- **Our files:** `experiments/count1/tree_check.py`, `src/chemcert/__init__.py`, `src/chemcert/balance_count_check.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/count1/tree_search.py`, `experiments/count1/blocks.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** the head of the checker, and [detailed-balance.md](detailed-balance.md#how-many-entries-are-off).
- **Read by:** a language model (gpt-6.3-astra, high effort), once, on 30 December 2026, in a clean room. It read the proof and the code of the tree, and found both correct. It compared 65,536 generated trees with full enumeration and found no false bound. It did not run the program on real mechanism or thermo files, and it did not run the installed package or the interval library. It did not test sums with negative channels, or values near a boundary. It had two findings about the output: the program did not say which entries the count is over, so a bound for a part of a file could be taken for one of the whole file; and text of a rejected certificate could add a line that looks like a verdict. Both are repaired. The reader saw the version before this repair; the repair was read only by us. Our own tests compare the program with the count over all subsets for small networks and give it damaged certificates.
- **Assumptions:** printed by the function `count_assumptions`: those of the block above.
- **Not printed:** the one of the block above.

### One rate constant against the collision limit

- **Names in the code:** `k <= F k_lim at every T in the range; for a falloff line k is its printed high-pressure rate constant kinf(T), in reverse the printed REV rate if there is one, otherwise kinf/Kc`
- **Meaning:** For one direction of a reaction with two reactant molecules, k(T) is at most F times the Lennard-Jones collision rate at every T of the range. **For a falloff line k is the printed kinf(T), not the rate at any pressure**; an earlier version of our text got this wrong ([correction of 29 December 2026](survey.md#correction-29-december-2026-falloff-lines)).
- **Answer:** VERIFIED, REFUTED or UNKNOWN. For PLOG rates it holds at every pressure, given the usual interpolation in ln P.
- **Program:** `src/chemcert/collision_check.py`; [how to run it](../README.md#run-it)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/collision_check.py`, `src/chemcert/falloff.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/transport.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/collision_search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** the head of the checker, and [collision-limit.md](collision-limit.md#method); for falloff, [what is tested](collision-limit.md#falloff-lines-what-is-tested).
- **Read by:** the checker was read three times, on 30 December 2026, by a language model (gpt-6.3-astra). It found faults each time. In the third reading it could run the checkers, and it found no false verdict for a species with one transport entry and a positive mass. The repairs after it were reviewed only by us ([what happened](#repaired-the-collision-checkers-could-accept-false-certificates-30-december-2026)).
- **Transport entries that differ:** a direction with such a reactant is REFUTED or UNKNOWN, never VERIFIED. k_lim is then taken with the largest sigma and the largest eps of all entries, which is an upper bound for every entry and every mix, because Omega falls with T/eps for every T/eps > 0 ([the argument](collision-limit.md#transport-entries-that-differ-only-refuted)). The checker prints all entries and accepts no upper bound of k/k_lim there. This rule is newer than the readings above; only we have reviewed it.
- **Assumptions:** printed by the function `assumptions` of the checker. The main one: k_lim is a model with a fitted collision integral, taken as exact. It is not a law of nature, and a rate above it is not proved impossible.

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

### The sum of all rates of A + B against the collision limit

- **Names in the code:** `the sum of k over the listed channels of A + B is <= F k_lim at every T in the range and every pressure. A sum with high-pressure limits is about printed constants and not about a pressure: kinf(T) of each falloff line, in reverse the printed REV rate if there is one, otherwise kinf/Kc, and each PLOG line at its highest printed pressure`
- **Meaning:** The sum of k over the listed reactions of the same two reactants is at most F times their collision rate, at every T of the range and every pressure. A sum "with high-pressure limits" is about printed constants, kinf(T) for each falloff line, and not about the total rate at any pressure.
- **Answer:** VERIFIED, REFUTED or UNKNOWN, with a class that says what the sum covers (constant `MEANING`). For an incomplete sum VERIFIED is about the listed reactions only. A pair with a species whose transport entries differ gets no verdict.
- **Program:** `src/chemcert/collision_total_check.py`; [how to run it](collision-limit.md#commands)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/collision_total_check.py`, `src/chemcert/collision_check.py`, `src/chemcert/falloff.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/transport.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/collision_search.py`, `src/chemcert/collision_total.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** [collision-limit.md, all reactions of A + B](collision-limit.md#all-reactions-of-a--b-together) and [PLOG at every pressure](collision-limit.md#plog-rates-at-every-pressure).
- **Read by:** the checker was read three times, on 30 December 2026, by a language model (gpt-6.3-astra). It found faults each time. In the third reading it could run the checkers, and it found no false verdict for a species with one transport entry and a positive mass. The repairs after it were reviewed only by us ([what happened](#repaired-the-collision-checkers-could-accept-false-certificates-30-december-2026)).
- **Assumptions:** printed by the function `assumptions` of the checker: those of the block above. A REFUTED sum is about the temperature of its item only. A REFUTED sum extends to the total at that temperature if the rates left out are defined and not negative there; this is sufficient, not necessary. The checker prints for each REFUTED sum what is left out and whether it extends.

### The total of A + B at every pressure and in every mixture

- **Names in the code:** `the total k(T, P, mixture) of all channels of A + B is <= F k_lim at every T in the range, at every pressure and in every mixture. Each plain and PLOG rate counts with its value, and each falloff line with an upper bound: max(0, kinf) for LOW alone, max(0, kinf) max(1, Fcent) for TROE, max(0, kinf d) T^e max(1, B) for SRI, each divided by Kc if the rate is a reverse one from thermo data. For the printed REV rate of a falloff line no such bound is certified here, for its forward rate it is`
- **Meaning:** All reactions of the same two reactants together, falloff lines included, stay below F times their collision rate, whatever the pressure and the mixture. Each falloff line counts with an upper bound of its rate. Pairs with a channel for which no such bound is certified here are listed with the reason and get no verdict.
- **Answer:** VERIFIED or UNKNOWN, never REFUTED: a sum of upper bounds above the limit shows nothing. UNKNOWN can also mean that the certificate gives no bound. The class is called "total at every pressure".
- **Program:** `src/chemcert/collision_total_check.py`; [how to run it](falloff-pressure.md#commands)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/collision_total_check.py`, `src/chemcert/collision_check.py`, `src/chemcert/falloff.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/transport.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `src/chemcert/collision_search.py`, `src/chemcert/collision_total.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above.
- **Proof:** [falloff-pressure.md, section 1](falloff-pressure.md#1-the-bounds-on-paper), Propositions 1 and 3.
- **Read by:** the proofs were read four times, and the checker with its falloff code three times, by a language model (gpt-6.3-astra), the checker on 30 December 2026. It found faults each time. In the third reading it could run the checkers, and it found no false verdict for a species with one transport entry and a positive mass. The repairs after it were reviewed only by us ([what happened](#repaired-the-collision-checkers-could-accept-false-certificates-30-december-2026)).
- **Assumptions:** those of the block above, and no negative concentration.

### A total energy stated by someone else

- **Names in the code:** `fcc`, `hcp`
- **Meaning:** The total energy per cell of one of our two helium models (fcc or hcp, reduced Hartree–Fock) lies within the stated tolerance of the stated number.
- **Answer:** VERIFIED (our interval lies inside the claimed range), REFUTED (the two are disjoint) or UNKNOWN. A claim about any other model gets no verdict.
- **What it does not say:** The intervals are 0.51 (fcc) and 0.59 mRy (hcp) per cell wide, so a smaller mistake can pass. It is not about real helium ([limits](energy-claims.md#6-limits)).
- **Program:** `src/chemcert/energy_claim.py`; [how to run it](../README.md#check-a-total-energy)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/claim.py`, `src/chemcert/energy_claim.py`, `src/chemcert/ewald.py`, `src/chemcert/outward.py`, `src/chemcert/source.py`
- **Outside packages:** `python-flint`
- **What else:** the stored intervals in `src/chemcert/crystals/`. **They are not recomputed and their certificates are not opened.** They come from the two blocks "full zone" for fcc and hcp helium, with everything those rest on.
- **Proof:** energy-claims.md, [the Ewald energy](energy-claims.md#2-the-ewald-energy) and [the G → 0 rest](energy-claims.md#3-the-g--0-rest-of-the-potential).
- **Read by:** the proofs of the tails by a second language model, which found no error. No person has refereed them and they are not formally verified.
- **Assumptions:** printed by the function `describe_trust`, with the command that recomputes the interval. The Ewald formula is taken as known.
- **Not printed:** that the stored interval leaves out exactly these two constants ([section 3](energy-claims.md#3-the-g--0-rest-of-the-potential)).

### Band energies in a fixed potential

- **Names in the code:** `band1/1`, `cosine-1d`, `diamond-local-pseudopotential`
- **Meaning:** At each listed k-point, the j-th band energy (or a gap) of the operator with the printed potential lies between the two bounds of the certificate.
- **Answer:** VERIFIED, REFUTED or UNKNOWN for each pair of bounds.
- **Program:** `experiments/band1/check.py`; [how to run it](../experiments/band1/README.md)
- **Our files:** `experiments/band1/check.py`
- **Search, not trusted:** `experiments/band1/make.py`
- **Outside packages:** `python-flint`
- **Proof:** [dft-scoping.md, section 1](dft-scoping.md#1-the-bounds-and-their-proof).
- **Read by:** not recorded.
- **Assumptions:** the line "assumes:" of the output, printed by the function `check`: the model as printed, with exact decimals, and the listed k-points only. It is not a statement about silicon.

### Energy of a 1D model on a k-grid

- **Names in the code:** `rhf1/1`, `rhf-1d`
- **Meaning:** The minimum of the reduced Hartree–Fock energy of the printed 1D model, on the k-grid of the certificate, lies between E_low and E_high.
- **Answer:** VERIFIED, REFUTED or UNKNOWN for each of the two bounds.
- **Program:** `experiments/rhf1/check.py`; [how to run it](../experiments/rhf1/README.md)
- **Our files:** `experiments/rhf1/check.py`, `experiments/band1/check.py`, `src/chemcert/outward.py`
- **Search, not trusted:** `experiments/rhf1/make.py`
- **Outside packages:** `python-flint`
- **Proof:** [rhf-1d.md, section 2](rhf-1d.md#2-bounds-and-proof).
- **Read by:** not recorded.
- **Assumptions:** the line "assumes:" of the output. The main one: this k-grid only, so nothing is said about the error of the grid.

### Energy of a 1D model, full zone

- **Names in the code:** `rhf1k/1`
- **Meaning:** The infimum of the reduced Hartree–Fock energy per cell of the infinite printed 1D crystal, over states with the period of the lattice, lies between E_low and E_high.
- **Answer:** VERIFIED, REFUTED or UNKNOWN for each of the two bounds. The proof needs a gap at every k; without one the answer is UNKNOWN.
- **Program:** `experiments/rhf1k/check.py`; [how to run it](../experiments/rhf1k/README.md)
- **Our files:** `experiments/rhf1k/check.py`, `experiments/rhf1/check.py`, `experiments/band1/check.py`, `src/chemcert/outward.py`
- **Search, not trusted:** `experiments/rhf1k/make.py`
- **Outside packages:** `python-flint`
- **Proof:** rhf-kgrid-1d.md, [from grid points to a strip](rhf-kgrid-1d.md#3-from-grid-points-to-a-strip) and [the enclosure](rhf-kgrid-1d.md#4-the-enclosure).
- **Read by:** not recorded.
- **Assumptions:** the line "assumes:" of the output: no exchange or correlation, states with the period of the lattice.

### Energy of a 3D model on a k-grid

- **Names in the code:** `rhf3/1`, `rhf-3d`
- **Meaning:** The minimum of the reduced Hartree–Fock energy of the printed fcc model crystal, on the k-grid of the certificate, lies between E_low and E_high.
- **Answer:** VERIFIED, REFUTED or UNKNOWN for each of the two bounds.
- **Program:** `experiments/rhf3/check.py`; [how to run it](../experiments/rhf3/README.md)
- **Our files:** `experiments/rhf3/check.py`, `experiments/band1/check.py`, `src/chemcert/outward.py`
- **Search, not trusted:** `experiments/rhf3/make.py`
- **Outside packages:** `python-flint`
- **Proof:** [rhf-3d.md, section 3](rhf-3d.md#3-proof).
- **Read by:** not recorded in that note. [rhf-local-psp.md](rhf-local-psp.md) says that language models have read the proofs of the 3D note as second readers, that no person has refereed them and that nobody has verified them formally.
- **Assumptions:** the line "assumes:" of the output. The main one: this k-grid only. It is a model crystal, not a material.

### Energy of a 3D model, full zone

- **Names in the code:** `rhf3k/1`
- **Meaning:** The infimum of the reduced Hartree–Fock energy per cell of the infinite printed fcc model crystal, over states with the period of the lattice, lies between E_low and E_high.
- **Answer:** VERIFIED, REFUTED or UNKNOWN for each of the two bounds. The proof needs a gap at every k.
- **Program:** `experiments/rhf3k/check.py`; [how to run it](../experiments/rhf3k/README.md)
- **Our files:** `experiments/rhf3k/check.py`, `experiments/rhf3/check.py`, `experiments/band1/check.py`, `src/chemcert/outward.py`
- **Search, not trusted:** `experiments/rhf3k/make.py`
- **Outside packages:** `python-flint`
- **Proof:** rhf-kgrid-3d.md, [section 3](rhf-kgrid-3d.md#3-the-proof) and [the additions for the checker](rhf-kgrid-3d.md#additions-for-the-checker).
- **Read by:** sections 1 to 3 of the note have had a second reader, who found no error. The additions were read separately, line by line and together with the checker, again with no error found. These readings were done within the team; there has been no outside review. [rhf-local-psp.md](rhf-local-psp.md) says that language models have read this note.
- **Assumptions:** the line "assumes:" of the output: no exchange or correlation, states with the period of the lattice, a model crystal.

### Energy of the fcc helium model, full zone

- **Names in the code:** `rhfpsp/1`
- **Meaning:** The infimum of the reduced Hartree–Fock energy per cell of the fcc helium model with a published local pseudopotential, over states with the period of the lattice, lies between E_low and E_high. The Ewald energy and the G → 0 constant are left out.
- **Answer:** VERIFIED, REFUTED or UNKNOWN for each of the two bounds.
- **What it does not say:** It is not the energy of solid helium and is not to be compared with experiment: no exchange or correlation, a pseudopotential fitted for LDA, one atom per fixed fcc cell.
- **Program:** `experiments/rhfpsp/check.py`; [the two full runs](rhf-local-psp.md#the-two-full-runs-checked), 3.1 CPU-hours
- **Our files:** `experiments/rhfpsp/check.py`, `experiments/rhfpsp/kpoint.py`, `experiments/rhfpsp/estimate.py`, `experiments/rhf3k/check.py`, `experiments/rhf3/check.py`, `experiments/band1/check.py`, `src/chemcert/outward.py`
- **Can be loaded, not trusted:** `experiments/rhf1/check.py`, `experiments/rhf1k/check.py`, `experiments/rhf1k/estimate3d.py`, `experiments/rhf1k/make.py`, `experiments/rhf3/make.py`; only float functions of the estimate load them
- **Search, not trusted:** `experiments/rhfpsp/make.py`
- **Outside packages:** `python-flint`, `numpy`, `scipy` (scipy only finds trial vectors, which are checked)
- **What else:** the log of the run, which the final sum reads. Its hashes find accidents, not a forgery. It is not in the repository.
- **Proof:** rhf-local-psp.md, [section 2](rhf-local-psp.md#2-proofs-with-an-infinite-potential), [section 7](rhf-local-psp.md#7-a-checker-for-one-k-point) and [section 8](rhf-local-psp.md#8-the-checker-for-the-energy-per-cell), and the note of the block above.
- **Read by:** language models as second readers; one of them had only the note and the code, one reading was cut off, one was not blind. They found inputs that were accepted falsely, since repaired ([a second reading](rhf-local-psp.md#a-second-reading)). None made the full run. No person has refereed the proofs and nobody has verified them formally.
- **Assumptions:** the constant `ASSUMES`, printed by the program. The main ones: no exchange or correlation, states with the period of the lattice.
- **Not printed:** that the log is trusted; the head of the program says it. The hashes of the program files in the log leave out `src/chemcert/outward.py`, so a run does not notice a change of that file.

### Lower bound of the energy of the fcc helium model

- **Names in the code:** `fcclower/1`
- **Meaning:** The infimum of the reduced Hartree–Fock energy per cell of the fcc helium model with a published local pseudopotential, over states with the period of the lattice and one electron pair per cell, is at least L. The Ewald energy and the G → 0 constant are left out.
- **Answer:** PROVEN with L, if the run computed every result itself; otherwise UNKNOWN. With results from a log it prints L, but as UNKNOWN: it then rests on the log too. If the certificate claims an E_low, a line of its own says VERIFIED or UNKNOWN for that number. It never says REFUTED, since a lower bound alone refutes no lower bound.
- **What it does not say:** nothing about how close L is to the energy: that needs an upper bound, from another program. It is not the energy of solid helium and is not to be compared with experiment.
- **Program:** `experiments/fcclower/check.py`; [the checker and the certificate](fcc-lower-strip.md#4-the-checker-and-the-certificate), [the run](fcc-lower-strip.md#7-the-run-the-lower-end-certified)
- **Our files:** `experiments/fcclower/check.py`, `experiments/rhfpsp/check.py`, `experiments/rhfpsp/kpoint.py`, `experiments/rhfpsp/estimate.py`, `experiments/rhf3k/check.py`, `experiments/rhf3/check.py`, `experiments/band1/check.py`, `src/chemcert/outward.py`
- **Can be loaded, not trusted:** `experiments/rhf1/check.py`, `experiments/rhf1k/check.py`, `experiments/rhf1k/estimate3d.py`, `experiments/rhf1k/make.py`, `experiments/rhf3/make.py`; only float functions of the estimate load them
- **Search, not trusted:** `experiments/fcclower/make.py`
- **Outside packages:** `python-flint`, `numpy`, `scipy` (scipy only finds trial vectors, which are checked)
- **What else:** nothing for a bound with PROVEN. For one with results from the log also that log: **a log that was altered and given fresh checksums is not noticed.**
- **Proof:** fcc-lower-strip.md, [section 2](fcc-lower-strip.md#2-from-the-exact-energy-to-l) and [section 3](fcc-lower-strip.md#3-the-hypotheses-of-the-lemma-for-n--1-and-a-local-potential), with the lemma of [direct-strip.md](direct-strip.md) and the notes of the two blocks above.
- **Read by:** a language model of another family (gpt-6.3-astra, high effort), once, on 31 December 2026, in a clean room: the chain in fcc-lower-strip.md and this program, without three of the files it loads and without running it. It found no way to a false bound in a run that computes everything itself, and one with a forged log. The repairs since then are read by nobody else ([the reading](fcc-lower-strip.md#9-a-reading-by-a-second-model-and-the-repairs)). The lemma of direct-strip.md had two readers before. No person outside the team has read any of it.
- **Assumptions:** the constant `ASSUMES` of `experiments/rhfpsp/check.py`, printed by the program. The main ones: no exchange or correlation, a pseudopotential fitted for LDA, one atom per fixed fcc cell.
- **Not printed:** the hashes of the program files in the log leave out `src/chemcert/outward.py`, as in the block above.

### Lowest level of the fcc helium model at one k-point

- **Names in the code:** none; the program is the kind.
- **Meaning:** At one k-point, the lowest level of the fcc helium model with a fixed trial density lies in the interval given, and at most one level lies below the number nu. The command `kinetic` proves the kinetic-energy bound (3)' that this needs.
- **Answer:** an interval, with PROVEN or NOT PROVEN.
- **Program:** `experiments/rhfpsp/kpoint.py`; [section 7 of the note](rhf-local-psp.md#7-a-checker-for-one-k-point)
- **Our files:** `experiments/rhfpsp/kpoint.py`, `experiments/rhfpsp/estimate.py`
- **Can be loaded, not trusted:** `experiments/band1/check.py`, `experiments/rhf1/check.py`, `experiments/rhf1k/check.py`, `experiments/rhf1k/estimate3d.py`, `experiments/rhf1k/make.py`, `experiments/rhf3/check.py`, `experiments/rhf3/make.py`, `src/chemcert/outward.py`; only float functions of the estimate load them
- **Outside packages:** `python-flint`, `numpy`, `scipy` (scipy only finds trial vectors, which are checked)
- **Proof:** rhf-local-psp.md, [section 2](rhf-local-psp.md#2-proofs-with-an-infinite-potential) and [section 7](rhf-local-psp.md#7-a-checker-for-one-k-point).
- **Read by:** as in the block above.
- **Assumptions:** the line "ASSUMED:" of the output: `check` takes (3)' as given for the listed pairs (a, b); `kinetic` proves it.
- **Printed too strongly:** "sum |W_G|" is shown rounded up, like an upper bound, but it is the sum of the rounded coefficients. The sum plus the printed delta is an upper bound, for the coefficients up to the cutoff. The proof uses the sum for the rounded operator only, where it is exact.

### Several levels of a helium model at one k-point

- **Names in the code:** none; the program is the kind.
- **Meaning:** At one k-point of the helium model in a simple cubic cell with four atoms, exactly N levels lie below a gap, and the sum of these N levels lies in the interval given.
- **Answer:** a count and an interval, with PROVEN or NOT PROVEN. It is a prototype: no zone integral and no energy.
- **Program:** `experiments/rhfblock/kpoint.py`; [results](rhf-block-kpoint.md#8-results)
- **Our files:** `experiments/rhfblock/kpoint.py`, `experiments/rhfpsp/kpoint.py`, `experiments/rhfpsp/estimate.py`
- **Can be loaded, not trusted:** `experiments/band1/check.py`, `experiments/rhf1/check.py`, `experiments/rhf1k/check.py`, `experiments/rhf1k/estimate3d.py`, `experiments/rhf1k/make.py`, `experiments/rhf3/check.py`, `experiments/rhf3/make.py`, `src/chemcert/outward.py`; only float functions of the estimate load them
- **Outside packages:** `python-flint`, `numpy`, `scipy` (scipy only finds trial vectors, which are checked)
- **Proof:** rhf-block-kpoint.md, sections 2 to 5, from [the count](rhf-block-kpoint.md#2-the-count-block-form-of-7-proven) on.
- **Read by:** a language model from another family, which rederived sections 2 to 4. It found one condition missing from a statement and no error in the results. It could not run the checker. No human outside the team has read the note ([least certain](rhf-block-kpoint.md#9-least-certain)).
- **Assumptions:** the line "ASSUMED:" of the output: (3)' for the listed pairs, proven by `rhfpsp/kpoint.py kinetic`.

### Two levels of the hcp helium model at one k-point

- **Names in the code:** none; the program is the kind.
- **Meaning:** At one k-point of the hcp helium model with a fixed trial density, exactly two levels lie below a gap, and their sum lies in the interval given. The command `kinetic` proves the bound (3)' for this lattice.
- **Answer:** a count and an interval, with PROVEN or NOT PROVEN. No zone integral and no energy.
- **Program:** `experiments/rhfhcp/kpoint.py`; [three k-points](hcp-helium-kpoint.md#three-k-points-checked)
- **Our files:** `experiments/rhfhcp/kpoint.py`, `experiments/rhfblock/kpoint.py`, `experiments/rhfpsp/kpoint.py`, `experiments/rhfpsp/estimate.py`
- **Can be loaded, not trusted:** `experiments/rhflih/estimate.py`, `experiments/rhfscreen/estimate.py` (the float solver uses them), `experiments/band1/check.py`, `experiments/rhf1/check.py`, `experiments/rhf1k/check.py`, `experiments/rhf1k/estimate3d.py`, `experiments/rhf1k/make.py`, `experiments/rhf3/check.py`, `experiments/rhf3/make.py`, `src/chemcert/outward.py` (only float functions of the estimates load them)
- **Outside packages:** `python-flint`, `numpy`, `scipy` (scipy only finds trial vectors, which are checked)
- **Proof:** hcp-helium-kpoint.md, [(3)' at k = 0](hcp-helium-kpoint.md#3-at-k--0), and the note of the block above.
- **Read by:** the proof of (3)' a second time by a language model of another family, which found no error in the proof or in the values of b. It did not rerun the program. There is no formal proof and no outside reader ([least certain](hcp-helium-kpoint.md#least-certain)).
- **Assumptions:** printed at the start of the output: the model (no exchange or correlation, a pseudopotential, the G = 0 term of the potential set to zero), the density of `rho.json`, and for `check` and `control` that (3)' is taken as given for the listed pairs ([what is proven, given what](hcp-helium-kpoint.md#what-is-proven-given-what)).

### Energy of the hcp helium model, full zone

- **Names in the code:** `hcp-helium`
- **Meaning:** The reduced Hartree–Fock energy per cell of the hcp helium model with two coupled bands, for states with the period of the lattice and in the limit of the full zone, lies in the interval given. The Ewald energy and the G → 0 constant are left out.
- **Answer:** an interval with PROVEN, if the run computed every pair (a, b) and every k-point itself; otherwise UNKNOWN. With results from a log it prints the interval, but as UNKNOWN: it then rests on the log too.
- **What it does not say:** It is not a total energy, not the energy of solid helium, and not to be compared with experiment.
- **Program:** `experiments/rhfnband/check.py`; [how it was run](nband-zone.md#114-how-it-was-run), 4.3 CPU-hours in one go
- **Our files:** `experiments/rhfnband/check.py`, `experiments/rhfnband/load.py`, `experiments/rhfnband/crystal.py`, `experiments/rhfnband/strip.py`, `experiments/rhfnband/zone.py`, `experiments/rhfhcp/kpoint.py`, `experiments/rhfblock/kpoint.py`, `experiments/rhfpsp/kpoint.py`, `experiments/rhfpsp/estimate.py`
- **Can be loaded, not trusted:** `experiments/rhflih/estimate.py`, `experiments/rhfscreen/estimate.py`; only the float solver uses them
- **Search, not trusted:** `experiments/rhfnband/make.py`
- **Outside packages:** `python-flint`, `numpy`, `scipy` (scipy only finds trial vectors, which are checked)
- **What else:** nothing for an interval with PROVEN. For one with results from a log also that log: **a log that was altered and given fresh checksums is not noticed.** The record we use is a run of 31 December 2026 that computed all 338 results itself, in 4.3 CPU-hours. An older run, whose record we keep, took 4 of its 338 results from the log of two earlier calls and still printed PROVEN; the program would now answer UNKNOWN for it. Both give the same interval ([how it was run](nband-zone.md#114-how-it-was-run)).
- **Proof:** nband-zone.md: [the strip](nband-zone.md#6-the-strip), [the sum](nband-zone.md#8-the-sum), [what a checker must enforce](nband-zone.md#9-what-a-checker-must-enforce).
- **Read by:** a language model of another family, "sound with corrections"; for the strip and the list of tests it was only partly blind. Nobody else has read the corrections ([section 10](nband-zone.md#10-open-and-least-certain)). A language model of that family also tried to refute the result. It found no false bound, but recomputed only 4 of the 338 rows of the log of the older run ([the attack](nband-zone.md#116-the-attack)). We have computed all 338 again, with our own program; nobody else has.
- **Assumptions:** the constant `ASSUMES`, printed by the program. The main ones: the theorem (Z27) of the note, and that every logged result was computed by this program.
- **Not printed:** nothing that we know of. The crystal, the potential and the two constants left out are printed since 29 December 2026; the output of the older run does not have them ([what it rests on](nband-zone.md#112-what-it-rests-on)).

### Upper bound of the energy of a helium crystal model, full zone

- **Names in the code:** `explicit-upper/1` (the format), with the models `fcc-helium` and `hcp-helium`
- **Meaning:** The infimum of the reduced Hartree–Fock energy per cell of the fcc or the hcp helium model, over states with the period of the lattice and in the limit of the full zone, is at most the number given. The Ewald energy and the G → 0 constant are left out.
- **Answer:** an upper bound with PROVEN, if the run computed every orbit itself; otherwise UNKNOWN. With results from a log it prints the number, but as UNKNOWN: it then rests on the log too.
- **What it does not say:** There is no lower bound and nothing about a spectrum. It is not a total energy and not the energy of solid helium.
- **Program:** `experiments/explicit/check.py`; [the runs](explicit-trial-state.md#10-step-a-done-the-certified-upper-bounds-certified)
- **Our files:** `experiments/explicit/check.py`, `experiments/explicit/bound.py`, `experiments/rhfnband/load.py`, `experiments/rhfnband/crystal.py`, `experiments/rhfnband/zone.py`, `experiments/rhfhcp/kpoint.py`, `experiments/rhfblock/kpoint.py`, `experiments/rhfpsp/kpoint.py`, `experiments/rhfpsp/estimate.py`
- **Can be loaded, not trusted:** `experiments/rhflih/estimate.py`, `experiments/rhfscreen/estimate.py`; only the float solver uses them
- **Search, not trusted:** `experiments/explicit/make.py`
- **Outside packages:** `python-flint`, `numpy`, `scipy` (scipy only finds trial vectors, which are checked)
- **What else:** nothing for a bound with PROVEN. For one with results from the log also that log: **a log that was altered and given fresh checksums is not noticed.**
- **Proof:** explicit-trial-state.md, [sections 1 to 4](explicit-trial-state.md#1-setting).
- **Read by:** a language model of another family (gpt-6.3-astra, high effort), once, on 30 December 2026, in a clean room: the proof and the program, without the files for the potential and the symmetry. It found no way to a false bound in a run that computes every orbit itself, and one with a forged log. The repairs since then are read by nobody else ([the reading](explicit-trial-state.md#103-what-it-rests-on-cost-and-limits)).
- **Assumptions:** the constant `ASSUMES`, printed by the program: the model, theorem 3 of the note, and, if results are taken from a log, that this program computed them.

### hcp against fcc helium in one model

- **Names in the code:** none; the program is the kind.
- **Meaning:** With the ion-ion energy included, the energy per atom of the hcp helium model lies below that of the fcc helium model by at least D. Both are infima of the reduced Hartree–Fock energy over states with the period of the lattice, in the limit of the full zone. The number of electrons is fixed only in the mean over k. So each of the two lower ends needs one number μ, the same for all k, with exactly N levels of H_k below it (N = 1 for fcc, 2 for hcp). That is a hypothesis, and a program checks it; the upper ends do not need it ([theorems.md](theorems.md), "One μ for all k").
- **Answer:** VERIFIED with D rounded down, or UNKNOWN. It never says REFUTED. Next to it stands the other side, an upper end M of E_fcc − E_hcp per atom: after VERIFIED, by how much hcp is lower at most; after UNKNOWN it holds with either sign.
- **What it does not say:** It is a statement about this model: no exchange, no correlation, no zero-point motion, ideal c/a, one density. Each of these may be far larger than the difference; we have no estimate for each here. It does not say which structure helium has.
- **Program:** `experiments/fcchcp/decide.py`; [the result](ion-ion.md#62-the-decision)
- **Our files:** `experiments/fcchcp/decide.py`, `experiments/fcchcp/ion_balls.py`, `src/chemcert/__init__.py`, `src/chemcert/ewald.py`, `src/chemcert/source.py`
- **Outside packages:** `python-flint`
- **What else:** the records of four runs: a lower and an upper end for each crystal. That the committed checkers made them is trusted; their SHA-256 is compared with the values written in the program. The runs are not repeated.
- **Proof:** [ion-ion.md](ion-ion.md), sections 1 to 4, for the ion-ion energy and what cancels. For the ends of the electrons, the proofs of the blocks [fcc, lower bound](#lower-bound-of-the-energy-of-the-fcc-helium-model), [upper bound](#upper-bound-of-the-energy-of-a-helium-crystal-model-full-zone) and, for the other side only, [hcp](#energy-of-the-hcp-helium-model-full-zone).
- **Read by:** a second model, with only the files given: the note, the two programs and `ewald.py`. It found no way to a false VERIFIED. It had no python-flint, so it ran our code with its own interval arithmetic, and it took the four bounds on the electrons as given. Other second models read the fcc lower checker and the explicit upper checker, also with only the files given, and found no way to a false bound in a fresh run; both found defects in how old log rows are reused. Both checkers are repaired, and the fcc lower run was made again with the repaired one. A reading is not an independent implementation of the whole ([ion-ion.md, section 6.3](ion-ion.md#63-who-has-read-it)).
- **Assumptions:** those of the three programs behind the ends and those of the ion-ion energy; all are printed.
- **Not printed:** that the logs of the four runs are not in the repository, so that a reader sees only their outputs. No result in them came from an earlier log: the outputs say so, and for the two lower ends `decide.py` reads that line and refuses a record with results from a log. That the four bounds are about the same electronic problem is our identification from the descriptions; the output of the fcc lower run does not itself say that the ion-ion energy is excluded, the form of the potential or the units of C1 and C2.

### Energy of a helium crystal model, narrow interval

- **Names in the code:** none; the program is the kind.
- **Meaning:** The infimum of the reduced Hartree–Fock energy of the electrons per primitive cell, over states with the period of the lattice and in the limit of the full zone, lies in the printed interval, for fcc or for hcp helium. It is the same number that the blocks [fcc, full zone](#energy-of-the-fcc-helium-model-full-zone) and [hcp, full zone](#energy-of-the-hcp-helium-model-full-zone) enclose, by another proof.
- **Answer:** PROVED with the interval in Ry, its decimals rounded outwards, or NOT PROVED with the reason. The record has the ends as exact fractions. It never says that a stated energy is wrong.
- **What it does not say:** A statement about the model: a local pseudopotential, no exchange, no correlation, no zero-point motion, one density, ideal c/a for hcp. The ion-ion energy and the constant of the pseudopotential at G = 0 are left out. It says nothing about real helium.
- **Program:** `experiments/gaproute/check.py`; [the result](theorems.md#10-the-gap-route-both-crystals-in-narrow-intervals)
- **Our files:** `experiments/gaproute/check.py`, `experiments/gaproute/core.py`
- **Search, not trusted:** `experiments/gaproute/make.py`
- **Outside packages:** `python-flint`, `numpy`
- **What else:** the two certificates are in the repository, and a run needs nothing else. The records in `experiments/gaproute/results` are trusted by whoever does not run the checker again: their hashes find an accident, not a forgery. `experiments/gaproute/difference.py` forms e(fcc) − e(hcp) from the records and the ion-ion energies; it decides nothing about the electrons unless it is called with `--rerun`, which runs both checks and compares the exact ends.
- **Proof:** [gap-route.md](gap-route.md): [the identity](gap-route.md#1-the-energy-identity), [the inequality for the sum of levels](gap-route.md#2-the-block-inequality), [the two ends](gap-route.md#3-the-two-bounds), [the wedges](gap-route.md#4-wedges-and-symmetry), [the gap at every k](gap-route.md#5-the-gap-at-every-k) and [rounding](gap-route.md#6-what-is-evaluated-and-where-rounding-enters).
- **Read by:** sections 1 to 5 of the note once by us and once by a second model in a clean room, which found the proof sound. The programs before their repair by us (`core.py` line by line, `check.py` once) and by that model, which could not run them. It found that the checker could accept a file that breaks the symmetry the proof needs, and so print a false interval; we ran its example and it did. The checker is repaired ([the attack](../experiments/gaproute/README.md#the-attack)). The repaired programs have had two readings, both by the team that wrote them, one of the changes and one in full; neither found an error. A model of another family then tested them with 53 runs: no false interval, each of (H1) to (H4) violated on purpose and refused, both full certificates run again with the same decimals. It also wrote the potential and the Coulomb factors from definition (C) without our code; they agree at the 12 reciprocal vectors compared, and so does the energy of one trial state per crystal. It did not check the infinite-dimensional proofs, the tiling, the tail of the potential or the libraries. All this was before two refusals were added, which change no number. Later a second program, written from definition (C) in a clean room, was compared with `core.py` at every reciprocal vector that the full certificates use: V, the Coulomb factor and the vectors agree, and the bound of the tail is above the sum ([the comparison](../experiments/gaproute_operator/README.md)). Both start from the same definition. Another program from a clean room computes again what `check.py` does after that, from the integrals to W(k) and the loss of the mesh; on three small random inputs per crystal the two agree ([the comparison](../experiments/gaproute_steps/README.md)). It was given the wedges and the formula of W. The formula was compared with the operator on small matrices, in exact fractions, by a test of our own ([the test](../tests/test_gaproute_lemma6.py)). The last step to the two ends was compared with Theorems A and B on chosen numbers, by a test of our own ([the test](../tests/test_gaproute_ends.py)). No person outside the team has read any of it ([who has read what](../experiments/gaproute/README.md#who-has-read-what)).
- **Assumptions:** none are printed. They are in the [README](../experiments/gaproute/README.md#what-is-still-trusted): the proof, the two programs, FLINT, numpy with exact binary64 products and sums of integers below 2^53.
- **Not printed:** that the ion-ion energy is left out, the form and the constants of the potential, and that the wedges are the right ones, which the test of the volumes does not show; [`wedges.py`](../experiments/gaproute/wedges.py) certifies it in exact arithmetic, and it is also proved on paper.

### Energy of a crystal model with n bands, narrow interval

- **Names in the code:** none; the program is the kind.
- **Meaning:** The infimum E of the electronic energy per primitive cell of one crystal model lies in the printed interval, in Ry. The model is reduced (restricted) Hartree–Fock WITHOUT exchange and without correlation, with a GTH pseudopotential, at one volume, over states with the period of the lattice and in the limit of the full zone. The crystals are fcc argon (a = 10.04 bohr, 4 bands, with projectors), fcc helium (1 band) and hcp helium (2 bands). In E the G = 0 coefficients of the Hartree potential and of the local ionic potential are set to zero ([the definition](../experiments/gaproute_bands/PROOFS.md#1-the-energy)). **For argon the interval holds only if λ₅(H(k)) ≥ β' for all k, which this program ASSUMES and does not prove**; it prints this next to the interval. [`join.py`](#one-argon-crystal-model-energy-interval-with-the-gap-proved) proves it in the same run. H(k) there has the exact projectors and the potential of the trial density. For helium the hypothesis about the gap is proved in the same run by `experiments/gaproute/check.py`.
- **Answer:** an interval, its decimals rounded outwards, with the ends as exact fractions in the record; or UNKNOWN with the hypothesis and the number that failed. It never says that a stated energy is wrong.
- **What it does not say:** Nothing about real argon or real helium: there is no exchange, no correlation, no motion of the nuclei, and the volume is given. E is not the total energy: the ion-ion (Ewald) energy and the finite G = 0 constant of the local pseudopotential are left out. For this argon lattice they are about −29.226212 and +0.056020 Ry, together −29.170193 Ry per cell. These three numbers are floats and not enclosures, and no interval of ours includes them. The numbers printed below the interval (R, q, ε, μ, m̄, the terms) are rounded summaries and not safe bounds.
- **Program:** `experiments/gaproute_bands/energy.py`; [the results](../experiments/gaproute_bands/README.md#results)
- **Our files:** `experiments/gaproute_bands/energy.py`, `experiments/gaproute_bands/taylor.py`, `experiments/gaproute/check.py`, `experiments/gaproute/core.py`, `experiments/gaproute_projectors/bounds.py`
- **Search, not trusted:** `experiments/gaproute_bands/make_argon.py`
- **Outside packages:** `python-flint`, `numpy`
- **What else:** a trial file. That of argon is not in the repository, so a reader cannot repeat the argon run from the repository alone; those of helium are the certificates of `experiments/gaproute`. A record in `experiments/gaproute_bands/results` is our report of a run: it holds the ends, the hashes of the trial file, of the trial density and of the programs, and the parts that were read from the state directory instead of being computed (none in the three records). It cannot be checked by itself. The interval for argon also needs the hypothesis. [The next block](#lower-bound-of-the-fifth-level-of-an-argon-crystal-model-at-every-k) has a program that proves such a bound for the density with the same digest, and [a third program](#one-argon-crystal-model-energy-interval-with-the-gap-proved) runs both on one file, compares the densities and operators they used, and gives the interval without this assumption.
- **Proof:** Propositions 1 and 3 of [gap-route-general.md](gap-route-general.md); Theorem 2 of [the projector note](gap-route-projectors.md) for the Taylor polynomial of the projectors; and the bounds that stand in neither note, [listed in the README](../experiments/gaproute_bands/README.md#bounds-that-are-in-the-code-and-in-no-note), the longer ones [with proofs](../experiments/gaproute_bands/PROOFS.md).
- **Read by:** a model of another family, in a clean room, [once](../experiments/gaproute_bands/reading-energy.md): the program before its last repairs, the notes and the tests. It did not run the program and had no trial data. It accepted the argon interval for a run without interruption, under the hypothesis and the assumptions about the arithmetic. It found that the state directory did not identify the data well enough, that an interrupted run could use two different polynomials X, that two bounds were false for inputs that do not occur here, that E was not defined well enough, and several wrong or too general sentences. We checked each finding and repaired the program; all records were made again from empty directories. This review was not repeated after the repairs. The two readings of the join (see [its block](#one-argon-crystal-model-energy-interval-with-the-gap-proved)) had the repaired program and PROOFS.md before them, but their subject was the join. No person outside the team has read any of it.
- **Assumptions:** printed: for argon λ₅(H(k)) ≥ β' for all k. The others are in the [README](../experiments/gaproute_bands/README.md#what-an-interval-rests-on): the paper proofs, python-flint, IEEE 754 arithmetic with gradual underflow, matrix products in numpy that are sums of products, and, only if a run was continued, the files in the state directory.
- **Not printed:** the assumptions about the arithmetic, the form and the constants of the pseudopotential, and that the wedges with their images cover the zone, which [`wedges.py`](../experiments/gaproute/wedges.py) certifies in exact arithmetic.

### Lower bound of the fifth level of an argon crystal model at every k

- **Names in the code:** none; the program is the kind.
- **Meaning:** For every k the fifth-lowest level of one operator is at least β': λ₅(H(k)) ≥ β'. H(k) = |G+k|² + w + V_nl(k), where w is the potential of ONE fixed trial density, which the verdict names by its digest, with w₀ = 0. The model is fcc argon with a = 10.04 bohr and 4 occupied bands, reduced Hartree–Fock without exchange and correlation, with the GTH-PADE-q8 pseudopotential. The bound holds for the exact potential of that density and for the same potential rounded to the nearest multiple of 2⁻⁵⁶ and cut at the radius named in the verdict. In general it holds for every real potential, w(−G) the conjugate of w(G), that close to the exact one ([which density, and which H](../experiments/gaproute_bands/GAP.md#which-density-and-which-h)).
- **Answer:** PROVED with β' as a fraction in Ry, UNKNOWN with the reason, or PART if only some cells were asked for and these passed, which proves nothing for the zone. It never says that a stated β' is wrong.
- **What it does not say:** It says nothing about real argon and gives no energy. The density is not shown to be self-consistent, that is, to be that of the minimiser. This program does not show that λ₄ < β', so it proves no gap between the fourth and the fifth level; [the program that joins the two](#one-argon-crystal-model-energy-interval-with-the-gap-proved) does, for the operators with w⁰ and with v. If a β' fails, that is no upper limit for λ₅ or for the β' that another mesh could reach. β' has a meaning only together with w₀ = 0, which fixes the zero of energy. The bound is about this density: for another one it would need a proved bound of the distance of the two potentials, which no program here computes, so our programs use it for the same density only. Equal digests show that two densities are the same only as well as sha256 identifies its input, which is an assumption; [the program that joins the two](#one-argon-crystal-model-energy-interval-with-the-gap-proved) compares the integers. Of the trial file only the fields that the proof uses are tested, so PROVED does not say that the rest of the file is in order.
- **Program:** `experiments/gaproute_bands/gap.py`; [the result](../experiments/gaproute_bands/GAP.md#result)
- **Our files:** `experiments/gaproute_bands/gap.py`, `experiments/gaproute_bands/gap_cells.py`, `experiments/gaproute_bands/gap_floats.py`, `experiments/gaproute_bands/gap_lemma7.py`, `experiments/gaproute_bands/gap_model.py`, `experiments/gaproute_projectors/bounds.py`, `experiments/gaproute/check.py`, `experiments/gaproute/core.py`
- **Outside packages:** `python-flint`, `numpy`, `scipy`
- **What else:** a trial file with the density. No trial file is in the repository, so a reader cannot repeat our four runs from the repository alone. The records of these runs, all of the trial file with sha256 `f940627a57450dce0c7d0d65557b9acdc06c03194c64c19e1b95d8a421940c3d`, are in `experiments/gaproute_bands/results`: PROVED for β' = 0.642345 and 0.662 Ry on the mesh m = 2, and for 0.642345 and 0.71 Ry on m = 3, all for the density with digest `6255718a8672dd1b47197923a1e8a1f4972de3efdd4f37db66fbfbb1841542f8`. A record is our report of a run. It holds the verdict, the margins of all cells and the hashes of the density, the trial file and the programs, but not the density, and nobody can check the bound from it. The hash of the programs shows which version was run if the record is honest; it does not protect against a forged one. `experiments/gaproute_bands/gap_sample.py` computes λ₅ at some k in plain floats and proves nothing.
- **Proof:** [Lemmas 6' and 7](gap-route-general.md#3-nonlocal-potential) for the step from the corners of a cell to all its k and for the finite blocks; [Theorem 1](gap-route-projectors.md#2-the-curvature) for the curvature of the nonlocal potential, whose number the program computes again; and [fifteen bounds that stand in no note](../experiments/gaproute_bands/GAP.md#bounds-in-the-code-that-are-in-no-note), each with its proof in the docstring named there.
- **Read by:** two readings in a clean room by a model of another family. The [first](../experiments/gaproute_bands/reading-gap.md) is of an older version. The packages were missing there, so of our programs it could run only the geometry of the cells. With a program of its own, in C++ and with other inequalities, it confirmed β' = 0.642345 Ry on m = 2 for the density used then, which is not the density of the four records. That program rests on the same notes and on our geometry of the cells, which the reader had checked. It found the bound sound and faults around it: a planted file of saved cells was accepted, so that a false β' could get PROVED; the density was read twice, so that the hash printed need not be that of the density used; the shape and type of the density file were not tested strictly; one general statement about rounding was false; and assumptions about the arithmetic were not stated. These are repaired ([what was done](../experiments/gaproute_bands/GAP.md#the-reading-and-what-was-done)). The [second reading](../experiments/gaproute_bands/reading-gap-2.md) is of the version just before the last small repairs. Again it could not run `gap.py`. It found the bound sound for the density of the records, and with another C++ program of its own it got λ₅ ≥ 0.643117 Ry on all 24 cells of m = 2 for that density. That program takes nothing from our code but rests on the same Theorem 1 with its number, on Lemmas 6' and 7 and on the same wedges; we ran it again and got the same 24 pivots, which is a repetition and not another check. The faults it found are in statements around the bound: the class of potentials did not say that they are real, the reader of the file was said to test more than it does and read bytes in the order of the machine, the number given for one small term was not the one that the program uses, and equal digests were taken for a proof. These are repaired ([what was done](../experiments/gaproute_bands/GAP.md#the-second-reading-and-what-was-done)); no formula changed. This reading was not repeated after the repairs. The two readings of the join had the repaired programs before them, but their subject was the join and not the single bounds here. And the team itself has not read the tests and every module line by line. Models of another family also read [Lemmas 6' and 7](../experiments/gaproute_general/reading.md) and [the projector note](gap-route-projectors.md#6-the-readings); both texts were corrected after their last reading. No person outside the team has read any of it.
- **Assumptions:** printed in short: binary64 with rounding to nearest, matrix products by the conventional method in numpy and its BLAS, python-flint, the Python interpreter and the statements of the notes. In full they are (A1) to (A5) at the top of `gap_floats.py` and the list in [GAP.md](../experiments/gaproute_bands/GAP.md#assumptions). The eigenvalue, Cholesky and linear solvers of numpy and scipy only make guesses, which the program then proves; scipy is used for nothing else.
- **Not printed:** that the density is not shown to be self-consistent, that λ₄ < β' is not proved by this program, and (A1) to (A5) one by one. Also not printed: the program shows that the cells cover one region of k, and that the images of this region under the symmetries of the crystal cover all k is proved on paper, at the top of `gap_cells.py`; [`wedges.py`](../experiments/gaproute/wedges.py) certifies it in exact arithmetic for the three wedges in that region.

### One argon crystal model, energy interval with the gap proved

- **Names in the code:** none; the program is the kind.
- **Meaning:** The infimum E of the electronic energy per primitive cell of one model of fcc argon lies in the printed interval, in Ry. The model is that of the two blocks above: reduced (restricted) Hartree–Fock WITHOUT exchange and without correlation, GTH-PADE-q8 pseudopotential, a = 10.04 bohr, 4 bands, in the limit of the full zone, E with the G = 0 coefficients set to zero ([the definition](../experiments/gaproute_bands/PROOFS.md#1-the-energy)). λ₅(H(k)) ≥ β' for all k is not assumed here: it is proved in the same run, for the potential that the energy part uses. The program also proves an upper bound of λ₄(H(k)) for all k, and so a gap above the fourth level, for two operators: with w⁰, the potential of the trial density, and with v, which is w⁰ cut and rounded. The interval does not need this gap.
- **Answer:** PROVED with an interval, its decimals rounded outwards and the exact ends in the record; or UNKNOWN with the reason, and then no interval. It never says that a stated energy is wrong.
- **What it does not say:** Nothing about real argon: there is no exchange and no correlation, the nuclei do not move, and the volume is given. E is not the total energy: the ion-ion (Ewald) energy and the finite G = 0 constant of the local pseudopotential are left out. The trial density is not shown to be self-consistent, which is not needed. So the gap is that of the trial operator, with w⁰ or v. This does not establish the gap at a self-consistent minimizer, and it says nothing about the gap of real argon.
- **Program:** `experiments/gaproute_bands/join.py`; the results, [coarse](../experiments/gaproute_bands/README.md#coarse-argon-β-proved-in-the-same-run) and [fine](../experiments/gaproute_bands/README.md#fine-argon-β-proved-in-the-same-run)
- **Our files:** `experiments/gaproute_bands/join.py`, `experiments/gaproute_bands/energy.py`, `experiments/gaproute_bands/taylor.py`, `experiments/gaproute_bands/gap.py`, `experiments/gaproute_bands/gap_cells.py`, `experiments/gaproute_bands/gap_floats.py`, `experiments/gaproute_bands/gap_lemma7.py`, `experiments/gaproute_bands/gap_model.py`, `experiments/gaproute_projectors/bounds.py`, `experiments/gaproute/check.py`, `experiments/gaproute/core.py`
- **Search, not trusted:** `experiments/gaproute_bands/make_argon.py`
- **Outside packages:** `python-flint`, `numpy`, `scipy`
- **What else:** a trial file. There are two, coarse and fine, with the same density. They are not in the repository, so a reader cannot repeat the runs from the repository alone without making them again. The two records in `experiments/gaproute_bands/results` are our reports of the runs and cannot be checked by themselves. The program compares the objects that the two halves really used (cutoff, each integer of the density, constants, projectors at one k, the class of potentials, β', the arguments of each cell) and adds up δ and the two ends again in exact fractions. It does not compute the single errors a second time, and B₀ is taken from the energy half as it is. An error that both halves share can escape: both take the constants, the data of the projectors and some of the lattice code from the same files of ours ([what the tests do not show](../experiments/gaproute_bands/PROOFS.md#8-the-join)).
- **Proof:** [the argument of the join](../experiments/gaproute_bands/PROOFS.md#8-the-join), and everything under Proof in the two blocks above.
- **Read by:** the join, its argument and PROOFS.md: a model of another family, in a clean room, twice. Neither time did it have a trial file or run the program. The [first reading](../experiments/gaproute_bands/reading-join.md) accepted the interval for an uninterrupted run under the assumptions and found no missing error term. It found sentences that were false or too strong, diagnostics weaker than described, a rounding argument with a gap, which it closed, and tests that would miss a deleted check ([what was done](../experiments/gaproute_bands/answer-join.md)). The [second](../experiments/gaproute_bands/reading-join-2.md) was of the repaired texts, programs and tests and of the record of the coarse run. It accepted the coarse interval, the bound of λ₄ and the gap of the trial operator. It found sentences that say too much, missing premises in the argument, a wrong label of the printed width and gaps in the tests ([what was done](../experiments/gaproute_bands/answer-join-2.md)). The fine run with its record and texts, and the changes made after the second reading, have been read by nobody outside the team. Beside the proof, not part of it: a model of another family derived and computed E from the definition alone, without our programs or numbers, and got −6.146605295 ± 2e-9 Ry. The ± is its empirical allowance, nothing is enclosed, and the value overlaps our interval ([`argon_blind`](../experiments/argon_blind/README.md)). That tests our reading of the model and the value, not the proof. For the two halves see the two blocks above. No person outside the team has read any of it.
- **Assumptions:** printed: the paper proofs by name, binary64 with rounding to nearest, conventional matrix products in numpy and its BLAS, exact int64 arithmetic, python-flint, the interpreter and the machine, and each part that was read from the state directory instead of being computed. In full they are those of the two blocks above.
- **Not printed:** the form and the constants of the pseudopotential, and that the wedges with their images cover the zone, which [`wedges.py`](../experiments/gaproute/wedges.py) certifies in exact arithmetic.

### Lower bound of the fifth level of a diamond crystal model at every k

- **Names in the code:** none; the program is the kind.
- **Meaning:** For every k the fifth-lowest level of one operator is at least β', so at most four levels are below β': λ₅(H(k)) ≥ β'. H(k) = |G+k|² + w + V_nl(k), where w is the potential of ONE fixed trial density, which the verdict names by its digest, with w₀ = 0. The model is diamond, two carbon atoms per cell, a = 3.566810 Å, reduced Hartree–Fock without exchange and correlation, with the GTH-PADE-q4 pseudopotential. The bound holds for the exact potential of that density and for the same potential rounded to 2⁻⁵⁶ and cut at the radius named in the verdict ([what is claimed](../experiments/diamond_gap/README.md#what-is-claimed-and-how)).
- **Answer:** PROVED with β' as a fraction in Ry, UNKNOWN with the reason, or PART if only some cells were asked for and these passed, which proves nothing for the zone. Our run: PROVED for β' = 2.2037 Ry on 192 cells with 75 points, smallest margin at least 0.01281 Ry. It never says that a stated β' is wrong.
- **What it does not say:** It says nothing about real diamond and gives no energy. The density is not shown to be self-consistent or nonnegative. The program does not show that λ₄ < β', so it proves no gap between the fourth and the fifth level. If a β' fails, that is no upper limit for λ₅. β' has a meaning only together with w₀ = 0. The bound is about this density and no other.
- **Program:** `experiments/diamond_gap/diamond_gap.py`; [the result and the commands](../experiments/diamond_gap/README.md#result)
- **Our files:** `experiments/diamond_gap/diamond_gap.py`, `experiments/diamond_gap/diamond_model.py`, `experiments/diamond_projectors/bounds.py`, `experiments/gaproute_bands/gap.py`, `experiments/gaproute_bands/gap_cells.py`, `experiments/gaproute_bands/gap_floats.py`, `experiments/gaproute_bands/gap_lemma7.py`, `experiments/gaproute_bands/gap_model.py`, `experiments/gaproute_projectors/bounds.py`, `experiments/gaproute/check.py`, `experiments/gaproute/core.py`
- **Search, not trusted:** `experiments/diamond_gap/make_diamond.py`
- **Outside packages:** `python-flint`, `numpy`, `scipy`
- **What else:** the trial file `experiments/diamond_gap/trial.xz`, which is in the repository, so the run can be repeated (about 50 s). The record `experiments/diamond_gap/record.json` is our report of the run, with the margins of all cells and the hashes of the trial and of each program file. Five errors made on purpose are seen by tests only and not by the verdict: C2 left out, the local part halved, half of the loss, a row norm in place of the largest eigenvalue for the projector rows left out, and the error τ of the potential left out of the shift ([the table](../experiments/diamond_gap/README.md#errors-made-on-purpose)). `experiments/diamond_gap/float_levels.py` computes levels in plain floats and proves nothing.
- **Proof:** [Lemmas 6' and 7](gap-route-general.md#3-nonlocal-potential) for the step from the corners of a cell to all its k, with one subspace for each cell; [Theorem 1 and Lemma 1'](gap-route-projectors-diamond.md#2-the-curvature) for the curvature of the nonlocal potential, whose number the program computes again, and for the terms between the two atoms; [Lemmas D1 to D3](gap-route-diamond-symmetry.md) for the signs, the Gram matrix of the two columns and the tail of the local part; and those of the [bounds of the argon check](../experiments/gaproute_bands/GAP.md#bounds-in-the-code-that-are-in-no-note) that do not depend on the crystal. These are paper arguments; the program evaluates them in verified arithmetic.
- **Read by:** us, and a model of another family (gpt-6.3-astra, high effort), once, on 1 January 2027, in a clean room, with the trial file, the record, the programs, the notes and the tests ([the reading](../experiments/diamond_gap/reading.md)). It first worked with the general note, `core.py` and the trial file only, and then opened the rest. python-flint, numpy and scipy were missing there, so it ran neither our program nor our tests. It confirmed the bound 2.2037 Ry for this density and found no fault in the program or in Lemmas D1 to D3. It found a wrong norm that our tests would have passed, no direct test that τ is in the shift, and sentences in the README and the notes that said too much. The tests are added and the sentences corrected; the program, the trial file and the record are unchanged ([what was done](../experiments/diamond_gap/README.md#the-reading-and-what-was-done)). With a program of its own, written from the definition and with its own error budget, it got λ₅ ≥ 2.20505 Ry for the same density. That program takes nothing from our code but rests on the same Lemmas 6' and 7, D3 and the same loss of the mesh. We ran it again and it passed all 768 corners, which is a repetition and not another check. Our claim stays 2.2037 Ry. The changes after the reading have been read only by us. No person outside the team has read any of it.
- **Assumptions:** printed in short: binary64 with rounding to nearest, conventional matrix products in numpy and its BLAS, python-flint, the Python interpreter and the statements of the notes. In full they are in the [README](../experiments/diamond_gap/README.md#assumptions). The eigenvalue solver of scipy and the solvers of numpy only make guesses, which the program then proves.
- **Not printed:** that the density is not shown to be self-consistent, that λ₄ < β' is not proved, and that the images of the region covered by the cells cover all k, which is proved on paper at the top of `gap_cells.py`.

### Energy of a diamond crystal model under an assumption about the gap

A model of another family has read this; no person outside the team has.

- **Names in the code:** none; the program is the kind.
- **Meaning:** The infimum E of the electronic energy per primitive cell of one model of diamond lies in the printed interval, in Ry, **if λ₅(H(k)) ≥ β' for all k, which this program ASSUMES**; it prints this next to the interval. The model is that of the block above: reduced (restricted) Hartree–Fock WITHOUT exchange and without correlation, GTH-PADE-q4 pseudopotential, a = 3.566810 Å, two atoms and 8 electrons per cell, over states with the period of the lattice and in the limit of the full zone. In E the G = 0 coefficients of the Hartree potential and of the local ionic potential are set to zero.
- **Answer:** an interval, its decimals rounded outwards, with the ends as exact fractions in the record; or UNKNOWN with the hypothesis and the number that failed. It never says that a stated energy is wrong.
- **What it does not say:** Nothing about real diamond. E is not the total energy: the ion-ion (Ewald) energy and the finite G = 0 constant of the local pseudopotential are left out.
- **Program:** `experiments/diamond_energy/energy.py`; we give no interval from it alone, only from [`join.py`](#one-diamond-crystal-model-energy-interval-with-the-gap-proved)
- **Our files:** `experiments/diamond_energy/energy.py`, `experiments/diamond_energy/columns.py`, `experiments/diamond_gap/diamond_model.py`, `experiments/diamond_projectors/bounds.py`, `experiments/gaproute_bands/energy.py`, `experiments/gaproute_bands/taylor.py`, `experiments/gaproute_bands/gap_model.py`, `experiments/gaproute_projectors/bounds.py`, `experiments/gaproute/check.py`, `experiments/gaproute/core.py`
- **Search, not trusted:** `experiments/diamond_energy/make_trial.py`
- **Outside packages:** `python-flint`, `numpy`
- **What else:** a trial file, which is not in the repository; [the commands that make it](../experiments/diamond_energy/README.md#trial-file).
- **Proof:** Propositions 1 and 3 of [gap-route-general.md](gap-route-general.md); Theorem 2 of [the projector note for diamond](gap-route-projectors-diamond.md); [Lemmas D1 and D3](gap-route-diamond-symmetry.md); [what changes from argon to diamond](../experiments/diamond_energy/PROOFS.md); and for the rest [the argon proofs](../experiments/gaproute_bands/PROOFS.md).
- **Read by:** us, and a model of another family, once, blind, as said in [the next block](#one-diamond-crystal-model-energy-interval-with-the-gap-proved). No person outside the team has read any of it.
- **Assumptions:** printed: λ₅(H(k)) ≥ β' for all k. The others are in the [README](../experiments/diamond_energy/README.md#what-the-interval-rests-on).
- **Not printed:** the assumptions about the arithmetic, and that the wedges with their images cover the zone, which [`wedges.py`](../experiments/gaproute/wedges.py) certifies in exact arithmetic.

### One diamond crystal model, energy interval with the gap proved

A model of another family has read this; no person outside the team has.

- **Names in the code:** none; the program is the kind.
- **Meaning:** The same E of the same model lies in the printed interval, and λ₅(H(k)) ≥ β' for all k is not assumed: the gap check of `diamond_gap` proves it in the same run, for the potential that the energy part uses. The program also proves an upper bound of λ₄(H(k)) for all k, and so a gap above the fourth level, for the potential of the trial density and for the same potential cut and rounded. The interval does not need this gap.
- **Answer:** PROVED with an interval, its decimals rounded outwards and the exact ends in the record; or UNKNOWN with the reason, and then no interval. In our run, for the trial density with digest db8b983e…: 9.77916447609320 ≤ E ≤ 9.77916549697901 Ry per primitive cell, width 1.021·10⁻⁶ Ry. This number says nothing about real diamond. It never says that a stated energy is wrong.
- **What it does not say:** Nothing about real diamond: there is no exchange and no correlation, the nuclei do not move, and the volume is given. E is not the total energy: the ion-ion (Ewald) energy and the finite G = 0 constant of the local pseudopotential are left out. The trial density is not shown to be self-consistent, which is not needed. The gap is that of the operator of the trial density. This does not establish the gap at a self-consistent minimizer.
- **Program:** `experiments/diamond_energy/join.py`; [the result](../experiments/diamond_energy/README.md#result)
- **Our files:** `experiments/diamond_energy/join.py`, `experiments/diamond_energy/energy.py`, `experiments/diamond_energy/columns.py`, `experiments/diamond_gap/diamond_gap.py`, `experiments/diamond_gap/diamond_model.py`, `experiments/diamond_projectors/bounds.py`, `experiments/gaproute_bands/energy.py`, `experiments/gaproute_bands/taylor.py`, `experiments/gaproute_bands/gap.py`, `experiments/gaproute_bands/gap_cells.py`, `experiments/gaproute_bands/gap_floats.py`, `experiments/gaproute_bands/gap_lemma7.py`, `experiments/gaproute_bands/gap_model.py`, `experiments/gaproute_projectors/bounds.py`, `experiments/gaproute/check.py`, `experiments/gaproute/core.py`
- **Search, not trusted:** `experiments/diamond_energy/make_trial.py`
- **Outside packages:** `python-flint`, `numpy`, `scipy`
- **What else:** a trial file, which is not in the repository; [the commands that make it](../experiments/diamond_energy/README.md#trial-file). The record `experiments/diamond_energy/record.json` is our report of the run and cannot be checked by itself. The program compares what the two halves hold and adds up δ, B₀ and both ends again in exact fractions. It does not compute the single errors a second time. A factor for spin lost inside the trace, and an error in a formula that both halves take from `diamond_model.py`, are left to comparisons with other computations: our tests against `experiments/diamond_energy/direct.py`, in floats, on a small case, with functions that use no code of the program, and the floats of the blind reading. That is no guarantee ([errors made on purpose](../experiments/diamond_energy/README.md#tests-and-errors-made-on-purpose)).
- **Proof:** [the argument of the join](../experiments/diamond_energy/PROOFS.md#3-the-join), and everything under Proof in the two blocks above.
- **Read by:** us, and a model of another family (gpt-6.3-astra), once, on 1 January 2027, in a clean room with copies of the files ([the reading](../experiments/diamond_energy/reading.md)). With programs of its own, in floats and not as bounds, it got about 9.77916545 Ry for the trial functional before it opened the files of this folder, and a variational energy of 9.77916543761 Ry from the stored frame, and it found no error in the argument; it ran none of our programs, did not do the gap half again and was not given six of the modules. It found sentences that were wrong or said too much and three errors that no test would have seen: the sentences are corrected and the tests added, and the interval, the record and the programs are unchanged ([what was done](../experiments/diamond_energy/README.md#the-blind-reading-and-what-was-done)). No person outside the team has read any of it.
- **Assumptions:** printed: the paper proofs by name, the arithmetic, and each part that was read from the state directory instead of being computed. In full they are in the [README](../experiments/diamond_energy/README.md#what-the-interval-rests-on).
- **Not printed:** that the constants of the pseudopotential are those of the published table, and that the wedges with their images cover the zone, which [`wedges.py`](../experiments/gaproute/wedges.py) certifies in exact arithmetic.

### Residual, energy and coupling of a helium trial state with exchange

- **Names in the code:** none; the program is the kind.
- **Meaning:** For one stored trial state P of fcc helium, in a model with LDA exchange, without correlation, with a GTH pseudopotential and at one volume: (a) the energy E(P) per primitive cell of this state lies in the printed interval; (b) the norm of Q H P, with H the operator of P itself and Q = 1 − P, is at most the printed number at every k; (c) **only if κ and β satisfy condition (1) of [the note](lda-certificate.md)**, the weighted residual ω of its Lemma 2 is at most the printed number. Everything is for the full zone and all plane waves, in Ry.
- **Answer:** the interval and the bounds, with decimals rounded in the safe direction and the ends as exact fractions in the record; or NOT PROVED with the step that failed. The command `omega` evaluates (c) again from a record for other κ and β, given in Hartree or read from a record of `margin.py` in Ry. It computes none of the numbers in these records again, and its own record says so. For the frame `fcc-exchange.xz`: E(P) in [−2.966485047169, −2.966485046052] Ry, ‖QHP‖ ≤ 0.012685 Ry, and ω² ≤ 2.1432e-8 Ry² with κ = 0.593815 Ry and β = 31.6226 Ry, which `margin.py` proves for this frame.
- **What it does not say:** Nothing about the ground state of the model: E(P) is the energy of one trial state, and no lower bound of other states is given. The program does not prove κ or β. Nothing about real helium. E(P) leaves out the ion-ion (Ewald) energy and the finite G = 0 constant of the local pseudopotential. This program does not test the conditions of the theorems. `join.py` does, with this record and three others; see [a minimiser near a helium trial state](#a-minimiser-near-a-helium-trial-state-with-exchange). That result is local and says nothing about the ground state either.
- **Program:** `experiments/lda_certificate/residual_bound.py`; [how to run it, and the numbers](../experiments/lda_certificate/README.md#bounds-for-ω-ep-and-qhp-with-exchange-residual_boundpy)
- **Our files:** `experiments/lda_certificate/residual_bound.py`, `experiments/lda_certificate/cuberoot.py`, `experiments/lda_certificate/cuberoot_input.py`, `experiments/gaproute_bands/energy.py`, `experiments/gaproute_bands/taylor.py`, `experiments/gaproute/check.py`, `experiments/gaproute/core.py`, `experiments/gaproute/wedges.py`, `experiments/gaproute_projectors/bounds.py`
- **Search, not trusted:** `experiments/lda_certificate/frame_make.py`
- **Can be loaded, not trusted:** `experiments/lda_certificate/residual.py`, `experiments/lda_modified_gap/study.py`, `experiments/band1/check.py`, `experiments/gaproute_general/floats.py`, `experiments/lda_modified_gap/inequality.py`, `experiments/rhf1/check.py`, `experiments/rhf1k/check.py`, `experiments/rhf1k/estimate3d.py`, `experiments/rhf1k/make.py`, `experiments/rhf3/check.py`, `experiments/rhf3/make.py`, `experiments/rhfblock/kpoint.py`, `experiments/rhflih/estimate.py`, `experiments/rhfnonlocal/estimate.py`, `experiments/rhfpsp/estimate.py`, `experiments/rhfpsp/kpoint.py`, `experiments/rhfscreen/estimate.py`, `src/chemcert/outward.py`; only by the function "lda" of the input file of the cube root, which this program never calls.
- **Outside packages:** `python-flint`, `numpy`
- **What else:** a trial frame and a file with the polynomial p, both hints: a bad one gives wide bounds or NOT PROVED. A record is our report of a run, with the hashes of the frame, of p and of the programs; `prove` computes everything else itself and reads nothing from an earlier run. `omega` trusts the numbers in the one or two records it reads. Of the residual record it checks the program, the units, the signs and that no part is missing; of a margin record the frame's hash, the units, that it says it is proved and that no condition is open. `cuberoot_input.py` has a float command of its own that loads `residual.py` and with it `scipy`; this program does not call it.
- **Proof:** Lemma 2, (6) and (7) of [lda-certificate.md](lda-certificate.md); Propositions 1 and 3 of [gap-route-general.md](gap-route-general.md) for the inner products and the zone; the steps in no note are at the top of the program.
- **Read by:** us only. `cuberoot.py` and the bounds (6) and (7) went through [a blind attack](../experiments/lda_certificate/attack-cuberoot.md) and were repaired after it; this program did not.
- **Assumptions:** printed: condition (1) with κ and β, for ω. The others are those of `experiments/gaproute_bands/energy.py`: the paper proofs, python-flint, IEEE 754 arithmetic, and matrix products in numpy that are sums of products.
- **Not printed:** the assumptions about the arithmetic, the form and the constants of the pseudopotential, and what E(P) leaves out.

### Curvature of the nonlocal potential of silicon and sodium

- **Names in the code:** none; the program is the kind.
- **Meaning:** For every k, every unit vector ξ and every f, the second derivative of ⟨f, V_nl(k+tξ)f⟩ in t is at most C₂|f|², in Ry bohr². V_nl(k) is the nonlocal part of the GTH-PADE pseudopotential on all plane waves. C₂ = 2.04246 for silicon (q4, a = 10.26 bohr) and 1.38603 for sodium (q1, bcc, a = 4.2906 Å). For argon (q8, a = 10.04 bohr) it is 1.9124496, a check against [our older proof](gap-route-projectors.md#2-the-curvature). The program also proves that 2.042437, 1.38509 and 1.9124495 are too small, at every k and ξ.
- **Answer:** one line per crystal with the constant that is proved and the one that is too small. If a step fails, the program stops with `Refused`, and then nothing is proved for that crystal and those after it.
- **What it does not say:** It gives no energy and no error of an energy. C₂ is one number in the bounds of [the note on crystals without a gap](no-gap-route.md), for example in the width of its Theorem 1. The energies and widths computed there are floats and no program encloses them. The constant belongs to these radii, strengths and lattice constants and to no others.
- **Program:** `experiments/nogap_curvature/curvature.py`; [how to run it](../experiments/nogap_curvature/README.md)
- **Our files:** `experiments/nogap_curvature/curvature.py`
- **Outside packages:** none; integers and fractions of the standard library.
- **What else:** nothing. The inputs are in the program.
- **Proof:** [no-gap-curvature.md](no-gap-curvature.md).
- **Read by:** us only. The program began as a script by a model of another family, at the end of [its attack on the no-gap note](../experiments/nogap_float/attack.md). We derived the argument again and changed the matrix test, the shells, the tail and the lower bounds; nobody outside the team has read this version.
- **Assumptions:** the statement of the note, and Python's integers and fractions. The constants of the pseudopotential are taken as given; the tests compare them with other files of ours.
- **Not printed:** all of the assumptions, and what C₂ means. The output gives the crystal, its shells, the largest allowance and the two numbers.

### Second checker: the fifth level of an argon or diamond crystal model at every k

A model of another family has read this; no person outside the team has.

- **Names in the code:** none; the program is the kind.
- **Meaning:** The same kind of claim as in the blocks for `gaproute_bands/gap.py` and `diamond_gap.py`, decided by a program that shares no code with them. For a trial file and a number β': λ₅(H_w(k)) ≥ β' for every k and for every potential w in a small class around the potential of the density in the file. The class has the exact potential in it, and the same potential rounded to 2⁻⁵⁶ and cut. The models are the argon and the diamond of those blocks. The exact statement is the claim GAP in [SPEC.md, section 2](../experiments/second_checker/SPEC.md#22-gap).
- **Answer:** PROVED or UNKNOWN, on the last line, with β' as a fraction and the sha256 of the file. It never says that a stated β' is wrong. Our runs: PROVED for five files and UNKNOWN for two whose claim is false in floats, the same verdicts as our own programs ([the seven runs](../experiments/second_checker/expected.md#52-the-seven-runs)).
- **What it does not say:** Nothing about real argon or diamond, and no energy. The density is not shown to be self-consistent or nonnegative. It proves no gap between the fourth and the fifth level, because it does not bound λ₄. β' has a meaning only together with w₀ = 0. Equal verdicts of two programs are weak evidence for the small error terms; the tests compare each of these with a direct value.
- **Program:** `experiments/second_checker/second_gap.py`; [how to run it](../experiments/second_checker/README.md#how-to-run-the-second-checker)
- **Our files:** `experiments/second_checker/second_gap.py`
- **Search, not trusted:** `experiments/second_checker/make_cases.py` (the small trial files)
- **Outside packages:** `numpy`
- **What else:** a trial file; a file `numpy.zip` beside the program; and `g++`, which compiles C++ code that stands in the program. The program is as it came out of a clean room and is not edited; its sha256 is in `experiments/second_checker/second_gap.py.clean.json`. `tests/test_second_gap.py` damages it from outside.
- **Proof:** [SPEC.md, section 4](../experiments/second_checker/SPEC.md#4-theorems-you-may-use), as far as the program uses it, and the arguments at the head of the program, where it has its own replacement for Lemma 7. These are paper arguments; the program evaluates them in verified arithmetic. The second checker is independent of ours in code, libraries and arithmetic; in the mathematics only as far as its author rechecked our proofs.
- **Read by:** written by a model of one family (gpt-6.3-astra, high effort) in a clean room, from SPEC.md and the trial files, without our programs or our numbers; attacked by a model of another family (claude-opus-5-6, medium effort) in a clean room, both on 2 January 2027. The attack found no way to make it print PROVED for a false claim ([its report](../experiments/second_checker/attack_gap.md)). Then us. No person outside the team has read any of it.
- **Assumptions:** printed: numpy and its BLAS use conventional matrix products, `g++` keeps strict binary64 with the options given, the processor rounds to nearest, and the Python interpreter and its standard library are right.
- **Not printed:** that SPEC.md states the model and its theorems correctly where the author did not check them ([not checked](../experiments/second_checker/expected.md#54-not-checked)); that λ₄ < β' is not proved; and that the exit code is 0 for UNKNOWN too.

### Second checker: energy of an argon or diamond crystal model under an assumption about the gap

A model of another family has read this; no person outside the team has.

- **Names in the code:** none; the program is the kind.
- **Meaning:** The infimum E of the electronic energy per primitive cell lies in the printed interval, in Ry, **if the claim GAP of the block above holds for the same file and the same β', which this program ASSUMES**; it says so in the output. The models and E are those of the blocks for `gaproute_bands/energy.py` (argon) and `diamond_energy/energy.py` (diamond): reduced Hartree–Fock WITHOUT exchange and without correlation. The exact statement is the claim ENERGY in [SPEC.md, section 2](../experiments/second_checker/SPEC.md#23-energy).
- **Answer:** PROVED IF GAP with an interval, its ends as exact fractions and as decimals rounded outwards; or UNKNOWN with the reason. Our runs on two small trial files, with β' and ν as in our own records: −63.2033199 ≤ E ≤ −4.7312643 for argon and −320.2047258 ≤ E ≤ 10.8823886 for diamond (decimals rounded outwards). Both overlap with the intervals of our own programs, which says little because they are so wide; [the comparison of the parts](../experiments/second_checker/expected.md#6-the-second-checker-of-energy) says more. It never says that a stated energy is wrong.
- **What it does not say:** Nothing about real argon or diamond. It does not prove GAP; `second_gap.py` does that, and so do our own gap programs, for the same file and β'. E is not the total energy: the ion-ion (Ewald) energy and the finite G = 0 constant of the local pseudopotential are left out. It has run on the small files only, so our narrow intervals for argon and diamond have not been repeated with it.
- **Program:** `experiments/second_checker/second_energy.py`; [how to run it](../experiments/second_checker/README.md#how-to-run-the-second-checker)
- **Our files:** `experiments/second_checker/second_energy.py`
- **Search, not trusted:** `experiments/second_checker/make_cases.py` (the small trial files)
- **Outside packages:** none
- **What else:** a trial file. The program is as it came out of a clean room and is not edited; its sha256 is in `experiments/second_checker/second_energy.py.clean.json`. Its own tests do not reach the formula of the two ends, so a passing `--tests-only` says nothing about them; `tests/test_second_energy.py` does reach it, by damaging the program from outside.
- **Proof:** [SPEC.md, sections 4.1 to 4.3, 4.5, 4.9 to 4.12, 4.14 and 4.15](../experiments/second_checker/SPEC.md#4-theorems-you-may-use), and the arguments in the head of the program, which it prints as PROOF MAP. These are paper arguments; the program evaluates them in exact integers and fractions. The second checker is independent of ours in code, libraries and arithmetic; in the mathematics only as far as its author rechecked our proofs.
- **Read by:** written by a model of one family (gpt-6.3-astra, high effort) in a clean room, from SPEC.md and two trial files, without our programs or our numbers; attacked by a model of another family (claude-opus-5-6, medium effort) in a clean room, both on 2 January 2027. The attack derived every step again and found no way to make it print a false PROVED IF GAP ([its report](../experiments/second_checker/attack_energy.md)). Then us. No person outside the team has read any of it.
- **Assumptions:** printed: GAP for this file and this β'; the integers, fractions, hashes and unpacking of ordinary CPython; the hardware and the operating system.
- **Not printed:** which program proves GAP, and that the word PROVED never stands alone: a line that only contains `PROVED IF GAP` is not enough, because an UNKNOWN line can quote text from the input file. Take the whole line and exit code 0.

### Energy of a sodium crystal model, no gap assumed

- **Names in the code:** none; the program is the kind.
- **Meaning:** lower ≤ E ≤ upper, in Ry per primitive cell. E is the infimum of the reduced Hartree-Fock energy of bcc sodium (a = 4.2906 Å, GTH-PADE-q1, one electron per cell, spin-paired), with all plane waves and the whole zone. No gap and no minimiser is assumed. Our run with L = 32 gives 0.33470478 ≤ E ≤ 0.33574131.
- **Answer:** PROVED with both ends and every loss, or UNKNOWN with the reason.
- **What it does not say:** Nothing about real sodium: there is no exchange and no correlation, the nuclei do not move, and the volume is given. E is not the total energy: the ion-ion energy and the finite G = 0 constant of the pseudopotential are left out. The energies on the k-grid that it prints on the way are close to each other, but the interval for E is no narrower than stated. It says nothing about the density, the Fermi level or the bands at other k.
- **Program:** `experiments/nogap_sodium/certificate.py`; [how to run it](../experiments/nogap_sodium/README.md)
- **Our files:** `experiments/nogap_sodium/certificate.py`, `experiments/nogap_sodium/sodium.py`, `experiments/nogap_sodium/residual.py`, `experiments/nogap_curvature/curvature.py`, `experiments/gaproute_bands/gap_floats.py`, `experiments/gaproute_bands/gap_lemma7.py`, `experiments/gaproute_bands/gap_model.py`, `experiments/gaproute_projectors/bounds.py`, `experiments/gaproute/check.py`, `experiments/gaproute/core.py`
- **Search, not trusted:** `experiments/nogap_sodium/make_sigma.py`
- **Outside packages:** `python-flint`, `numpy`, `scipy`
- **What else:** the comparison density `sigma.json`. Its charge and symmetry are checked; any density that passes gives a true interval. Finished orbits are read again from `cache/nogap-sodium/` and believed: delete that folder to compute everything anew. The two files of `experiments/gaproute/` run only because `gap_model.py` imports them; nothing of theirs is used for these numbers, and the program hashes in the records leave them out. The saved records are reports of our runs; the tests form both ends again from the levels in them, and compute one orbit again.
- **Proof:** [no-gap-sodium.md](no-gap-sodium.md), which rests on [no-gap-route.md](no-gap-route.md) (Theorems 1 and 2, Lemmas 3 to 5), [no-gap-curvature.md](no-gap-curvature.md) and Lemma 7 of [gap-route-general.md](gap-route-general.md#3-nonlocal-potential).
- **Read by:** us only. A model of another family attacked the no-gap note once; it has not seen this note or its programs.
- **Assumptions:** printed: the proofs in the three no-gap notes, and the arithmetic of the machine and of Arb.
- **Not printed:** that the constants of the pseudopotential are those of the published table, and that Lemma 7 is used.

### Condition (1) of the local theorem for a helium trial frame

- **Names in the code:** none; the program is the kind.
- **Meaning:** Let P(k) be the projection on the range of the trial frame U(k) in the file, one band, Q = 1−P, and ρ the density of P. Let H = T + V + V_H[ρ] − (4/3)cρ^(1/3) and J = H − ν − (8/9)cρ^(1/3), for fcc helium with a = 7.4 bohr and the pseudopotential in `core.py`. Then at every k, on all plane waves: QJQ ≥ κ on Ran Q, P(ν−H)P ≥ κ_P on Ran P, and J ≥ T − β, with κ > 0 and κ_P ≥ 0. This is condition (1) of [the note](lda-certificate.md). For the frame in the repository: ν = −0.738168, κ = 0.593815, κ_P = 0.148453, β = 31.6226, in Ry.
- **Answer:** the four numbers, rounded in the safe direction, or NOT PROVED with the reason. NOT PROVED does not say that the condition is false.
- **What it does not say:** Nothing about the ground state and no energy. H is the operator of the trial density, and the density is not shown to be near one that minimises anything. This program does not test the other conditions of the theorems. `join.py` does, with this record and three others; see [a minimiser near a helium trial state](#a-minimiser-near-a-helium-trial-state-with-exchange). The four numbers belong to this frame and to this ν. The column of floats printed beside them proves nothing.
- **Program:** `experiments/lda_certificate/margin.py`; [the result](../experiments/lda_certificate/README.md#condition-1-for-this-frame-marginpy)
- **Our files:** `experiments/lda_certificate/margin.py`, `experiments/lda_certificate/level.py`, `experiments/lda_certificate/cuberoot.py`, `experiments/lda_certificate/cuberoot_input.py`, `experiments/gaproute/check.py`, `experiments/gaproute/core.py`, `experiments/gaproute_bands/gap_cells.py`, `experiments/gaproute_bands/gap_floats.py`, `experiments/gaproute_bands/gap_lemma7.py`, `experiments/gaproute_bands/gap_model.py`, `experiments/gaproute_projectors/bounds.py`
- **Can be loaded, not trusted:** `experiments/lda_certificate/residual.py`, `experiments/lda_modified_gap/study.py`, `experiments/band1/check.py`, `experiments/gaproute_general/floats.py`, `experiments/lda_modified_gap/inequality.py`, `experiments/rhf1/check.py`, `experiments/rhf1k/check.py`, `experiments/rhf1k/estimate3d.py`, `experiments/rhf1k/make.py`, `experiments/rhf3/check.py`, `experiments/rhf3/make.py`, `experiments/rhfblock/kpoint.py`, `experiments/rhflih/estimate.py`, `experiments/rhfnonlocal/estimate.py`, `experiments/rhfpsp/estimate.py`, `experiments/rhfpsp/kpoint.py`, `experiments/rhfscreen/estimate.py`, `src/chemcert/outward.py`; only by the function "lda" of the input file of the cube root, which this program never calls.
- **Search, not trusted:** `experiments/lda_certificate/frame_make.py`
- **Outside packages:** `python-flint`, `numpy`, `scipy`
- **What else:** the frame, `experiments/lda_certificate/fcc-exchange.xz`. Its interval from `gaproute/check.py` would be for H without exchange and is not used. The program reads the frame once and makes ρ̃ from what it read; there is no other input.
- **Proof:** [Lemma 1 and the step from (ρ̃, p) to ρ](lda-certificate.md#5-from-a-finite-check-to-1); [Lemma 7](gap-route-general.md#3-nonlocal-potential) for level 2 of J; the bounds on the frame and the sum of the errors are at the top of `margin.py` and stand in no note.
- **Read by:** us, and [a blind attack](../experiments/lda_certificate/attack-margin.md) on `margin.py` and `level.py`. It confirmed the four numbers for this frame and found two ways to get a false record out of the program. They were [repaired after it](../experiments/lda_certificate/answer-margin.md); the repaired programs were read by us only. Lemma 1, section 5 of the note, `cuberoot.py` and Lemma 7 were attacked before.
- **Assumptions:** the statements of the notes, python-flint, the Python interpreter, and that sums of integers below 2⁵³ in binary64 are exact. Level 2 of J also rests on (A1) to (A5) at the top of `gap_floats.py`, on the arithmetic of the machine and its BLAS. Eigenvalue and Cholesky solvers only make guesses.
- **Not printed:** the definitions of H, J and P, and the assumptions; the record names them in short. The output says that the numbers are for the operators of this frame.

### A minimiser near a helium trial state with exchange

- **Names in the code:** none; the program is the kind.
- **Meaning:** Let P be the trial state of the file, for fcc helium with a = 7.4 bohr, LDA exchange, no correlation and the pseudopotential in `core.py`, and let n(γ) = tr(1−P)γ per cell. **If the numbers in the four records are right**, then among the states with n(γ) ≤ n₀: (Theorem 1) a minimiser γ\* of the energy exists, with an interval for E(γ\*) and bounds of its distance from P; (Theorem 2) γ\* fills the lowest level of its own Kohn–Sham operator at every k, with at least the printed gap; (Theorem 3) γ\* is the only minimiser in this ball. The theorems are in [the note](lda-certificate.md).
- **Answer:** VERIFIED or UNKNOWN for each theorem, and with UNKNOWN the first test that failed. For the frame in the repository, all three VERIFIED: n₀ = 1.4e-6, n(γ\*) ≤ 3.190e-7, E(γ\*) in [−2.966485129848, −2.966485046052] Ry, gap ≥ 0.67521 Ry, mean of ‖γ\*−P‖² over the zone ≤ 6.380e-7. The only minimiser with n ≤ 2.2e-5 is the same state.
- **What it does not say:** Nothing about the ground state of the model. The result is local: a state outside the ball may have a lower energy. Nothing about real helium or about supercells. The energy leaves out the ion-ion energy and the finite G = 0 constant of the local pseudopotential. UNKNOWN does not say that there is no minimiser.
- **Program:** `experiments/lda_certificate/join.py`; [the result](../experiments/lda_certificate/README.md#the-join-theorems-1-to-3-for-this-frame-joinpy)
- **Our files:** `experiments/lda_certificate/join.py`, `experiments/lda_certificate/residual_bound.py`, `experiments/lda_certificate/cuberoot.py`, `experiments/lda_certificate/cuberoot_input.py`, `experiments/gaproute_bands/energy.py`, `experiments/gaproute_bands/taylor.py`, `experiments/gaproute/check.py`, `experiments/gaproute/core.py`, `experiments/gaproute/wedges.py`, `experiments/gaproute_projectors/bounds.py`
- **Can be loaded, not trusted:** `experiments/lda_certificate/residual.py`, `experiments/lda_modified_gap/study.py`, `experiments/band1/check.py`, `experiments/gaproute_general/floats.py`, `experiments/lda_modified_gap/inequality.py`, `experiments/rhf1/check.py`, `experiments/rhf1k/check.py`, `experiments/rhf1k/estimate3d.py`, `experiments/rhf1k/make.py`, `experiments/rhf3/check.py`, `experiments/rhf3/make.py`, `experiments/rhfblock/kpoint.py`, `experiments/rhflih/estimate.py`, `experiments/rhfnonlocal/estimate.py`, `experiments/rhfpsp/estimate.py`, `experiments/rhfpsp/kpoint.py`, `experiments/rhfscreen/estimate.py`, `src/chemcert/outward.py`; only by the function "lda" of the input file of the cube root, which this program never calls.
- **Outside packages:** `python-flint`, `numpy`
- **What else:** the four records of `margin.py`, `residual_bound.py` (`prove` and `omega`) and `ratio.py`. Their numbers are trusted as read and not computed again. `ratio.py` proves M = sup 2P(x,x)/ρ(x) ≤ 10.394, ρ ≥ 2.6825e-4 and max ρ^(1/3) ≤ 1.30681, if ε ≤ 1/10000; `margin.py` proves that and the join tests it. The join refuses records of different frames, densities or versions of the crystal's code, and margin or ratio records that do not say that they are proved.
- **Proof:** Theorems 1 to 3 of [lda-certificate.md](lda-certificate.md); the choice j = β and the tail of the lattice sums are at the top of `join.py`, the bound of M at the top of `ratio.py`. Every hypothesis has its place in [a table](../experiments/lda_certificate/README.md#every-hypothesis-and-its-place).
- **Read by:** the theorems went through [a blind attack](../experiments/lda_certificate/attack.md); `join.py` and `ratio.py` were read by us only.
- **Assumptions:** the statements of the note, the four records, python-flint, and two short arguments on paper: P is measurable in k and V is bounded. The assumptions of the programs that made the records come with them.
- **Not printed:** the assumptions about the arithmetic, and those of the programs that made the records.

### Ignition delay, boxes

- **Names in the code:** none; the program is the kind.
- **Meaning:** For the two files as printed, in an ideal constant-volume reactor from the given initial state, T stays below T0 + rise up to time a and is above it at time b. So the first time at which T reaches T0 + rise lies in [a, b].
- **Answer:** an interval with VERIFIED, or UNKNOWN. There is no REFUTED.
- **What it does not say:** It is about the model, not about the real gas.
- **Program:** `experiments/vign1/check.py`; [commands](validated-ignition.md#8-commands)
- **Our files:** `experiments/vign1/check.py`, `experiments/vign1/reactor.py`, `src/chemcert/__init__.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/outward.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/vign1/search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above. The search also uses the checker's own reactor model.
- **Proof:** [validated-ignition.md, section 2](validated-ignition.md#2-the-argument). That the matrix J in the program is the derivative of f is tested, not proven: [ignition-model.md, section 1.10](ignition-model.md#110-j-is-the-derivative-of-f).
- **Outputs:** the [records](../experiments/vign1/records/README.md) have none of this program alone. They have those of the two programs below, which use its reactor and its input lines.
- **Read by:** "read by us" for the argument; a reader of this checker alone is not recorded.
- **Assumptions:** the lines "Model:" and "Constants:", printed by the function `describe_inputs`: adiabatic, constant volume, ideal gas, mass action, the files exactly as printed.
- **Not printed:** a run that crosses a Tmid is refused ([section 1](validated-ignition.md#1-the-claim-and-what-it-assumes)). The program refuses a start at which the heat capacity of the gas is not positive, and it uses the temperature range of every declared species. The recorded run is older than these two checks; two tests do the same for our cases ([gaps G13 and G15](theorems-kinetics.md#gaps-found)).

### Ignition delay, moving frame

- **Names in the code:** none; the program is the kind.
- **Meaning:** The same claim as in the block above, proved in coordinates that follow the solution. This reaches methane with GRI-Mech 3.0. If the output says NOT THE WHOLE MECHANISM, the claim is about the file without the reactions that it lists; both checkers can do this.
- **Answer:** an interval with VERIFIED, or UNKNOWN. There is no REFUTED.
- **Program:** `experiments/vign1/check_frame.py`; [commands](validated-ignition.md#8-commands)
- **Our files:** `experiments/vign1/check_frame.py`, `experiments/vign1/check.py`, `experiments/vign1/reactor.py`, `src/chemcert/__init__.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/outward.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/vign1/certify.py`, `experiments/vign1/search.py`
- **Outside packages:** `python-flint`, `numpy`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above. The hole in the reader was found by an attack on this checker: a forged methane file passed.
- **Proof:** [validated-ignition.md, the same argument in a moving frame](validated-ignition.md#the-same-argument-in-a-moving-frame). That the matrix J in the program is the derivative of f is tested, not proven: [ignition-model.md, section 1.10](ignition-model.md#110-j-is-the-derivative-of-f).
- **Outputs:** the nine methane runs are in the [records](../experiments/vign1/records/README.md), with the hashes of the certificates and of the trusted files.
- **Read by:** us, and a language model of the same family that attacked it. It found no error in the mathematics and one hole, a file that changes between two readings, since repaired. The repairs after the fifth attack have been attacked by nobody else ([the attack](attack-moving-frame.md)). A language model of another family (gpt-6.3-astra) read the proof and the program too. On 1 January 2027 it ran the program on our hydrogen certificate for 1100 K: VERIFIED. It had no methane files ([the reading](theorems-kinetics.md#fifth-reading)).
- **Assumptions:** as in the block above, printed by the same function.
- **Not printed:** NumPy's doubles are trusted: bounds are rounded up with `nextafter`, which needs gradual underflow (no flush to zero). A run that crosses a Tmid is refused ([section 1](validated-ignition.md#1-the-claim-and-what-it-assumes)). The program refuses a start at which the heat capacity of the gas is not positive, and it uses the temperature range of every declared species. The recorded run is older than these two checks; two tests do the same for our cases ([gaps G13 and G15](theorems-kinetics.md#gaps-found)).

### Ignition delay, a family of mechanisms

- **Names in the code:** none; the program is the kind.
- **Meaning:** Take every mechanism whose directional rates are those of the printed one, each times a constant factor of its own in [1 − δ, 1 + δ]. Forward and backward are separate directions with separate factors, and the factors do not change in time. For each of these mechanisms, in the reactor and from the initial state of the block [boxes](#ignition-delay-boxes), the first time at which T reaches T0 + rise lies in [a, b], with the same a and b for all of them. δ is a number in the certificate, 0 ≤ δ < 1.
- **Answer:** an interval with VERIFIED, or UNKNOWN. There is no REFUTED. We have four certificates, all for hydrogen in air at 1100 K and 1 atm, with δ from 1e-10 to 4e-6 ([table](ignition-family.md#8-checked-certificates-for-hydrogen-enclosed)). For methane we have none ([why](ignition-family.md#9-methane-floats-no-certificate)).
- **What it does not say:** It is about the model, not about the real gas. Not covered are factors that depend on T or on the concentrations (a changed activation energy, exponent n or third-body efficiency, or only one of k_inf and k_0), other thermo data, and a change of R, at any δ. The other stated conventions stay as they are: standard pressure 1 atm, R in E/(RT), 1 cal = 4.184 J. The uncertainty of measured rate coefficients is percents to factors, far more than any δ we reached ([what δ covers](ignition-family.md#5-what-δ-covers)).
- **Program:** `experiments/vign1/check_family.py`; [commands](ignition-family.md#8-checked-certificates-for-hydrogen-enclosed)
- **Our files:** `experiments/vign1/check_family.py`, `experiments/vign1/family.py`, `experiments/vign1/check.py`, `experiments/vign1/reactor.py`, `src/chemcert/__init__.py`, `src/chemcert/balance_check.py`, `src/chemcert/check.py`, `src/chemcert/reader.py`, `src/chemcert/yaml_reader.py`, `src/chemcert/mechanism.py`, `src/chemcert/outward.py`, `src/chemcert/precision.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/vign1/search_family.py`, `experiments/vign1/search.py`
- **Outside packages:** `python-flint`, `ruamel.yaml` (only for YAML files)
- **Shared reader:** yes, see above. The search also uses the checker's own reactor model and its gross rates.
- **Proof:** [ignition-family.md, sections 2 to 4](ignition-family.md#2-elements-and-energy-stay-exact-proven), the component-wise certificate. It builds on [validated-ignition.md, section 2](validated-ignition.md#2-the-argument). That the matrix J in the program is the derivative of f is tested, not proven: [ignition-model.md, section 1.10](ignition-model.md#110-j-is-the-derivative-of-f).
- **Outputs:** the four hydrogen runs are in the [records](../experiments/vign1/records/README.md), with the hashes of the certificates and of the trusted files.
- **Read by:** us, and a language model of another family (gpt-6.3-astra, high effort), in clean rooms. In the first reading, on 31 December 2026, it saw the three ignition notes, this program with `family.py`, `check.py`, `check_frame.py`, `reactor.py`, `outward.py` and `source.py`, and our certificate for δ = 1e-6. It found both proofs (component-wise and moving frame) and the code correct and no way to a false interval, and it had five remarks on wording and output. All five are corrected. It had no python-flint and no mechanism files and did not run the production checker, so it verified no certificate. It repeated some conditions on that certificate in fractions, and tested the code on small made-up systems with replacements for python-flint and the missing modules. Two later readings had the corrected note and this program, as part of the ignition theorems ([fourth](theorems-kinetics.md#fourth-reading) and [fifth reading](theorems-kinetics.md#fifth-reading)). In the last one, on 1 January 2027, the model ran this program on our certificate for δ = 4e-6: VERIFIED. For the other three δ it built certificates of its own, and the program accepted them. Only we have read the changes after that. `check_frame.py` does not check δ: a VERIFIED of that program is for δ = 0 only. A language model's reading is not a proof check by a person, and no person outside the team has read the proof or the checker ([the reading](../experiments/vign1/blind/README.md#a-reading-of-the-family-proof-and-its-checker)).
- **Assumptions:** as in the block [boxes](#ignition-delay-boxes), but the files are as printed only up to the factors. The family and δ are printed with the verdict.
- **Not printed:** what δ does not cover. A run that crosses a Tmid is refused ([section 1](validated-ignition.md#1-the-claim-and-what-it-assumes)). The program refuses a start at which the heat capacity of the gas is not positive, and it uses the temperature range of every declared species. The recorded run is older than these two checks; two tests do the same for our cases ([gaps G13 and G15](theorems-kinetics.md#gaps-found)).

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

### Two lowest levels of H2+

- **Names in the code:** `h2plus-1`
- **Meaning:** For one electron and two fixed protons at distance R, without relativity and without the repulsion 1/R of the protons, the lowest even level and the lowest odd level lie in the intervals given.
- **Answer:** two intervals, each of which can be UNKNOWN. A certificate that is not of the right form is REFUSED. The program also prints two numbers that a lower bound for H2 may use.
- **What it does not say:** This program does not bound H2 itself; [the next one](#ground-state-of-h2-at-one-distance) does. The bounds are not bounds for the molecule in nature.
- **Program:** `src/chemcert/twoel/h2plus_check.py`; [how to run it](h2plus-exact.md)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/twoel/h2plus_check.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/twoel/h2plus_find.py`
- **Outside packages:** none
- **Proof:** [h2plus-exact.md, in the order of the code](h2plus-exact.md#proof-in-the-order-of-the-code).
- **Read by:** not recorded.
- **Assumptions:** the constant `ASSUMPTIONS`, printed by the program: fixed point nuclei, no relativity, Coulomb's law.

### Two lowest levels of HeH2+

- **Names in the code:** `heh2plus-1`
- **Meaning:** For one electron and two fixed nuclei of the charges and at the rational distance R of the certificate, without relativity and without the repulsion of the nuclei, the lowest level and the second level lie in the intervals given.
- **Answer:** two intervals, or UNKNOWN for both. A certificate that is not of the right form is REFUSED. The program also prints two numbers that a lower bound for two electrons may use: they are not above the first and the second min-max value, which need not be eigenvalues (spatial functions, not spin copies). We have one certificate, for charges 2 and 1 at R = 73/50 bohr.
- **What it does not say:** This program gives no useful interval for HeH+, which has two electrons: the first of the two numbers is a crude lower bound of its energy, and there is no upper bound. The intervals hold at one distance only. They are not bounds for the molecule in nature.
- **Program:** `src/chemcert/twoel/heh2plus_check.py`; [how to run it](heh2plus-exact.md)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/twoel/heh2plus_check.py`, `src/chemcert/twoel/h2plus_check.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/twoel/heh2plus_find.py`
- **Outside packages:** none
- **Proof:** [heh2plus-exact.md, in the order of the code](heh2plus-exact.md#proof-in-the-order-of-the-code-proven).
- **Read by:** a language model (gpt-6.3-astra, high effort), once, on 30 December 2026, in a clean room with only the proof, the program with the modules it imports, the certificate and the H2+ note. It found no error in the nine steps of the proof or in the bounds, but sentences that were wrong or too broad. It ran the checker; before opening it, it had computed N and H with its own code, and all six entries are equal exactly. Its own bound for B gave slightly sharper lower ends; with the checker's constant all six endpoints agree. It did not see the tests or the search. The corrections after it were reviewed only by us. No person outside the team has read it ([limits](heh2plus-exact.md#limits)).
- **Assumptions:** the constant `ASSUMPTIONS`, printed by the program: fixed point nuclei, no relativity, Coulomb's law.

### Ground state of H2 at one distance

- **Names in the code:** `h2-1`, `h2-2`
- **Meaning:** For two electrons and two fixed protons at the rational distance R of the certificate, without relativity, the lowest energy lies in the interval given. The repulsion 1/R of the protons is included.
- **Answer:** an interval, with PROVEN or UNKNOWN. A certificate that is not of the right form is REFUSED. For R = 7/5 bohr the interval we quote, −1.174517191 to −1.174475425 hartree, comes from `h2-depth-R1.4.json`, in the format h2-2 with s = 1. An earlier certificate in h2-1, `h2-R1.4.json`, gives a wider one. In h2-2 the repulsion may be s/r12 with 0 < s ≤ 1; for s < 1 the answer is a lower bound only. We have fifteen certificates in h2-2, four of them with s < 1, for [the well depth](#well-depth-of-h2).
- **What it does not say:** The interval holds at one distance only. So it gives no dissociation energy and no reaction energy, and it does not say at which distance the energy is lowest. For s < 1 the energy of the vector is no upper bound. It is not a bound for the molecule in nature.
- **Program:** `src/chemcert/twoel/h2_check.py`; [how to run it](../experiments/twoel/README.md)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/twoel/h2_check.py`, `src/chemcert/twoel/h2plus_check.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/twoel/h2_find.py`, `experiments/twoel/h2_vectors.py`, `experiments/twoel/h2plus_find.py`, `experiments/h2_depth/find.py`
- **Outside packages:** `python-flint`
- **Proof:** [h2-exact.md, in the order of the code](h2-exact.md). It uses the proof of Neumann's series in [h2-integrals.md](h2-integrals.md#2-reduction-to-one-dimensional-integrals), the weighted bound in [two-electron-scoping.md](two-electron-scoping.md) (section 2) and the H2+ bounds in [h2plus-exact.md](h2plus-exact.md). For s < 1: P5 in [h2-well-depth.md](h2-well-depth.md#1-proofs).
- **Read by:** for the certificate that we quote (138 functions), us, and its numbers were computed again by a language model (gpt-6.3-astra, high effort, 30 December 2026) in a clean room, with its own programs and without our values: norm, energy, residual, the two constants from H2+ and the bound ([comparison](../experiments/h2_vectors_blind/README.md)). It was given the formula for the lower bound, and did not see the program or the proof. For the earlier certificate in h2-1 (78 functions), us and a language model that saw only the files it was given: the checker, the certificate and the notes. It found the interval justified. It redid the calculation with the 78 terms, with its own radial integration, and obtained both printed endpoints; the angular identity (Neumann's series) it shares with us. It could not run `h2_check.py`, because python-flint was missing there. So it did not check FLINT, the widths of the balls or the tests. We did not rerun its numbers. It did not see the format h2-2. A later reader did, for [the well depth](#well-depth-of-h2): it recomputed the bounds of two certificates in h2-2, one with s = 1 and one with s < 1.
- **Assumptions:** the lines "Assumptions:", printed when the answer is PROVEN: two protons as fixed points, Coulomb forces, no relativity, no radiation; the proofs and the programs, python-flint included, are correct.
- **Not printed:** the textbook theorems that the proof uses (self-adjointness, min-max, positivity of the ground state, the spectral theorem; [section 8](h2-exact.md#8-what-is-trusted)).

### Well depth of H2

- **Names in the code:** `h2-depth-1`
- **Meaning:** For two electrons and two protons held fixed, without relativity, let E₀(R) be the lowest energy at distance R, 1/R included. The well depth D_e = −1 − inf E₀(R), over all R > 0, lies in the interval given. There is an R at which E₀(R) is lowest, and a second interval contains every such R.
- **Answer:** an interval, with PROVEN or UNKNOWN. A list or a certificate that is not of the right form is REFUSED. We have one list: 0.174473699 ≤ D_e ≤ 0.174564753 hartree, and 1.3867 ≤ R ≤ 1.4150 bohr. If the bounds for all smaller or all larger R do not suffice for the second one, the report says so and gives only the first.
- **What it does not say:** This is not the dissociation energy D_0, which contains the zero-point motion of the nuclei, and not a measured number. The interval for R does not say that the energy is lowest at only one R, and it is no statement on a measured bond length. The single R that the program prints is where its own lower bound is lowest.
- **Program:** `src/chemcert/twoel/h2_depth_check.py`; [how to run it](h2-well-depth.md)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/twoel/h2_depth_check.py`, `src/chemcert/twoel/h2_check.py`, `src/chemcert/twoel/h2plus_check.py`, `src/chemcert/twoel/he_check.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/h2_depth/find.py`, `experiments/h2_depth/cost.py`, `experiments/h2_depth/scan.py`, `experiments/h2_depth/ion.py`, `experiments/twoel/h2plus_find.py`, `experiments/twoel/h2_find.py`, `experiments/twoel/he_find.py`
- **Outside packages:** `python-flint`
- **Proof:** P1 to P8 in [h2-well-depth.md](h2-well-depth.md#1-proofs), with those of [H2 at one distance](#ground-state-of-h2-at-one-distance), [H2+](#two-lowest-levels-of-h2) and [the helium atom](#ground-state-of-a-two-electron-atom). For the interval for R: B1 to B3 in [h2-bond-length.md](h2-bond-length.md#1-proof).
- **Read by:** *The interval for R:* a language model of another family (gpt-6.3-astra, high effort), once, on 30 December 2026, in a clean room, with the note, an earlier version of the well-depth note and the program. It tried to refute the interval, with its own derivation of the main step (our proof was in its folder), its own program and 12,000 random curves, and the interval stood. It found sentences that were false or said too much, among them that nothing shorter follows, which was false for the ends with six decimals; they are corrected, and only we have read the corrections. It did not check the certificates, the bounds they give, the whole checker, our tests or the prior art ([top of the note](h2-bond-length.md)). *The well depth:* the same model, twice, on the same day, each time in a clean room. The first reader had only an earlier version of the note with the same proofs, the three notes it relies on and the chord formula as code (`chords.py`, not the checker). It read P0 to P8 and found no error, but conditions that were not stated; they are now. It did not check all the integrals of the other notes, and did not prove the H2+ values at the new distances. The second reader had the four checkers, the certificates and the notes, but not `h2-integrals.md`. It ran the checker on our first list, with 16 distances, got the same interval as we did (up to 0.174763064) and found no false bound. The certificates at R = 1.375, 1.425 and 1.5 were added later; neither reader had them. The same model later computed the bounds at these three and at 1.4 again, in another clean room and without our values, and got ours. Then it computed the nine others that nobody had compared (gpt-6.3-astra, high effort, 30 December 2026, in another clean room, without our values): its estimates lie inside our enclosures, and no bound of it is below ours. At R = 0.9 our τ is wide, so a small error there would not show ([section 6](h2-well-depth.md#6-tests-and-limits)). The second reader recomputed two of the twelve bounds with two electrons, the H2+ levels at four distances, all chords and both ends with its own code; its values for H2 and H2+ are numerical estimates, not proofs. It found one flaw: a file named for two kinds of bound was opened twice, so after an exchange in between one name could be credited with bounds that no single file proves. That is repaired, and so are sentences that said too much. It did not check the other H2 vectors, helium, FLINT, the full expansion of 1/r12 or our tests with seeded errors. The corrections after both readings were reviewed only by us. No person outside the team has read the proofs or the program ([top of the note](h2-well-depth.md)). Apart from these readings, the same model derived the statements again without seeing our proofs, programs or numbers, and computed its own interval, 0.174473950949 to 0.174699245288. All its bounds and ours are in the right order where both have them. It was given the statements, so the idea is not independent, and it did not read this program ([section 7](h2-well-depth.md#7-an-independent-derivation)). A Claude model (claude-opus-5-6, medium effort), in a clean room, then read those independent programs, not ours, and tried to refute their interval. It found no error.
- **Assumptions:** the lines "Assumptions:", printed when the answer is PROVEN: two electrons, two protons as fixed points, Coulomb forces, no relativity, no radiation; the proofs and the programs, python-flint included, are correct.
- **Not printed:** the textbook theorems that the proofs use (self-adjointness, min-max, the spectral theorem, positivity of the ground state).

### Ground state of HeH+ at one distance, and He + H+ -> HeH+

- **Names in the code:** `hehp-1`
- **Meaning:** For two electrons and two fixed nuclei of the charges and at the rational distance R of the certificate, without relativity, the lowest energy lies in the interval given. The repulsion of the nuclei is included. With a certificate for the two-electron atom of the first charge, the energy of the molecule minus that of the atom lies in a second interval.
- **Answer:** an interval, or two, with PROVEN or UNKNOWN. If one of two cannot be proven, neither is given. A certificate that is not of the right form is REFUSED. We have one certificate, for charges 2 and 1 at R = 73/50 bohr.
- **What it does not say:** The second interval is not the measured proton affinity of helium: it holds at one distance, without zero-point energy and without motion of the nuclei. The program does not say at which distance the energy is lowest. UNKNOWN speaks about the vectors and the method, not about the molecule.
- **Program:** `src/chemcert/twoel/hehp_check.py`; [how to run it](hehp-exact.md)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/twoel/hehp_check.py`, `src/chemcert/twoel/h2_check.py`, `src/chemcert/twoel/h2plus_check.py`, `src/chemcert/twoel/heh2plus_check.py`, `src/chemcert/twoel/he_check.py`, `src/chemcert/source.py`
- **Search, not trusted:** `experiments/twoel/hehp_find.py`, `experiments/twoel/heh2plus_find.py`, `experiments/twoel/he_find.py`
- **Outside packages:** `python-flint`
- **Proof:** [hehp-exact.md](hehp-exact.md), which states what differs from [h2-exact.md](h2-exact.md). It uses the weighted bound in [two-electron-scoping.md](two-electron-scoping.md) (section 2), the one-electron bounds in [heh2plus-exact.md](heh2plus-exact.md) and, for the atom, [two-electron-helium.md](two-electron-helium.md).
- **Read by:** a language model (gpt-6.3-astra, high effort), once, on 30 December 2026, in a clean room with the notes, the program with its imports and the certificates. It found no false interval, but a few sentences that were wrong or too strong. Before opening the program it wrote its own quadrature in C++ from Cartesian gradients. For the 416 functions this gives E = −2.97870419657465 and τ = 5.48130753643e-5, against 5.48130738975e-5 from the checker (2.7e-8 relative; the accuracy is empirical, from comparing orders 32, 40 and 48). Two small vectors with odd terms times r12 and r12³ agree to 2.8e-8 in τ as well. Its program is not in the repo, and we did not rerun it. We had not given it [h2-integrals.md](h2-integrals.md), so it derived the factor of Neumann's series again and found the same. It did not see the tests or the search, and did not audit FLINT, He or H2 independently. The corrections after it were reviewed only by us. No person outside the team has read it ([limits](hehp-exact.md#7-what-a-wrong-checker-could-still-pass-and-limits)).
- **Assumptions:** the lines "Assumptions:", printed when the answer is PROVEN: two electrons, nuclei as fixed points, Coulomb forces, no relativity, no radiation; the proofs and the programs, python-flint included, are correct.
- **Not printed:** the textbook theorems that the proof uses (self-adjointness, min-max, positivity of the ground state, the spectral theorem).

### An energy of He, Li+, H2 or HeH+ stated by someone else

- **Names in the code:** `He`, `Li+`, `H2`, `HeH+`
- **Meaning:** The exact energy without relativity and with fixed point nuclei lies within the stated tolerance of the stated number. It is the total energy of He, Li+, H2 at R = 7/5 bohr or HeH+ at R = 73/50 bohr, or the energy of two hydrogen atoms minus that of H2 at its R, or the energy of HeH+ at its R minus that of He.
- **Answer:** VERIFIED (our interval lies inside the claimed range), REFUTED (the two are disjoint) or UNKNOWN. A claim about another system, distance or model gets no verdict.
- **What it does not say:** An error smaller than our interval can pass; the interval is 0.042 mHa wide for H2, 0.30 mHa for HeH+ and 0.33 mHa for the reaction. REFUTED does not mean that a program has a bug. The energy at 7/5 bohr is not the dissociation energy D_e or D_0, the reaction energy at 73/50 bohr is not the proton affinity of helium, and none of these is a measured energy ([limits](molecule-claims.md#limits)).
- **Program:** `src/chemcert/molecule_claim.py`; [how to run it](molecule-claims.md#example)
- **Our files:** `src/chemcert/__init__.py`, `src/chemcert/claim.py`, `src/chemcert/molecule_claim.py`, `src/chemcert/outward.py`, `src/chemcert/source.py`, `src/chemcert/twoel/he_check.py`, `src/chemcert/twoel/h2_check.py`, `src/chemcert/twoel/h2plus_check.py`, `src/chemcert/twoel/heh2plus_check.py`, `src/chemcert/twoel/hehp_check.py`
- **Outside packages:** `python-flint`
- **What else:** nothing stored is believed. The interval is recomputed from the certificate in every run. All five checkers are loaded for every claim, but only those that the report names decide it. The reaction needs two certificates, for HeH+ and for He.
- **Proof:** that of [the two-electron atom](#ground-state-of-a-two-electron-atom), of [H2](#ground-state-of-h2-at-one-distance) or of [HeH+ and the reaction](#ground-state-of-heh-at-one-distance-and-he--h---heh). The step to the binding energy is in [molecule-claims.md](molecule-claims.md#the-claim-file).
- **Read by:** as in those three blocks. The step to the binding energy: only us.
- **Assumptions:** printed with every verdict: those of the block concerned; for a claim in eV that 1 Ha = 27.211386245981 eV; for a binding energy that one hydrogen atom has exactly −1/2 Ha in this model, a textbook result that we do not prove.
- **Not printed:** the textbook theorems that the proofs use.

## Programs that look like a checker and are not one

The test finds checkers by their name, by a first line that begins with "Check" or "Prove", and by the words (VERIFIED, PROVED and the like) that they print, return, assign to a variable, pass as a keyword or store in a dict. The programs below match and decide nothing themselves:

- `src/chemcert/__main__.py`: the command line of the search; it prints the verdicts that it wrote into the certificates.
- `src/chemcert/balance.py`: the same for detailed balance.
- `src/chemcert/search.py`: the search that `src/chemcert/__main__.py` calls; it writes a verdict into each certificate and has `chemcert.check` test it before the certificate is returned.
- `experiments/survey1/lookup.py`: prints the lines of the files behind a finding, in floats.
- `experiments/vign1/forged_cantera.py`: compares our reader with Cantera's on forged files.
- `experiments/vign1/recheck_methane.py`: starts `check_frame.py` or `check_family.py` on recorded ignition certificates, one after another, and compares each output with its record; the verdicts are those of these two checkers.
- `experiments/survey1/recompute/manual_checks.py`: another model's check, in floats, of two rows of its own recomputation.
- `experiments/h2_independent/chord_check.py`: a reader's check, in fractions, of the chords of the independent derivation, from printed bounds that it takes as given.
- `experiments/argon_blind/programs/checks.py`: another model's program; it prints, in floats, the Fourier transforms of the argon pseudopotential by formula and by quadrature, and one energy on a small basis with and without symmetry, side by side.
- `experiments/fcchcp_blind/checkgap.py`: another model's program; for each crystal it prints, in floats, the smallest eigenvalue of its band-gap comparison matrix over the k-points of three meshes, without subtracting the loss between the points.
- `experiments/fcchcp_blind/checks.py`: another model's program; it prints, in floats, the energy of a simple state by two routes, Ewald sums for several splittings, and one fcc energy in two cells, side by side.
- `src/chemcert/claim.py`: the parts that `energy_claim.py` and `molecule_claim.py` share: reading a claim file, units, and the comparison of two intervals. It has no command line. The claims are in the blocks of those two programs, where this file is listed as trusted.
- `src/chemcert/collision_total.py`: the search behind `python -m chemcert collision --total`; it writes the verdicts into the certificate, and `chemcert.collision_total_check` decides.
- `experiments/survey1/table.py`: makes the tables of the survey and counts the verdicts that are recorded in the results.
- `experiments/survey1/compare_falloff.py`: counts the recorded verdicts of the survey and compares them with the floats of `falloff.py`.
- `experiments/vign1/attack_neighbours.py`: an attack on `check_frame.py`; it runs that checker on certificates whose problem was changed and prints whether it accepted them.
- `experiments/twoel_methods/compare.py`: compares printed energies of common methods with intervals that the checkers of `chemcert.twoel` have proved, and writes tables; its V, R and U are about the error of a method and take the intervals as given.
- `experiments/hehp_methods/judge.py`: the same for HeH+ and its reaction.
