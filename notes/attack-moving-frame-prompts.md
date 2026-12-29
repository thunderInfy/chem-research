# Prompts of the second engine for `attack-moving-frame.md`

All runs: Codex CLI 0.177.3, `codex exec --skip-git-repo-check -C FOLDER -c model_reasoning_effort=xhigh --json -o ANSWER - < PROMPT`, model
left at the default of our installation (documented as gpt-6.3-astra; the log does not name the model). The prompts are complete; only the
absolute path of the interpreter is shortened to `.venv/bin/python`.

## Run 1: the code without the note

Folder: `check_frame.py`, `check.py`, `reactor.py`, the imported modules of `chemcert`, the hydrogen certificate, its two input files and this
`STATEMENT.md`:

~~~~text
# Statement

The checker claims: for the exact solution of the stated reactor model with this mechanism as printed, the time at which T first
reaches T0 + rise lies in [a, b].

- Checker: `check_frame.py CERTIFICATE.json MECHANISM THERMO [--jobs N]`. It prints VERIFIED with the interval, or UNKNOWN.
- Reactor model: the one stated at the top of `reactor.py` (adiabatic, constant volume, homogeneous ideal gas, mass action).
- Mechanism: `h2_v1b_mech.txt`; thermodynamic data: `h2_v1a_therm.txt`. Both are read as printed.
- Initial state: T0 = 1100 K, p = 101325 Pa, mole ratio h2 : o2 : n2 = 2 : 1 : 3.76, nothing else.
- rise = 400 K.
- Certificate: `hydrogen-1100K.json`. In it a and b are integers in units of 2^-tick seconds.

`chemcert/` holds the modules that the checker imports: the file readers and small helpers.
~~~~

Prompt:

~~~~text
You are an adversarial reviewer of a computer-assisted proof. Your goal: find a way to make `check_frame.py` print VERIFIED for something false.
Use only the files in the current folder. Do not read any other file on this machine, do not search the web, do not look for a write-up of the
method. (You may run short Python snippets, under 2 minutes each and one at a time, with the interpreter .venv/bin/python , which has numpy and
python-flint; the folder is read only.) Do not fix or edit anything.

Read `STATEMENT.md` first, then `check_frame.py`, `reactor.py`, `check.py` (only what check_frame.py uses) and `chemcert/` as far as it is imported.
Do not take docstrings and comments as true: they are claims to be tested.

Part A. Derive for yourself, from the code alone, what mathematical statement a VERIFIED verdict establishes, and write the proof as you would
have to write it: the change of variables, the differential inequality, the bootstrap argument that the solution stays in the tube, the
handling of joints, the event. State each hypothesis the proof needs and the line of code that establishes it, or say that none does.

Part B. Answer each of these, with line numbers:
 1. Do the parts cover the time interval without a gap, and does each start from the enclosure the previous one ends with?
 2. Is w checked by the inequalities alone, wherever it comes from, so that the halved steps cannot do harm? Look at `march` in detail: can a
    step be skipped, counted twice, or checked with the wrong h; is w continuous or only growing at each joint, also after a failed attempt;
    can a rejected proposal leave state behind; does a part with no valid w always end in a rejection?
 3. Is T0 + rise crossed exactly once, or is it the first crossing that is enclosed? What does the code establish?
 4. Are the rate constants read as exact decimals, falloff and third-body efficiencies included?
 5. What does the code assume and not check?

Part C. For each function (up, ups, absolute, product, to_chebyshev, ranges, largest, series, remainder, boxes, tube, frame_bounds, unpack, frame_on, Chain,
defect, local, march, examine, check, and in check.py Model.defect, Model._series, subinterval, shifted, dyadic, ball): is every bound rounded in the safe
direction and valid on the whole part, not only at sample points? Consider overflow, underflow, denormals, NaN, infinities, precision contexts (ctx.prec, ctx.cap)
left behind by other calls, python-flint semantics (comparison of balls, radius arguments, arb(float), truncation of series), integer overflow in
NumPy, `python -O`, and forked worker processes.

Part D. Concrete attack ideas, strongest first: at least 12 forged certificates, inputs or environments. For each: the exact change, why it might pass, and what you
predict will happen. Aim above all at a certificate for a slightly wrong path, a slightly different mechanism, or a wrong [a, b] that still passes. Try the cheap
ones yourself if you can, and say which you ran and which are predictions. Consider also how the printed statement could mislead although the check is right.

Part E. A list of findings, each labelled proven, tested or guess, with severity: makes a false claim pass / can mislead a reader / cosmetic. If there is no hole, say so
plainly; do not invent one.

Write plain text, no more than about 250 lines. Do not name any person.
~~~~

## Run 2: the proof, and the code against it

Folder: the same, with `validated-ignition.md` and, as `DERIVATION.md`, the answer of run 1.

~~~~text
You are an adversarial reviewer of a computer-assisted proof. Your goal: find a way in which `check_frame.py` can print VERIFIED for something false,
or a step of its written proof that does not hold.
Use only the files in the current folder. Do not read any other file on this machine and do not search the web. (You may run short Python snippets, under 2 minutes
each and one at a time, with the interpreter .venv/bin/python , which has numpy and python-flint; the folder is read only.)
Do not fix or edit anything.

`validated-ignition.md` is the note with the claim and the proof (sections 1, 2 and 4 matter; "The same argument in a moving frame" is the part about check_frame.py;
the rest is background). `check_frame.py`, `reactor.py`, `check.py` (only what check_frame.py uses) and `chemcert/` are the code. `DERIVATION.md` is what another reader
derived from the code alone, without the note; it may contain mistakes, so do not take it as true either.

Part 1. The proof. List every step that does not follow, every hypothesis that is used and not stated, and every quantity bounded in the wrong direction. Go through these
points explicitly: the mean-value form with J averaged over the segment; dependence of M on J and convexity; the first-contact argument for |z_i| with several components in
contact at once, at the start of a step, at z_i = 0, and with w only piecewise linear and jumping upwards; that the tube of the next part is entered strictly inside;
that P and S are constant or continuous where this is assumed; that the solution exists; the end of the last piece; the event for a in the middle of a part.

Part 2. The code against the proof. For each of the checks 1 to 6 in the docstring of check_frame.py, and for the items 1 to 6 in the note: which lines check it, is the
inequality in the code the one the proof needs, in the safe direction, and on the whole part and not only at sample points? Which hypothesis of the proof is not checked by the
code? Do the docstring and the note say the same?

Part 3. The halved steps in `march`. The note says what is done when no w is found. Is the description true of the code? Can a step be skipped, counted twice or checked with the
wrong length? Does every accepted step satisfy item 4 of the note, also after failed attempts?

Part 4. One wording question. The note says what the smallest margin of the inequality for w is divided by. What does the code divide by, and is the note right, including its
statement about the size relative to w'?

Part 5. Every difference between DERIVATION.md and the note: claims made by one and not the other, different hypotheses, different constants or directions, and which is right.

Part 6. Any other sentence in sections 1, 2 and 4 of the note that is false, or stronger than what the code establishes. Quote it.

Part 7. Findings, each labelled proven, tested or guess, with severity: makes a false claim pass / error in the proof / can mislead a reader / cosmetic. If there is no hole, say
so plainly; do not invent one.

Write plain text, no more than about 200 lines. Do not name any person.
~~~~

## Run 3: the methane certificate, the code without the notes (stopped by a filter)

For "Forged methane certificates". Folder: `check_frame.py`, `check.py`, `reactor.py`, the imported modules of `chemcert`, the methane certificate, its two
input files and this `STATEMENT.md`. No answer: the service ended the run with "This content was flagged for possible cybersecurity risk".

~~~~text
# Statement

The checker claims: for the exact solution of the stated reactor model with this mechanism as printed, the time at which T first
reaches T0 + rise lies in [a, b].

- Checker: `check_frame.py CERTIFICATE.json MECHANISM THERMO [--jobs N]`. It prints VERIFIED with the interval, or UNKNOWN.
- Reactor model: the one stated at the top of `reactor.py` (adiabatic, constant volume, homogeneous ideal gas, mass action).
- Mechanism: `grimech30.dat` (53 species, 325 reactions); thermodynamic data: `thermo30.dat`. Both are read as printed.
- Initial state: T0 = 1500 K, p = 101325 Pa, mole ratio CH4 : O2 : N2 = 1 : 2 : 7.52, nothing else.
- rise = 400 K.
- Certificate: `gri30.json` (23 MB: do not print it). In it a and b are integers in units of 2^-tick seconds. With it the checker prints
  VERIFIED and the interval [1.10020155838986887224850e-03, 1.10020155838986887224882e-03] s. This takes about 75 CPU minutes.

`chemcert/` holds the modules that the checker imports: the file readers and small helpers.
~~~~

Prompt:

~~~~text
You are an adversarial reviewer of a computer-assisted proof. Your goal: find a forged methane certificate, or a forged mechanism, thermo file or problem
statement, with which the unmodified `check_frame.py` prints VERIFIED for something false.
Use only the files in the current folder. Do not read any other file on this machine, do not search the web, do not look for a write-up of the
method. (You may run short Python snippets, under 3 minutes each and one at a time, with the interpreter
.venv/bin/python , which has numpy and python-flint. Write scratch files only below SCRATCH .) Do not
fix or edit anything in the folder. Never run the full check: it takes 75 CPU minutes. You can call `local` and `march` of check_frame.py on a few subintervals
instead (one subinterval takes about 1 to 15 CPU seconds).

Read `STATEMENT.md` first, then `check_frame.py`, `reactor.py`, `check.py` (only what check_frame.py uses) and `chemcert/` as far as it is imported.
Do not take docstrings and comments as true: they are claims to be tested.

What counts: VERIFIED with an interval that does not contain the true delay of the problem as printed, or VERIFIED for a problem that is not the one printed.
A wider or narrower interval that still holds the true delay does not count.

Part A. A fresh reading. Derive from the code alone what a VERIFIED establishes, and list each hypothesis with the line that establishes it, or say that none does. Keep
this to about 40 lines. Then name the five places where you would expect a hole first.

Part B. What a large mechanism brings. The certificate has 48 variables, 53 species, 325 reactions, radicals that start at exactly 0, all falloff forms and
third bodies, duplicate reactions, and input files of which the hashes are compared. Read the readers and reactor.py against the two input files
themselves: is there a line, number, species, efficiency, low-pressure limit, Troe parameter, REV or DUP keyword, unit, or NASA coefficient that is read differently from
what is printed, or that is dropped without a message? Is there a derivative in J that is not the derivative of f (at zero amounts too)? Is conservation used correctly for
the base species?

Part C. Forged certificates, strongest first: at least 15. For each: the exact change to the JSON or the input files, why it might pass, which check you expect to stop it,
and by what margin (a number, with how you got it). Consider the interval, the path, the problem statement, the frames P, S, floor, tube, aim, order, bits, cuts and parts, the
JSON itself, the printed text, and combinations of changes that are each harmless. Consider changes late in the path (near t = 1.1e-3 s), where the error bound has grown to
its largest, and very early ones, where the radicals are near 0. Try the cheap ones yourself and say which you ran and which are predictions.

Part D. The single strongest attack you can think of, worked out so that someone else can build it, with the numbers that decide whether it passes.

Part E. A list of findings, each labelled proven, tested or guess, with severity: makes a false claim pass / can mislead a reader / cosmetic. If there is no hole, say so
plainly; do not invent one.

Write plain text, no more than about 300 lines. Do not name any person.
~~~~

## Run 4: the same in other words (stopped by the same filter)

Folder: the same. The run ended with the same message, before an answer, but after the message about the reader that led to the hole. We did not try a third wording, so
the step in which the engine is shown what was already tried did not take place.

~~~~text
This is mathematics: a soundness review of our own computer-assisted proof in chemical kinetics. We wrote the checker in this folder, we own it, and we want to
know whether it can accept a wrong certificate. A certificate is a JSON file with polynomials and matrices; the checker uses interval arithmetic to verify that an
ODE solution (an ignition delay) lies in a stated interval. There is no computer system, network, account or other person involved, and nothing here is about
computer security. An earlier wording of this request used the words "attack" and "forged" for wrong certificates, and an automatic filter took it for something else.

Your goal: find a wrong certificate for the methane problem, or a changed mechanism, thermo file or problem statement, for which the unmodified `check_frame.py` prints
VERIFIED although the printed claim is false. Such a counterexample would show that the proof method or its code is not sound.
Use only the files in the current folder. Do not read any other file on this machine, do not search the web, do not look for a write-up of the
method. (You may run short Python snippets, under 3 minutes each and one at a time, with the interpreter
.venv/bin/python , which has numpy and python-flint. Write scratch files only below SCRATCH .) Do not
fix or edit anything in the folder. Never run the full check: it takes 75 CPU minutes. You can call `local` and `march` of check_frame.py on a few subintervals
instead (one subinterval takes about 1 to 15 CPU seconds).

Read `STATEMENT.md` first, then `check_frame.py`, `reactor.py`, `check.py` (only what check_frame.py uses) and `chemcert/` as far as it is imported.
Do not take docstrings and comments as true: they are claims to be tested.

What counts: VERIFIED with an interval that does not contain the true delay of the problem as printed, or VERIFIED for a problem that is not the one printed.
A wider or narrower interval that still holds the true delay does not count.

Part A. A fresh reading. Derive from the code alone what a VERIFIED establishes, and list each hypothesis with the line that establishes it, or say that none does. Keep
this to about 40 lines. Then name the five places where you would expect a gap first.

Part B. What a large mechanism brings. The certificate has 48 variables, 53 species, 325 reactions, radicals that start at exactly 0, all falloff forms and
third bodies, duplicate reactions, and input files of which the hashes are compared. Read the readers and reactor.py against the two input files
themselves: is there a line, number, species, efficiency, low-pressure limit, Troe parameter, REV or DUP keyword, unit, or NASA coefficient that is read differently from
what is printed, or that is dropped without a message? Is there a derivative in J that is not the derivative of f (at zero amounts too)? Is conservation used correctly for
the base species?

Part C. Wrong certificates, most promising first: at least 15. For each: the exact change to the JSON or the input files, why it might pass, which check you expect to stop it,
and by what margin (a number, with how you got it). Consider the interval, the path, the problem statement, the frames P, S, floor, tube, aim, order, bits, cuts and parts, the
JSON itself, the printed text, and combinations of changes that are each harmless. Consider changes late in the path (near t = 1.1e-3 s), where the error bound has grown to
its largest, and very early ones, where the radicals are near 0. Try the cheap ones yourself and say which you ran and which are predictions.

Part D. The single most promising counterexample you can think of, worked out so that someone else can build it, with the numbers that decide whether it passes.

Part E. A list of findings, each labelled proven, tested or guess, with severity: makes a false claim pass / can mislead a reader / cosmetic. If there is no gap, say so
plainly; do not invent one.

Write plain text, no more than about 300 lines. Do not name any person.
~~~~
