# The first argument in Lean: the well depth of H2

`lean/` proves in Lean 4 the short steps of [`h2-well-depth.md`](h2-well-depth.md), section 1: P1 (concavity), P2 (chords), P5 (Temple's bound with a weaker repulsion) and P8 (the whole half line). **The well depth itself is not proved in Lean.** The Hamiltonian of H2 does not occur: the bounds at the distances and at the two ends are hypotheses. They come from the Python checkers and from proofs on paper.

## What is proved

E stands for E₀(R); names are in the namespace `H2Depth`. No `sorry`, no `native_decide`, no axiom of our own: for all twelve theorems listed in `lean/H2Depth.lean` the build prints `propext`, `Classical.choice`, `Quot.sound`, the axioms of Lean itself.

| step | theorem | statement | difference from the note |
|---|---|---|---|
| P1 | `concaveOn_iInf_affine`, `concaveOn_sq_mul_energy` | inf (t + Rv) over any nonempty family of real pairs (t, v) is concave on (0, ∞) if finite at every R > 0. So R² E(R) is concave for E(R) = inf (t/R² + v/R) | In the note the family is t = ⟨φ,Tφ⟩, v = ⟨φ,Vφ⟩ over unit φ in H¹. That E₀ has this form (unitary scaling) and is finite is not in Lean |
| P2 | `chord_le`, `chordMin_isLeast` | If R² E(R) is concave, L₁ ≤ E(R₁), L₂ ≤ E(R₂), 0 < R₁ < R₂, then E(R) ≥ A/R² + B/R on [R₁, R₂]. The note's rule gives the least value of the right side there, in both cases | None. The estimate of the loss is left out |
| P8 | `lower_bound_of_table` | R² E(R) concave, E ≥ the 18 numbers of the table in section 2, E ≥ −0.729846537 on (0, 0.46], E ≥ −1.171906897 on [33, ∞) ⇒ **E(R) ≥ −1.174763064 for every R > 0** | The printed 9 digits suffice; the Python checker uses longer fractions |
| P8 | `lower_bound_of_energy` | The same for E = inf (t/R² + v/R), concavity now proved, from 16 points and the inequalities E ≥ −2.903759580 + 1/R (P3) and E ≥ −1 − 5/R − 9π²/(4R²) (P7). The two end numbers are derived, with Mathlib's bound for π | P3 and P7 are hypotheses |
| end | `depth_le` | then −1 − inf E ≤ 0.174763064 | The lower end, 0.174473699, is not treated |

The table's arithmetic is in exact fractions, done by the kernel (`table_chordsAbove`, `decide +kernel`). `table_sharp`: −1.174763063 fails, so these chords give no better number with 9 digits. `tests/test_lean_table.py` compares the table in Lean with the note's: equal.

**P5, `temple_weaker_repulsion`.** V is a real inner product space, h and w symmetric bilinear forms on it, w ≥ 0, 0 < s ≤ 1, τ ≥ 0. Let h(x,x) ≥ e₀|x|² on V and h(x,x) ≥ ρ|x|² on the kernel of one linear functional; u a unit vector, E = h(u,u) + s w(u,u), e₀ < E < ρ; and (h(u,x) + s w(u,x) − E⟨u,x⟩)² ≤ τ w(x,x) for all x. Then for every unit vector x

    h(x,x) + w(x,x) ≥ e₀ + a²(ν−a)/(a(ν−a) + ντ/s),    a = E − e₀, ν = ρ − e₀.

The task was the bounded or finite-dimensional case; this is more general, as V need not be complete and nothing is assumed bounded. Differences from the note:
- *Another proof.* It looks only at the plane through u and x: no spectral theorem, no inverse, and no eigenvalue is needed or shown to exist.
- Real functions only. The condition on the second min-max value becomes one on the kernel of a functional; the note's version (at most one dimension below ρ) implies it, on paper.
- τ enters by the inequality above, which follows from τ = ∫ r₁₂ |(H_s − E)u|² by Cauchy-Schwarz, on paper.
- The conclusion is about unit vectors of V. That it bounds inf spec H for V = H¹ ∩ S needs P0 and P4, on paper.

**The hypotheses can be met.** `example_hypotheses`: t = a², v = 1 − 2a, a real, gives E = 1/R − 1 and satisfies those of `lower_bound_of_energy`. It is not H2 and only shows that they are consistent. `temple_example`: a case of P5 in the plane, with a nonzero residual.

**Still taken on trust:** the Hamiltonian, H¹ and P0; the scaling in P1; P3, P4, P6, P7; the energies of H2+ and the count of levels behind ρ; the helium bound; all integrals, so the 16 bounds in the table. An error there would not show in Lean. No person outside the team has read the Lean statements.

## Build and cost

    cd lean
    export MATHLIB_CACHE_DIR=$PWD/../cache/mathlib
    lake exe cache get Mathlib.Tactic Mathlib.Analysis.Convex.Function Mathlib.Data.Real.Archimedean Mathlib.Analysis.Real.Pi.Bounds Mathlib.Analysis.InnerProductSpace.PiL2
    lake build

Lean 4.30.0-rc1 and Mathlib v4.30.0-rc1 are pinned, the commit in `lake-manifest.json`. Measured on our shared machine, load 13 to 16:

| | |
|---|---|
| once: Mathlib's source; its compiled files, only what we import | 4 min 47 s; 2 min 16 s |
| **our own files, from nothing** | **80 s** in three calls in turn, 65 CPU s |
| memory | 3.9 GB in the largest process, mapped files of Mathlib included |
| disk | 3.7 GB in `lean/.lake`, 0.2 GB in `cache/`, not in git; the toolchain was installed already |
| lines | 562: P1 54, P2 148, P8 170, P5 170, axioms 20 |
| work | about half an hour of one AI agent; the files were written after 13 minutes |

**What the rest would cost [our estimates].** Hours are of an AI agent. They assume that analysis goes several times slower per line than the algebra here, and can be wrong by a factor of 3.

| piece | needs | lines | hours |
|---|---|---|---|
| P5, the inequality | done | 170 | – |
| P5 for the real H_s | forms as integrals; Cauchy-Schwarz with weight r₁₂. Our u has no compact support, so H¹ or a density argument | 300–600 | 1–2 |
| P7 | the cut-off identity; −Δ/2 − 1/r ≥ −1/2 on R³ by a square and one integration by parts; Fubini for two electrons | 400–800 | 1–3 |
| separator and count, given hydrogen | k_A, k_B ≥ −1/4 on the kernel of one functional each ⇒ h ≥ −1/2 in one parity: algebra. The count for two electrons needs forms on a product space | 200–500 | 0.5–2 |
| second level of hydrogen, for the separator | −Δ/4 − 1/r ≥ −1/4 off the ground state: angular decomposition or a factorisation on R³ | 600–1500 | 2–6 |

In the pinned Mathlib we found integration by parts and Lax-Milgram. A search by name found no Sobolev space, min-max principle or unbounded self-adjoint operator; that is no proof of absence. The way around is that of P5: forms on a space of functions, no spectrum.

**Judgement.** The abstract steps are cheap, and P5 gained a proof that asks for less. Next: P7 for smooth functions of compact support, since no program checks its proof, then the separator given hydrogen. Not the integrals: that is another project, with the certificates checked in Lean too.

**CI.** `.github/workflows/lean.yml` is a workflow of its own, run when `lean/` or `h2-well-depth.md` changes. It installs the pinned toolchain, takes Mathlib from a cache keyed by the manifest and the toolchain, runs `lake build --wfail` (a `sorry` is a warning, so it fails) and then `lake env lean CheckAxioms.lean`. The latter looks at every constant our files declare, not at a list, and fails on any axiom but the three above and on a file that nothing imports. Tested here on a scratch copy: it passes on our files, and names each of a `sorry`, an axiom of our own, a `native_decide` and a file not imported. **The workflow itself has never run on GitHub**; its time there, and whether Mathlib fits the cache quota, are not known. `tools/check.py` stays without Lean, but `tests/test_lean_table.py`, part of it, compares the table and the constants in Lean with the note and fails if a digit or a row differs.
