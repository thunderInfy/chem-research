# A proven interval for the well depth of H2

E₀(R) is the ground-state energy of H2 with nuclei fixed at the distance R, 1/R included, in hartree and bohr, without relativity; D_e = −1 − inf_{R>0} E₀(R). Then

    0.174473699 ≤ D_e ≤ 0.174564753 hartree      (width 0.0911 mHa, or 0.057 kcal/mol).

    uv run python -m chemcert.twoel.h2_depth_check src/chemcert/twoel/certificates/h2-depth.json

This command proves it, or prints UNKNOWN. It took 349 s of CPU time, and 5 min 21 s in two processes on a busy machine. **D_e is not D₀**, which contains the zero-point motion, and not a measured number: the nuclei are fixed, and relativity and radiation are left out.
The lower end is an upper bound on E₀(7/5), from [`h2-exact.md`](h2-exact.md). The upper end needs a lower bound for E₀(R) at every R > 0. Section 1 gets it from lower bounds at finitely many R, and the checker computes those from certificates.
The best energies in the literature, without a proven error, give D_e = 0.17447593 (K. Pachucki, arXiv:1007.0322). That is inside, 2 µHa above the lower end; so nearly all of the width comes from the lower bound on the curve.
From the same bounds, every R at which E₀(R) is lowest lies between 1.3867 and 1.4150 bohr: [`h2-bond-length.md`](h2-bond-length.md).

| rule fixed before the work | found |
|---|---|
| width at most 1.6 mHa (1 kcal/mol) | 0.289 mHa |
| aim: at most 0.5 mHa | met |
| at most 25 distances, at most 10 CPU h of search | 16 and two free ends, 112 CPU s |
| *second rule, fixed before the extra distances:* the smallest set of them with a width of at most 0.10 mHa; at most 6, at most 1 CPU h | 1.375, 1.425 and 1.5: 0.091 mHa, 25 CPU s of search |

The first three rows are about the first list, with 16 distances. It gave 0.174473699 ≤ D_e ≤ 0.174763064. The present list has these 16, unchanged, and the three new ones.

**Who has read this.** Besides us, a language model of another family (gpt-6.3-astra, high effort), twice, on 30 December 2026, each time in a clean room. Both readings were made with the first list. The three certificates added later, and the interval above, were in neither. Those three and the one at 1.4 were computed again later that day, by the same model in another clean room and without our values, and then nine more of the first list in the same way: section 6.
*The proofs in section 1.* The first reader had only an earlier version of this note with the same proofs, the three notes it relies on and `chords.py`. It found no error in P0 to P8, but conditions that were not stated; they are now. It did not see the checker or the certificates, and it did not check all the integrals of the other notes or prove the H2+ values at the new distances.
*The program.* The second reader had the four checkers, the certificates, this note and three of the notes it relies on. It ran the whole check, got the interval of the first list and found no false bound. With its own code it recomputed two of the twelve P5 bounds of that list (section 6), the H2+ levels at four distances, all its 17 chords and both ends.
It found one flaw: a file named for two kinds of bound was opened twice, so if it was exchanged in between, the report credited one name with bounds that no single file proves. That is repaired, and so are several sentences here and in the programs that said too much.
It did not check the integrals for the other H2 vectors, the helium bound, python-flint, the full expansion of 1/r12 ([`h2-integrals.md`](h2-integrals.md) was not given to it) or our tests with errors put into the programs.
The corrections after both readings were reviewed only by us. No person outside the team has read the proofs or the program.
*An independent derivation.* The same model, in another clean room, got only the statements, without our proofs, programs or numbers. It wrote its own proofs and computed 0.174473950949 ≤ D_e ≤ 0.174699245288 with its own programs. That fits our interval and does not replace it. What it shows and what not: section 7. A Claude model (claude-opus-5-6, medium effort), also in a clean room, then read those programs and tried to refute that interval. It found no error. It did not see our programs.

## 1. Proofs

H(R) = T + W_R + 1/R on L²(R⁶), T = −(Δ₁+Δ₂)/2, W_R the attraction by the nuclei plus 1/r12. "Energy" means infimum of the spectrum. No step but P5 needs an eigenvalue, and P5 proves the one it needs: the bottom of H_s, under its hypotheses.

**P0. The infimum as a variational quantity [proven].** The Coulomb terms are form bounded relative to T with bound 0 (Hardy), so H(R) is bounded below with form domain H¹(R⁶) for every R > 0, and
E₀(R) = inf ⟨φ,H(R)φ⟩ over unit vectors φ ∈ H¹. Electrons as fermions have the same energy: a function with spin has at least this energy, and by P4 functions symmetric under exchange, which go with the singlet, come arbitrarily close to the same infimum. This does not say that one attains it.

**P1. f(R) = R²E₀(R) is concave on (0, ∞) [proven].** (U_Rφ)(r) = R^(−3)φ(r/R) is unitary on L²(R⁶) and maps H¹ onto itself. Lengths scale by R, so ⟨U_Rφ,H(R)U_Rφ⟩ = R^(−2)⟨φ,Tφ⟩ + R^(−1)⟨φ,Vφ⟩ with V the potential for nuclei
at distance 1, their repulsion included. So f(R) = inf_φ (⟨φ,Tφ⟩ + R⟨φ,Vφ⟩) over a set of φ that does not depend on R. For each φ this is affine in R; an infimum of affine functions that is finite is concave. ∎
Nothing is attained or differentiated here. The same proof holds for R²e(R), e(R) the electronic ground energy of H2+, and with 1/r12 replaced by s/r12.

**P2. Chords [proven].** If L₁ ≤ E₀(R₁), L₂ ≤ E₀(R₂) and R₁ < R < R₂, then f(R) is at least the value at R of the line A + BR through (R₁, R₁²L₁) and (R₂, R₂²L₂), because the weights of the two ends are positive.
So E₀(R) ≥ Ax² + Bx with x = 1/R. Its minimum over [R₁, R₂] is −B²/(4A) if A > 0 and 1/R₂ < −B/(2A) < 1/R₁, and the smaller of L₁, L₂ otherwise: rational arithmetic. Outside [R₁, R₂] one weight is negative and the chord gives no lower bound.
*Loss.* Let h = R₂ − R₁ be the full spacing, and assume that f is C² on [R₁, R₂]. Then a chord with exact ends lies at most (h²/8) max|f″|/R² below E₀(R), f″ = 2E₀ + 4RE₀′ + R²E₀″. This is an estimate for planning; the checker does not use it.

**P3. Small R [proven].** W_R is the mean of the potentials of two helium atoms, one at each nucleus (each has −2/r and 1/r12). An infimum of a mean is at least the mean of the infima, so E₀(R) ≥ E(He) + 1/R ≥ −2.903759580 + 1/R
([`two-electron-helium.md`](two-electron-helium.md)). This exceeds −1.174473699 for R < 1/1.729285881 = 0.57827…. It holds for every R, so any small R may serve as the left end of a chord at no cost.

**P4. The symmetry class loses nothing [proven].** Let G be the four maps generated by exchange of the electrons and inversion of both at the midpoint, S the functions invariant under G. For φ ∈ H¹ put φ̄ = (¼Σ_g|φ∘g|²)^½ ∈ S. The norm and the potential energy are unchanged,
and |∇φ̄|² ≤ ¼Σ|∇(φ∘g)|² (Cauchy-Schwarz). So the infimum over S equals the infimum over H¹, also if it is not attained.

**P5. Temple's bound with a weaker repulsion [proven].** Let 0 < s ≤ 1 and H_s = H₀ + s/r12, with H₀ the Hamiltonian without 1/r12 (1/R included). Then E₀(R) ≥ inf spec H_s, since 1/r12 ≥ 0.
Let H₀ ≥ e₀, let ρ be a lower bound for the second min-max value of H₀ in S, counted with multiplicity and with the essential spectrum (so the spectral subspace of H₀ in S below ρ has dimension at most 1), u ∈ S a unit vector in the domain, E_s = ⟨u,H_su⟩, τ = ∫r12|(H_s−E_s)u|² < ∞, a = E_s − e₀, ν = ρ − e₀. If 0 < a < ν, then

    E₀(R) ≥ e₀ + a²(ν−a)/(a(ν−a) + ντ/s).

*Proof.* H_s ≥ H₀, so by min-max H_s has in S at most one level below ρ, and because E_s < ρ it has one, λ + e₀, an eigenvalue; the rest of its spectrum in S is ≥ ρ. By P4 it is inf spec H_s. A = H_s − e₀ ≥ s/r12 has no kernel, so λ > 0 and A is invertible on S.
(t−λ)(t−ν)/t ≥ 0 on the spectrum gives a − λ − ν + λν⟨u,A⁻¹u⟩ ≥ 0. With r = (H_s−E_s)u, Au = au + r and r ⊥ u, so ⟨u,A⁻¹u⟩ = (a + q)/a², q = ⟨r,A⁻¹r⟩. Solving for λ, λ ≥ a²(ν−a)/(a(ν−a) + νq). Finally A ≥ s/r12 implies A⁻¹ ≤ r12/s as forms, so q ≤ τ/s. ∎
The eigenvalue is inf spec H_s. For s < 1 this does not say that the bottom of H₁, the true E₀(R), is an eigenvalue, and E_s need not be an upper bound on E₀(R).
s = 1 is the bound of `h2-exact.md`. *Why s < 1 is needed:* the bound works only if E_s < ρ, and for s = 1 this fails once E₀(R) > ρ(R).
From H2+, with g and o lower bounds of its lowest even and odd level, e₀ = 2g + 1/R and ρ = 1/R + min(g − 1/2, 2o) for every R > 0, both at this same R ([`h2plus-exact.md`](h2plus-exact.md): step 1 allows one level below −1/2 in each parity, and step 7 counts the pairs in S).
*In the program* e₀ and ρ are exact fractions, E_s and τ are balls that contain the true values. Unless inf E_s > e₀ and sup E_s < ρ are certain, both strictly, the answer is UNKNOWN. The formula is then evaluated on the whole balls, with τ/s, and the lower end of the result is rounded down. No end of E_s is singled out, since the bound need not be monotonic in E_s.

**P6. Without 1/r12 [proven].** E₀(R) ≥ 2e(R) + 1/R =: b(R) for every R. R²b(R) is concave by P1 (R²·1/R is affine), so chords work for b with points from H2+ alone.

**P7. Large R [proven].** For 0 < w < R/2,

    e(R) ≥ −1/2 − 1/(R/2 − w) − π²/(32w²).

*Proof.* Nuclei at z = ∓R/2. Let θ(z) rise linearly from 0 at −w to π/2 at w, constant outside; J_A = cos θ, J_B = sin θ. They are Lipschitz, J_A² + J_B² = 1, and for φ ∈ H¹: |∇φ|² = |∇(J_Aφ)|² + |∇(J_Bφ)|² − θ′²|φ|², θ′² ≤ π²/(16w²).
On the support of J_A, z ≤ w and r_B ≥ R/2 − w; there −Δ/2 − 1/r_A ≥ −1/2 as a form. Likewise for B. With h = −Δ/2 − 1/r_A − 1/r_B and |φ| = 1, the localisation term is subtracted:
⟨φ,hφ⟩ = ⟨J_Aφ,hJ_Aφ⟩ + ⟨J_Bφ,hJ_Bφ⟩ − ½∫θ′²|φ|² ≥ −1/2 − 1/(R/2 − w) − π²/(32w²). ∎
With w = R/6: b(R) ≥ −1 − 5/R − 9π²/(4R²). The right side increases with R. At R = 33 it is −1 − (5/33 + π²/484), and π < 22/7 gives 5/33 + π²/484 < 278/1617 < 0.1720. The further digits in section 2 come from the program, with π as a ball. So **E₀(R) > −1.1720 for all R ≥ 33**, with no computation.

**P8. The whole half line [proven].** Let 0 < R₁ < … < R_n with proven L_i ≤ E₀(R_i), where L_i may come from P3, P5, P6 or P7. If R₁ ≤ 0.578 and R_n ≥ 33, then inf_R E₀(R) ≥ min(−1.17447, the chord minima of P2 over all neighbours), and D_e ≤ −1 − this number.
The checker does not use the constant −1.17447: it takes P3 at R₁ and P7 at R_n, which hold on (0, R₁] and [R_n, ∞), into the minimum. How good the number is depends on the list of distances: section 2.

## 2. The distances and their bounds [proven, given section 1]

Output of the command. "Chord" is the minimum of the bound P2 between this R and the next one; every number is rounded down.

| R | from | s | functions | E₀(R) ≥ | chord ≥ |
|---|---|---|---|---|---|
| 0.46 | P3, for all smaller R too |  |  | −0.729846537 | −1.122781478 |
| 0.9 | P5 | 1 | 138 | −1.083717588 | −1.167759478 |
| 1.2 | P5 | 1 | 138 | −1.164978765 | −1.172402392 |
| 1.3 | P5 | 1 | 138 | −1.172388271 | −1.174006606 |
| 1.35 | P5 | 1 | 138 | −1.174004669 | −1.174387593 |
| 1.375 (new) | P5 | 1 | 138 | −1.174387352 | −1.174559171 |
| 1.4 | P5 | 1 | 138 | −1.174517191 | **−1.174564753** |
| 1.425 (new) | P5 | 1 | 138 | −1.174414983 | −1.174415839 |
| 1.45 | P5 | 1 | 138 | −1.174099870 | −1.174102116 |
| 1.5 (new) | P5 | 1 | 138 | −1.172900100 | −1.172906341 |
| 1.6 | P5 | 1 | 138 | −1.168636230 | −1.170691116 |
| 2 | P5 | 1 | 138 | −1.138243476 | −1.160881088 |
| 3 | P5 | 0.9 | 186 | −1.093881923 | −1.152787511 |
| 4 | P5 | 0.55 | 186 | −1.145324053 | −1.171113732 |
| 5 | P5 | 0.28 | 186 | −1.163376296 | −1.173163686 |
| 6 | P5 | 0.14 | 186 | −1.163544306 | −1.166188459 |
| 7 | P6, H2+ only |  |  | −1.154045233 | −1.164599394 |
| 10 | P6, H2+ only |  |  | −1.101177819 | −1.139684658 |
| 16 | P6, H2+ only |  |  | −1.062572751 | −1.094443665 |
| 24 | P6, H2+ only |  |  | −1.041680337 | −1.172924167 |
| 33 | P7, for all larger R too |  |  | −1.171906897 |  |

The smallest number is the chord from 1.4 to 1.425, near R = 1.4089. It alone sets the upper end of D_e. The next one, from 1.375 to 1.4, is 0.006 mHa higher.
All certificates planned were accepted, and none was replaced. Each bound of the first 16 lies 0.08 to 0.23 mHa above the value in the plan, which had been lowered by 0.1 mHa for safety.
From R = 3 on the bounds are far below E₀: by 37 mHa at 3 and by 163 mHa at 6, compared with the reference energies. That does no harm as long as the chords stay above the lowest one.

## 3. What the checker does

`h2_depth_check.py` reads a list: names of certificate files, a distance for each, and the two ends. There is no energy in it.
- *Every bound is computed* from its certificate by `h2_check.py` (P5), `h2plus_check.py` (P6) or `he_check.py` (helium, for P3). Each name is opened once, and all that is said of it comes from the same bytes; a symbolic link is followed. π in P7 is a ball. The bounds are then fractions, and so is all arithmetic with chords.
- *Refused:* distances that do not increase strictly, a left end above 0.578, a right end below 33, a certificate for another R than the list says, a nuclear charge other than 2, an s outside (0, 1].
- *UNKNOWN:* if a bound that is needed cannot be proven for any one certificate in the list, there is no interval at all. P6 needs only the lowest even level of H2+, so there the odd vector may fail. P5 needs both levels, and E_s certainly between e₀ and ρ; the file for the upper bound must pass the same test.
- *s < 1 gives no upper bound*, as part of the repulsion is missing. `h2_check.py` prints none, and the depth checker refuses such a file as the source of the upper bound.
- *A distance left out* never makes the interval false: the chord then spans the gap. In the list used here, leaving out any single one of the 19 makes the interval wider (tested). That is no general rule: a valid but very weak bound at a point can be worse than no point there.
- *Processes:* each certificate is one job. The result does not depend on their number, and a process that dies while a result is outstanding ends the program with an internal error. If one dies after all results have arrived, the report is complete and the exit code is 0.

**Why an excited level of H2+ cannot pass as the lowest one.** At R = 11/2 the search `h2plus_find.py`, started at −2, finds an even level near −0.31; the lowest one is −0.699. The checker does not ask which level a vector is meant for.
In each parity every level but the lowest is ≥ −1/2, for every R > 0 ([`h2plus-exact.md`](h2plus-exact.md), step 1). `enclose` answers only if the energy of the vector is below −1/2, and then Temple's inequality with this separator bounds the *lowest* level, whatever the vector looks like. A vector near an excited level has an energy above −1/2, and the answer is UNKNOWN. A poor mixture below −1/2 gives a true bound that is wide.

*Cost.* Search, `experiments/h2_depth/find.py`: 112 CPU s for the first 16, of which 8 to 9 s for each with two electrons and about 3 s for H2+ alone; 25 CPU s for the three new ones. Check: 349 CPU s, 5 min 21 s in two processes while other jobs were running, at most 68 MB in one process. For the first list it was 246 CPU s. The certificates have 172 kB together.
*Why the first 16 distances.* `plan.py` picked them from a grid of 45 candidates, with float bounds (`plan.txt`). In that plan 14 distances give a width of 0.83 mHa, 16 give 0.39 and 17 give 0.33; more from this grid do not help. The width that then remained came mostly from the chords near the minimum, which lose about 0.1 h² hartree at spacing h; the bound at 1.4 itself is 0.04 mHa below the reference energy.
*The extra distances.* The plan was an interpolation in floats, made before the search; the second column of widths is certified, by chords through the bounds of section 2.

| added to the first list | planned width in mHa | certified width in mHa |
|---|---|---|
| none |  | 0.289 |
| 1.5 | 0.22 | 0.223 |
| 1.375, 1.425, 1.5 | 0.09 | **0.091** (chosen) |
| eight more | 0.056 | not made |

Three is the smallest number that can meet the rule with the first 16 certificates kept. A width of 0.10 mHa needs every chord above −1.1745737. In the first list the chords from 1.35 to 1.4, 1.4 to 1.45 and 1.45 to 1.6 were all lower, and a new point changes only the chord of its own piece.
More distances stop paying: the bound at 1.4 alone leaves 0.0435 mHa. Of the 0.0911 mHa, this is the part from the point, and 0.0476 is the part from the chord. To go below 0.04 mHa one needs a better function at R = 1.4, not more distances.
*Where s = 1 stops.* Temple's bound needs E_s < ρ. For s = 1 the room ρ − E₀(R) shrinks from 0.10 at R = 1.4 to 0.036 at 2 and is gone at 3 [float], hence s < 1 from 3 on. From 7 on H2+ alone is enough.

## 4. Mistakes and gaps in the ideas we started from

- Concavity and small R are right as stated; no minimiser is needed. The loss of 3.3 and 2.5 mHa in [1.2, 1.4] and [1.4, 1.6] is confirmed from reference energies.
- H2+ alone from R near 6 on: from about 6.4, since b(6) = −1.1906. More important, *joining* b to the s = 1 bound fails: between 2.2 and 6.4 neither works, and the best chord across the gap falls to −1.51 [float]. P5 with s < 1 fills it.
- Localisation with an error c/R²: the tail of the other nucleus costs a multiple of 1/R, so P7 has −5/R where the truth is −1/R. It suffices, as b only has to stay above −1.1745, but only from R = 33 (b itself is far better), so three H2+ points (10, 16, 24) are spent on reaching 33.

## 5. Prior art (30 December 2026)

The tables, the sentence we may write, the unread list and the searches are in [prior-art-certified-energies.md](prior-art-certified-energies.md), table B. In short:

- **Lower bounds for the curve of H2 at eight distances are from 1967.** P. Jennings, "Lower Bounds for Some Potential-Energy Curves of H2 and He2++", J. Chem. Phys. 46, 2442 (1967), doi 10.1063/1.1841057, read in full, by a method of W. H. Miller: −0.834, −1.175, −1.211, −1.214, −1.203, −1.167, −1.072 and −1.026 Ha at R = 0.6, 1.0, 1.2, 1.4, 1.6, 2.0, 3.0 and 4.0.
  At R = 1.4 the gap to the upper bound given there is 39 mHa, ours is 0.042. Nothing is said about the points between, and rounding and quadrature are not bounded. Jennings names the step to a well depth, for an excited state of He2++, but does not take it: "We could obtain an upper bound to D_e for the excited state but the accuracy of the lower bound does not warrant it."
- **The scaling argument is known.** For atoms, concavity of the scaled energy in the nuclear charge was proved by T. K. Rebane, Opt. Spektrosk. 34, 846 (1973), and by H. Narnhofer and W. Thirring, Acta Phys. Austriaca 41, 281 (1975); this is what E. H. Lieb and B. Simon, Adv. Math. 23, 22 (1977) say, and we have read neither of the two. W. Thirring, "Convexity Properties of Coulomb Systems", Acta Phys. Austriaca Suppl. XIV, 631–642 (1975), doi 10.1007/978-3-7091-8424-0_15, is also unread. P1 may be in any of them.
  D. Goel, Hexagon preprint 2612.07196 (25 December 2026; section 2 read up to its theorem 2.1; the abstract page says that the work was done overwhelmingly by AI models under the author's supervision), shows for electrons and moving nuclei in a volume V that at fixed entropy E V^(1/3) is concave in V^(−1/3), and that two known states bound what lies between, as P2 does. For fixed nuclei the same argument reads: R E₀ is concave in 1/R, which is equivalent to P1. We claim no priority for P1 or P2.
- R. F. Borkman and R. G. Parr, J. Chem. Phys. 48, 1116 (1968), abstract read: a virial identity whose left side is (R²W)″. With it P1 says that R² times the kinetic energy grows with R; the abstract does not say so.
- E. H. Lieb and B. Simon, J. Phys. B 11, L537 (1978) (first pages read): e(R) of one electron and two nuclei does not decrease with R; and the energy is lowest with the nuclei together, by concavity in the charges, which is the idea of P3. Their monotonicity could replace P7: from b at some R₀, 2e(R) ≥ 2e(R₀) for R ≥ R₀. We do not need it.
- **Weak lower bounds for all R exist.** M. Hofacker, arXiv:2610.34480 (read in part), eq. 25, bounds the energy of any molecule from below, for all positions of the nuclei at once. So a finite but very weak upper bound on D_e follows from it [ours].
- *P5.* We found no Temple inequality weighted with r12, or with the repulsion s/r12, for two electrons. Related: the projection method uses r12 as the inverse of the repulsion (J.-M. Richard, J. Fröhlich, G.-M. Graf and M. Seifert, arXiv:nucl-th/9305013, read), and Shelley, Yang and Tartakovsky, Hexagon preprint 2611.00325 (2026), use a Cauchy-Schwarz inequality weighted with a distance.
- *Not found in what we read:* a proven upper bound on D_e near the true value, a proven lower bound near the H2 curve on an interval or for all R, or a statement of P1 for a molecule. This is no proof of absence.
- Reference energies, used only for comparison and in a test: J. S. Sims and S. A. Hagstrom, J. Chem. Phys. 124, 094101 (2006); minimum −1.17447593 at R = 1.4011, K. Pachucki, arXiv:1007.0322.

## 6. Tests and limits

`tests/test_h2_depth_check.py` runs the whole check and compares each bound with the table. It also tries the ways to cheat named in section 3. Errors put into copies of the two programs are noticed:

| error | noticed by |
|---|---|
| τ in place of τ/s; full repulsion in E_s; an upper bound returned for s < 1 | `test_h2_check.py`: P5 applied to the printed e₀, ρ, E_s and τ |
| maximum over the pieces in place of the minimum; R E₀ in place of R² E₀; minimum of the chord outside its piece; ends of the piece alone | chords by hand, and `chords.py` |
| P7 rounded up; 2/R in P3 | the ends by hand |

For s = 1/2 and four functions, E_s is compared with E₁ − (1 − s)⟨1/r12⟩, and E_s and τ with sampling; s = 1 in the format with s gives the interval of `h2-exact.md`. The proven curve lies below the energies of Sims and Hagstrom at all distances in `tests/test_h2_depth.py`.

- The proofs: who has read them, and what was not read, is said at the top. P5 with s < 1 and P7 are not in `h2-exact.md`.
- The fifteen P5 bounds and the lower end of D_e come from `h2_check.py`. An error there can depend on the input, so a right bound at one distance does not vouch for the others. P3 and P6 do not use this program, and P7 uses only its rounding of a ball.
- We compared its integrals with other routes for small vectors, mostly at R = 7/5. The second reader compared E_s and τ for two of the vectors used here, with all terms and its own quadrature: R = 1.45 (s = 1) and R = 3 (s = 0.9). They agree to 2·10⁻¹³ in E_s and 2.4·10⁻¹² in τ, and give the same printed bounds. These are numerical estimates, not proofs. The vector at 1.4 and the three new ones are compared below, and after them the other nine P5 vectors of the first list (0.9, 1.2, 1.3, 1.35, 1.6, 2, 4, 5 and 6). The vector behind the lower end of D_e was recomputed by an earlier reader ([`claims.md`](claims.md#ground-state-of-h2-at-one-distance)).
- The comparison with reference energies notices a bound that is too high only once it passes them. They are 0.04 to 0.11 mHa above the bounds with s = 1 (there is none in our table at 1.35, 1.375, 1.425, 1.45 and 1.5), but 37 mHa and more above those with s < 1.
- What is trusted: the four checkers, `chemcert.source`, Python, python-flint, and the proofs named above ([`claims.md`](claims.md#well-depth-of-h2)).
- The CPU times and the memory are from one machine. The list is not optimal.

**Four vectors, a second time without our values.** On 30 December 2026 gpt-6.3-astra (high effort), in a clean room, got the certificates at 1.375, 1.4, 1.425 and 1.5 and the definitions of u, H, E, τ, g, o and L. It did not get our values, our programs or our notes. Three of the four are those added after the first list, and the lowest chord lies between 1.4 and 1.425. Its values, rounded; ⟨u,u⟩ is before normalisation:

| R | ⟨u,u⟩ | E | 10⁶ τ | g | o | its L | our bound |
|---|---|---|---|---|---|---|---|
| 1.375 | 9.977079954307780324 | −1.174345943195412577 | 5.64487057199238779 | −1.293459632395407811 | −0.609223914028449132 | −1.174387351720965161 | −1.174387352 |
| 1.4 | 10.149036488748157955 | −1.174475425614180794 | 5.56488045283067454 | −1.284269242342499661 | −0.612079976427185141 | −1.174517190540799353 | −1.174517191 |
| 1.425 | 10.320866693438125911 | −1.174372663963906087 | 5.50816808231843733 | −1.275230199096803228 | −0.614904847291692344 | −1.174414982730326465 | −1.174414983 |
| 1.5 | 10.833915482414212959 | −1.172854794357604502 | 5.47650296481687347 | −1.248989872121644287 | −0.623168202127746348 | −1.172900099682264189 | −1.172900100 |

Its enclosures of ⟨u,u⟩, E and τ lie inside ours, which are 10⁻²⁰ wide; those of g and o lie inside ours, at most 1.2·10⁻⁸ and 4·10⁻⁷ wide. Its L, rounded down, is our bound. Its chords from 1.375 to 1.4 and from 1.4 to 1.425 give our −1.174559171 and −1.174564753.
Its programs, our rerun and the comparison are in [`experiments/h2_vectors_blind/`](../experiments/h2_vectors_blind/README.md); `uv run python experiments/h2_vectors_blind/compare.py` compares again. What this does not cover:
- The formula for L and the chord inequality were given to it, not derived there.
- It computed τ by one route only. ⟨u,u⟩ and E it computed by two, at R = 1.4 only.
- Its enclosures rest on its own analytic estimates, which we did not check line by line, and on the same library as ours, FLINT.
- While developing, it found and repaired a sign error of its own in τ, before it reported. It never saw our value.
- The other distances, and all vectors with s < 1, are not covered by these four; the next nine cover them.

**Nine more vectors, a second time without our values.** Later that day the same model (gpt-6.3-astra, high effort), in another clean room, got the certificates at the nine other distances of the first list named above, and the same definitions, now with s. Again it did not get our values, our programs or our notes. Its values, rounded; ⟨u,u⟩ is before normalisation:

| R | s | ⟨u,u⟩ | E_s | 10⁶ τ | g | o | its L | our bound |
|---|---|---|---|---|---|---|---|---|
| 0.9 | 1 | 6.7333833947485469 | −1.0836425180153748 | 14.098228953545376 | −1.5013815992357867 | −0.55343515437575676 | −1.0837155194291179 | −1.083717588 |
| 1.2 | 1 | 8.7826605289819099 | −1.1649348834088387 | 6.9191253545378536 | −1.3623078578336629 | −0.58860268543890924 | −1.1649787642558828 | −1.164978765 |
| 1.3 | 1 | 9.4627194629539251 | −1.1723468361018247 | 6.0295297714105852 | −1.3219713911112564 | −0.60049607537671472 | −1.1723882704757220 | −1.172388271 |
| 1.35 | 1 | 9.8052466173226270 | −1.1739634289306869 | 5.7485343420064258 | −1.3028045902622797 | −0.60633932624609857 | −1.1740046683555328 | −1.174004669 |
| 1.6 | 1 | 11.520113167951194 | −1.1685830685418391 | 5.7660209418060467 | −1.2159372245053716 | −0.63361728920575892 | −1.1686362299861181 | −1.168636230 |
| 2 | 1 | 9.7865201494379766 | −1.1381325700422917 | 6.5341701945829703 | −1.1026342144949465 | −0.66753439220238293 | −1.1382434750245351 | −1.138243476 |
| 4 | 11/20 | 0.15257182652147424 | −1.1423267662803948 | 10.200438451200727 | −0.79608488371293829 | −0.69555063936049186 | −1.1453240529222348 | −1.145324053 |
| 5 | 7/25 | 0.0082752640922965678 | −1.1612430747241373 | 43.256350364486116 | −0.72442029516760771 | −0.67729161322828175 | −1.1633762951048983 | −1.163376296 |
| 6 | 7/50 | 0.00020898621820285395 | −1.1522097686130362 | 224.63680105242150 | −0.67863571513331894 | −0.65731055903505285 | −1.1635443035491358 | −1.163544306 |

These are estimates with convergence tests, not enclosures. We ran its programs again and got the same table. The numbers that they print, with 60 digits and more, all lie inside our enclosures. Each L lies in the interval that our enclosures give for it, and none is below our bound.
Its L is less than 10⁻⁹ above our bound, but for two:
- *R = 6:* 2.45·10⁻⁹. Our g is 3.3·10⁻⁹ wide, which makes 1.79·10⁻⁹ of it; our o makes 0.22·10⁻⁹, and rounding 0.44·10⁻⁹.
- *R = 0.9:* 2.07·10⁻⁶. **Our τ is loose there**: 1.36998·10⁻⁵ to 1.44967·10⁻⁵, while the others are known to 10⁻²⁰. The checker ends its quadrature at x₁ = 1 + exp(5) and bounds the rest. With the small exponent 18/25 of this vector that bound is 3.2·10⁻⁴ for the integral of r12 (Hu)²; at R = 1.2 it is 6·10⁻³⁶.
  More bits change nothing. With exp(6) in place of exp(5) we get τ = 1.409822895354537·10⁻⁵ and L ≥ −1.083715520, which is its L rounded down. Our bound is true, but 2·10⁻⁶ hartree too low. We leave it: the chord at 0.9 is 7 mHa above the lowest one, so D_e does not feel it.

Its programs, our rerun, the comparison and the two tests of the loose τ are in [`experiments/h2_vectors_blind_2/`](../experiments/h2_vectors_blind_2/README.md). What this does not cover:
- **A small error in our τ at 0.9 would not be noticed.** Up to 3.9·10⁻⁷, about 3 % of τ, it would stay inside our enclosure.
- The formula for L was given to it, not derived there.
- It has a second route for the integrals only at R = 5, in floating point. By its own count that confirms 13 digits of E_s and 9 of τ. At the other eight distances there is one route. Both routes use the same formula for Hu.
- It compared Hu with finite differences only at R = 4 and 1.2, at four points each.
- It did not bound the errors of quadrature and truncation, and did not certify g and o.
- It found and repaired two errors of its own before it reported, both in the H2+ levels: a square root at a link that does not exist, below l = 0, and the coupling of the wrong row in both eliminations. A negative pivot at R = 1.6 showed the second. It then computed all levels again.
- It uses FLINT, as we do.

With this, all fifteen P5 vectors have been compared with another computation at least once: four and nine here, and R = 1.45 and 3 by the second reader, E_s and τ only. These comparisons are numerical and do not prove the bounds.

## 7. An independent derivation

A language model of another family (gpt-6.3-astra, high effort, 30 December 2026) got the statements P1 to P8 without proofs, code or numbers. It wrote a proof of each and computed its own interval, with its own programs:

    0.174473950949 ≤ D_e ≤ 0.174699245288 hartree      (width 0.225 mHa).

Its text, its programs, what it was given and our rerun are in [`experiments/h2_independent/`](../experiments/h2_independent/README.md). The rerun gives the same numbers, digit for digit (35 CPU s, at most 291 MB).
**Our claim stays the interval at the top.** We do not cut the two intervals with each other.

**The values.** H2, at the distances that both have; "energy" is that of the trial function, an upper bound on E₀(R), rounded up:

| R | its E₀(R) ≥ | its energy | our E₀(R) ≥ | our energy |
|---|---|---|---|---|
| 1.3 | −1.172504128960 | −1.172345531034 | −1.172388271 | −1.172346836 |
| 1.35 | −1.174132832466 | −1.173962045419 | −1.174004669 | −1.173963428 |
| 1.375 | −1.174522397243 | −1.174344515740 | −1.174387352 | −1.174345943 |
| 1.4 | −1.174659640249 | −1.174473950949 | −1.174517191 | −1.174475425 |
| 1.45 | −1.174258860513 | −1.174055207706 | −1.174099870 | −1.174056787 |
| 1.6 | −1.168862996837 | −1.168581076331 | −1.168636230 | −1.168583068 |
| 16 (from H2+ alone) | −1.062572750934 |  | −1.062572751 |  |

Our upper bound at 1.4 in this proof is −1.174473699, from the vector of `h2-R1.4.json`. Chords on the three pieces that both have:

| piece | its chord | our chord |
|---|---|---|
| 1.3 to 1.35 | −1.174134398 | −1.174006606 |
| 1.35 to 1.375 | −1.174522502 | −1.174387593 |
| 1.375 to 1.4 | −1.174699246 | −1.174559171 |

H2+, lowest even and lowest odd level. Its two ends agree in all digits printed here, so one number is given, to the nearest digit. Ours are the enclosures made from the vectors in the certificates of the well depth:

| R | its even level | our enclosure | its odd level | our enclosure |
|---|---|---|---|---|
| 1.3 | −1.321971391111 | −1.321971410030 … −1.321971391103 | −0.600496075377 | −0.600496730080 … −0.600496075342 |
| 1.35 | −1.302804590262 | −1.302804601082 … −1.302804590258 | −0.606339326246 | −0.606339655532 … −0.606339326228 |
| 1.375 | −1.293459632395 | −1.293459644010 … −1.293459632390 | −0.609223914028 | −0.609224275175 … −0.609223914007 |
| 1.4 | −1.284269242342 | −1.284269254804 … −1.284269242337 | −0.612079976427 | −0.612080372283 … −0.612079976402 |
| 1.45 | −1.266339343319 | −1.266339350485 … −1.266339343316 | −0.617696030425 | −0.617696232767 … −0.617696030411 |
| 1.6 | −1.215937224505 | −1.215937227273 … −1.215937224504 | −0.633617289206 | −0.633617355454 … −0.633617289200 |

**What must be ordered.** At the same R every lower bound, from either side, must lie below every upper bound, from either side; the same for each level of H2+. Two lower bounds, or two upper bounds, need not be in any order. The two intervals for D_e must overlap.
All of this holds, also for the sharper H2+ values at 1.4 in [`h2plus-exact.md`](h2plus-exact.md). `tests/test_h2_independent.py` checks it from the stored numbers. It would notice an error of 0.3 mHa in a value for H2, and of 10⁻⁶ in one for H2+; a smaller one can pass.
*Where they differ.* Our lower bounds are better, 0.04 mHa below the energy against its 0.16 to 0.28. Its energy at 1.4 is 0.25 µHa below the upper bound that we use for D_e, so its lower end of D_e is a little better than ours. Both are allowed.

**What this shows.** Someone who did not see our proofs found proofs of all the statements, and no counterexample. Two bases, two ways to do the integrals and two programs give bounds that fit together at six distances. So a gross error in our values there is less likely.

**What it does not show.**
- *The idea is not independent.* It was given the statements, with the formula of P5 and the choice of ρ. If we both overlooked the same thing in a statement, this would not show it.
- Both use python-flint, in the same version. An error there could be in both.
- At R = 3 to 6 it has no values with s < 1, so our four bounds there are not compared with it (section 6 has another comparison). The same holds for the vectors at 0.9, 1.2, 1.425, 1.5 and 2, and for helium: it uses −4 where we use −2.9037….
- Ordered bounds are no proof that either is right, and we did not check every step of its text.

**Its programs were read.** On the same day a Claude model (claude-opus-5-6, medium effort), in a clean room, tried to refute its interval, and found no error in the programs, the proofs or the direction of any rounding.
It also computed the integrals by another route: elliptic integrals and Gauss points, no Neumann series and no recursion of moments. Only the coefficients of the trial functions were taken over. In our rerun, against the values of the programs:

| R | Gauss points, order | difference in E | difference in τ, relative |
|---|---|---|---|
| 1.4 | 52 | 2·10⁻¹⁴ | 5·10⁻¹¹ |
| 1.375 | 52 | 1·10⁻¹⁴ | 5·10⁻¹¹ |
| 2.4 | 44 | 2·10⁻¹² | 5·10⁻⁸ |

This is a test in floating point without an error bound, not a second proof. It covers the independent programs and **not ours**. Not checked: FLINT, and E and τ at the other 13 distances where P5 is used.
It also criticises the text: statements that are missing there, and sentences that say more than was done. The verdict, its programs, our rerun and the list are in [the README](../experiments/h2_independent/README.md#a-reading-of-the-programs).

**Its proof of the step on H2+ is the same as ours.** It writes the operator as the average of the two hydrogen operators with charge 2, and says that in a fixed parity one orthogonality condition removes the 1s functions at both nuclei. That is step 1 of [`h2plus-exact.md`](h2plus-exact.md): there h = k_A + k_B, and each k is half of such an operator.
The only difference is in detail. It derives the hydrogen inequality by factorisation, which we take as known, and it writes out the essential spectrum and the count of pairs at greater length. So this is a second reading of the step by someone who found it alone, and not a second proof. Liu had it before both.

**New to us: a bound from H2+ alone at intermediate R.** Let p be the normalised product φφ of an even trial function φ of H2+, G ≥ g its energy, r∗² = ⟨p, r12² p⟩, e₀ and ρ as in P5, v₀ = ρ − e₀ > 0 and d₀ = (2(G − g)/v₀)^½. Then

    E₀(R) ≥ e₀ + min(v₀, 1/r∗) − d₀/r∗.

We went through its proof line by line and found no error.
1. The count in step 7 of `h2plus-exact.md` says that H₀ has in S at most one level below ρ, the product P of the exact even ground state with itself. So H₀ ≥ e₀ + v₀(1 − P) on S, with P the projection on it. (If that level is not below ρ, H₀ ≥ ρ and this holds too.)
2. The expectation in p gives 2G + 1/R ≥ e₀ + v₀‖(1 − P)p‖², so ‖(1 − P)p‖ ≤ d₀. For projections on two lines ‖P − P_p‖ is the sine of the angle between them, which is the same number.
3. |⟨p,q⟩|² ≤ ⟨p, r12 p⟩⟨q, r12⁻¹ q⟩ (Cauchy-Schwarz) and ⟨p, r12 p⟩ ≤ r∗. So 1/r12 ≥ P_p/r∗ ≥ P/r∗ − d₀/r∗ as forms.
4. The sum: H ≥ e₀ + v₀(1 − P) + P/r∗ − d₀/r∗ ≥ e₀ + min(v₀, 1/r∗) − d₀/r∗ on S, and P4 carries it to all functions. ∎

For r∗ one needs a moment of φ: by parity the mean position is zero, so r∗² = 2⟨r²⟩, r from the midpoint.

| R | this bound (its program) | ours, P5 with s < 1 |
|---|---|---|
| 3 | −1.123941166 | −1.093881923 |
| 4 | −1.141101281 | −1.145324053 |
| 5 | −1.154583228 | −1.163376296 |
| 6 | −1.147954454 | −1.163544306 |

*What it could replace.* At 4, 5 and 6 it is better than our bounds, by 4, 9 and 16 mHa. In place of these three certificates it gives chords above −1.1638 from R = 3 to 7, so the interval would not change.
At 3 it is worse by 30 mHa, and the chord from 2 to 3 then falls to −1.17701, below the lowest one: the certificate at 3 is still needed. Or one more point with s = 1: with its P5 bound −1.112131612 at 2.4 and the projection bound at 3, 4, 5 and 6, all chords from 2 to 7 are above −1.1638.
It would save certificates with 186 functions each and the two-electron integrals for them.
*What it loses.* It uses the repulsion only through one projection, so it does not converge to E₀(R) with a better φ, and it can never exceed ρ. Between 1.4 and 2.6 it is far too low (−1.318 at 1.4, −1.169 at 2.6). And r∗ is one more quantity that a checker would have to enclose.
We have not built it in: the present certificates suffice, and the lowest chord is elsewhere.

Files: `experiments/h2_depth/` (`find.py` the search; `chords.py`, `plan.py`, `ion.py`, `scan.py`, `scan_all.py`, `cost.py` the plan, in floats but for the first; `.txt` their output), `tests/test_h2_depth.py`. The plan itself is in the git history of this file. `experiments/h2_vectors_blind/`, `tests/test_h2_vectors_blind.py`: the first four vectors of section 6. `experiments/h2_vectors_blind_2/`, `tests/test_h2_vectors_blind_2.py`: the nine others. `experiments/h2_independent/`, `tests/test_h2_independent.py`: section 7.
