# The headline results in kinetics as theorems

One mathematical statement for each headline result on reaction mechanisms, written to be attacked without opening our code. The results on molecules and crystals are in [`theorems.md`](theorems.md).
What the programs print, and what to trust in them, is in [`claims.md`](claims.md). This note says what is mathematically true if the proofs and programs are right.

**How to read it**

- Every interval, bound and count that is claimed as a theorem stands on a line that begins with a tag, such as (K1a). Other numbers in the text describe the files or the records. `tests/test_theorems_kinetics.py` compares each tagged line with the record named below it.
- The decimals on tagged lines are exact rational numbers, the ends of a proved interval rounded outwards. Integers are exact. Values marked "about" or [float] are diagnostics and carry no claim.
- Status of an ingredient: **[paper]** proved on paper, here or in the section named; **[program]** an inequality between explicit numbers, checked by the program named in exact or ball arithmetic; **[Lean]** a theorem of the project `lean/`; **[literature]** used from a book or paper. No result in this note has a [Lean] ingredient.
- "Inputs" are numbers that define the statement. "Proof parameters" are numbers that a reader may change without changing the statement, such as multipliers, grids and polynomials: a bad choice gives a wide interval or none.
- Certificates are named, not printed. So the inequalities marked [program] cannot be recomputed from this note alone; what they say, and what follows from them, can be checked from it.
- None of the paper proofs has been refereed by a person outside the team. A language model of another vendor (OpenAI, gpt-6.3-astra) read four earlier versions, each time in a new session. The first time it had this note alone and was asked to refute it. It found hypotheses that were missing in K1, K3, K4 and K5; see [Second reading](#second-reading). The second time it had this note, [`ignition-model.md`](ignition-model.md), `experiments/vign1/reactor.py` and `tests/test_jacobian_identity.py`. It found a gap in the proofs of K4 and K5, false sentences in K3 to K5, and called K4 and K5 "unclear"; see [Third reading](#third-reading). The third time it had Lemmas 1 to 3, K4 and K5 as its subject, with both ignition notes, five programs and one test. It called the three lemmas "correct", and K4 and K5 "unclear", as it had no certificates and no input files. It found false sentences around the lemmas; see [Fourth reading](#fourth-reading). The fourth time it had the text with the repairs of the third time, and also the hydrogen files, one certificate for K4a and one for K5d, and it ran our checkers on them. It called the three lemmas, K4a and K5 "correct", and K4 as a whole "unclear", as it had no methane files; see [Fifth reading](#fifth-reading). We repaired the text after each reading; no interval changed. Only we have read the changes made after the fifth reading.

| | result | tags |
|---|---|---|
| K1 | [detailed balance in one mechanism](#k1-detailed-balance-in-one-mechanism) | K1a to K1e |
| K2 | [how many entries violate it](#k2-how-many-entries-to-leave-out) | K2a to K2l |
| K3 | [collision limit](#k3-collision-limit) | K3a to K3l |
| K4 | [ignition delay](#k4-ignition-delay) | K4a to K4c |
| K5 | [ignition delay of a family of mechanisms](#k5-ignition-delay-of-a-family-of-mechanisms) | K5a to K5d |
| | [Gaps found](#gaps-found), [Second reading](#second-reading), [Third reading](#third-reading), [Fourth reading](#fourth-reading), [Fifth reading](#fifth-reading) | |

Not covered: the error of a reduced mechanism.

# Common setting

**Mechanism.** A mechanism is a finite list of *lines*. A line r has rational numbers a_kr ≥ 0 and b_kr ≥ 0, integers in most lines, for the species k = 1, …, K, written Σ_k a_kr X_k ⇌ Σ_k b_kr X_k, and rate parameters. ν_kr = b_kr − a_kr is the net change of species k. An *Arrhenius rate* with parameters (A, n, E) is

    k(T) = A Tⁿ exp(−E·cal/(R T)),      cal = 4.184 J,   R = 8.31446261815324 J/(mol K),

with T in K, A in mol, cm³, s, K and E in cal/mol. A mechanism file whose header names another energy unit is read in that unit.

**Numbers in a file.** A decimal in a file means the rational number that it denotes. It is not rounded to a binary number. This is part of the definition of every quantity below.

**Defects of two thermo files.** The thermo files of LLNL n-heptane and iso-octane give some species of the mechanism two or more entries (80 and 77 species) and have cards with a shifted or missing mark. By convention the *first* entry of a species in the file counts, and the shifted cards are read as if the mark stood in its column. The format states no rule for either. The entries of one species differ for 7 and 9 species.
K1 and K2 use only elements and phases, which are the same in all entries of a species used by these mechanisms; K3 uses the energies too, for backward directions without REV. The hydrogen and GRI-Mech 3.0 files are read without these two conventions.

**Constants.** R above is the exact product of the SI values of N_A and k_B. One calorie is 4.184 J exactly. The *files* are fixed by SHA-256:

| name here | reactions | thermo data |
|---|---|---|
| LLNL hydrogen, version 1b | `d4743672e08e0290f0dc6e4f21f1c93a8ba4489e249d5f158a28fb4198dd408b` | `f0bcea410d1920f7af8242810cee8c8d4270f24f735de3a5d95e55794113bb58` |
| LLNL n-heptane 3.1 | `ea0980fcb6415b0508dd31fbab2e3f765bc01b10783fb9455baf906e61c68089` | `8ca731f7b2768aa31a5cee0075205d3c54e477f03641e4015c6dd5a89020522a` |
| GRI-Mech 3.0 | `a7726208619d27b50e43b9fb6b27dc0a737003c049cc79e0a849bc75301cd763` | `8d918b771aa965fe05e8c8f1f7e926a5326ebc90e7fc923ce129dc118b634dcc` |

The other files (LLNL iso-octane 3, CRECK, DLR) are listed with their sources in [`count-survey.md`](count-survey.md).

# Detailed balance

## K1. Detailed balance in one mechanism

**Setting.** *Entries.* A line gives one rate from left to right and, if it has the word REV, a printed rate from right to left. A line is a *candidate* if its rates have the Arrhenius form, possibly times a factor [M]; its orders are its coefficients; it conserves every element; and all its species are gases. The elements and the phase of a species are read from the thermo file, and nothing else of that file is used.
Two candidates belong to one *group* if they have the same two sides, in either order, and the same third-body efficiencies. For a group let k_f be the sum of all its rates in the direction in which its first line is written, and k_b the sum of all its rates in the other direction. So a line that is written backwards adds its forward rate to k_b.
A group is a *tested entry* if each of its lines has REV or is irreversible, and if both sums have a term with A ≠ 0. Most entries are one line with REV; the others are DUPLICATE lines, or irreversible lines of which some run one way and some the other. A single term may be negative, but k_f and k_b must be > 0 at every T considered: else L_r below is not defined and the program gives no verdict.
Not tested, and not part of any statement here: lines whose rate depends on pressure (falloff, PLOG, Chebyshev), reversible lines without REV and the lines in a group with one, groups with one direction only (REV with A = 0, or irreversible lines with no partner). The factor [M] is the same for all rates of a group and cancels in k_f/k_b.
For the tested entries r = 1, …, m let

    L_r(T) = ln( k_f,r(T) / k_b,r(T) ),      ν_r = (ν_1r, …, ν_Kr) ∈ Q^K.

*Thermodynamic data* at T are numbers g_k = G_k/(R T), one per species, with G_k the molar Gibbs energy at a pressure p₀ in Pa. They give the equilibrium constant in concentrations in mol/cm³

    ln Kc_r = −Σ_k ν_kr g_k + (Σ_k ν_kr) ln( p₀/(R T·10⁶) ) = −Σ_k ν_kr γ_k,      γ_k = g_k + ln( R T·10⁶/p₀ ).

For fixed T and p₀ the map g ↦ γ is a bijection of R^K. So "there are thermodynamic data" means "there is γ ∈ R^K", and neither p₀ nor the size of the unit of concentration enters what follows. Define

    size(T) = min over γ ∈ R^K of max_r | L_r(T) + Σ_k ν_kr γ_k |,      and size(T) = 0 if there is no tested entry.

A factor F ≥ 1 is a choice of the reader. "k_f/k_b is within a factor F of Kc" means |L_r + Σ_k ν_kr γ_k| ≤ ln F.

**Theorem K1.** Let F ≥ 1 and 0 < T_a ≤ T_b.

1. *(duality)* The minimum exists, and size(T) = max { Σ_r c_r L_r(T) : c ∈ R^m, Σ_r c_r ν_r = 0, Σ_r |c_r| ≤ 1 }.
2. *(at one T)* There is γ ∈ R^K with every tested k_f/k_b within a factor F of Kc at T if and only if size(T) ≤ ln F.
3. *(at every T)* The following are equivalent: (i) for every T in [T_a, T_b] there is γ, which may depend on T, with every tested k_f/k_b within F of Kc at T; (ii) there is one function γ: [T_a, T_b] → R^K with this property at every T; (iii) max over [T_a, T_b] of size(T) ≤ ln F.
4. *(at some T)* There are T in [T_a, T_b] and γ with every tested k_f/k_b within F of Kc at T if and only if min over [T_a, T_b] of size(T) ≤ ln F.

Nothing is said about the function in 3(ii) beyond its values: not that it is a polynomial of a given form, or that the heat capacities it implies are positive. *One vector γ for all T* is not what 3 says, and would be a different and stronger demand.

For LLNL hydrogen (17 tested entries, from 19 of its 21 lines; 8 species), with size_H for its size:

    (K1a)  0.0564445 ≤ size_H(300) ≤ 0.0564455
    (K1b)  0.043155404011 ≤ max size_H(T) over 500 ≤ T ≤ 2000 ≤ 0.043155404012
    (K1c)  0.030918529843 ≤ min size_H(T) over 500 ≤ T ≤ 2000 ≤ 0.030918530844

As ln 2 > 0.69, the answer to 2 at T = 300 K, and to 3 and 4 on [500 K, 2000 K], is yes for F = 2.
For LLNL n-heptane (2014 tested entries, from 2019 of its 2827 lines), with size_C7 for its size:

    (K1d)  30.021310963996 ≤ max size_C7(T) over 500 ≤ T ≤ 2000 ≤ 30.021310963997
    (K1e)  23.477573168357 ≤ min size_C7(T) over 500 ≤ T ≤ 2000 ≤ 23.477573169358

As ln 10¹⁰ < 23.1, the answers to 3 and 4 are no for every F ≤ 10¹⁰: at no T in [500 K, 2000 K] do thermodynamic data exist with all 2014 entries within that factor.

Records: K1a `tools/published.json`, group `balance-hydrogen`, "300 K, size, as printed", a value rounded to nearest; K1b to K1e `experiments/survey1/results/balance.json`, "whole range".

**Proof.** *1.* Fix T. The function γ ↦ max_r |L_r + ν_r·γ| is the maximum of finitely many affine functions and is ≥ 0, so it has a minimum (a linear program that is feasible and bounded has a solution).
Weak direction: if Σ c_r ν_r = 0 and Σ|c_r| ≤ 1, then for every γ, Σ c_r L_r = Σ c_r (L_r + ν_r·γ) ≤ Σ|c_r| · max_r |L_r + ν_r·γ| ≤ max_r |L_r + ν_r·γ|. So "max ≤ min".
Equality: let V = { (ν_r·γ)_r : γ ∈ R^K } ⊆ R^m. size(T) is the distance s from −L to V in the maximum norm. If s = 0, then c = 0 reaches the value 0. If s > 0, the open ball of radius s around −L is convex and does not meet the subspace V, so there are c ≠ 0 and β with c·v ≥ β for v ∈ V and c·x < β for x in the ball. A linear function bounded below on a subspace is 0 there, so Σ c_r ν_r = 0 and β ≤ 0.
The supremum of c·x over the ball is −c·L + s Σ|c_r|, hence −c·L + s Σ|c_r| ≤ 0. Divide by Σ|c_r|: a feasible c with Σ c_r L_r ≥ s.
*2* is the definition of size(T), whose minimum exists.
*3.* (ii) ⇒ (i) is trivial. (i) ⇒ (ii): choose for each T a minimiser, for instance the one of least Euclidean norm, which is unique as the minimisers form a closed convex set. (i) ⇔ (iii) by 2, once the maximum exists: each L_r is continuous on [T_a, T_b], since k_f,r and k_b,r are continuous and > 0 there by the definition of a tested entry, and |size(T) − size(T')| ≤ max_r |L_r(T) − L_r(T')|, so size is continuous on a compact interval. *4* is the same with the minimum. ∎

**From one T to a range.** Part 1 gives a lower bound of size(T) from any feasible c, that is Σ_r c_r ν_r = 0 and Σ_r |c_r| ≤ 1, and an upper bound from any γ. On a short interval J the checker does the following. [program: `balance_check.py`]

- *Upper bound on J.* Take γ_k(T) = α_k + ε_k/T with rational α, ε. For an entry with one rate on each side, L_r + ν_r·γ has the form p + q ln T + r/T. Its derivative (qT − r)/T² vanishes at most at T = r/q (or everywhere), so its extreme values on J are at the two ends or there, and all are enclosed in ball arithmetic. For an entry with a sum of rates, an enclosure by the mean value theorem on J, halved as needed.
- *Lower bound on J.* Take a fixed c ≠ 0 with Σ c_r ν_r = 0. The function Σ c_r L_r / Σ|c_r| is bounded below on J in the same way; the division by Σ|c_r| makes c feasible in part 1.
- The intervals J cover [T_a, T_b]. The maximum over the J of the upper bounds is an upper bound of max size, and the minimum of the lower bounds one of min size. A lower bound of max size and an upper bound of min size need one T each.

**Status of the ingredients.**

- Theorem K1. [paper: above]
- The bounds at the T and on the intervals J, for explicit c, α, ε. [program: `balance_check.py`, exact rationals and 256-bit balls]
- That the entries in the program are those of the file. [program: `mechanism.py`; it reads the text, and no proof says that it reads it as every other program does]

**Constants.** *Inputs:* the printed A, n, E of the tested lines, cal/R, and the range. The thermo file enters size(T) only through the choice of the entries (elements and phases), not through an energy. *Proof parameters:* c, α, ε, the intervals J.

**What it does not say.** It does not say that a mechanism is wrong. The authors may have chosen measured rates for both directions on purpose. It does not say which entry, or which of its two rates, is at fault. F = 2 is our choice. Untested lines may be better or worse.

**Weakest link.** The definition of a tested entry: the sums over DUPLICATE lines, and what is left out. After that the reading of the file: a misread exponent changes size(T) and no later step would notice.

## K2. How many entries to leave out

**Setting.** As in K1, at one fixed T, with E the finite set of tested entries of a file. Let λ = ln F ≥ 0. A set S ⊆ E is *admissible* if some γ ∈ R^K has |L_r(T) + Σ_k ν_kr γ_k| ≤ λ for all r ∈ E∖S. Define

    N(T, F) = min { |S| : S ⊆ E admissible }.

E is admissible, so N is defined. In words: whatever thermodynamic data one takes at T, at least N tested entries have k_f/k_b further than a factor F from Kc, and for some data exactly N have.

A *cycle* is c ∈ R^E with Σ_r c_r ν_r = 0. It is *violating* if |Σ_r c_r L_r(T)| > λ Σ_r |c_r|. Its support is supp c = { r : c_r ≠ 0 }. A cycle c ≠ 0 is *elementary* if no cycle c' ≠ 0 has a support strictly inside supp c; up to a factor there are finitely many. Let 𝒞 be the finite set of supports of violating elementary cycles.

**Theorem K2.**

1. *(integer program)* S is admissible if and only if it meets every set in 𝒞. So N(T, F) = min { Σ_r x_r : x ∈ {0,1}^E, Σ_{r∈C} x_r ≥ 1 for every C ∈ 𝒞 }.
2. *(lower bound)* Let C_1, …, C_p be supports of violating cycles and y_1, …, y_p ≥ 0 with Σ_{i: r∈C_i} y_i ≤ 1 for every r ∈ E. Then N(T, F) ≥ ⌈Σ_i y_i⌉.
3. *(with a case distinction)* Let (O_j, H_j), j = 1, …, l, be pairs of disjoint subsets of E such that every S ⊆ E has O_j ⊆ S and H_j ∩ S = ∅ for at least one j. For each j let C_i and y_i be as in 2, but with every C_i disjoint from O_j and the condition on y only for r ∉ H_j. Then N(T, F) ≥ min_j ( |O_j| + ⌈Σ_i y_i⌉ ).
4. *(upper bound)* An S and one γ with |L_r + ν_r·γ| ≤ λ for r ∉ S give N(T, F) ≤ |S|.
5. *(no thermo file)* For a given set E, N(T, F) depends only on the ν_r and the printed rates of the entries, not on any Gibbs energy, enthalpy or entropy. (Which lines are entries depends on the elements and phases in the thermo file, see K1.)
6. *(several files)* Let E be the disjoint union of E₁ and E₂. Then N_E(T, F) ≥ N_{E₁}(T, F) + N_{E₂}(T, F). The right side is the least number left out if E₁ and E₂ may each have their own γ.
7. *(more entries)* If E ⊆ E', then N_E ≤ N_{E'}.

*n-heptane at T = 1000 K*, N_C7 for the 2014 tested entries of LLNL n-heptane 3.1:

    (K2a)  196 ≤ N_C7(1000, 2) ≤ 227   of 2014 entries
    (K2b)  80 ≤ N_C7(1000, 10) ≤ 80   of 2014 entries
    (K2c)  11 ≤ N_C7(1000, 1000) ≤ 11   of 2014 entries

*iso-octane at T = 1000 K*, N_C8 for the 3063 tested entries of LLNL iso-octane 3:

    (K2d)  255 ≤ N_C8(1000, 2) ≤ 336   of 3063 entries
    (K2e)  99 ≤ N_C8(1000, 10) ≤ 156   of 3063 entries

*Two files added up.* 1270 of the entries of iso-octane have the same equation as a tested entry of n-heptane. The files are related, so adding (K2a) and (K2d) would count the same reaction twice. Let E_rest be the other 1793 entries of iso-octane, and N_rest its number:

    (K2f)  108 ≤ N_rest(1000, 2) ≤ 140   of 1793 entries
    (K2g)  48 ≤ N_rest(1000, 10) ≤ 64   of 1793 entries

For the 2014 + 1793 = 3807 entries together, if each file may have its own γ, the least number to leave out is the sum of the two:

    (K2h)  304 ≤ N_C7(1000, 2) + N_rest(1000, 2) ≤ 367   of 3807 entries
    (K2i)  128 ≤ N_C7(1000, 10) + N_rest(1000, 10) ≤ 144   of 3807 entries

Let N_common be the least number if one γ must serve all 3807 entries. By part 6, N_common(1000, 2) ≥ 304 and N_common(1000, 10) ≥ 128. The upper ends of (K2h) and (K2i) say nothing about N_common.

*Three other files at T = 1000 K*, F = 2, with few tested entries:

    (K2j)  14 ≤ N_CRECK(1000, 2) ≤ 14   of 528 entries
    (K2k)  2 ≤ N_DLR(1000, 2) ≤ 2   of 25 entries
    (K2l)  0 ≤ N_H2(1000, 2) ≤ 0   of 17 entries

At F = 10 the record has 0, 2 and 0 for these three.

Record: `experiments/count_all/results.json`, "as printed". The upper ends of K2h and K2i are the sums of the two upper ends there; the record states only the lower sums.

**What is not tested.** Of the 2827 lines of n-heptane, 808 are in no entry: 35 depend on pressure, 412 have REV with A = 0, 185 are reversible without REV, 176 are irreversible without a line for the other direction. Of the 3796 lines of iso-octane, 728 are in no entry: 658 have REV with A = 0, 38 are reversible without REV, 32 are irreversible.
In CRECK 13397 of 14462 lines and in DLR 455 of 505 lines are in no entry. By part 7 a further entry could only raise N, as long as it leaves the tested entries as they are.

**Proof.** *1.* By Theorem K1, parts 1 and 2, for the entries E∖S: S is admissible iff |Σ c_r L_r| ≤ λ Σ|c_r| for every cycle c with supp c ∩ S = ∅. So an admissible S meets the support of every violating cycle, in particular every C ∈ 𝒞. Conversely let S be not admissible. Then some violating cycle c has supp c ∩ S = ∅.
Every cycle is a finite sum c = Σ_i cⁱ of elementary cycles whose entries have the sign of those of c or are 0 [literature: conformal decomposition; Rockafellar 1969]. Hence Σ_r |c_r| = Σ_i Σ_r |cⁱ_r|. If no cⁱ were violating, |Σ_r c_r L_r| ≤ Σ_i |Σ_r cⁱ_r L_r| ≤ λ Σ_i Σ_r |cⁱ_r| = λ Σ_r |c_r|, a contradiction. So some cⁱ is violating, with support in supp c, and S misses it.
*2.* Let S be admissible, x its indicator. By the first half of 1, Σ_{r∈C_i} x_r ≥ 1 for each i. So |S| = Σ_r x_r ≥ Σ_r x_r Σ_{i: r∈C_i} y_i = Σ_i y_i Σ_{r∈C_i} x_r ≥ Σ_i y_i, and |S| is an integer.
*3.* Let S be admissible and j a pair with O_j ⊆ S, H_j ∩ S = ∅. Then |S| = |O_j| + Σ_{r∉O_j} x_r, and x_r = 0 on H_j. As the C_i avoid O_j, the computation of 2 over r ∉ O_j ∪ H_j gives Σ_{r∉O_j} x_r ≥ Σ_i y_i.
*4* is the definition. *5:* γ is bound by the quantifier in the definition of admissible, and L_r and ν_r contain no thermo data.
*6.* If S is admissible for E with γ, then S ∩ E_i is admissible for E_i with the same γ, so |S| = |S ∩ E₁| + |S ∩ E₂| ≥ N_{E₁} + N_{E₂}. With separate γ the two problems are independent, and the minimum of the sum is the sum of the minima. *7* is the same with S ∩ E. ∎

**Status of the ingredients.**

- Theorem K2. [paper: above]
- That each cycle used is one (Σ c_r ν_r = 0) and is violating, the conditions on y, the case distinction, and the inequalities of 4. [program: `balance_count_check.py`; for the lower ends of K2a and K2b the checker with a case distinction, `experiments/count1/tree_check.py`]
- K2a: the lower end 196 comes from a search in the harder problem in which every rate parameter may also move within its last printed digit. There N can only be smaller, so 196 holds for the printed values.

**Constants.** *Inputs:* the printed rates of the tested entries, T and F. *Proof parameters:* the cycles, y, the case distinction, S and γ.

**What it does not say.** It does not say that a mechanism is wrong, which entries are at fault, or that the N entries are the same for every thermo data. Explicit reverse rates may be deliberate. F = 2 is our choice, so F = 10 stands beside it. Numbers at different T must not be added.

**Weakest link.** The set of tested entries, as in K1. Then the lower ends K2a and K2b (and with them K2h and K2i), which rest on the checker with a case distinction, a prototype outside `src/`.

# Collision limit

## K3. Collision limit

**Setting.** *The model rate.* Each species A has two numbers σ_A > 0 (in Å = 10⁻⁸ cm) and ε_A > 0 (in K, the well depth divided by k_B), and a molar mass M_A in g/mol. For two reactants A, B put

    σ = (σ_A + σ_B)/2,    ε = (ε_A ε_B)^½,    μ = M_A M_B/(M_A + M_B),    x = T/ε,
    Ω(x) = 1.16145 x^(−0.14874) + 0.52487 exp(−0.7732 x) + 2.16178 exp(−2.43787 x),
    k_LJ(T) = η_AB · 10⁻¹⁴ N_A σ² ( 8π R T/(10⁻³ μ) )^½ Ω(T/ε)      in cm³/(mol s),

with σ in Å, N_A = 6.02214076·10²³, R as in the common setting, η_AB = 1 for A ≠ B and η_AA = ½. So k_LJ is η_AB times N_A σ² (8π k_B T/m)^½ Ω, with the reduced mass m of one pair. Without η_AB and Ω this is the rate constant for collisions of hard spheres of diameter σ; Ω is the correction for a Lennard-Jones potential.
The ½ belongs to the convention that A + A → products has the rate k[A]², not ½k[A]². Exactly n molecules have n(n − 1)/2 pairs; the law of mass action takes n²/2, the value for large n.
Ω is a printed fit for the reduced collision integral (2,2)\* [literature: Neufeld, Janzen and Aziz 1972, for 0.3 ≤ x ≤ 100]. Here the formula is the *definition*; that it is close to an integral is not used. σ_A and ε_A are the numbers in the transport file of the mechanism, M_A is the sum of the atomic weights of its atoms: H 1.008, HE 4.0026, C 12.011, N 14.007, O 15.999, AR 39.95, exactly these decimals [literature: IUPAC 2021, abridged values; Prohaska et al. 2022]. These six elements are all that occur in the three files.

*Directions.* Each line is read in both directions, unless it is irreversible. A direction is *tested* if it has two reactant molecules A + B and nothing else on that side, apart from a falloff sign (+M). Its rate constant k(T), in cm³/(mol s), is

- the printed Arrhenius rate, forward, or the printed REV rate, backward;
- without REV, backward: k_f/Kc, with ln Kc = −Σ_k ν_kr g_k(T) + (Σ_k ν_kr) ln( p₀/(R T·10⁶) ), p₀ = 101325 Pa (so p₀/(R T·10⁶) is in mol/cm³), and g_k the function (g) of section K4 with the coefficients of the thermo file: the low range for T ≤ Tmid, the high range for T > Tmid;
- for a falloff line (+M), the printed high-pressure rate constant k_inf(T), backward k_inf/Kc, and nothing else of the line (no falloff line of the files below has a REV rate);
- for several lines with the same two sides and the same form of rate (both falloff or both not), the sum.

Not tested: directions with one reactant, with three or more, or with A + B + M; directions with A = 0; and directions with a reactant for which the transport file has several entries that differ (100 in n-heptane).
For a compact interval I of temperatures let s_d(I) = sup over T ∈ I of k(T)/k_LJ(T). At a Tmid k may jump; the value there is that of the low range, and the limit from above is a limit of values in I, so the supremum covers it if T > Tmid occurs in I. Below, s_d without I means I = [500 K, 2000 K].

*Pairs.* For a pair {A, B}, let S_AB(T) be the sum of k over all tested directions with these reactants, whatever the products, with k_inf for falloff lines; s_AB(I) = sup over T ∈ I of S_AB/k_LJ, and s_AB is that for I = [500 K, 2000 K].

**Falloff.** With k_0, k_inf Arrhenius rates and [M] = Σ_k e_k c_k, e_k ≥ 0, a falloff line has

    k(T, [M]) = k_inf · Pr/(1 + Pr) · 𝓕,      Pr = k_0 [M]/k_inf,

with 𝓕 = 1 (Lindemann), or Troe: log₁₀𝓕 = L/(1 + y²), L = log₁₀ Fcent(T), y = X/(N − 0.14 X), X = log₁₀ Pr − 0.4 − 0.67 L, N = 0.75 − 1.27 L, with 𝓕 = 1 where N = 0.14 X. Where Pr = 0, that is [M] = 0 or k_0 = 0, we define k = 0.
For Troe k_inf is in general not the limit of this formula: as Pr → ∞, 𝓕 → Fcent^(1/(1 + 1/0.14²)), about Fcent^0.019. This limit is 1 exactly where Fcent = 1; at every other T the formula does not tend to k_inf. We call k_inf the printed high-pressure rate constant for this reason.
None of the three files below has a PLOG line, and the two for which part 3 is stated have no SRI line; both cases are in [`falloff-pressure.md`](falloff-pressure.md).

**Theorem K3.** Let F > 0 and 0 < T_a < T_b.

1. *(one direction on a range)* Let I = [T_a, T_b] be the union of closed intervals J_1, …, J_n such that no Tmid is inside one of them. For each i let a number u_i ≤ ln F satisfy ln k(T) − ln k_LJ(T) ≤ u_i for all T ∈ J_i, where at the ends of J_i the coefficients are those that count inside J_i. If T_a is a Tmid, let the inequality also hold at T_a with the low range. Then k(T) ≤ F k_LJ(T) for all T ∈ I, and s_d(I) ≤ F. If k(T*) > F k_LJ(T*) at one T* ∈ I, then s_d(I) > F.
2. *(total of a pair)* The same holds with S_AB in place of k and s_AB(I) in place of s_d(I).
3. *(total at every pressure and in every mixture)* Let the directions with reactants A + B be: directions j with rate constants k_j(T) that do not depend on [M], and falloff lines i with k_inf,i > 0, k_0,i ≥ 0 and, for Troe, Fcent,i > 0 on the range. Let U_i(T) = k_inf,i(T) for Lindemann and k_inf,i(T)·max(1, Fcent,i(T)) for Troe, backward each divided by Kc,i(T). If Σ_j k_j(T) + Σ_i U_i(T) ≤ F k_LJ(T) for all T in the range, then for all T in the range and all concentrations c ≥ 0

       Σ_j k_j(T) + Σ_i k_i(T, [M]_i) ≤ F k_LJ(T).

*Numbers for [500 K, 2000 K].* LLNL hydrogen has 28 tested directions, GRI-Mech 3.0 has 558, LLNL n-heptane has 3814. #{…} is a number of directions or pairs.

    (K3a)  28 ≤ #{ d : s_d ≤ 1 } ≤ 28   of 28 directions, LLNL hydrogen
    (K3b)  555 ≤ #{ d : s_d ≤ 1 } ≤ 555   of 558 directions, GRI-Mech 3.0
    (K3c)  558 ≤ #{ d : s_d ≤ 10 } ≤ 558   of 558 directions, GRI-Mech 3.0
    (K3d)  3808 ≤ #{ d : s_d ≤ 10 } ≤ 3808   of 3814 directions, LLNL n-heptane

The three directions of GRI-Mech 3.0 with s_d > 1, and the tested direction of n-heptane with the largest s_d (the record has s_d ≤ 100 for all others but C2H+H(+M)=>C2H2(+M), and for that one an upper bound 178.2979 of the total of the pair C2H + H; this direction is the only channel of that total in the record, so the bound holds for its s_d itself):

    (K3e)  4.0181463 ≤ s_d   for H2O2+OH=>H2O+HO2, GRI-Mech 3.0, at 2000 K
    (K3f)  2.4775020 ≤ s_d   for C2H+OH=>C2H2+O, GRI-Mech 3.0, at 500 K
    (K3g)  1.1023214 ≤ s_d   for CH2+H(+M)=>CH3(+M), GRI-Mech 3.0, at 500 K
    (K3h)  5609.633 ≤ s_d   for CH3+NC3H7(+M)=>C4H10(+M), LLNL n-heptane, at 500 K

(K3g) and (K3h) are about k_inf, a printed rate constant, and not about a rate at any pressure. (K3f) is a backward direction without REV: its cause may be the forward rate or the thermo data. Totals of pairs:

    (K3i)  24 ≤ #{ {A,B} : s_AB ≤ 1 } ≤ 24   of 24 pairs, LLNL hydrogen
    (K3j)  358 ≤ #{ {A,B} : s_AB ≤ 1 } ≤ 358   of 361 pairs, GRI-Mech 3.0
    (K3k)  361 ≤ #{ {A,B} : s_AB ≤ 10 } ≤ 361   of 361 pairs, GRI-Mech 3.0

Part 3 is of interest for pairs with a falloff line. GRI-Mech 3.0 has 28 such pairs to which it applies. All 28 satisfy its hypothesis with F = 2:

    (K3l)  28 ≤ #{ {A,B} : total ≤ 2 k_LJ at every pressure and in every mixture } ≤ 28   of 28 pairs, GRI-Mech 3.0

In LLNL hydrogen there are 2 such pairs, and both satisfy it with F = 1. Part 3 says nothing for pairs with a line A + B + M: 12 pairs in GRI-Mech 3.0, 4 in LLNL hydrogen. Such a line adds k(T)[M] to the total, with [M] = Σ_k e_k c_k. This has no bound if k(T) > 0 and some e_k > 0, and if no negative term cancels it. All this holds for these 16 pairs: every printed A is > 0, and although some lines set the efficiencies of a few species to 0, every species that a line does not name has efficiency 1.

Records: `experiments/survey1/results/llnl-h2.json`, `experiments/survey1/results/gri30.json` and `experiments/survey1/results/heptane.json`, "collision", "500-2000".

**Proof.** *1.* Let T ∈ I. If T is no Tmid, it lies in some J_i, whose coefficients are those of k(T), and k/k_LJ ≤ e^{u_i} ≤ F. If T > T_a is a Tmid, it is the right end of some J_i, on which the low range counts, as in k(T). If T = T_a is a Tmid, the extra hypothesis applies. The second statement is the definition of a supremum. *2* is the same.
*3.* Fix T and c ≥ 0; then [M]_i ≥ 0 and Pr ≥ 0. If Pr = 0, k_i = 0 ≤ U_i. If Pr > 0, then 0 < Pr/(1+Pr) < 1. For Lindemann k_i < k_inf,i. For Troe log₁₀𝓕 = L/(1+y²) lies between 0 and L, so 𝓕 ≤ max(1, 10^L) = max(1, Fcent,i), also in the case 𝓕 = 1. A division by Kc,i(T) > 0 does not depend on [M]. Add the inequalities. ∎

*How u_i is found.* On J_i, ln k − ln k_LJ is a sum of a constant, a multiple of ln T, a multiple of 1/T, the polynomial of the g_k, and −ln Ω(T/ε). Each is enclosed in ball arithmetic, with the mean value theorem where that is narrower; an interval that does not pass is divided. For sums the enclosures of the exponentials are added. [program: `collision_check.py`, `collision_total_check.py`]

**Status of the ingredients.**

- Theorem K3. [paper: above; Troe, Lindemann, SRI and PLOG: [`falloff-pressure.md`](falloff-pressure.md), Propositions 1 and 3]
- The inequalities on each J_i, and the values at one T. [program: `collision_check.py`, `collision_total_check.py`]
- Ω, and the combination rules for σ and ε. [definition; the literature is only the reason to choose it]

**Constants.** *Inputs:* the rate parameters, NASA coefficients, σ_A, ε_A of the files, the atomic weights, N_A, R, p₀, the coefficients of Ω. *Proof parameters:* the intervals J_i. The transport files are fixed by SHA-256: hydrogen `cff4bd92fe559e507f6636fd20d2508e57e299eec683ee12a08b9524b199d081`, GRI-Mech 3.0 `e2ef4437568311ad0ba6c2311a564966c9accb2b43ea3157b764c1e8febc5825`, n-heptane `5af79e31c8b993ae9b0825cd930184de38a541fc9a14f8a02b55935a90b272e7`.

**What it does not say.** k_LJ is a yardstick and not a physical upper bound: attraction between dipoles or ions, or quantum effects, can make a true rate larger. For a falloff line parts 1 and 2 are about k_inf and not about a rate at a pressure.
A total can be compared with k_LJ in the physical sense only if its channels compete for the same collisions, which is not checked. A rate below k_LJ need not be right.

**Weakest link.** The choice of k_LJ as a limit, which is a model and not mathematics. Inside the mathematics: the factor ½ for A = A, which rests on the convention r = k[A]², and the reading of σ and ε.

# Ignition

## K4. Ignition delay

**Setting.** A closed vessel of constant volume without heat loss, filled with a uniform ideal gas. The state is x = (c_1, …, c_K, T), with c_k in mol/cm³ and T in K. Species with net change ν_kr = 0 in every line (*inert*) are among the K, also those that are written as a collider, such as AR in H + O2 + AR ⇌ HO2 + AR.

*Thermo data.* Each species has seven coefficients a_1, …, a_7 for a low and seven for a high range of T, which meet at Tmid. **One set per species is used, chosen at T₀: the high one if Tmid ≤ T₀, else the low one.** With them

    cv_k(T)/R = a_1 − 1 + a_2 T + a_3 T² + a_4 T³ + a_5 T⁴
    u_k(T)/R = (a_1 − 1) T + a_2 T²/2 + a_3 T³/3 + a_4 T⁴/4 + a_5 T⁵/5 + a_6
    g_k(T) = a_1 (1 − ln T) − a_2 T/2 − a_3 T²/6 − a_4 T³/12 − a_5 T⁴/20 + a_6/T − a_7                    (g)

Let (T_lo, T_hi) be the open interval on which the chosen sets of all K declared species are valid. (`reactor.py` forms it from all of them, also from a species that it drops; see gap G15.)

*Rates.* In K4 and K5 all coefficients a_kr, b_kr are integers ≥ 0, and every printed A of a rate that is used (k_f, k_b, k_0, k_inf) is > 0; both hold for the two files, and `reactor.py` refuses other ones. For line r let m_r = Σ_k e_kr c_k if it has a third body +M (e_kr = 1 unless the file prints another value ≥ 0; the sum is over all K species), else m_r = 1. The net rate is

    q_r = m_r ( k_f,r Π_k c_k^{a_kr} − k_b,r Π_k c_k^{b_kr} )      in mol/(cm³ s).

- k_f,r is the printed Arrhenius rate, or for a falloff line (+M) k_inf·Pr/(1+Pr)·𝓕 as in K3 with [M] = Σ_k e_kr c_k, and m_r = 1. The Troe parameters a, T₃, T₁ and, if printed, T₂ give Fcent = (1−a) exp(−T/T₃) + a exp(−T/T₁) + exp(−T₂/T), the last term absent if T₂ is not printed.
- k_b,r is 0 for an irreversible line; the printed Arrhenius rate for a line with REV; else k_f,r/Kc,r, with k_f,r the full falloff rate and

      Kc,r = exp( −Σ_k ν_kr g_k(T) ) · ( p₀/(R T·10⁶) )^{Σ_k ν_kr},      p₀ = 101325 Pa.

- DUPLICATE lines are separate lines, whose rates add.

*The differential equation.*

    dc_k/dt = ω_k := Σ_r ν_kr q_r ,    k = 1, …, K,
    dT/dt = − Σ_k u_k(T) ω_k / Σ_k cv_k(T) c_k ,                                          (ODE)

both sums over all K species. *Initial state:* T(0) = T₀ and c_k(0) = (n_k/Σ_j n_j) · p/(R T₀·10⁶), with n_k = 0 for every species not named.

*Domain.* D is the open set of all x ∈ R^{K+1} with T_lo < T < T_hi, Σ_k cv_k c_k > 0, and for each falloff line k_inf + k_0[M] ≠ 0 and, for Troe, k_0[M]/k_inf > 0, Fcent > 0 and N ≠ 0.14 X. The exponents of the concentrations are integers ≥ 0. The exponents n of T are real numbers, for example 2.67 and −1.40 in the hydrogen file, and Tⁿ = exp(n ln T) is analytic for T > 0. So the right side of (ODE) is real-analytic on D. (With an exponent ½ of a concentration it would not be, and solutions need not be unique.) Concentrations may be negative in D. The initial state is in D. So through it there is exactly one maximal solution in D [literature: Picard-Lindelöf].
Write H(x) = Σ_k cv_k(T) c_k, the sum over all K species. Let D' be defined as D, but with H ≠ 0 in place of H > 0. D' is open, D ⊆ D', and the right side of (ODE) is real-analytic on D' too, because it only divides by H. We need D' because on the tube the programs show H ≠ 0 and not the sign of H. They test the sign at the start only.

*The delay.* For a rise ΔT > 0,

    τ = min { t ≥ 0 : the solution exists on [0, t] and T(t) = T₀ + ΔT },

defined if the set is not empty; it is closed in the interval of existence, so the minimum exists.

**The three cases.** All have ΔT = 400 K. The numbers are exact.

| | file | T₀ | p | n_k | species, lines | (T_lo, T_hi) |
|---|---|---|---|---|---|---|
| hydrogen | LLNL hydrogen 1b | 1100 K | 101325 Pa | H2 2, O2 1, N2 3.76 | 10 (9 kept), 21 | (1000, 1710) K |
| methane, 1 atm | GRI-Mech 3.0 | 1500 K | 101325 Pa | CH4 1, O2 2, N2 7.52 | 53, 325 | (1478, 3000) K |
| methane, 10 atm | GRI-Mech 3.0 | 1500 K | 1013250 Pa | CH4 1, O2 2, N2 7.52 | 53, 325 | (1478, 3000) K |

*The sign of H at t = 0.* Only the species named in the case have c_k(0) ≠ 0. With the coefficients of the files, all of the high range:

| | cv_k(T₀)/R of the species present, exact | H(x(0))/R ≥, in mol/cm³ |
|---|---|---|
| hydrogen | H2 2.6833545859852, O2 3.2420949236265, N2 3.0000626402009 | 3.25954e-05 |
| methane, 1 atm | CH4 9.874274296875, O2 3.3989938846625, N2 3.1861203930625 | 3.13792e-05 |
| methane, 10 atm | CH4 9.874274296875, O2 3.3989938846625, N2 3.1861203930625 | 3.13792e-04 |

The last column is rounded down. All terms are > 0, so H(x(0)) > 0. K5 starts at the state of the first row. [program: `reactor.py` refuses H(x(0)) ≤ 0, in fractions; the recorded runs are older than that, see gap G13. Apart from it, `tests/test_start_in_domain.py` computes the table from the files, in fractions]

**Theorem K4.** *Hypothesis:* the mechanism and thermo files are those with the SHA-256 in the common setting, each decimal in them is the rational number that it denotes, and R, cal, p₀, the unit factors and all formulas are exactly those written above.
Then in each of the three cases there are rational numbers 0 < a* < b*, the ends in the certificate, such that the maximal solution in D exists at least on [0, b*], T(t) < T₀ + 400 K on [0, a*] and T(b*) > T₀ + 400 K. So τ is defined and a* < τ < b*. The decimals below are a* rounded down and b* rounded up:

    (K4a)  7.82903318798869796546342e-05 ≤ τ ≤ 7.82903318798869796546503e-05   s, hydrogen, 1 atm
    (K4b)  1.10020155838986887224850e-03 ≤ τ ≤ 1.10020155838986887224882e-03   s, methane, 1 atm
    (K4c)  1.72156346870215747409058e-04 ≤ τ ≤ 1.72156346870215747409111e-04   s, methane, 10 atm

Records: K4a `experiments/vign1/certificates/hydrogen-1100K.json`, fields `a`, `b`, `tick`: a* = a/2¹⁰⁰ s and b* = b/2¹⁰⁰ s. K4b and K4c: the outputs of `check_frame.py`, in the logs listed in `experiments/vign1/records/README.md`, with a* and b* as fractions; `tests/test_vign1_blind.py` compares the decimals with [`validated-ignition.md`](validated-ignition.md) and with a separate computation, `experiments/vign1/blind/result.json`. See gap G5.

These digits depend on the hypothesis. With p₀ = 1 bar, with another calorie, with R cut to ten digits or with the file's numbers rounded to doubles the model is another one, and nothing here says that its delay lies in the same interval.

**Lemma 1 (fewer variables).** Let n_ek be the number of atoms of element e in species k, and let every line conserve atoms: Σ_k n_ek ν_kr = 0. Then Σ_k n_ek c_k and Σ_k u_k(T) c_k are constant along (ODE).
Inert species keep their initial values. From the list take the energy and one row for each element e that occurs in a species that is not inert. (An element that occurs in inert species only, such as N in the hydrogen case, gives no equation.) Choose as many *base species* as there are rows, none of them inert, and call the other concentrations of species that are not inert *free*. Let U ⊆ D' be an open set of full states (T, c_1, …, c_K) on which the square matrix B(T) with the rows (n_ek)_k and (u_k(T))_k, k over the base species, is regular. There the conserved quantities, *with their values at the initial state of the case*, give the base concentrations as a real-analytic function β of T and the free ones. For y = (T, free concentrations) let Φ(y) be the full state with T and the free concentrations from y, the base concentrations β(y), and each inert species k at its initial value c_k(0), which may be 0. So Φ goes from the reduced space to the full one, and Φ⁻¹(U) is an open set of the reduced space. On Φ⁻¹(U) let x' = f(x) be the equations for T and the free species of (ODE), taken at Φ(x).
Then: the free part of the solution of (ODE) from the initial state (that is, T and the free concentrations) solves x' = f(x) as long as the solution is in U; and if y solves x' = f(x) from the free part of the initial state and stays in Φ⁻¹(U), then Φ(y) is the solution of (ODE).
*Proof.* The conserved quantities: Σ_k n_ek ω_k = Σ_r q_r Σ_k n_ek ν_kr = 0, and d/dt Σ u_k c_k = Σ u_k ω_k + (Σ cv_k c_k) dT/dt = 0, as u_k' = cv_k; this needs H ≠ 0 and not its sign. The first claim follows by insertion. (For a solution with other values of the conserved quantities it is no longer guaranteed, as β would be another function. It can still hold in special cases.) For the second, let V be the right side of (ODE) at Φ(y). Both V and the derivative of Φ(y(t)) are in the kernel of the differentials of the chosen conserved quantities, both have the component 0 for every inert species, and they have the same components for T and the free species. A vector in that kernel is determined by its components for T, the free and the inert species, because B is regular. (Without the inert components it is not: an inert isomer could take the place of a base species.) So they are equal. ∎
[That B is regular on the whole tube of Lemma 2 is checked there: a regular matrix of atoms and one number that is not 0, [program]. The formulas for β are in [`ignition-model.md`](ignition-model.md) §1.6.]
Hydrogen has 6 free variables, methane 48.

**Lemma 2 (moving frame).** Let f be continuously differentiable on an open set, J its Jacobian, x(0) given. Let 0 = t_0 < t_1 < … < t_n = b. Let p be on each [t_{i−1}, t_i] a polynomial in t with values in R^N, S a fixed diagonal matrix with positive entries, and P(t) a continuous matrix function, on each [t_{i−1}, t_i] a polynomial and invertible.
Let ρ_i > 0 be constants on each interval and w(t) ∈ R^N be positive and linear on each interval. p, w and ρ may jump at a joint t_i; there p⁻, w⁻ are the values from the left and p⁺, w⁺ those from the right, and we require

    w⁺ ≥ w⁻ + |P⁻¹| S⁻¹ |p⁺ − p⁻|     at each joint, and at t = 0 with p⁻ = x(0), w⁻ = 0.                    (J)

Suppose, on each closed interval, with the values that belong to it:

- (i) f is defined on the tube B(t) = { y : |y_i − p_i(t)| ≤ ρ_i for all i };
- (ii) for all y ∈ B(t) the matrix P⁻¹( S⁻¹ J(y) S P − P' ) has its diagonal entries ≤ M_ii and the absolute values of the other entries ≤ M_ij, and |P⁻¹| S⁻¹ |p' − f(p)| ≤ g, entry by entry;
- (iii) w_i' > Σ_j M_ij w_j + g_i for every i;
- (iv) S_i Σ_j |P_ij| w_j < ρ_i for every i;

Then the solution of x' = f(x) from x(0) exists on [0, b], and |x_i − p_i| ≤ S_i Σ_j |P_ij| w_j < ρ_i there.

*Proof.* Let z = P⁻¹S⁻¹(x − p). While x is in the tube, x' − p' = f(x) − f(p) − (p' − f(p)) = A(x − p) − (p' − f(p)), with A = ∫₀¹ J(p + θ(x − p)) dθ, because the segment from p to x is in the tube. So

    z' = P⁻¹( S⁻¹ A S P − P' ) z − P⁻¹S⁻¹( p' − f(p) ).

The matrix is the mean over θ of the matrices in (ii), so it obeys the same bounds. Suppose |z_i| ≤ w_i for all i does not hold as long as the solution exists. Let t* be the infimum of the times at which it fails. Then |z_i(t*)| ≤ w_i(t*) for all i, with the values from the right: at t = 0 and at a joint by (J), elsewhere by continuity. By (iv) x is inside the tube at t* and shortly after.
For some i there are times t ↓ t* with |z_i(t)| > w_i(t), so |z_i(t*)| = w_i(t*) > 0 with w taken from the right, and the right derivative satisfies |z_i|'(t*) ≥ w_i'(t*). But at t*, |z_i|' ≤ M_ii w_i + Σ_{j≠i} M_ij w_j + g_i < w_i', a contradiction.
So |z| ≤ w and by (iv) x stays in the tube, whose graph over [0, b] is a finite union of compact sets and lies in the domain of f; hence the solution cannot end before b. ∎

**Lemma 3 (the event).** Let W(t) = S_T Σ_j |P_Tj| w_j be the bound for T, and 0 ≤ a < b. Suppose p_T(b) − W(b) > T₀ + ΔT and,

- if a > 0: p_T + W < T₀ + ΔT on [0, a], where at a joint, also at t = a, the values from one side are enough;
- if a = 0: only T₀ < T₀ + ΔT, that is ΔT > 0. Here p_T(0) + W(0) may be above T₀ + ΔT.

Then τ is defined and a < τ < b. *Proof.* By Lemma 2, |T − p_T| ≤ W, at a joint with the values from either side. So T < T₀ + ΔT on [0, a], for a = 0 because T(0) = T₀, and T(b) > T₀ + ΔT; T is continuous. Any larger number in place of W will do too. ∎

**Proof of Theorem K4**, with a = a* and b = b*. *The solution stays in the tube.* A certificate gives p, S, the values from which P is made, and a width from which ρ follows. The checker makes w itself and verifies it. It proves the hypotheses of Lemmas 2 and 3 for f of Lemma 1. It also proves that each closed tube B(t) lies in Φ⁻¹(U), that is, Φ maps it into U: T is in (T_lo, T_hi), B(T) is regular, H ≠ 0, and the falloff formulas are defined. (For T the program uses the ranges of all declared species. The version of the recorded runs used only those of the species that it keeps. `tests/test_declared_ranges.py` checks apart from it that a dropped species has no smaller range; see gap G15.) So the solution of x' = f(x) exists on [0, b*] and stays in the tube, and by Lemma 1 Φ of it is the solution x(t) of (ODE) in D'.
*It lies in D.* The function t ↦ H(x(t)) is continuous on [0, b*]: x is continuous, and each cv_k is one polynomial during the whole run, because the range of the NASA coefficients is chosen once, at T₀. It is never 0, as x(t) is in D'. It is > 0 at t = 0 by the table above. So it is > 0 on [0, b*], and x(t) is in D there. Hence the maximal solution in D exists at least on [0, b*], and Lemma 3 gives the event. ∎
At other points of the tube we claim H ≠ 0 only.

**Status of the ingredients.**

- Lemmas 2 and 3. [paper: above, and [`validated-ignition.md`](validated-ignition.md) §2]
- Lemma 1. [paper: above, and [`ignition-model.md`](ignition-model.md) §1.6]
- H(x(0)) > 0. [program: `reactor.py`, in fractions, since 1 January 2027; and apart from it `tests/test_start_in_domain.py`]
- (T_lo, T_hi) of the table is valid for every declared species, also for a dropped one. [program: `reactor.py`, since 1 January 2027; and apart from it `tests/test_declared_ranges.py`, from the files]
- Hypotheses (i) to (iv), (J), Lemma 3's inequalities, that the tube is in D', and the regular B. [program: `check_frame.py`, with `reactor.py` for f and J, in ball arithmetic]
- J is a hand-written derivative of f in the program. Lemma 2 needs that this is right. For the three cases it agrees with the derivative of that f at all points tried. [checked by `tests/test_jacobian_identity.py`, exactly, modulo primes above 2¹²⁷. The seeds are fixed, so this is deterministic evidence and no proof. For ideal random draws a wrong J would pass with a chance below 2⁻⁸⁶. Proposition and bound: [`ignition-model.md`](ignition-model.md) §1.10. See gap G9]
- That f in the program is the f written here. [checked by reading; a separate program written from the formulas gives values inside the intervals, [float]]

**Constants.** *Inputs:* the two files, T₀, p, n_k, ΔT, R, cal, p₀. *Proof parameters:* p, S, P, ρ, w, the subdivision, the choice of base species.

**What it does not say.** It is about the stated model with these digits, not about an experiment. The small width of the intervals says nothing about how well the rates are known; those are uncertain by percents to factors. No sign of a concentration is claimed: the tubes contain negative values.

**Weakest link.** That f in `reactor.py` is the one written here. A wrong f would prove a true statement about another model, and the check of J against f would not notice. A wrong J would make Lemma 2 void. The evidence against that is strong, but it is a test and not a proof (G9). The reader is next: until 29 December 2026 it dropped reactions that begin with a species named SPEC or SPECIES. Neither file has one, and the certificates were checked again after the repair.

## K5. Ignition delay of a family of mechanisms

**Setting.** As in K4, hydrogen: LLNL hydrogen 1b, T₀ = 1100 K, p = 101325 Pa, H2 : O2 : N2 = 2 : 1 : 3.76, ΔT = 400 K. Each line has a forward direction and, unless it is irreversible, a backward one: 42 directions r. Let Q_r(x) be the rate of direction r alone, so q = Q_forward − Q_backward for a line, and let ν_kr be the net change of species k in direction r. For θ = (θ_r) ∈ R⁴² let (ODE_θ) be (ODE) with

    ω_k = Σ_r θ_r ν_kr Q_r.

Each Q_r is real-analytic on D, and on D', by itself, as its formula has no other denominators than those in K4. It is computed from the printed file, also where Q_backward comes from k_f/Kc. So θ is constant in t and x, and the two directions of a line have independent factors: most members of the family have equilibrium constants other than those of the thermo data. θ = (1, …, 1) is the case of K4.

**Theorem K5.** *Hypothesis* as in Theorem K4. For each δ below there are rational numbers 0 < a*_δ < b*_δ such that for **every** θ ∈ [1 − δ, 1 + δ]⁴² the maximal solution of (ODE_θ) in D exists at least on [0, b*_δ], its delay τ_θ is defined, and a*_δ < τ_θ < b*_δ. The numbers a*_δ and b*_δ depend on δ and not on θ; the decimals below are a*_δ rounded down and b*_δ rounded up:

    (K5a)  7.8290331661296e-05 ≤ τ_θ ≤ 7.8290332098478e-05   s, for δ = 1e-10
    (K5b)  7.8290310002076e-05 ≤ τ_θ ≤ 7.8290353757450e-05   s, for δ = 1e-8
    (K5c)  7.8287897025387e-05 ≤ τ_θ ≤ 7.8292784208576e-05   s, for δ = 1e-6
    (K5d)  7.8275359131127e-05 ≤ τ_θ ≤ 7.8306048990768e-05   s, for δ = 4e-6

Record: the outputs of `check_family.py`, in the logs listed in `experiments/vign1/records/README.md`, with a*_δ and b*_δ as fractions. The table in [`ignition-family.md`](ignition-family.md) §8 has the same decimals; K5c is also in `experiments/vign1/blind/family_reading.json`. See gap G6.

**Proof.** *Conservation.* Σ_k n_ek ω_k = Σ_r θ_r Q_r Σ_k n_ek ν_kr = 0 for every θ, and the energy argument of Lemma 1 holds for any ω. So the reduction to 6 free variables is the same for all θ, with the same base concentrations at a point x, and gives x' = f_θ(x) with

    f_θ(x) − f(x) = Σ_r (θ_r − 1) F_r(x) Q_r(x),    (F_r)_k = ν_kr for a free species,    (F_r)_T = −Σ_k u_k ν_kr / Σ_k cv_k c_k.

Hence |f_θ − f|_i ≤ δ G_i at every point of a set on which Σ_r |(F_r)_i| |Q_r| ≤ G_i. *Comparison.* Let 0 = t_0 < t_1 < … < t_n = b be a finite partition, the same for p and w. On each closed piece [t_{i−1}, t_i] let p be a polynomial and w > 0 linear, with their own values and one-sided derivatives at its two ends. At a joint both may jump, with w⁺ ≥ w⁻ + |p⁺ − p⁻| there and at t = 0 with p⁻ = x(0), w⁻ = 0 (this is (J) with P = S = 1). Let 0 ≤ a < b. Suppose that on each closed piece, with the values that belong to it, the closed box |y − p(t)| ≤ w(t) lies in the open set Φ⁻¹(U) of Lemma 1, so that f and every F_r Q_r, taken at Φ(y), are C¹ near it, that G is as above on it, and that

    w_i' > J_ii(y) w_i + Σ_{j≠i} |J_ij(y')| w_j + |p_i' − f_i(p)| + δ G_i      for all y, y' in the box,        (3δ)

with J the Jacobian of the printed f. Suppose also the two strict tests of the event: p_T(b) − w_T(b) > T₀ + ΔT, and p_T + w_T < T₀ + ΔT on [0, a] if a > 0, as in Lemma 3 (for a = 0 only ΔT > 0).
Let e = x − p for a solution of x' = f_θ(x). At every time at which x is in the box, e' = A e − (p' − f(p)) + h. Here A = ∫₀¹ J(p + s(x − p)) ds is the mean of J along the segment from p(t) to x(t), which lies in the box, and |h_i| ≤ δ G_i. At a joint e' is the right derivative, and p, p' and w are those of the piece on the right. As in Lemma 2, at the infimum t* of the times at which |e| ≤ w fails, x is still in the box, by continuity or by the condition at the joints, and some |e_i| = w_i > 0 has a right derivative ≥ w_i'. But (3δ) at t*, for the piece that begins at t* or contains it, holds at each point y = y' of the segment, so also for the mean, and gives |e_i|' < w_i' for the right derivatives: a contradiction.
Therefore |x − p| ≤ w for every θ as long as the solution exists. The boxes over the finitely many closed pieces are a finite union of compact sets in Φ⁻¹(U), so it exists on [0, b]. With |T − p_T| ≤ w_T the two tests give the event, as in the proof of Lemma 3 with W = w_T. *Domain.* The full solution is Φ(x), in U ⊆ D', so H ≠ 0 along it. H(x) and the initial state do not contain θ, and H(x(0)) > 0 by the first row of the table in K4. As in the proof of K4, H > 0 on [0, b], so for every θ the solution lies in D. Theorem K5 is this with a = a*_δ and b = b*_δ. The hypotheses contain δ and G, not θ, so one certificate serves all members. ∎

**Status of the ingredients.**

- The proof. [paper: above, and [`ignition-family.md`](ignition-family.md) §§2 to 4]
- (3δ), the condition at the joints, that the boxes are in Φ⁻¹(U), the bounds G, and the two tests of the event. [program: `check_family.py`, with `family.py` and `reactor.py`]
- H(x(0)) > 0. [program and test, as in K4, see gap G13]
- The range of T for the dropped species `ar`, as in K4. [program and test, see gap G15]
- That J is the derivative of f: as in K4, see G9.
- That each F_r Q_r in `family.py` is the one written here. [checked for each of the 42 directions alone by `tests/test_jacobian_identity.py`, against f of `reactor.py`; deterministic evidence as in G9. See gap G14]

**Constants.** *Inputs:* those of K4 and δ. *Proof parameters:* p, w, the subdivision.

**Methane: no theorem.** For GRI-Mech 3.0 there are floating-point estimates only: δ up to about 2e-14 might be reached [float]. There is no certificate.

**What it does not say.** It covers constant factors on rates. It does not cover a changed activation energy or temperature exponent, a changed third-body efficiency, one of k_0 and k_inf alone, other thermo data, or another R or calorie: these factors depend on T or on the mixture, or are no factors on rates. A δ of 4e-6 is far below the uncertainty of any measured rate.
*Two pressures.* The standard pressure p₀ in Kc and the initial pressure p have the same value here, but they are different inputs. If p₀ becomes α p₀ and the coefficients of the thermo file stay, Kc,r is multiplied by α^{Σ_k ν_kr}, so a backward rate k_f/Kc is multiplied by α^{−Σ_k ν_kr}. This is a constant factor. In the hydrogen file only two lines take their backward rate from Kc: H + O2 (+M) ⇌ HO2 with Σν = −1, factor α, and H2O2 (+M) ⇌ OH + OH with Σν = +1, factor 1/α. All other lines have REV. So Theorem K5 covers this change if 1/(1 + δ) ≤ α ≤ 1 + δ. The step from 1 atm to 1 bar is far outside. A change of the initial pressure changes the initial state, and the theorem does not cover it.

**Weakest link.** As in K4, f of `reactor.py`; and the bounds G, which must contain every direction, also those whose net rate nearly cancels.

# Gaps found

**In the statements**

- **G1. Other data at each T** [stated here]. "Some thermodynamic data at every T in the range" allows other data at each T. Theorem K1, part 3, shows that this is the same as one function of T, but a function without any condition: no NASA form, no positive heat capacity, no continuity. Whether one set of NASA polynomials would do is a different question, which the records of size do not answer.
- **G2. Printed digits** [open here]. The programs also decide each claim with every rate parameter free within its last printed digit, chosen anew at each T. That is a third quantifier: rate parameters that depend on T are no Arrhenius rate. We state only the values as printed. The records within the digits are not theorems about one mechanism with rounded numbers.
- **G3. "All files together" is two files** [stated here]. The number 304 of 3807 is for n-heptane and the part of iso-octane with other equations. DLR, CRECK and hydrogen are not in it. The record gives the lower sums only. The upper ends 367 and 144 are our sums of two recorded numbers and need separate thermo data for each file.
- **G4. The collision limit is a definition** [open]. No theorem says that a rate cannot exceed k_LJ. That channels of one pair compete for the same collisions is a hypothesis of every physical reading of K3, part 2, and is checked nowhere. The paper of 1972 was not read: the coefficients come from a software package, which has one more sine term. Its size relative to Ω is at most 0.12 % for 0.3 ≤ x ≤ 100 [float: maximum over a grid] and grows beyond that range, to 0.24 % at x up to 400. For this estimate we took the term as 6.435·10⁻⁴ x^0.14874 sin(18.0323 x^(−0.7683) − 7.27371), from memory of that package and not compared with the paper. And (2,2)\* is the integral for viscosity, not one for capture; it is used because other checkers use it.

**In the records**

- **G5. Methane intervals** [open in part]. The outputs of the checker for K4b and K4c, with the exact fractions of the ends, are in the logs listed in `experiments/vign1/records/README.md`, with the SHA-256 of the certificates and of the trusted files at those runs. Three trusted files have changed since these runs, but no computation for these two certificates: `check.py` can now leave reactions out if a certificate says so, `check.py` and `check_frame.py` print control characters in names and texts as escapes, and `check.py` and `reactor.py` have new comments. Since 1 January 2027 all three also test the start, the range of every declared species or the form of the certificate (G13, G15). We did not run the two checks again after that. On the same day `src/chemcert/check.py` and `src/chemcert/balance_check.py` changed: their own entry functions set their precision now, with the new file `src/chemcert/precision.py`. The ignition checkers do not call these functions. The README names the files, also three that the lists of these runs do not have. A test derives K4b and K4c from the fractions. Open: the certificates (23365319 and 21479720 bytes) are not in the repository. An output is no proof, and to check again one has to make the certificates first; a check then takes more than an hour of CPU time for each.
- **G6. Family intervals** [open in part]. The outputs of the checker for the four δ are in the same folder. These four runs were made again on 31 December 2026, after the older changes of `check.py` and `reactor.py` named in G5. The outputs are the same as before, except for the CPU time and the file name of the certificate. On 1 January 2027 `check.py`, `check_family.py` and `reactor.py` changed again (G13, G15). The four certificates of K5 were checked with the new files on 1 January 2027: the same verdicts, and every digit of the intervals is the same, in fractions and in decimals. These outputs are not in the records yet. After that, still on 1 January 2027, `src/chemcert/check.py` and `src/chemcert/balance_check.py` changed, with the new file `src/chemcert/precision.py` (G5). We checked the four certificates once more with these files: again the same verdicts and every digit the same. These outputs are not in the records either. A test derives K5a to K5d from their fractions and compares them with the table in `ignition-family.md`. Open: as in G5, the certificates (0.6 MB each) are not in the repository. Here it takes minutes to make them and about half a minute to check each.
- **G7. Certificates of K1 to K3** [open]. They are not in the repository. The records are summaries of runs; `tools/recheck.py` makes the certificates again and compares.
- **G8. The lower end 196** [stated here]. It comes from the search within the digits and from a prototype checker. The search for the values as printed gave 191. The step from one to the other is right (a set that is admissible as printed is admissible within the digits), but the record shows only the result.

**In the proofs**

- **G9. The derivative J** [open; strong evidence, no proof]. Lemma 2 and K5 need a true enclosure of the Jacobian, and the program uses formulas derived by hand. `tests/test_jacobian_identity.py` runs the code of `reactor.py` on residues modulo a prime above 2¹²⁷, with the values of exp and log as unknowns, and compares J with the derivative of f by dual numbers. They agree for hydrogen and for methane at both pressures. By the proposition in [`ignition-model.md`](ignition-model.md) §1.10 an identity of formal expressions would cover all points of the domain, and for ideal random draws of prime and points a false identity passes with a chance below 2⁻⁸⁶. But the test takes prime and points from fixed seeds. Fixed seeds are no random draw, so the bound is not a statement about these runs: they are deterministic evidence. A proof would go through the rules one by one. The test does not say that f is the one written here, nor does it test the ball arithmetic that encloses J.
- **G10. Factors that change in time** [open]. The proof of K5 seems to allow θ_r(t) or θ_r(x) with values in [1 − δ, 1 + δ]. That is not written out, and the theorem is for constants. The bound δG alone would not do: the factors must also be regular enough that a solution exists and is unique. Changes of E or n would need it.
- **G11. Reading the file** [open]. In all five results the map from the text of a file to numbers is a program. The theorems hold for the numbers that it reads. The conventions are written in [`ignition-model.md`](ignition-model.md) and [`claims.md`](claims.md), but not as a grammar that one could check a file against. For n-heptane and iso-octane the choice among several entries of one species is part of the map. With the last entry instead of the first, some k_f/Kc in K3 are other numbers. The record of K3 is for the first entry; for the last one there are floats only, see [`survey.md`](survey.md).
- **G12. Pairs without a bound at every pressure** [open]. For a pair with a line A + B + M the total grows with [M] without bound if the rate constant is > 0, some efficiency is > 0 and no negative term cancels it. This is so for the 16 pairs in the two files (see K3), so no bound at every pressure exists for them. A limit for termolecular steps would need another yardstick.
- **G13. The sign of the heat capacity** [repaired; the methane records are older than the test in the program]. The domain D asks for H = Σ_k cv_k c_k > 0. The programs divide by H and so prove H ≠ 0 on each box, but `inverse` in `reactor.py` accepts either sign, and earlier versions of this note said that the programs prove the tube to be in D. Found by a language model of another vendor (Third reading, finding 5). Repair: the domain D' with H ≠ 0, H(x(0)) > 0 in exact fractions, and continuity along the solution; see the proofs of K4 and K5. It uses that all three checkers show H ≠ 0 on each whole box: `check.py` and `check_family.py` in `growth`, `check_frame.py` in `tube`, where the constant term of the series is the whole box. This was confirmed by reading. No computation and no certificate changed; the comment at the head of `reactor.py` now says how the sign follows.
  *Until 1 January 2027 VERIFIED alone permitted H(x(0)) < 0.* An example from the fifth reading (finding 2): lower a1 of the high set of N2 by 6, from 2.926640 to −3.073360. Then H(x(0))/R falls from 3.2595e-5 to −4.3773e-6. The reader reports that `check_frame.py` and `check_family.py` both accept a certificate for this file, for a rise of 3e-16 K. We repeated the arithmetic of H(x(0)). Such a verdict is about a solution in D', and its initial point is not in D. For this card and a small rise of T we made certificates of our own: the older `check.py` and `check_family.py` said VERIFIED. *Now* `reactor.py` computes H(x(0)) in exact fractions and refuses a value ≤ 0. All three checkers build their reactor there. `tests/test_vign1_domain.py` has this card and a start with H(x(0)) = 0; both are refused, with the reason in words. `tests/test_start_in_domain.py` stays as a second computation. *Open:* the records of the methane runs come from the older programs. K4 and K5 are not affected: the sign is checked for them.
- **G14. Each direction of the family** [test added; no proof]. The bound G in K5 needs |F_r Q_r| for each of the 42 directions. The old test compared only their sum with f, and errors in two directions that cancel leave the sum as it is. Named as a gap of its own by the same reader (finding 8). Now `tests/test_jacobian_identity.py` compares each direction alone, with its T component, with f of a mechanism that has only that line. All 42 agree. Of five deliberate errors it notices every one; the sum misses the one that cancels. It shares with the program the reader of the files, the Arrhenius, falloff and thermo functions and the base concentrations, so an error there is not seen. The step from F_r Q_r to G, a sum of absolute values, was only read. Details: [`ignition-model.md`](ignition-model.md) §1.10.
- **G15. The range of a dropped species** [repaired; the methane records are older than the test in the program]. D asks for a T at which the chosen NASA set of every declared species is valid. `reactor.py` drops a species that does not react, is absent at the start and is on neither side of a reaction line, and until 1 January 2027 it formed the interval for T without it. So the programs did not check the range of a dropped species, and a card with a short range did not stop them. In the hydrogen file one species is dropped, `ar`; its card is valid from 300 to 5000 K with Tmid 1000 K, so (1000, 1710) K stays as it is. In the methane cases none is dropped. Such a species has c_k = 0 all the time. It adds 0 to H, to the energy and to [M], also if a line gives it an efficiency, so its range matters for D as we define it and not for the solution. `tests/test_declared_ranges.py` reads the ranges of all declared species from the files and compares; it notices a dropped species with a short range. Found by the same reader (Fourth reading, finding 5).
  *An example* from the fifth reading (finding 1): cut the upper temperature of `ar` from 5000 to 1300 K and put the new hash of the file into the certificate. The older `check_family.py` still said VERIFIED for the event at 1500 K. We repeated this with our checker, with the same result. For the altered file D asks for T < 1300 K, so the event is outside D. The interval is still right for the species that are kept. *Now* `reactor.py` forms the interval for T from every species in the SPECIES list, and a refusal names the species that set its ends. A declared species without a card in the thermo file is refused, because its range is not known. `tests/test_vign1_domain.py` has the altered `ar` for all three checkers. `tests/test_declared_ranges.py` stays as a second computation. *Open:* as in G13, the records of the methane runs come from the older programs. K4 and K5 are not affected: the ranges are checked for them.

# Second reading

*Reader.* OpenAI gpt-6.3-astra through the Codex CLI 0.177.3, reasoning effort high, on 31 December 2026, in an empty folder with a copy of an earlier version of this note and nothing else. It has not read the text as it stands now. It is a language model, so its agreement is no referee's report.

*Prompt.* It was told that the note states five results as theorems with proofs, and to "try to refute it", as a mathematician who does not trust it, without looking for the programs or records. It was to look for: wrong or unclear quantifiers; wrong units, factors or signs in any formula; steps in the proofs that do not follow, with a counterexample; hypotheses used but not stated, and undefined objects; claims beyond what is proved, and contradictions, including the arithmetic between the numbers. For each point it had to give the place, the reason, how serious it is and a repair; and to list what it had followed and what it could not judge.

*Answer.* It judged that parts of the text did not hold as written, and wrote that it had not refuted the numerical values. What we changed:

| point | change |
|---|---|
| K5: p may jump at a joint, and the proof did not say what w must do there | condition at the joints stated |
| Lemma 2: it accepted the proof, for a continuous p. The certificates may have jumps, which the lemma did not allow (found by us while we repaired K5) | condition (J) |
| K3, part 1: if T_a is a Tmid, no interval J_i covers the low range at T_a | extra hypothesis |
| K4: with an exponent ½ the right side is not analytic and solutions need not be unique; k_inf = 0 divides by 0 | integer coefficients and A > 0 required, as in the program |
| K1, lower bound on a range: c was not scaled to Σ\|c_r\| ≤ 1 | division by Σ\|c_r\| |
| K3: s_d and s_AB used without their range | written s_d(I), s_AB(I) |
| K4, K5: existence up to b was claimed for the rounded decimal and not for the end in the certificate | a* and b* introduced |
| Lemma 1: the way back from the reduced equations was not proved | regular B required, proof added |
| K3: k_inf was called the limit of the Troe formula | it is not, unless Fcent = 1; now "printed high-pressure rate constant" |
| falloff at Pr = 0 | k = 0 by definition |
| K1: "tested entry" did not say what happens to reversed, irreversible and DUPLICATE lines | the rule of the program written out |
| K1: units of Kc | mol/cm³ written into the formula |
| K3: one symbol for two factors | η_AB for the factor ½ |
| K5: analytic net rates do not give analytic one-way rates | stated for each Q_r |
| K2h, K2i: read as a statement on one common γ | N_common, with lower ends only |
| K1: size without any tested entry | 0 by definition |

*What we answered otherwise.*

- That (K3h) is the largest s_d of n-heptane does not follow from the note, it said. The record supports it: at F = 100 two directions are refuted, and for the other one the total of its pair is at most 178.2979. That total has only this one channel, so it bounds the direction itself (see [Third reading](#third-reading), finding 6). We added this reason and kept the claim.
- It found "every interval is a theorem" and similar sentences too wide, and some status labels too generous. We changed the wording and marked estimates [float], but kept the status words, which are those of [`theorems.md`](theorems.md).

*What it said it had followed and accepted:* Theorem K1; all seven parts of Theorem K2; part 3 of Theorem K3; k_LJ with its powers of ten and the factor ½; the thermo polynomials, Kc and the energy equation; Lemmas 2 and 3, given the condition at the joints; the bound δG in K5; the sums of the counts and the nesting of the intervals.
*What it could not judge:* the certificates, the reading of the files, J, the centres in K5, the atomic weights, and the agreement with the literature. The convention for species with several entries, missing in the version it read, was found by us afterwards and not by it.

# Third reading

*Reader.* The same model, OpenAI gpt-6.3-astra through the Codex CLI 0.177.3, reasoning effort high, on 31 December 2026, in a new session in an empty folder. It had an earlier version of this note, of [`ignition-model.md`](ignition-model.md), of `experiments/vign1/reactor.py` and of `tests/test_jacobian_identity.py`. It did not have the mechanism, thermo and transport files, the certificates, the logs and records, the readers of the files or the other checkers. Its answer is in `experiments/vign1/blind/jacobian_theorems_reading.json`, unchanged; the line numbers there are those of the version it read. The README in that folder says how it was run.

*Verdicts.* Both parts of the proposition in §1.10 of the model note: correct. K1, K2 and K3: correct, as mathematical implications. **K4 and K5: unclear.** For K4 it named the missing sign of the heat capacity (finding 5), and that the theorem rests on certificates, programs and the derivative J, which it could not check. For K5 it named the same, and the bounds G. It found no counterexample to a delay and no wrong number. It has not read the repairs, so "unclear" is its last word on K4 and K5.

We checked each finding ourselves. All 13 are right, with two remarks: for finding 6 the record already had the bound that was asked for, and in finding 11 the program was right and only the text said something else.

| | finding | our answer | what changed |
|---|---|---|---|
| 1 | K3: the Troe limit can equal k_inf | right: exactly where Fcent = 1 | sentence in K3, row in Second reading |
| 2 | K3, G12: a line A + B + M alone does not give growth without bound | right: it needs a positive coefficient, a positive efficiency and no cancelling. We checked that this holds for the 16 pairs | K3 and G12 |
| 3 | K5: a change of p₀ can be a constant factor on backward rates | right: the factor is α^(−Σν). The initial pressure is another matter | "Two pressures" in K5 |
| 4 | model note: k_f/k_b = Kc at every pressure fails for Lindemann at [M] = 0 | right: both are 0. k_b Kc = k_f holds | §1.4 there. The comment at the head of `reactor.py` said that falloff needs [M] ≠ 0; only Troe needs [M] > 0. It is corrected |
| 5 | K4, K5: the programs prove H ≠ 0, and D asks for H > 0 | right, the most important one | D', the table of H(x(0)), both proofs, G13, a new test; §§1.6 and 2.3 of the model note |
| 6 | K3: an upper bound of the total of a pair does not bound one direction if other channels can be negative | right in general. Here the total has one channel, so nothing can cancel | reason written in K3; the test checks that it is the only channel |
| 7 | the chance of a miss does not apply to fixed seeds, and "Balls" assumed the identity | right | K4, G9, §1.10 and part 3 of the model note, the text of the test |
| 8 | the sum over directions does not check each one, which G needs | right | G14, a new test for each direction |
| 9 | Lemma 1: values of the conserved quantities, inert colliders, which atom rows | right | Lemma 1 and its setting; §§1.3 and 1.6 of the model note |
| 10 | §1.10: "exactly" for one row only, rounded sizes, pair bounds not printed | right | §1.10: exact b, d' and b', the definition of a symbol, ≤ in the proof |
| 11 | Lemma 3 asks for both sides at a joint; the checker makes w, the certificate does not give it | right: one side is enough | Lemma 3, proof of K4; §2.3 of the model note |
| 12 | K1: "any c"; K2: ⊆ can be read as strict | right | "feasible c", continuity where the sums are > 0, ⊆ |
| 13 | K3: η_AB dropped in a sentence, n²/2 pairs; the unit of A lacks the power of K | right | K3; §1.1 of the model note |

# Fourth reading

*Reader.* The same model, OpenAI gpt-6.3-astra through the Codex CLI 0.177.3, reasoning effort high, on 31 December 2026, in a new session in an empty folder. Its subject was Lemmas 1 to 3, K4 and K5, after the repairs of the third reading. It had that version of this note, [`ignition-model.md`](ignition-model.md), [`ignition-family.md`](ignition-family.md), the programs `reactor.py`, `check.py`, `check_frame.py`, `check_family.py` and `family.py` of `experiments/vign1`, and `tests/test_jacobian_identity.py`. It did not have the mechanism and thermo files, the certificates, the logs and records, the readers of the files or the other tests. Its answer is in `experiments/vign1/blind/repaired_theorems_reading.json`, unchanged; the line numbers there are those of the version it read. The README in that folder says how it was run.

*Not fully blind.* We cut the sections on the second and third reading from its copy. But the text itself named earlier findings, for example in G13 and G14, and the task said that there had been two readings.

*Verdicts.* Lemmas 1, 2 and 3: correct. **K4 and K5: unclear.** For K4 it wrote: "The mathematical implication checks out. I cannot establish the numerical premise for the three runs from these files." For K5: "The argument works conditional on the four certificate checks and the model data." It found no counterexample to a delay. This session has not seen the repairs below, so "unclear" stands as its verdict on K4 and K5. The reader of the [Fifth reading](#fifth-reading) had the repaired text.

We checked each finding ourselves. All 9 are right. No program, no certificate and no interval changed.

| | finding | our answer | what changed |
|---|---|---|---|
| 1 | Lemma 1: with other conserved values the reduced equations need not be false | right: it gives two isomers for which they stay true | "no longer guaranteed", in Lemma 1 and in §1.6 of the model note |
| 2 | model note, §2.2.1: the Taylor remainder of a matrix has no common point | right. `check_frame.py` bounds each entry over the whole interval, so it is safe | the remainder is stated for each entry |
| 3 | family note, §5: the bound 2 · 1.8e-11 for a change of R is too small | right: λ² − 1 = 3.686e-11. The bounds 1.0e-9 and 7.8e-10 beside it were rounded down, too (found by us). None of them is used in K5 | 3.7e-11, 1.1e-9 and 7.9e-10; λ = 1/(1 + ε); a new test in fractions |
| 4 | family note, §7: w_i/x_i is undefined where x_i = 0 | right: the search divides by the larger of the two end values of the polynomial piece | the column is defined; its numbers stay |
| 5 | D asks for the ranges of all declared species, and the program looks only at those that it keeps | right. The one dropped species, `ar`, has a range that is long enough | G15, the setting, the proof of K4, a new test; §1.5 of the model note |
| 6 | Lemma 3 with a = 0: the upper test at 0 is not the same as T₀ < T₀ + ΔT | right: the test asks for more. The programs have it right, and a > 0 in all our cases | Lemma 3, with the two cases apart |
| 7 | the test of single directions asserts less than the model note quotes | right. The quoted bounds hold | the test asserts 2⁻⁹⁵, 2⁻⁸⁴ and 2⁻⁹⁹, and the sizes behind them |
| 8 | Lemma 1: Φ leaves out the inert species, and U and the boxes are in different spaces | right: without the inert values the step with the kernel fails | Φ with the inert values, Φ⁻¹(U), the kernel |
| 9 | K5: the derivative at a jump, the mean of J, the partition and the two tests of the event | right | right derivatives, the mean along the segment, a finite common partition, the two tests as hypotheses |

# Fifth reading

*Reader.* The same model, OpenAI gpt-6.3-astra through the Codex CLI 0.177.3, reasoning effort high, on 1 January 2027, in a new session in an empty folder. Its subject was again Lemmas 1 to 3, K4 and K5, after the repairs of the fourth reading. For the first time it could run the checkers. It had that version of this note, [`ignition-model.md`](ignition-model.md), [`ignition-family.md`](ignition-family.md), the programs `reactor.py`, `check.py`, `check_frame.py`, `check_family.py` and `family.py`, the modules of `chemcert` that they need, python-flint and NumPy, the two hydrogen input files, the certificates of K4a and K5d, the log of K5d and three tests. It did not have the methane files and certificates, or the certificates and logs of K5a to K5c. Its answer is in `experiments/vign1/blind/theorems_with_certificate_reading.json`, unchanged; the line numbers there are those of the version it read. The README in that folder says how it was run.

*Not fully blind.* We cut the sections on the earlier readings from its copy. But the text itself named earlier findings, for example in G13, and the task said that the note had been read and repaired.

*Verdicts.* Lemmas 1, 2 and 3: correct. K4a, hydrogen at 1100 K: correct. The reader adds: "This verdict accepts the stated arithmetic and runtime assumptions." K5: correct, "under the same arithmetic assumptions". **K4 as a whole: unclear.** It wrote that "the general implication is correct", and on the two methane cases: "I draw no conclusion on those two numbers."

*What it ran.* `check_frame.py` on the certificate of K4a and `check_family.py` on that of K5d: both VERIFIED. For K5a to K5c it built new certificates for the same δ. The unchanged checker accepted them, with intervals inside the printed ones. They are not the certificates of our records, and they were not kept. It also altered certificates and input files to make the checkers accept something false. Findings 1 and 2 come from this.

*What it did not check.* K4b and K4c; the original certificates and logs of K5a to K5c; the full test suite; the libraries and the hardware.

We checked each finding ourselves. For finding 2 we repeated the arithmetic, not the runs of the checkers. All 3 are right. No program, no certificate and no interval changed.

| | finding | our answer | what changed |
|---|---|---|---|
| 1 | VERIFIED does not show that T is in the range of a dropped species: with `ar` cut to 1300 K the event at 1500 K is still accepted | right, the same with our checker. For our files a test checks the ranges | the example in G15; since 1 January 2027 a check in the program |
| 2 | VERIFIED alone permits H(x(0)) < 0: an altered card of N2 gives −4.377e-6 for H(x(0))/R | right. For our cases a test checks the sign | the example in G13; since 1 January 2027 a check in the program |
| 3 | K4, *Domain*: only the exponents of the concentrations are integers | right: those of T are real, and Tⁿ is analytic for T > 0 | the sentence in K4; §2.3 of the model note |
