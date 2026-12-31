# Attack on the narrow helium intervals

**Result.** I found no error that changes a number. Nine steps are sound. One (step 3) has a one-line gap: the invertibility of X is asserted, not shown. It is repaired below, and the numbers stay the same. Recomputed from the section 3 tables, the interval is d ∈ [9.23994, 9.24229] µRy/atom, so the stated [+9.2399, +9.2423] is correctly rounded.

**Main limit.** numpy is missing, so I could not run the listings. I did **not** recompute B₀, R, q, ε, the M window or a² for the radius-39 polynomial trial. These are only read. Everything else has a proof or an independent plain-Python calculation, as labelled.

Labels: **[P]** proved here by hand; **[N]** tested numerically with my own code; **[R]** only read in `reading.md`.

| step | verdict | one line |
|---|---|---|
| 1. E(g) with reference density s | SOUND | Identity exact, sign of the V−V₀ term is +, size ≤2nτ. One line on infinite kinetic energy supplied. [P] |
| 2. Filling with only the mean fixed | SOUND | Tr Hg ≥ −Tr H₋ fibre by fibre, for any occupation. The minimiser has mean n because exactly n levels are negative at every k. [P] |
| 3. Trace inequality | **GAP (repairable, no change in numbers)** | "X must be invertible" is not argued. It follows from 0<D≤X\*ΛX and X being n×n. "Exactly n positive eigenvalues" is essential. [P][N] |
| 4. Gap test, all k | SOUND | Eliminations, v² term, rank-n term and rounding constant all correct. Both minima reproduced: 0.117025 and 0.120364, against losses 0.0180 and 0.0134. [P][N] |
| 5. Symmetry | SOUND | Wedges complete, weights 3/8, 3/8, 1/4 right, sign rule right, symmetrised density belongs to an admissible state. [P][N] |
| 6. Degrees, Gauss, between nodes | SOUND | Highest degree 6m+6 including the Jacobian; 3m+4 nodes are exact to 6m+7. Between-node margin is valid. [P][N] |
| 7. Identity for R | SOUND | Identity exact; the part of HU outside the sphere is in it. The value of R itself is only read. [P][N][R] |
| 8. Upper bound | SOUND | Correction is YF²Y\*≥0 with mass 2q; true L is 9.9, so L=2000 is safe; tail factor valid. [P][N] |
| 9. τ | SOUND | 1.7950e−11 and 2.3536e−11 reproduced; remainder 1.7e−20 <1e−18; largest ratio 0.1184 <0.14. [P][N] |
| 10. Final arithmetic | SOUND | All endpoints reproduced and rounded outward. [N] |

## Details

Notation: A=β−H, β=0.05, W the cell volume, h_G=8π/(W|G|²), n=1 (fcc) or 2 (hcp).

### 1. The identity for E(g): SOUND

**Statement.** For any real s with a finite Fourier list and H=(−i∇+k)²+V₀+h∗s (zero mode 0), every state of finite kinetic energy satisfies E(g)=2⟨Tr Hg⟩−½‖s‖_h²+½‖ρ−s‖_h²+∫(V−V₀)ρ.

**Proof [P].**
- The model's Hartree term is (4π/W)Σ|ρ_G|²/|G|²=½‖ρ‖_h².
- 2⟨Tr Hg⟩ = kinetic + ∫V₀ρ + (s,ρ)_h.
- Adding −½‖s‖²+½‖ρ−s‖² turns (s,ρ)_h into ½‖ρ‖_h². What is still missing from E is ∫(V−V₀)ρ, with sign **+**.
- Its size: |∫(V−V₀)ρ| ≤ sup|V−V₀|·∫ρ ≤ τ·2n, using ρ≥0 and the mean trace n.
- The charge of s never enters, because zero modes are dropped. "Matching total charge" is harmless but unnecessary.

**Is the given proof complete?** Almost. "Divergent positive energies cannot improve the infimum" needs this line: V has absolutely summable coefficients, so |∫Vρ|≤2n‖V‖∞; the Hartree term is ≥0; hence infinite kinetic energy gives E=+∞. With finite kinetic energy ρ is in L¹∩L³, so all terms are finite and the expansion is legitimate.

### 2. Filling: SOUND

**Statement.** Over measurable 0≤g_k≤1 with ⟨Tr g_k⟩=n, the least value of 2⟨Tr Hg⟩ is twice the mean sum of negative eigenvalues.

**Proof [P].** H=H₊−H₋. For 0≤g≤1, Tr Hg ≥ −Tr H₋g ≥ −Tr H₋ in every fibre, whatever Tr g_k is. So −2⟨Tr H₋⟩ is a lower bound even without the mean constraint, and uneven filling over k is covered. Equality holds for g=1(H<0), which is measurable. It is admissible because exactly n eigenvalues are negative at every k:
- at least n, from the Ritz values ≤−0.08;
- at most n, from λ_{n+1}≥0.05.

**Where it would fail.** If an extra band dipped below zero somewhere, the bound −2⟨Tr H₋⟩ would still be true. But the trial trace over n orbitals would no longer estimate it, and the lower bound on E would be false. All of this rests on step 4. Mean trace n enters only through 2nτ.

### 3. The trace inequality: GAP, repairable

**Statement.** A is self-adjoint and bounded above, with **exactly n** positive eigenvalues Λ. Y is an isometry from Cⁿ into the domain of A, and D=Y\*AY>0. Then Tr Λ ≤ Tr D + Tr[D⁻¹Y\*H(1−YY\*)HY].

**What is missing.** The text says "Here X must be invertible" and gives no reason.

**Complete proof [P].**
1. Split Y into X (positive eigenvectors, n×n) and Z (the rest). Then D=X\*ΛX−Z\*NZ with N≥0, so D≤X\*ΛX.
2. If Xc=0, then c\*Dc≤0, so c=0. X is square, hence invertible. *This is the repair.* It needs X to be square, i.e. exactly n positive eigenvalues.
3. Inversion reverses order: (X\*ΛX)⁻¹≤D⁻¹.
4. (X\*ΛX)⁻¹X\*Λ²X = X⁻¹ΛX, with trace Tr Λ. So Tr Λ ≤ Tr[D⁻¹X\*Λ²X] ≤ Tr[D⁻¹Y\*A²Y], since Y\*A²Y=X\*Λ²X+Z\*N²Z.
5. Y\*A²Y=D²+Y\*A(1−YY\*)AY, and (1−YY\*)AY=−(1−YY\*)HY.

Large negative eigenvalues of A only help, in steps 1 and 4. That is why the unbounded kinetic energy does no damage.

**"Exactly n" is needed.** Counterexample with n+1: n=1, A=diag(1,1,−N), Y=e₁. The left side is 2, the right side is 1.

**Random tests [N]** (`t2.py`, small matrices):

| positive eigenvalues | negatives down to | cases with D>0 | violations | largest excess / residual term |
|---|---|---:|---:|---:|
| n | −1 | 11217 | 0 | 0.99935 |
| n | −10³ | 9636 | 0 | 0.99928 |
| n | −10⁶ | 7332 | 0 | 0.99884 |
| n+1 | −1 | 11600 | 11229 | – |
| n+1 | −10³ | 10102 | 8160 | – |
| n+1 | −10⁶ | 8228 | 4719 | – |

The constant 1 in front of the residual term is therefore essentially sharp. The use of 0.13 is right: β−λ_max(Ritz) ≥ 0.05+0.082/(1+ε) > 0.13. A further random test applied the lower and upper band-energy bounds to non-orthonormal trials, including the F correction and the 1/(1−ε) factor: 400 of 400 passed.

### 4. The gap test: SOUND

**Statement.** λ_{n+1}(H(k))≥0.05 for every k and in the full infinite basis.

**First elimination [P].** On Q (x⁰≥64) the kinetic part is ≥64, because |G+k|²≥|G|²+2G·k≥x⁰: the linear function takes its minimum over a wedge at a vertex, and |k|²≥0 was dropped. So the Q block of H−β is ≥(64−b−β)I, and the Schur correction is at most v_PQ v_QP/(64−b−β). Since v_PQ v_QP=(v²)_PP−(v_PP)² exactly, all eliminated modes are included. The search |G|≤10 suffices: with |k|≤0.95, x⁰≥100−19=81>64 outside it.

**Second elimination [P].** The middle block uses x⁰ instead of |G+k|², so it does not depend on k. The k-dependence is only diag(2G·k+|k|²) on J. The added ½TTᵀ lives only on J, so adding it before or after the eliminations is the same.

**Rank n [P].** TTᵀ has at most n columns. If H−β+½TTᵀ≥0, then H−β≥0 on ker Tᵀ, which has codimension ≤n; min-max gives λ_{n+1}≥β. This also holds for complex vectors.

**Finite mesh → every k [P].** Let K be a random mesh point with mean k. Then the mean of P(K) is P(k)+Var(K)·I, so λ_min(P(k)) ≥ min over the mesh − Var(K). The variance of the rounding:
- Each move changes two fractional entries by +δ and −δ with mean 0. Their product changes in mean by −E δ²≤0, and products with a third entry do not change. So all off-diagonal covariances stay ≤0.
- Row sums of the covariance matrix C are 0, so Var=m⁻²Σ_{i<j}(−C_ij)|v_i−v_j|² ≤ diam²·½ΣC_ii/m² ≤ diam²·N_v/(8m²), where N_v is the number of vertices.

Recomputed for m=5 [N] (exact enumeration of the rounding at sampled k):

| simplex | diam² | bound | worst sampled |
|---|---:|---:|---:|
| OLKW, OLUW, OXUW (each) | 0.90117 | 0.01802 | 0.00901 |
| hcp triangle | 0.64083 | 0.00961 | 0.00641 |
| hcp vertical, (π/c)²/36 | | 0.00375 | |
| hcp prism total | | 0.01337 | |

All are <0.024. The vertical rounding is independent, so its variance adds.

**Independent run [N]** (`gap.py`: own assembly, own Cholesky, own SCF density with harmonics only up to 23):

| | fcc mine | fcc text | hcp mine | hcp text |
|---|---:|---:|---:|---:|
| b | 28.50653 | 28.506300 | 35.499734 | 35.499414 |
| sizes P, J | 1009, 44 | 1009, 44 | 2002, 81 | 2002, 81 |
| middle block minimum | in [5.375, 5.4375] | 5.3958 | >5.0 | 5.0676 |
| mesh points | 126 | 126 | 84 | 84 |
| minimum after addition (at Γ) | 0.117025 | 0.11702778 | 0.12036357 | 0.12036484 |
| minus the loss | 0.0990 | | 0.1070 | |

The small differences come from my coarser density. This is an independent certificate in floats, not a copy of theirs.

### 5. Symmetry: SOUND

**Statement.** Integrals over the wedges with the given weights equal zone means, and the group average of the wedge density is the density of an admissible state.

**Wedges [P][N].**
- fcc: the volumes are 1/32, 1/32, 1/48 in units (2π/7.4)³. Their sum ×48 is 4, the reciprocal cell volume, so the weights are 3/8, 3/8, 1/4. Of 40000 random k folded into the wedge, none fell outside and none in two tetrahedra; fractions .3724/.3776/.2500.
- hcp: 12×(triangle area)=hexagon area. Of 20000 folded points none fell outside.

**hcp sign rule [P][N].** An operation S either maps the atom set to itself or to itself shifted by a₃/2. In the second case the harmonic picks up e^{iπg₃}=(−1)^{g₃}. This happens exactly when the basal part and the vertical part act with opposite signs on t₁. I built all 24 operations from Cartesian rotations: 12 carry the half shift, and isometry and sign rule hold to 1.1e−14. Both listings (`Model.__init__`, `density.py`) apply this rule, with two different but equivalent tests.

**Admissibility [P].** Set g_{Rk}=U_R g_k U_R\* on the images of the wedge. This is measurable, 0≤g≤1, and has the same trace. H is covariant if s is exactly symmetric, so the energy terms are the same on every image. The density of this state is the group average with the signs. Jumps across wedge faces do not matter.

**Remark.** Exact symmetry of s is required. The text says to project once more after reading the stored numbers; the code does not do it (measured defect <5e−24, irrelevant in size).

### 6. Polynomial degrees and Gauss exactness: SOUND

**Statement.** Every integral used is a polynomial of degree ≤6m+7 in each cube variable, so 3m+4 Gauss nodes per direction are exact.

**Degree count [P].** k is multi-affine, so |k|² has degree 2 per variable. The Jacobians 6u²v and 2u add at most 2.

| integrand as coded | degree without J | with J |
|---|---:|---:|
| Tr F² (q) | 4m | 4m+2 |
| Tr (I−F)M (B₀) | 4m+2 | 4m+4 |
| U(I−F)U\* (matrix C) | 4m | 4m+2 |
| Tr U\*H²U | 2m+4 | 2m+6 |
| Tr (I−F)M² (R) | 6m+4 | **6m+6** |

**Test [N].** For m=16, 12, 10 the rule is exact to 103, 79, 67, where 102, 78, 66 are needed (monomial error ≤7e−16). One node fewer has worst-case error of 100% at degree 6m+6. So the order is the smallest that works, and it does work.

**Between nodes [P].**
- ε: each product of Chebyshev polynomials is ≤1 in modulus, so Σ‖coefficients of F‖_F bounds ‖F‖ everywhere. F has degree 2m and the transform has degree 2m+2, so nothing aliases.
- M: in the angles, |∂ᵢ²(x\*Mx)|≤Lᵢ for unit x. Linear interpolation in one angle errs by ≤Lᵢ·step²/8. Doing the angles one after another uses convex weights, so the errors add and are not amplified. The margin (π/40)²ΣLᵢ/8 is correct, and `cert` computes exactly this.

### 7. The identity for R: SOUND

**Statement.** ‖HU−UM‖_F²=Tr U\*H²U−Tr[(I−F)M²], with H the full operator.

**Proof [P].** Expand, with U\*HU=M and U\*U=I+F: Tr U\*H²U−2Tr M²+Tr M(I+F)M=Tr U\*H²U−Tr(I−F)M².

**The part outside the sphere is included [P].**
- For u inside the sphere, the kinetic terms keep it inside. Only v leaves it.
- The Gram matrix of the outside part is u\*v²u−(vu)\*_in(vu)_in. The listing has `Z=y@u.T-h@h.T`, where `y` is v²u and `h` is vu restricted to the sphere, taken **before** the kinetic part is added to `h`. Then `Z+=h@h.T` adds the inside part of H(0)²; the cross terms with 2Gᵢ follow. The weights in `integrate` (1, 2kᵢ, kᵢkⱼ with factor 2 for i≠j, and the 2|k|²Tr M−|k|⁴Tr S shift) are right.
- No wraparound: v²u read back inside the sphere needs a length >2·79·|Aᵢ|/2π, i.e. 131.6 and 214.9. The grids have 135 and 216.

**Test [N]** (`resid.py`, 400 random models with a wall between inside and outside). The identity with the outside Gram holds to 1.4e−15. Without it the error is up to 0.75, so the term is essential.

**From R to the bound [P].** (1−YY\*)HY=(1−YY\*)(HU−UM)S^{−1/2}, because the projection kills UM. Its squared norm is ≤‖HU−UM‖²/(1−ε).

**Only read [R]:** R=5.406e−11 and 1.0974e−10. Indirect support from their own tables [N]: ΔB₀/ΔR is 1.92 and 2.00 Ry⁻¹ between polynomial degrees, and 0.163 and 0.168 between basis sizes. Second-order theory expects 2/(effective gap), i.e. gaps of about 1 and 12 Ry. That is physically sensible and well below the 15.4 used in the bound. A badly wrong R would be unlikely to show this pattern.

### 8. The upper bound: SOUND

**Statement.** The energy of the state YY\* is ≤B₀+0.70q+½(a+4000q)²+2nτ.

**Proof [P].**
- S⁻¹=I−F+F²S⁻¹, so YY\*−U(I−F)U\*=US⁻¹F²U\*=YF²Y\*≥0 (F commutes with S). Its trace is Tr F².
- The density correction is therefore nonnegative with mass 2q (spin included), and each Fourier coefficient changes by ≤2q. The h-norm changes by ≤2qL with L²=Σh_G over 0<|G|≤78.
- Band energy: the correction is 2⟨Tr F²·(Ritz matrix)⟩, at most 2·0.35q=0.70q in size. It is in fact negative here because the Ritz matrix is negative, so the upper bound does not even need it.
- Tail: beyond radius 40, h_G≤8π/(1600W)<8π/(1599W), and averaging over rotations and phases does not increase the sum of squares. The density stops at radius 78, so the tail beyond 40 is complete.

**L [N].** The true L is 9.90 (fcc) and 9.92 (hcp), so 2000 is about 200 times too large and safe. By hand, (number of points in the index box)×(largest h_G) gives L≲1330. Even so 4000q≈2e−12, against a≈8.4e−7 and 3.1e−7.

**Only read [R]:** the values of a².

### 9. The constant τ: SOUND

**Statement.** Σ|V_G| over |G|>40 is ≤3e−11 in both cells.

**Count [P].** |gᵢ|≤|G||Aᵢ|/2π. The largest |Aᵢ|/2π is 0.833 (fcc) and 1.360 (hcp), so there are ≤2.72(j+1)+1 values per index. The bound (3(j+1)+1)³ holds.

**Formula [P].** q²/2=0.02|G|², which gives e^{−0.02j²}. The bracket uses absolute values, with (j+1)² where the term grows and j² where it falls. The prefactor 2n/W includes the structure factor.

**Numbers [N].**

| | fcc | hcp |
|---|---:|---:|
| 40<\|G\|≤55 | 1.794923e−11 | 2.353588e−11 |
| 55..78, direct | 2.1e−23 | 2.5e−23 |
| shell formula from 55 on | 1.64e−20 | 1.64e−20 |
| largest ratio of successive terms | 0.1184 | 0.1184 |
| direct count / count bound, at most | 0.0034 | 0.0066 |

### 10. The final arithmetic: SOUND

Recomputed with rational arithmetic from the section 3 tables [N]:

| | lower | upper |
|---|---:|---:|
| E fcc, no allowances | −1.40582178764511 | −1.40582178669307 |
| E fcc, with allowances | −1.40582178770041 | −1.40582178668135 |
| E hcp, no allowances | −2.81185843950826 | −2.81185843757988 |
| E hcp, with allowances | −2.81185843959923 | −2.81185843756786 |
| d, µRy/atom, no allowances | 9.240130 | 9.242046 |
| d, with allowances | 9.240069 | 9.242103 |
| d, from the rounded table | 9.239935 | 9.242285 |

- The ion part 2I(fcc)−I(hcp) is −98.191014941 µRy/atom. I recomputed both Ewald sums with u=0.45 and 0.6 and got the text's 16 digits.
- Sector averages with weights 3/8, 3/8, 1/4 reproduce R=5.40598e−11 and q=5.502e−16.
- The estimate line follows from the m=12 row plus the 40−26 shift: d=9.241003.

## Independent energies [N]

Own plain-Python SCF, symmetry built from rotations and written from the brief alone (`scf.py`). Ry/cell.

| run | mine | text |
|---|---:|---:|
| fcc (15,36,17), 4³ | −1.404971622 | −1.404971622485 |
| fcc (20,40,23), 4³ | −1.40579010974 to …0966 | −1.4057901129 (frozen density) |
| hcp (20,40,23), 4×4×3 | −2.81181570786 to …0777 | −2.8118157116 (frozen density) |
| fcc (26,48,28), 8³ | between −1.405821754882 and −1.405821751106 | −1.4058217514627 (frozen) |
| hcp (26,48,28), 8×8×5 | between −2.811858371135 and −2.811858364590 | −2.8118583647735 (frozen) |
| electronic part of d at m=8, µRy/atom | between 107.4274 and 107.4345 | 107.4309 |

The m=8 rows are one-shot evaluations with my K=20 density. The two ends are the linearised energy and the energy of the output state, which enclose the energy on that mesh (apart from solver error and rounding). All three text values lie inside.

At m=4 the frozen values must lie slightly below the self-consistent ones, by ½‖δρ‖_h² to leading order. They do, by 3–4e−9.

My first m=8 runs (at K=20) were bad: they stopped after one step with loose orbitals (error 5e−4). I discarded those energies and tightened the solver; in the runs quoted above the orbital error is ≤4e−6 at m=8.

These runs check the model, geometry, potential, Hartree factor and size of the electronic difference. They do not check the 1e−9 widths.

## Do the listings do what the text says?

I read all listings and ran none of them. The mathematics in the code matches the text. Differences and omissions:

1. **The proof constants are never computed or asserted.** The numbers 0.13, 0.35, 0.70, τ=3e−11, L=2000, 0.024, the conditions ε≤1e−6 and M∈[−0.34,−0.082], the allowances and the final intervals exist only in the text. The code prints ingredients; the reader compares by eye.
2. `checkgap.py` prints mesh minima and never subtracts the interpolation loss.
3. **Projection of s.** The text defines s as projected once more on the symmetry group. The code uses the stored s and only measures the defect.
4. `extcheck` sums τ only for 40..55. The rest is by hand (correct, step 9).
5. `solve` only prints "solver" when it does not converge and carries on. Harmless for the proof, not for the estimate.
6. `integ.py` overwrites `C.npy` on every run, also for truncated bases, and `density.py` silently cuts the basis to `len(C)`. The result is right only because the 16,12,10 run comes last in the shell block.
7. `ion` defaults to M=10, u=0.5, so the I printed in SCF logs is not the reported one (M=18, u=0.55). `checks.py` does compute the reported one.
8. The extra-band sample ("at m=4") uses 22,44,25 and, for hcp, 4×4×2, not the 4×4×3 of the table beside it.
9. `train.py` solves at radius 39 on a 72-point FFT, which can wrap around. The text says only that this affects tightness, which is true.
10. `audit.py` tests three points per patch, on Ritz vectors of the reduced matrix, not on the interpolant U. It checks the matrices H and R. It does not check `frame`, `integrate` or the Gauss sums.
11. The shell block needs `/work/pkgs`, which is absent here.

None changes a reported number.

## The most dangerous statement

**The shared formulas `crystal()` and `ext()`** (geometry, atom positions, V_G). Every energy, bound and check in the text uses the same two functions, including both routes of check (a) and the ABC comparison in check (b). The answer is a cancellation: +107.432 (electronic) −98.191 (ionic) µRy/atom. A relative error of 9% in either part flips the sign. A wrong constant in `ext` would pass every listed check and leave intervals just as narrow. I re-derived both functions from the brief, and my independent energies agree, so I consider this closed.

**Within the proof** it is "exactly n negative eigenvalues at every k" (step 4). If an extra band dipped below zero:
- the lower bounds could be false by up to about twice the mean depth of the dip, which R does not limit;
- R, q, ε, the SCF and the audit would not notice.

Only the gap test sees it. I reproduced it for both crystals.

**Third** is R itself. It enters only the lower endpoints, but nothing beyond the three-point audit and the convergence table supports its value. An error of a factor 2 in R(fcc) would move the lower end of d by 8e−4 µRy: it would spoil the stated interval, not the sign.

## What needs interval arithmetic

**For the full intervals:** W, B, V_G, h_G; the shell memberships; b and the convolution v²; the two gap factorisations and the final minima; the matrices H and R; the Chebyshev coefficients behind ε and M; Gauss nodes and weights; B₀, R, q, a²; τ; both Ewald sums with tails. The stored s and the trial coefficients are exact binary numbers and need no enclosure. SCF, selection of k points and eigenvector solves need none either. The text's allowances (1e−11 on B₀, about 3e−12 and 5e−12 on R) are what the stated widths require.

**For the sign only**, much less is needed. d>0 uses only the **lower** bound of fcc and the **upper** bound of hcp. The hcp gap test, hcp R and the fcc density norm a drop out. The slack is 9.24e−6 Ry/atom.

| quantity | needed for | accuracy that is enough |
|---|---|---|
| B₀ fcc; B₀ hcp | both | 1e−6 Ry/cell each |
| I fcc, I hcp | both | 1e−7 Ha/cell each |
| R fcc | lower fcc | any proved R ≤1e−7 Ry² (costs 1.5e−6 Ry); limit if it used all the slack: 6e−7, about 10⁴ times the value |
| final gap minima, fcc | lower fcc | absolute error <0.09 |
| middle block, fcc | lower fcc | positive; minimum is 5.4 |
| b, fcc | lower fcc | b<64−β with the same b used in the Schur term; 1e−3 is plenty |
| M fcc, upper end | lower fcc | 1e−2 Ry; the denominator then falls from 0.13 to 0.12 |
| ε fcc, ε hcp | both | ≤1e−2, if q is enclosed separately |
| q fcc, q hcp | both | ≤1e−7; for hcp use L≤10, or q≤1e−7 with L=2000 costs 4e−4 in a, still fine |
| a hcp | upper hcp | ≤1e−3 (costs 2.5e−7 Ry/atom) |
| τ | both | ≤1e−7 |

Used together these cost about 4.5e−6 Ry/atom, just under half the slack. Ordinary double-precision ball arithmetic would do. The hard item is R(fcc), because of the cancellation, but it needs only an upper bound of 1e−7 in place of 5e−11. The sign therefore does not depend on the narrowness of the intervals.

## What I did not do

- I did not run the listings or rebuild the radius-39 polynomial trial. B₀, R, q, ε, the M window and a² are read, not checked. My energies support the text's m=8 mesh values to about 4e−9 (fcc) and 7e−9 (hcp) Ry/cell. The step from there to B₀ rests on the text's own convergence tables.
- My gap certificates are in floats, with my own density at cutoff 23, not their s.
- No interval arithmetic anywhere.
- The rounding variance was enumerated exactly only at sampled k; the bound itself is proved.
