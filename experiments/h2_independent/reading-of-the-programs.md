# Verdict on 0.174473950949 <= D_e <= 0.174699245288 hartree

**I could not refute the claim, and I found no error in the programs, the proofs or the direction of any rounding.** The interval stands, given that FLINT/Arb arithmetic is correct. What I did find are gaps in presentation and wording (item 9). None of them changes a digit.

"Computed" means run by me. "Argued" means derived or read by hand. My own numerical checks use floats or midpoints: they are strong consistency tests, not second proofs.

## Most serious points (none affects the interval)

1. **The text is not self-contained.** `reading.md` has the *proofs* of S1-S9 but not their *statements*. H_s, e0, a, v, rho and the permitted range of the coupling s are never defined there. I had to take them from the proofs and from `grid.py:12-16`: e0 = 2g+1/R, rho = min(g-1/2, 2o)+1/R, v = rho-e0, a = E-e0, s = 1. With these the proofs are correct.
2. **The "independent quadrature" (`second.py`) is weak evidence.** It imports the basis, `swap`, `optimize` and the polynomial algebra from `calc.py`. At its best order it misses tau by 0.47 % and E by 1.1e-6, which is much coarser than the printed digits. The text does say it is floating point without proven error. My check in item 8 closes this gap at R = 1.4 and 1.375.
3. **The tails R < 0.35 and R > 40 are handled only in the text**, not by a program. I checked them by hand and in fractions, and they are correct.

## Items

**1. Formulas: correct (argued; confirmed by the computation in item 8).** I rederived everything in units of h = R/2.
- `partsH` (`calc.py:163-173`): 1/rA+1/rB = 2x/(hD) gives -2xtP. Half of the repulsion for each electron gives DP/2. grad x . grad t = (xB-yZ)/(Dt), and the y term is analogous. Lap t = 2/t gives -D(tP_tt+2P_t)/2. The exponential enters through P_x - bP. No term is missing.
- `certify` (238-252): the norm is [DD'P^2]; e = 2[PCD'/t]/N; E = e/h^2+1/(2h), and 1/(2h) = 1/R. tau = <(H-E)u, r12 (H-E)u> has the factor h/h^4 = 1/h^3 and the symmetrised form 2[(L M D'/D + L M')/t]. All agree. The rational r (line 247) is only an expansion point; lines 249-251 restore the exact E.
- Moments: the t^2 recursion with its signs and the factor 2 at m = 0, the Neumann coefficient (-1)^m(2N+1)[(N-m)!/(N+m)!]^2, the finite sum over N, the 1/(x^2-y^2) reduction and both radial recursions, including the diagonal terms, are correct.
- `ion.py`: the tridiagonals, the extra row, <D> = <X^2>-<Y^2>, the residual norm, M and the r* formula are correct.

**2. Enclosures and floats: correct.** Floats enter only as follows:
- the Gram matrices and `optimize`, which choose the vector; it is then rounded to exact multiples of 2^-55 (`calc.py:239`);
- the ion parameter b and the shifts (`ion.py:103,119-121`); a float passed to `arb` is exact, and the state is re-evaluated in balls;
- `float(R)`, for printing only.

No bound depends on a float. The other entry points:
- Cache: values are written as ball strings and read back as enclosing balls (computed). The allowance 2^(130-K) is added after reading. A stale cache or `g162.npz` would not be noticed. A stale `g162.npz` could only worsen the vector, but a wrong cache would be trusted. I started without either.
- Truncation: the panel, Cauchy and tail majorants are correct (argued). With other panels, K = 720 and 640 bits, all 16 single and 31 double starting moments agree to 1.1e-131; the allowance is 4.4e-106 (computed). The 16 single moments also agree with `acb.integral` to 4e-40, the level of the tails I cut.
- Python-flint: comparisons of overlapping balls return False, so the assertions are safe. A floor that is not unique returns None, and `int(None)` stops the program.

**3. S5 and rounding: correct.** `assert 0<a<v` (`grid.py:15`) is a certain comparison on whole balls. From the printed values I recomputed L at all 16 points to better than 1e-16. The smallest margin v-a is 0.0059, at R = 2.4; at 1.4 it is 0.104. `fixed(L)` rounds down and `fixed(E,-1)` rounds up. Using the lower bound g in e0 and rho is the safe direction. The final 0.174699245288 is rounded up from 0.17469924528703.

**4. H2+: correct.**
- Lowest level: each parity has at most one state below -1/2. The operator is the average of two Z = 2 hydrogen operators, and orthogonality to one 1s orbital implies orthogonality to the other by inversion. So with G < -1/2, which is asserted at each R used (`ion.py:131`), G - var/(-1/2-G) is below the *lowest* level of that parity. No node counting is needed.
- rho: the count (even x even, odd x odd, exchange-symmetric only) holds at every R > 0. It needs only g < -1/2 and lower bounds for g and o.
- Computed: my own ODE shooting, where absence of nodes selects the lowest state, gives the values below. All agree with the program's bounds within their printed radii.

| R | even | odd |
|---|---|---|
| 1.4 | -1.28426924234249966057 | -0.61207997642718514130 |
| 1.375 | -1.29345963239540781143 | -0.60922391402844913199 |
| 2.8 | -0.94149886061027775149 | -0.69911450512938376617 |

**5. Chords and half lines: correct (computed in exact fractions).** The 27 nodes give 26 chords. The minimum is on [1.375, 1.4] at R = 1.391870947878..., value -1.17469924528703. The next lowest is -1.17468731957, on [1.4, 1.418]. The results without the starred nodes, 0.174940545633 and 0.174845364152, are also reproduced. For R <= 0.35 the bound is -4+1/0.35 = -8/7. For R >= 40 it is at least -1-13/120-10/400 = -1.1333. Neighbouring intervals share endpoints, so **no R > 0 is left out**.

**6. S1-S9 (argued): correct, apart from the missing statements.**
- S1/S2: R^2 E0(R) is an infimum of affine functions, hence concave. Chords through lowered endpoints stay below it. All sign cases are right.
- S3: average of two helium forms. S4: square average over exchange and inversion.
- S5: needs u normalised and in H^2, 1/r12 > 0, and a < v strictly; all hold. a < v gives exactly one eigenvalue below v. Equality is rightly excluded.
- S6: the factorisation, including the l = 0 adjoint domain, gives -Z^2/8. The threshold e(R)+1/R lies above rho.
- S7: drops the repulsion. S8: the localisation cost pi^2/(32w^2) is right for 0 < w < R/2. S9: the tail -1-13/(3R)-4pi^2/R^2 is right and increasing.
- The trial functions (polynomials in distances times exponentials, linear and quadratic in r12) are in H^2.

**7. `far.py`: correct.** H0 >= e0+v0(1-P). 1/r12 >= |p><p|/<p|r12|p> by Cauchy-Schwarz, and <r12> <= r* because r*^2 = 2<r^2>. ||P-P_p|| = ||(1-P)p|| <= d0. Together these give the stated bound, and the program evaluates it in balls with the signs in the safe direction. My own small variational calculation (floats) gives r* = 2.629704178 at R = 2.8 and 5.003663771 at 6.5, as in the program. At all five nodes its bound without d0/r* is above the printed one by at most 1.7e-9. At 2.8, d0/r* is 1.70e-9, which explains the difference.

**8. Own recomputation (computed).** I took only the trial coefficients from the programs. The Laplacian is written with grad rA . grad r12, the azimuthal integral with elliptic K and E, and the remaining 4D integral is Gauss quadrature in cosh/cos coordinates with corner maps. There is no Neumann series and no moment recursion.

| R | order | N | E | 10^5 tau |
|---|---|---|---|---|
| 1.4 | 36 | 0.99999999999 | -1.174473950865 | 2.474699 |
| 1.4 | 44 | 0.9999999999999 | -1.1744739509501 | 2.47466722 |
| 1.4 | 52 | 1.00000000000001 | -1.17447395094978 | 2.47466735013 |
| 1.4 | program | 1.0000000000000048 | -1.1744739509497855 | 2.47466735009 |
| 1.375 | 52 | 0.99999999999999 | -1.17434451574059 | 2.42535759100 |
| 1.375 | program | 0.9999999999999889 | -1.1743445157405940 | 2.42535759096 |
| 2.4 | 44 | 0.9999999999986 | -1.1024112503076 | 11.3109840 |
| 2.4 | program | 1.0000000000000069 | -1.1024112503051852 | 11.3109845 |

Observed agreement at order 52 is about 1e-14 in E and 1e-10 relative in tau. Judging by convergence and by two different maps, I trust E to 1e-13 and tau to 1e-9 relative. g and o at three R are under item 4.

Rerun: starting from an empty cache, the given programs reproduce `A`, `B`, `C`, `report` and `check` byte for byte.

**9. Sentences that say more than was done or shown**
- "S1 proved ... S9 proved": the statements are not in the file (point 1 above).
- "Independent quadrature": independent of the moment engine only (point 2 above). The order-16 results in `rerun/check` are not mentioned in the text.
- "A degree-five test ... gave about 1.84e-4" and "equal unsplit ... grids gave appreciably larger discrepancies": no program or output is supplied. Neither is used in the proof.
- "Save the five Python blocks": the file contains no such blocks; the programs are separate files. `rerun/far.out` (R = 3, 4, 5, 6) comes from no listed command and is not used in the claim.
- "Proven" means proven given FLINT, python-flint and the compiled libraries. The text says so only later, under "Numerical proof". The assertions are part of the proof, so `-O` would void it.

## Not checked
- The source code and correctness of FLINT/Arb and python-flint, beyond the few behaviours in item 2.
- E and tau by my own route at the other 13 S5 nodes. They use the same code and trial family as the three I tested. The bound itself is set by 1.375 and 1.4, both tested.
- g and o by my own high-precision route at other R. At the five `far.py` nodes I have only a float check.
- The double radial moments by a method outside `calc.py`: my test with other parameters used the same formulas. Item 8 tests them indirectly.
- My quadrature and shooting have no rigorous error bound. The proofs were read by hand, not formalised.
