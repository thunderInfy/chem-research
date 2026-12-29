> **What this is.** A report by a language model of another family (gpt-6.3-astra, effort high, codex-cli 0.177.3, 29 December 2026), which was given copies of the
> code, the certificate, the density, the notes and the log of this run, and was asked to refute the result
> ([attack-prompt.md](attack-prompt.md)). It worked alone and could not see the repository. It is an attack that found no false bound,
> not a proof. What it recomputed and what it did not: section 11 of [nband-zone.md](../../../../notes/nband-zone.md).
> Below the line the text is unchanged; `/work` in it is the folder it worked in. sha256 of the original:
> `17296f5ef8b803afad40f00bfd9c7d944b6e03e481e8be0e91ed89bc9e64c516`.

---

no false bound found

| Severity | Evidence | How to reproduce |
|---|---|---|
| wrong statement | On a deliberately changed copy, a conflicting first row produced PROVEN [−2.82025627, −2.81967194] Ry, disjoint from the original. The stated cache premise fails on that copy. | Section 4, tests.py, resume first. |
| wrong statement | A single resealed ubar set to l also received PROVEN. Its local upper is inconsistent with my high-cutoff numerical sum. | Section 4, k:85. |
| wording | The record supports a common key and all four inherited answers reproduced. Timestamps cannot authenticate one execution. | Section 4, verify.py and fresh tasks. |
| wording | Even the header omits the hcp geometry, potential parameters and explicit Ewald omission. | Section 5, compare stdout with both model notes. |
| wording | The scaled diagnostics for the lower mean, density error, B and upper D round inward. They cannot be used as directed bounds. Both exact Ry ends survive. | Compare Section 1 with the last block of output.txt. |

## 1. Independent sum from the supplied rows

The actual arithmetic leaves **−2.81189987 ≤ E ≤ −2.81131410 Ry per two-atom cell** intact, conditional on the row results and theorem. The exact lower fraction is below my Z27 calculation by 4.3270882e−24 Ry. The exact upper fraction is above mine by 4.8069383e−24 Ry. I would reject a claim that the short scaled printout itself is a list of rigorous bounds. The checker prints these with float formatting after forming the endpoints.

I ran my own Python with Fraction, 220-bit python-flint arb and integer operations. No experiment imports. I consulted the source for data conventions, cutoff parameters and display behavior. The independent programs are included below for reproducibility. Commands throughout use /work, PYTHONPATH=/work/pkgs, OMP_NUM_THREADS=1 and OPENBLAS_NUM_THREADS=1.

| Quantity | Mine, rounded here | Supplied print | Supplied minus mine |
|---|---:|---:|---:|
| Grid orbits | 336 | 336 in certificate | 0 |
| Total weight | 5733 | 5733 in certificate | 0, all weights equal individually |
| mean l | −0.2104985024840360172934 | −0.21049850248 | +4.03602e−12 |
| mean ubar | −0.2104983716522205908901 | −0.21049837165 | +2.22059e−12 |
| alpha | 0.00952554652906769956320 | 0.0095255465291 | +3.23004e−14 |
| F | 6.43384798308434113134e−7 | 6.4338479831e−7 | +1.56589e−18 |
| Z11 mismatch bound | 1.52086622171040444116e−5 | 1.5208662217e−5 | −1.04044e−16 |
| A_f | 1.25204929615224530795e−5 | 1.2520492962e−5 | +4.77547e−16 |
| B | 0.00843894861214519802627 | 0.0084389486121 | −4.51980e−14 |
| D | 3.05829873323909661238 | 3.0582987332 | −3.90966e−11 |
| tau | 8.66725119657651075654e−7 | 8.6672511966e−7 | +2.34892e−18 |
| lower Ry | −2.81189986462391777806164644871129113 | −106230573391085456874439/37778931862957161709568 | −4.32709e−24 |
| upper Ry | −2.81131410463485934964345077685839046 | −1699335104069932351594533/604462909807314587353088 | +4.80694e−24 |
| lower Ry, decimal | same | −2.81189987 | −5.37608e−9 |
| upper Ry, decimal | same | −2.81131410 | +4.63486e−9 |

The comparisons used unshortened balls, absolute uncertainty below 1e−45 on the calculated parts and ends. Diagnostics through tau are scaled. The negative differences for B and mismatch dwarf arithmetic uncertainty. This measures loss on printing the formulas, and does not show those numbers are below the true physical errors. D enters with a minus sign at both ends.

* I rotated (i,j) to (−j,i+j) six ways and independently swapped coordinates and reversed z. Reducing modulo (21,21,13), taking the least residue triple and deleting the distinct images from a set gave counts 1, 7, 6, 19, 141, 162 for weights 1, 2, 4, 6, 12, 24. No overlaps or omissions. I compared the entire ordered representative/size list to hcp.json and matched log records by n, also checking the task index. No ordering assumption on log lines.
* I used all weights divided by 5733 for every mean. Z12 uses the certified low pair (0.3,0.811445899), t = 0.6935 and c_w = 0.82837. I applied the square root per point. I also recomputed Z23–24 on all 336 orbits, with 16 short pairs, zero, radius 20 and g0 = 4. My upper estimates peak at 0.820169456162 at Gamma versus logged maximum 0.820169637008 and are smaller than logged by at least 1.73895e−7 everywhere. I rounded each reciprocal upward in units 2^−29 and added products in groups of 12 (12 ceil(2^29/t)^2 < 2^63), then used Python integers.
* On the reciprocal lattice I used lexicographic maximum representatives, sorted, without reducing modulo grid size. There are 112322 nonzero vectors through squared radius 711, 5412 orbits and 239 forced-zero orbits. A rotation step, swap or z reversal each contributes a sign flip at odd z. I tested for an actual negative stabilizer and checked the zeros in every row. All 5173 input keys fit. I subtracted the 48-bit density from the weighted mean of the 60-bit entries, then summed squared differences with orbit sizes and scaled kappa/|G|². Inside norm 1.519504729953824e−5, rounding term 2.28173567990364e−18. I combined the first with F in quadrature before adding the second. The log already contains folded coefficients and F_k. It cannot establish the original signed averages or the Z9 convolutions by itself.
* Z7–8 give h = 0.0395290305905762 and c_m = 101.248353589568. I summed 1470 nonzero vectors through squared direct length divided by 4π² of 20000. Energy and density give finite sums 1.02697300216523e−5 and 2.53580167730392e−5, Z20 tails 1.04927e−29 and 1.20873e−27 (rounded up), Z17 full diagonals 1.21916476237688 and 1.20523004621785. Multiply each sum including tail by its diagonal (N = 2), and the density result by 0.82837/0.003.
* For tau I summed the moduli from the local potential (1) with the two-atom structure factor over 198096 vectors at 711 < |G|² ≤ 1400, then twice the integral (2) beyond with covering bound √(5u)/2. These give 1.24970430348863e−6 and 1.18307204911554e−12 Ry before division by u.
* Ω = 202.612, u = 1.44187062105030805, scaled kappa = 8π/(Ωu²) = 0.0596653387014191. My lower is u times (2 mean l − 2 A_f − D/2 − 4 tau). My upper is u times (2 mean ubar + 2 A_f − D/2 + 4 tau + (mismatch + alpha + 2 B)²/2). Width 0.0005857599890584284182 Ry. No intermediate decimal from output.txt was used to construct either end.

## 2. Float attack on H

I built the operator from scratch. For the input density I expanded each signed orbit. I used the CP2K digits of local-psp §1, hcp volume, and the factor 2 cos(2π(4h+8j+3l)/12). On the nonzero retained G I added scaled Hartree kappa rho_G/|G|² to the scaled external coefficient. The constant is zero. I used the Z3 diagonal at n/(21,21,13) and FFT convolution in the plane-wave index with padding for the potential support and basis differences. A block subspace iteration expanded by residuals divided by T+1 gave the following results at |G+k|² ≤ 625. The largest final residual norm there was below 2e−9. Units are scaled. Random points were Python random.Random(173).sample(sorted(grid()),2) on representatives.

| n | level 1 | level 2 | level 3 | s = 1 + 2 | s − l | ubar − s |
|---|---:|---:|---:|---:|---:|---:|
| Gamma | −.2293374898 | −.0979761298 | .4406679355 | −.327313619545 | 9.999e−8 | 1.671e−8 |
| 5,5,1 | −.1135210596 | −.0591474820 | .5136472620 | −.172668541652 | 1.245e−7 | 1.945e−8 |
| 5,5,2 | −.1111836043 | −.0615509009 | .5150626385 | −.172734505164 | 1.249e−7 | 1.950e−8 |
| 2,4,4 | −.1593929631 | −.1008188663 | .5289200915 | −.260211829375 | 1.002e−7 | 1.732e−8 |
| 3,9,4 | −.0852198027 | −.0681102124 | .4879342943 | −.153330015098 | 1.189e−7 | 2.007e−8 |

All five pass U = −.057564112 and nu = .43346469. Closest margins are .00158337 on level 2 and .00720325 on level 3. I ran cutoffs 225, 485 and 625 separately. At 225 **every pair sum exceeds ubar**, by 3.47e−5 to 4.32e−5. Finite-space Ritz values come from above. At 485 all five are already inside by about 2.96e−9 on the upper side. Raising to 625 drops the sums by 1.37e−8 to 1.71e−8. This is evidence of consistency, without a certified bound on remaining basis error.

### Complex shifts

I tested c = 0, mu = 0.099975392. I used the 162 vertices followed by the 320 triangle centroids in file order, normalized in the **dual** metric A⁻¹. At direction i (zero based) for y, I used x along direction (37i+53) mod 482 except in the third case below where I used i. The four (|x|,|y|) pairs were (0,η), (h/2,η/2), (h,0.095771148), (h,η), η = 0.102586889. Thus 1928 shifts per k, including directions between the listed vertices. I used the analytic diagonal T+2(G+k)·ζ+ζ A⁻¹ ζᵀ in dual components, without conjugation.

A trap here is that the 109–111 wave matrices at cutoff 7 give the wrong count. Over the sweep the **maximum** real part of the second level exceeds mu by .09930 and .10506 respectively. I re-solved at cutoff 485 at the offending samples (zero-based indices 611 and 591). The second eigenvalues are about −.053357+.002206i and −.053382−.003634i. The apparent violation disappears. I discarded an intermediate cutoff-120 pass because the small FFT array could wrap high potential indices onto each other when filled by assignment. The 485 and higher arrays fit the potential. For smaller arrays the included code accumulates coincident entries.

I then ran all shifts in a 45-dimensional projection built from the 485 basis (63200+ waves), including the three unshifted eigenvectors, preconditioned directional derivatives, free waves and a further residual expansion. Minimum distances on each side, ordered by real part, were as follows. I followed up the minimizing samples and the centroid-only minima by independent iterative complex solves in the full cutoff-485 space (three lowest by real part, residual norms < 1e−8).

| k | projected min mu−Re λ2 | projected min Re λ3−mu | refined distances at respective samples | sample indices |
|---|---:|---:|---:|---|
| 5,5,1 | .15315693 | .39634597 | .15316133, .39634277 | 163, 1707 |
| 5,5,2 | .15335703 | .39799208 | .15335710, .39798927 | 591, 1707 |

No spectral point on the line found in the resolved tests. Small residuals for non-normal matrices alone cannot certify distance to the spectrum. This search misses unsampled shifts, possible missing modes and nonzero test potentials c w. It does not prove (S).

## 3. A separate small SCF estimate

I used the supplied density as the initial guess. I solved for two orbitals per representative, formed their spin-doubled autocorrelations by FFT, averaged across the grid, folded with signs and updated Hartree using residual extrapolation. Potential and density modes were kept through 711. Energies below include the new-density quadratic correction, namely u times the Z26 expression using the old potential and new orbitals. These are **numerical estimates** with zero mode omitted. No logged bands or density outputs enter.

| grid | scaled wave cutoff | Ry/cell | final scaled density residual |
|---|---:|---:|---:|
| 3×3×2 | 145 | −2.8101240101 | 9.89e−7 |
| 5×5×3 | 145 | −2.8096578323 | 6.51e−6 |
| 7×7×4 | 145 | −2.8096639720 | 6.48e−6 |
| 8×8×6 | 145 | −2.8096642229 | 6.48e−6 |
| 5×5×3 | 225 | −2.8117420643 | 1.91e−4 |
| 5×5×3 | 320 | −2.8118516913 | 3.08e−5 |
| 5×5×3 | 485 | −2.8118566451 | 2.31e−5 |
| 5×5×3 | 625 | −2.8118566905 | 2.65e−8 |
| 7×7×4 | 485 | −2.8118583171 | 2.63e−6 |

The 145 series and final two cases iterated. The 225, 320 and 485 entries at 5×5×3 passed the looser residual target on the first diagonalization, so those three are one-step estimates. To reproduce the final two use `python3 -c 'from scf import scf; scf(5,3,625,target=5e-6); scf(7,4,485,target=5e-6)'`.

**My error estimate first.** I get −2.811858 Ry per cell with an empirical allowance of ±0.000015 Ry. Going from 485 to 625 on 5×5×3 changes E by 4.54e−8, after a 4.95e−6 change from 320 to 485. The last high-cutoff grid change is 1.67e−6. The two finest grids at 145 differ by 2.51e−7, but even the 5-to-7 change depends on cutoff, so I allow 8e−6 for sampling, 2e−6 for basis and iteration, and 5e−6 for the potential tail (4 times the Section 1 value in Ry, rounded up). This is an estimate, especially for the grid and truncation of the Hartree density. The final fine SCF updates changed the trial energies by less than 1e−10 Ry.

**Comparison.** Inside, even with that allowance. The 7×7×4 value lies about 4.15e−5 Ry above the claimed lower end and 5.44e−4 below the upper end. A cutoff of 145 alone would have produced a spurious contradiction.

## 4. Attacks on copies and provenance

### What the original files support

I hashed the 11 checker source files in the loader manifest, hcp.json and rho.json, reconstructed the sorted JSON key input with the package versions, and checked all row seals. The provenance prefix matches output.txt exactly. Both recorded input digests match the bytes here.

| Item | SHA-256 |
|---|---|
| certificate | 028f3e66d66e46efdf4501839399f34f12a630cd1541be93908b642c542f18fa |
| density | b233f51eef5a003adbf9ac0657b4ceeaaa75fda2f1c0cf0e79dd0821a20a8ba8 |
| original run.log, my fingerprint for this copy | 56cf5842ad65c3bcc5f9285d8caab4d6ea58b9be654b2ea6a8dfdde8cea38ddc |
| all 338 rows and three stdout headers | f1bc6a74106459260a148da32c7229d57d903b419bc145283881967dcba2a8df |
| local job | f9eb2b288233574a3cf203b6736a680cba5797f24bd7edeabe669b366bba7cca |

Python **3.12.15** reproduces the recorded key with the supplied sources, certificate, density, numpy 2.5.5, scipy 1.18.1 and python-flint 0.9.0. I identified the version by recomputing keys for 3.10 through 3.15 with patch numbers 0–30. The interpreter here is 3.12.3. For replay I rekeyed rows **in a copy** to the actual local job key and renewed each seal. I left the checker and original log unchanged. Rekeying is a test accommodation. It cannot authenticate or recompute any old answer.

* 338 distinct tasks, no repeated ones. Every task, CPU millisecond and memory MB matches its stdout line in file order. CPU total 15724.055 s, compatible with two workers over 11253 s elapsed. First call low pair 51.097 s, second call k indices 288, 289 and 0 in 48.686, 49.879 and 42.439 s. Both stop without an enclosure. Their three k widths from the rows are 2.0758890e−7, 2.0818780e−7 and 1.6826284e−7 Ry, matching the gate summary. I scanned the strip values. Maximum far values are .9788020825 energy at 288 and .9780992998 density at 289. Both near maxima are at 216 (.06627070, .06816244). This explains testing 288 and 289 early. The last call announces 4 reused results, then computes high pair and 333 other k-points.
* 2026-12-29 UTC, file mtimes rounded down to seconds. Certificate 13:44:17, provenance/start 13:44:18, log 16:51:46, output/exit 16:51:51. The supplied checker sources and density share a 15:56:16 timestamp **inside** the run. Their mtimes cannot establish which bytes existed at launch. There are no per-row timestamps or individual call start/end times in the record. The commit string d435edb56639318d24c1841c9027bf0724cefe47 is an assertion I cannot check here.
* One common set of bytes is consistent with every key. This is as far as these records go. The 16-hex-digit seal is a public checksum over sorted JSON with the seal field removed. There is no per-run identity in the key, authenticated chronology or independent record of the worker calculations. A reader has to trust the recorded history, actual execution and library implementations. Matching all these fields cannot exclude substitution.

### Perturbations

I ran two levels of tests. **API** below means I actually loaded a copy via the supplied Log, looked up by task and called the supplied result when complete. Refusals and numerical changes there are observations of those routines. **CLI** means I ran check.py itself with --jobs 1. The accompanying verify.py and tests.py give the mutations and commands. The baseline API replay matched both exact fractions. Changes to row contents below include a fresh checksum except for the explicit damage test. The target is k:85, n = (1,2,1), weight 24.

| Mutation | Observed effect |
|---|---|
| Swap entire lines for k:288 and Gamma, or duplicate a correct row | API identical exact ends in both cases. |
| Set l to its ubar | API accepted. Lower increases 1.41712e−9 Ry, upper decreases 1.43938e−6 Ry. The row now asserts zero trial error. |
| Set ubar to its l | API accepted. Lower unchanged, upper decreases 1.44079e−6 Ry. |
| Set F_k to zero | API accepted. Upper decreases 3.79e−12 Ry, invisible at eight decimals. |
| Set rho[1] to zero | API accepted. Upper increases 9.95965e−5 Ry. |
| Set energy strip far to zero | API accepted. Both ends identical. This field can pass a range test without establishing a strip. |
| Increase l or decrease ubar by one scaled unit | API order refusal in both tests. |
| Decrease l by one scaled unit | API accepts a wider interval [−2.82397205, −2.75788287] Ry. |
| Replace l without renewing seal | Log counts one unused and finds k:85 missing. |
| Keep only first 500 bytes of last line | Log removes fragment, k:334 missing. |
| Add conflicting row l = ubar = −1 | API original exact ends if appended, [−2.82025627, −2.81967194] Ry if prepended. **First valid row wins**, silently. |

The last case is disjoint from the supplied interval. It changes two numbers together to keep the row ordered. Changing just one end inward is constrained by the other end. A change in a reported bound need not make the energy fall outside. The single-value cases show loss of support for particular numbers.

I also changed the final exact endpoints in memory in copies of the output. The checker takes no output file as input and ends are absent from the log. No output-file edit can make a fresh computation print a different bound. My comparisons detected an inward unit shift on either side. One numerator unit adds 2.64698e−23 Ry at the lower end, enough to cross my Z27 lower value. Subtracting one numerator unit at the upper end removes 1.65436e−24 Ry, still within the outward margin. Moving the displayed decimals inward one last place gives −2.81189986 and −2.81131411, both inside the respective Z27 endpoints. Moving by a full Ry would even reverse the interval. These are checks of arithmetic and transcription, not counterexamples to the original enclosure.

### Actual command-line results

* With no --resume the nonempty changed log was refused (exit 1). With --resume and the conflicting row first, **exit 0, PROVEN −2.82025627 to −2.81967194**. With only ubar changed to l, **exit 0, PROVEN −2.81189987 to −2.81131554**. Both used 338/338 cached results. These are demonstrably wrong replays of the supplied computation. Only the former gives a disjoint enclosure. The program explicitly assumes the integrity of reused results. The altered copies violate that assumption. No evidence of those edits appears in the original.
* Swapped lines combined with an extra correct duplicate gave exit 0, 338/338 reused, original displayed bounds. The log is indexed by task. A duplicate does not contribute extra weight.
* I generated a genuine k:0 line with a different certificate (energy eta changed to 0.1025), using --only. It was ignored by the original job. With 337 original tasks, that foreign row and a 500-byte fragment of Gamma last, the CLI discarded the fragment, reported one unused line, took 337/338, recalculated Gamma (46.093 CPU s) and gave PROVEN with original printed ends. The new Gamma out object equals the original in every field. Mixing that new result with the other 337 gave both original fractions exactly via the API.
* With both keys present and all tasks available under the right key the CLI ignored one, used 338/338 and returned the original displayed interval. I also ran --only pair:low k:288 k:289 from scratch on the original certificate (67.982, 50.294 and 51.787 CPU s). All three out objects were exactly equal to the supplied ones, including the two full integer density arrays. Inserting **all four freshly computed** inherited answers into the rest of this run gave the original two exact fractions. This is substantial evidence for the four inherited results, independent of their timestamps. It does not check the other 334 answers from scratch.
* To check the single-ubar edit numerically I also ran the Section 2 solver at n=(1,2,1), cutoff 625. Using `g,T,V=build(625,np.array([1,2,1])/[21,21,13]); e,X,i,r=solve(T,V)` from ham.py gives a lowest-pair sum −0.307796964772 (max residual 6.12e−10). Original bounds −0.307797065367 to −0.307796947979. The edited upper misses this sum by 1.006e−7. This is numerical evidence against the edited row, subject to basis error.

## 5. What a stranger actually learns

The PROVEN line says Ry per cell. The next pair of bare fractions inherits that unit. The header says reduced Hartree–Fock, clamped nuclei, a local pseudopotential, no exchange or correlation, lattice-periodic states, full zone, G = 0 dropped and a trusted log. It explicitly disclaims real-crystal energy. It names Python, numpy integer arithmetic, python-flint and Z27. The header matters. Quoting only the last two lines loses virtually all the conditions.

| Missing or ambiguous in stdout | What must travel with the number |
|---|---|
| Which crystal and state space | hcp He, two atoms at ±(1/3,2/3,1/4), a²=27.38 bohr², c/a=√(8/3), four electrons, spin degeneracy two, two occupied bands. Full-zone infimum at fixed mean filling. Per primitive cell, divide by two for per atom. |
| Which local potential | He GTH-PADE-q2, CP2K digits as specified in the supplied local-psp note, Z=2, r_loc=.2 bohr, C1=−9.11202340 and C2=1.69836797 Ha, no projectors. The external tail is allowed for in the energy. |
| Zero of energy | V_0=0 and D excludes G=0. “G = 0 terms are dropped” fails to say explicitly that the ion–ion Ewald energy and finite residual local-potential constant are both omitted. A total-energy comparison with a different convention can be meaningless. |
| Arithmetic and evidence | No printed interpreter/package versions, underlying FLINT build or library binary fingerprints. python-flint uses FLINT including Arb ball arithmetic. Versions, even when recovered from the key, do not establish correct binaries. The output gives no standalone proof of the theorem or of a cached result. |
| Scale and precision | No conversion constant in stdout, and the scaled lines lose directional rounding. Print u, distinguish energies from square-root units, and label diagnostics approximate. Retain exact directed Ry fractions. |

## Scope of the verdict

I ran the computations and file experiments described above. I read the model and inequalities, serialization and relevant checker routines. I did not independently prove the strip lemma, certify the non-Hermitian spectrum, audit FLINT or Python, or repeat the line-by-line review. The full-zone claim still depends on the premises of Z27 and on trusting the remaining task computations. The supplied data give no basis for calling either original endpoint false.

Resource note. Numerical libraries were set to one thread, checker to one job. Separate single-thread test processes briefly overlapped at two handoffs during the spectral tests, so strict wall-to-wall serialization was not maintained. I did not meter aggregate peak memory or CPU across all processes. The numerical runs and checker replays were well within the two CPU-hour budget by timings. I worked alone using the supplied files.

## Reproduction programs

Save each block under its heading in /work. Run sum.py, cw.py, ham.py, striptest.py, project.py and scf.py with python3 and the environment above. Run verify.py and tests.py for Section 4. The latter writes test.log, cli.log and other.json in the working directory and launches actual checker jobs. The programs share my own helpers. The small-array FFT fill is corrected here. The two strip programs give the coarse sweep and larger-space tests respectively.

### sum.py

```python
import json,itertools,collections,re
from fractions import Fraction as Q
from flint import arb as A,ctx
ctx.prec=220
def ab(q):return A(str(q))
c=json.load(open('hcp.json')); d=json.load(open('experiments/rhfhcp/rho.json'))
den={tuple(map(int,k.split())):Q(v,2**d['bits']) for k,v in d['rho'].items()}
def images(i,j,k):
 for rot in range(6):
  for x,y in ((i,j),(j,i)):
   for z in (k,-k):yield x,y,z
  i,j=-j,i+j
def signs(i,j,k):
 for rot in range(6):
  for x,y,s in ((i,j,1),(j,i,-1)):
   for e in (1,-1):yield (x,y,e*k),(s*e*(-1)**rot)**(k%2)
  i,j=-j,i+j
def sq(i,j,k):return 32*(i*i+i*j+j*j)+9*k*k
def sf(i,j,k):return (4*i+8*j+3*k)%12
def recip():
 return sorted((i,j,k) for i in range(27) for j in range(-26,27) for k in range(44) if 0<sq(i,j,k)<=711*24 and max(images(i,j,k))==(i,j,k))
def grid(m=21,n=13):
 pool=set(itertools.product(range(m),range(m),range(n)))
 out={}
 for v in sorted(pool):
  if v in pool:
   o={(x%m,y%m,z%n) for x,y,z in images(*v)}
   assert o<=pool
   out[v]=len(o);pool-=o
 assert not pool
 return out
if __name__=='__main__':
 w=grid();M=sum(w.values());print(len(w),M,collections.Counter(w.values()))
 assert [[list(n),v] for n,v in w.items()]==c['orbits']
 rows={}
 for line in open('run.log'):
  r=json.loads(line)
  if r['task'][0]=='k':
   x=r['out']; k=tuple(x['n']);assert k not in rows and list(w)[r['task'][1]]==k
   rows[k]=x
 assert w.keys()==rows.keys()
 G=recip();print(len(G),len(den),len(den.keys()-set(G)))
 assert set(den)<=set(G)
 U,nu,mu=map(Q,[c['U'],c['nu'],c['mu']]);a=Q('0.3');b=Q(c['pairs']['low']['b']);cw=Q('.82837');t=Q('.6935')
 beta=((nu+b)/a+t)*2/(nu-U);to=(U+b)/a+t
 l=u=F=Q(0);al=A(0);vals=[0]*len(G)
 for k,m in w.items():
  x=rows[k];p,q,f=map(Q,[x['l'],x['ubar'],x['F']]);assert len(x['rho'])==len(vals)
  l+=m*p;u+=m*q;F+=m*f;v=beta*(q-p)
  al+=m*ab(2*cw)*(ab(v)+2*ab(to*v).sqrt())
  vals=[i+m*j for i,j in zip(vals,x['rho'])]
 l/=M;u/=M;F/=M;al/=M
 print(l,u,F)
 pi=A.pi();a2=A('27.38');unit=4*pi*pi/a2;omega=(2*a2**3).sqrt();kap=8*pi/(omega*unit**2)
 print('unit omega kap',unit,omega,kap)
 ds=es=rs=A(0);cnt=0;forced=[]
 for h,num in zip(G,vals):
  mult=len(set(images(*h)));cnt+=mult
  if (h,-1) in signs(*h):forced.append(h);assert num==den.get(h,0)==0
  weight=ab(Q(24*mult,sq(*h)));y=den.get(h,0)
  ds+=weight*ab(y*y);es+=weight*ab((Q(num,M*2**60)-y)**2);rs+=weight
 assert all(x['rho'][i]==0 for i,h in enumerate(G) if h in forced for x in rows.values())
 print('full forced',cnt,len(forced))
 D=kap*ds;err=(kap*es+ab(F)**2).sqrt()+(kap*rs).sqrt()/2**61
 print('in,round', (kap*es).sqrt(),(kap*rs).sqrt()/2**61)
 h=(A(4)/(9*441)+A(3)/(32*169)).sqrt();cm=2*pi*(A(779)/3).sqrt();V=(2*pi)**3*A(2).sqrt()*M
 print('h cm V',h,cm,V)
 def alias(name):
  eta=ab(c[name]['eta']);rel=ab(c[name].get('rel',0));ap=ab(a)-rel
  L=ab(mu+b)+eta**2+rel*ab(t)
  R=(h+(h*h+ap*L).sqrt())/ap
  H=2*eta*(R+h)+rel*(R**2+ab(t))
  diam=((L+h*h/ap)**2+4*H*H).sqrt()
  cnt=0;S=A(0)
  for i,j,k in itertools.product(range(-8,9),repeat=3):
   n=1323*(i*i-i*j+j*j)+1352*k*k
   if 0<n<=60000:
    S+=(-2*pi*eta*(A(n)/3).sqrt()).exp();cnt+=1
  p=2*pi*A(20000).sqrt()-cm
  tail=4*pi/V*(eta*(cm-p)).exp()*((p*eta)**2+2*p*eta+2)/eta**3
  print(name,cnt,S,tail,diam)
  return diam*(S+tail)*(ab(cw)/rel if name=='density' else 1)
 Af=alias('energy');B=alias('density')
 C=collections.Counter()
 for i,j,k in itertools.product(range(-37,38),range(-37,38),range(-61,62)):
  z=sq(i,j,k)
  if 711*24<z<=1400*24:C[z,sf(i,j,k)%6]+=1
 J=8*pi;T=(2*pi)**A('1.5')/125;P=A('9.11202340')-3*A('1.69836797');R=A('1.69836797')/25
 modulus=[2,A(3).sqrt(),1,0,1,A(3).sqrt()]
 direct=A(0)
 for (z,s),m in C.items():
  y=unit*z/24
  direct+=m*modulus[s]*2/omega*(-y/50).exp()*(J/y+T*(P+R*y))
 cc=(5*unit).sqrt()/2;x=((1400*unit).sqrt()-2*cc)**2/50
 mom={n:A(50)**(A(n+1)/2)*x.gamma_upper(A(n+1)/2)/2 for n in range(-2,5)}
 def integral(i):return mom[i+2]+2*cc*mom[i+1]+cc**2*mom[i]
 far=2/pi**2*(J*integral(-2)+T*(P*integral(0)+R*integral(2)))
 tau=(direct+far)/unit
 print('V tail Ry',sum(C.values()),direct,far)
 low=unit*(2*ab(l)-2*Af-D/2-4*tau);high=unit*(2*ab(u)+2*Af-D/2+4*tau+(err+al+2*B)**2/2)
 out=open('output.txt').read()
 vals=dict(re.findall(r'^  (\w+)\s+([+-]\S+)  \(scaled\)',out,re.M))
 ends=re.findall(r'exactly: \[(.*?), (.*?)\]',out)[-1]
 for (k,v),s in zip(dict(l=ab(l),ubar=ab(u),alpha=al,F=ab(F),error=err,A_f=Af,B=B,D=D,tau=tau,low=low,high=high).items(),list(vals.values())+list(ends)):
  print(k,v.str(40),s,(ab(s)-v).str(8))
 print('width',high-low,'D decimal delta',A('3.0582987332')-D)
```

### cw.py

```python
from sum import *
import numpy as np
r={tuple(j['out']['n']):ab(j['out']['c'][0][1]) for j in map(json.loads,open('run.log')) if j['task'][0]=='k'}
pi=A.pi();kap=8*pi/(A('202.612')*(4*pi**2/A('27.38'))**2)
cv=A('155/288').sqrt()
short=[(0,0,0)]+[g for g in itertools.product(range(-1,2),range(-1,2),range(-3,4)) if g>(0,0,0) and sq(*g)<96 and (g,-1) not in signs(*g)]
print(len(short))
D=24*273**2
def inv(z):
 return (D*2000*2**29-1)//(2000*z+1387*D)+1
X,Y,Z=np.mgrid[-21:21,-21:21,-33:33].reshape(3,-1)*273
mx=A(0);dm=A(1)
for i,j,k in grid():
 x,y,z=X+13*i,Y+13*j,Z+21*k
 p=sq(x,y,z);keep=p<=400*D;x,y,z=x[keep],y[keep],z[keep];v=inv(p[keep])
 best=A(0)
 for g in short:
  a,b,c=g
  h=inv(sq(x+273*a,y+273*b,z+273*c))*v
  L=ab(Q(sum(map(int,np.add.reduceat(h,np.arange(0,h.size,12)))),2**58))
  G=ab(Q(sq(*g),24));d=cv+G.sqrt();s=20-cv-d
  val=((L+4*pi*A(2).sqrt()*(1/s+d/s**2+d**2/(3*s**3)))*kap/(G if any(g) else 4)).sqrt()
  best=best.max(val)
 dm=dm.min(r[i,j,k]-best)
 if best>mx: mx=best;pt=i,j,k
print(mx,pt,dm,max(r.values()))
```

### ham.py

```python
from sum import *
import numpy as np, scipy.fft as ft, scipy.linalg as la,random,time
unit=4*np.pi**2/27.38
kap=8*np.pi/(202.612*unit**2)
def norm(h):
 x,y,z=h.T
 return (4/3)*(x*x+x*y+y*y)+.375*z*z
def ext(g):
 y=unit*norm(g)
 f=2*np.cos(np.pi*(g@np.array([4,8,3])%12)/6)
 return f*(2/202.612/unit)*np.exp(-y/50)*(-8*np.pi/y+(2*np.pi)**1.5*.008*(-9.11202340+1.69836797*(3-y/25)))
def box(L):
 a,b=np.ceil(np.sqrt([L,8*L/3])).astype(int)+1
 return np.mgrid[-a:a+1,-a:a+1,-b:b+1].reshape(3,-1).T
def inp():
 rho={}
 for p,v in den.items():
  for q,s in signs(*p):
   assert rho.setdefault(q,float(v)*s)==float(v)*s
 g=np.array(list(rho));return g,ext(g)+kap*np.array(list(rho.values()))/norm(g)
def basis(k,L):
 g=box(L);T=norm(g+k);ix=np.argsort(T);g=g[ix[T[ix]<=L+1.e-10]]
 return g,norm(g+k)
def positions(g):return tuple(g.T)
def transform(g,w,shape):
 f=np.zeros(shape);np.add.at(f,positions(g),w)
 return ft.rfftn(f).real
def setup(g,W):
 ix=positions(g);shape=(*W.shape[:2],(W.shape[2]-1)*2)
 def apply(X):
  f=np.zeros((*shape,len(X.T)),X.dtype);f[ix]=X
  y=ft.irfftn(ft.rfftn(f,axes=(0,1,2))*W[...,None],axes=(0,1,2))
  return y[ix]
 return apply
def build(L,k):
 g,T=basis(k,L);p,v=inp()
 shape=tuple(ft.next_fast_len(int(x)+1,real=True) for x in np.ptp(g,axis=0)+np.abs(p).max(axis=0))
 if shape[-1]%2:shape=(*shape[:2],shape[-1]+1)
 return g,T,setup(g,transform(p,v,shape))
def solve(T,V,n=3,X=None,tol=2e-9):
 if X is None:
  m=12;X=np.eye(len(T),m)
 X=la.qr(X,mode='economic')[0]
 def apply(x):return T[:,None]*x+V(x)
 B=X;H=apply(B)
 for i in range(100):
  e,z=la.eigh(B.T@H,subset_by_index=[0,n-1]);X=B@z;Y=H@z;res=Y-X*e;err=la.norm(res,axis=0)
  if err.max()<tol:return e,X,i,err.max()
  if B.shape[1]>55:B=X;H=Y
  P=res[:,err>tol]/(T[:,None]+1)
  for _ in range(2):P=la.qr(P-B@(B.T@P),mode='economic')[0]
  B=np.column_stack((B,P));H=np.column_stack((H,apply(P)))
 raise ValueError(e,err)
def points():return [(0,0,0),(5,5,1),(5,5,2)]+random.Random(173).sample(sorted(grid()),2)
if __name__=='__main__':
 rows={tuple(j['out']['n']):j['out'] for j in map(json.loads,open('run.log')) if j['task'][0]=='k'}
 for p in points():
  k=np.array(p)/[21,21,13];r=rows[p];l,u=[float(Q(r[j])) for j in ['l','ubar']]
  print(p,'l,u',l,u)
  for L in [225,485,625]:
   st=time.process_time();g,T,V=build(L,k)
   e,X,i,err=solve(T,V,tol=2e-9);s=e[0]+e[1]
   print(L,len(g),*e,s,s-l,u-s,i,err,time.process_time()-st,flush=True)
```

### striptest.py

```python
from ham import *
mu=float(Q(c['mu']));h=np.sqrt(4/3969+3/5408)
energy,density=[float(Q(c[y]['eta'])) for y in ('energy','density')]
def dual(v):return v@np.array([[1,-.5,0],[-.5,1,0],[0,0,8/3]])
def normalize(v):return v/np.sqrt((v*dual(v)).sum(-1,keepdims=True))
vertices=np.array([[float(Q(x)) for x in v] for v in c['vertices']])
dirs=normalize(np.vstack((vertices,vertices[c['triples']].mean(1))))
def shifts():
 for i,y in enumerate(dirs):
  for j,(a,b) in enumerate([(0,1),(.5,.5),(1,density/energy),(1,1)]):
   x=y if j==2 else dirs[(i*37+53)%len(dirs)]
   yield a*h*x+1j*b*energy*y
def diag(g,k,z):return norm(g+k)+2*(g+k)@z+z@dual(z)
def stats(e):
 v=np.sort(e.real)
 return [mu-v[1],v[2]-mu]
def iterative(T,V,z,g,k):
 D=diag(g,k,z)
 B=np.eye(len(T),12,dtype=complex)
 def mult(X):return D[:,None]*X+V(X.real)+1j*V(X.imag)
 H=mult(B)
 for i in range(55):
  e,v=la.eig(B.conj().T@H)
  ix=np.argsort(e.real)[:3];e=e[ix];v=v[:,ix];X=B@v;R=H@v-X*e
  r=la.norm(R,axis=0)
  if r.max()<1e-8:return e,r.max()
  P=R[:,r>1.e-8]/(1+T[:,None])
  for _ in range(2):P=la.qr(P-B@(B.conj().T@P),mode='economic')[0]
  H=np.column_stack((H,mult(P)));B=np.column_stack((B,P))
 raise ValueError(e,r)
if __name__=='__main__':
 p,v=inp();tab=np.zeros((55,55,90));tab[positions(p)]=v
 Z=list(shifts());print(len(Z),mu,h,energy,density)
 for point in points()[1:3]:
  k=np.array(point)/[21,21,13]
  g,T=basis(k,7);W=tab[positions((g[:,None]-g[None,:]).reshape(-1,3))].reshape(len(g),-1)
  st=time.process_time();print(point,len(g))
  scores=[]
  for z in Z:
   H=W+np.diag(diag(g,k,z));scores.append(stats(la.eigvals(H,overwrite_a=True,check_finite=False)))
  scores=np.array(scores);print('min',scores.min(0),scores.argmin(0),'sec',time.process_time()-st)
  chosen=sorted(set(scores.argmin(0))|set(scores[648:].argmin(0)+648)|{3,651})
  for L in [120,485]:
   g,T,V=build(L,k)
   for i in chosen:
    e,r=iterative(T,V,Z[i],g,k);print(i,L,stats(e),r,e)
```

### project.py

```python
from striptest import *
def project(g,k,T,V,Z):
 e,X,*_=solve(T,V)
 P=np.column_stack([(g[:,i,None]+k[i])*X/(1+T[:,None]) for i in range(3)])
 B=la.qr(np.column_stack((X,P,np.eye(len(g),12))),mode='economic')[0]
 def mult(X):
  return T[:,None]*X+np.column_stack([V(X[:,i:i+3]) for i in range(0,X.shape[1],3)])
 H=mult(B)
 Y=(H[:,3:]-mu*B[:,3:])/(1+T[:,None])
 for _ in range(2):Y=la.qr(Y-B@(B.T@Y),mode='economic')[0]
 B=np.column_stack((B,Y));H=np.column_stack((H,mult(Y)))
 mats=np.array([B.T@(v[:,None]*B) for v in (g+k).T])
 K=B.T@H
 return np.array([stats(la.eigvals(K+2*np.einsum('i,ijk->jk',z,mats))+z@dual(z)) for z in Z])
Z=list(shifts())
for point in points()[1:3]:
 k=np.array(point)/[21,21,13]
 g,T,V=build(485,k)
 s=project(g,k,T,V,Z)
 print(point,s.min(0),s.argmin(0),s[648:].min(0),s[648:].argmin(0)+648,flush=True)
 for i in sorted(set(s.argmin(0))|set(s[648:].argmin(0)+648)):
  e,r=iterative(T,V,Z[i],g,k)
  print(i,stats(e),r,e,flush=True)
```

### scf.py

```python
from ham import *
G=[];S=[];ids=[];start=[]
for i,(p,v) in enumerate(den.items()):
 start.append(float(v))
 for q,s in dict(signs(*p)).items():G.append(q);S.append(s);ids.append(i)
G=np.array(G);S=np.array(S);ids=np.array(ids);start=np.array(start)
mult=np.bincount(ids);vext=ext(G);pot=kap/norm(G)
def d2(y):return np.sum(pot*y[ids]**2)
def scf(m,n,L,steps=5,target=1e-4):
 st=time.process_time();w=grid(m,n);M=sum(w.values())
 data=[basis(np.array(k)/[m,m,n],L) for k in w]
 shape=tuple(ft.next_fast_len(int(x)+1,real=True) for x in np.max([np.ptp(g,axis=0) for g,T in data],axis=0)+np.abs(G).max(0))
 if shape[-1]%2:shape=(*shape[:2],shape[-1]+1)
 rho=start.copy();guess=[None]*len(w);R=[];Y=[]
 for it in range(steps):
  W=transform(G,vext+pot*S*rho[ids],shape);Dk=np.zeros_like(W);e=0.
  for j,((g,T),wt) in enumerate(zip(data,w.values())):
   ev,x,iters,err=solve(T,setup(g,W),2,guess[j],tol=3e-7)
   guess[j]=x
   e+=2*wt/M*ev.sum()
   for col in x.T:
    f=np.zeros(shape);f[positions(g)]=col
    Dk+=2*wt/M*abs(ft.rfftn(f))**2
  y=ft.irfftn(Dk);assert abs(y[0,0,0]-4)<1e-9
  z=np.bincount(ids,S*y[positions(G)])/mult
  r=z-rho;E=(e-d2(rho)/2)*unit
  print(m,n,L,len(w),it,E,E+d2(r)*unit/2,np.sqrt(d2(r)),time.process_time()-st,flush=True)
  if d2(r)<target**2:return
  R.append(r);Y.append(z)
  gram=np.array(R)@np.array(R).T
  a=la.solve(gram,np.ones(len(R)))
  rho=(a/a.sum())@np.array(Y)
if __name__=='__main__':
 for m,n in [(3,2),(5,3),(7,4),(8,6)]:scf(m,n,145,target=5e-5)
 for L in (225,320,485):scf(5,3,L,target=2.5e-4)
```

### verify.py

```python
import json,sys,ast,hashlib,re,importlib.metadata as md
from pathlib import Path
from fractions import Fraction as Q
def digest(b):return hashlib.sha256(b).hexdigest()
def encode(x):return digest(json.dumps(x,sort_keys=True).encode())
rho='experiments/rhfhcp/rho.json'
src=Path('experiments')
files=next(ast.literal_eval(n.value) for n in ast.parse((src/'rhfnband/load.py').read_text()).body if isinstance(n,ast.Assign) and n.targets[0].id=='FILES')
hashes={f:digest((src/f).read_bytes()) for f in files}
def key(ver,cert='hcp.json'):
 versions={'python':ver,**{p:md.version(p) for p in ('numpy','scipy','python-flint')}}
 return encode([hashes,versions,{'certificate':digest(Path(cert).read_bytes()),'rho':digest(Path(rho).read_bytes())}])
local=sys.version.split()[0];K=key(local)
data=Path('run.log').read_bytes();rows=[json.loads(x) for x in data.splitlines()]
old=rows[0]['key']
def seal(x):return encode({k:v for k,v in x.items() if k!='seal'})[:16]
if __name__=='__main__':
 print('local',local,K,'old',old,'matches',[f'3.{i}.{j}' for i in range(10,16) for j in range(31) if key(f'3.{i}.{j}')==old])
 out=Path('output.txt').read_text();prov=Path('provenance.txt').read_text()
 assert out.startswith(prov)
 for f in ['hcp.json',rho]:assert digest(Path(f).read_bytes()) in prov
 assert re.findall('^key (.*)$',out,re.M)==[old]*3
 assert all(r['key']==old and r['seal']==seal(r) for r in rows)
 tasks=re.findall(r"^(\[.*?\]): proven, ([\d.]+) CPU s, (\d+) MB",out,re.M)
 assert [(ast.literal_eval(t),int(Q(s)*1000),int(m)) for t,s,m in tasks]==[(x['task'],x['cpu_ms'],x['memory_mb']) for x in rows]
 print('rows, distinct, cpu s',len(rows),len({tuple(r['task']) for r in rows}),sum(x['cpu_ms'] for x in rows)/1000)
 for f in ['energy','density']:
  for m in ['near','far']:
   print(f,m,max((float(Q(r['out']['strip'][f][m])),r['task']) for r in rows if r['task'][0]=='k'))
 for r in rows[:4]:
  print(r['task'],r['cpu_ms'],r['memory_mb'])
  if 'l' in r['out']:print(1.44187062105*float(Q(r['out']['ubar'])-Q(r['out']['l'])),[float(Q(r['out']['strip'][f]['far'])) for f in ('energy','density')])
 print(digest(data))
 if __name__=='__main__':
  ends=list(map(Q,re.findall(r'exactly: \[(.*?), (.*?)\]',out)[-1]))
  for i,z in enumerate(ends):
   step=1-2*i
   dec=Q(('-2.81189987','-2.81131410')[i])
   for u in [z+Q(step,z.denominator),dec+Q(step,10**8),z+step]:
    changed=out.replace(str(z),str(u))
    parsed=list(map(Q,re.findall(r'exactly: \[(.*?), (.*?)\]',changed)[-1]))
    print(i,'change',float(parsed[i]-z),'inward',step*(parsed[i]-z)>0)
```

### tests.py

```python
from verify import *
import subprocess,copy
sys.path.insert(0,'experiments/rhfnband')
import load
ch=load.Loader().get('check')
job=ch.Job('hcp.json',rho)
assert job.key==K
def line(r):
 r['seal']=seal(r)
 return json.dumps(r).encode()+b'\n'
def localize(r):
 r['key']=K
 return line(r)
lines=list(map(localize,rows))
a=next(i for i,r in enumerate(rows) if r['task']==['k',85])
b=3
print('sample index',a,rows[a]['out']['n'])
def edited(action,i=a):
 x=copy.deepcopy(rows[i]);action(x['out'])
 return line(x)
def edit(**kw):return edited(lambda x:x.update(kw))
def change(row):return lines[:a]+[row]+lines[a+1:]
def measure(title,seq):
 path=Path('test.log');path.write_bytes(b''.join(seq))
 log=ch.Log(path,K,True)
 try:
  ks=[log.get(['k',i]) for i in range(336)]
  pairs={k:log.get(['pair',k]) for k in job.cert.pairs}
  if None in ks:print(title,'missing',ks.index(None),'unused',log.unused);return
  res=ch.result(job.model,job.cert,job.cutoff,pairs,ks)
  ends=[res['low_ry'],res['high_ry']]
  print(title,'unused',log.unused,ch.decimal(ends[0],False),ch.decimal(ends[1],True),*[float(x-y) for x,y in zip(ends,base)])
  return ends
 except ch.NotProven as e:print(title,'refused',e)
 finally:log.file.close()
def cli(name,seq,cert='hcp.json',extra=(),resume=True):
 path=Path('cli.log');path.write_bytes(b''.join(seq))
 cmd=[sys.executable,'experiments/rhfnband/check.py',cert,'--rho',rho,'--log',str(path),'--jobs','1']+(['--resume'] if resume else [])+list(extra)
 p=subprocess.run(cmd,text=True,capture_output=True)
 print(name,p.returncode,[s[:130] for s in (p.stdout+p.stderr).splitlines() if 'results taken' in s or 'PROVEN' in s or 'unused' in s or 'not used' in s or 'UNKNOWN' in s or 'nonempty' in s or 'not empty' in s or 'proven,' in s or 'parts proven' in s])
 return path.read_bytes().splitlines(keepends=True)
base=list(map(Q,re.findall(r'exactly: \[(.*?), (.*?)\]',Path('output.txt').read_text())[-1]))
assert measure('baseline',lines)==base
seq=lines.copy();seq[1],seq[3]=seq[3],seq[1]
assert measure('swap',seq)==base
assert measure('repeat',lines+[lines[a]])==base
y=rows[a]['out']
for name,v in [('l',y['ubar']),('ubar',y['l']),('F','0'),('l',str(Q(y['l'])+1)),('ubar',str(Q(y['ubar'])-1)),('l',str(Q(y['l'])-1))]:
 measure(name+'='+v,change(edit(**{name:v})))
measure('rho',change(edited(lambda x:x['rho'].__setitem__(1,0))))
measure('far',change(edited(lambda x:x['strip']['energy'].update(far='0'))))
fake=edit(l='-1',ubar='-1')
assert measure('last',lines+[fake])==base
measure('first',[fake]+lines)
measure('torn',lines[:-1]+[lines[-1][:500]])
measure('damaged',change(lines[a].replace(y['l'].encode(),b'"'[:0]+b'-1',1)))
cli('no resume',change(fake),resume=False)
cli('resume first',[fake]+lines)
cli('single',change(edit(ubar=y['l'])))
cli('swap and repeat',seq+[seq[1]])
cert=json.loads(Path('hcp.json').read_bytes());cert['energy']['eta']='0.1025'
Path('other.json').write_text(json.dumps(cert))
other=cli('different',[],'other.json',('--only','k:0'),False)
assert len(other)==1 and json.loads(other[0])['key']==key(local,'other.json')
rest=lines[:b]+lines[b+1:]
measure('foreign replacement',other+rest)
new=cli('cut, foreign',rest+other+[lines[b][:500]])
assert len(new)==339 and json.loads(new[-1])['task']==['k',0]
print('same answer?',json.loads(new[-1])['out']==rows[b]['out'])
measure('mix same key',rest+[new[-1]])
cli('mix two keys',[new[-1]]+other+rest)
gated=cli('fresh gate',[],'hcp.json',('--only','pair:low','k:288','k:289'),False)
for x in gated:
 r=json.loads(x)
 orig=next(o for o in rows if o['task']==r['task'])
 print(r['task'],'changed out fields',[f for f in orig['out'] if orig['out'][f]!=r['out'][f]],'cpu',r['cpu_ms'])
if len(gated)==3:measure('fresh start',gated+[new[-1]]+lines[4:])
```

