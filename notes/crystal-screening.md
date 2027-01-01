# Which crystal with more than one band is affordable for a certified energy?

*What came later:* measured times put hcp helium at the limit, about 22 CPU h ([one k-point](hcp-helium-kpoint.md)). A cheaper bound on the k-grid error brought the
estimate to about 4 ([direct strip](direct-strip.md)). It has now been run, in 4.4 CPU h ([the result](nband-zone.md#11-the-energy-of-hcp-helium)).
The [gap route](gap-route-general.md), which allows nonlocal projectors, has since been run for a model of argon ([T11](theorems.md#11-fcc-argon-by-the-gap-route)); no hydrogen crystal has been run with it. The text below is as it was before.

**hcp helium is a go, no hydrogen crystal is.** The limit, fixed in [`PLAN.md`](../experiments/rhfscreen/PLAN.md) before any number: a width of 1e-3 Ry per cell for at
most 20 CPU h, k-grid error included, central estimate.

- **hcp helium (N = 2): go**, 14 CPU h. The low case is 5.9. **The high case is 29 CPU h, on the other side of the limit.**
- **Parallel H2 molecules on hcp sites at half volume (N = 2): no-go**, 42 CPU h, between 20 and 100. The low case, 17, is below the limit.
- **The same at ambient volume, and Pa3 hydrogen at both volumes: no-go** by a rough estimate only, 29, 46 and 79 CPU h, also between 20 and 100. The low case of the first, 13, is below the limit, and the high case of the last, 197, is above 100.
  Pa3 at half volume has 107 in the high case.

All these are [estimate]. hcp helium is physically very close to the fcc helium we have certified: it would test the N-band method, not a new kind of bond.
The covalent crystals fail on the gap, 0.28 to 0.37 Ry against 0.72 Ry for helium.

Nothing here is a proof. [tested] means compared with a second calculation, [estimate] means a float calculation or a formula with the assumptions named below. Primes mark
equations of [`rhf-kgrid-3d.md`](rhf-kgrid-3d.md), plain numbers those of [`rhf-local-psp.md`](rhf-local-psp.md), (6N) and (8N) those of
[`rhf-block-kpoint.md`](rhf-block-kpoint.md). Energies in Ry, lengths in bohr, no exchange or correlation, V_0 = 0.

## Candidates

The method needs a pseudopotential without a nonlocal projector. In the CP2K table only **H (q1), He (q2), Li (q3) and Be (q4)** have none. Li and Be bring a 1s level that
b(a) must cover, half of what ruined [LiH](lih-scoping.md), so we left them out.

- **He, hcp**: density of our fcc helium (a = 7.4), ideal c/a.
- **H2, Pa3**: four molecules, bond 0.7414 Å. We found no readable lattice constant for this phase, so the volume is that of hcp para-hydrogen, 23.00 cm³/mol. The true
  one may differ by 1 to 2%.
- **H2, parallel, hcp sites, axes along c: a model, not the observed structure.** The fourth choice is this model at half the volume: the smallest hydrogen cell here, to
  see what compression does.

## The estimator on known cases [tested]

[`estimate.py`](../experiments/rhfscreen/estimate.py) treats any lattice with an inversion centre and an m × m × m3 grid. It stops if the structure factor has an imaginary part
(wrong origin). fcc helium comes back: strip 0.0711, smallest m 38, 1661 orbits at m = 40, width there 4.0e-4 (the certificate has 5.07e-4, so we are somewhat optimistic). LiH
comes back to 3.4e-8 Ry in the energy. The first helium run failed on c_w at t = 0.25, by 5%: the older code cuts its lattice sum off earlier. With that cut-off we get its
number, and the tolerance is unchanged.

## Stage 1, all five [estimate]

100 Ry, density on 2 points per direction, bands on 4, no loss from the trial vectors. Each crystal has 24 operations.

| | He hcp | H2 hcp, half V | H2 hcp | H2 Pa3, half V | H2 Pa3 |
|---|---|---|---|---|---|
| volume, N | 202.6, 2 | 257.7, 2 | 515.5, 2 | 515.5, 4 | 1030.9, 4 |
| lowest level | −0.322 | −0.154 | −0.168 | −0.156 | −0.170 |
| top of band N, at | −0.069 (¼,¼,0) | 0.194 (¼,¼,0) | −0.019 (¼,¼,0) | 0.189 (0,0,½) | −0.023 (0,0,½) |
| bottom of N + 1, at | 0.636 Γ | 0.472 Γ | 0.312 Γ | 0.535 (½,½,½) | 0.344 (½,½,½) |
| **indirect gap** | **0.705** | **0.279** | **0.330** | **0.346** | **0.367** |
| direct gap, at | 0.751 (0,½,0) | 0.344 Γ | 0.357 Γ | 0.440 (½,½,½) | 0.403 (½,½,½) |
| b at a = 0.25, 0.45, 0.65 | 0.93, 2.18, 4.72 | 0.29, 0.57, 1.27 | 0.35, 0.70, 1.43 | 0.29, 0.58, 1.28 | 0.36, 0.71, 1.44 |
| widest strip, 1/bohr | 0.0702 | 0.0435 | 0.0525 | 0.0526 | 0.0573 |
| m, m3, orbits | 39, 25, 1911 | 57, 37, 5700 | 38, 23, 1680 | 35, 35, 1956 | 25, 25, 741 |
| s per k: count + rest | 2.3 + 10.0 | 4.2 + 12.7 | 36 + 25 | 33 + 51 | 282 + 102 |
| CPU h: low, **central**, high | 3.3, **6.5**, 14 | 12, **26.8**, 61 | 13, **28.7**, 65 | 23, **45.6**, 107 | 40, **79.0**, 197 |

Times are scaled from the measurements in [`rhf-block-kpoint.md`](rhf-block-kpoint.md): the count as n² times the far waves, the rest as N times the volume. Stage 2 measured
2.0 (He) and 1.5 (H2) times as much, so the three crystals we did not measure probably cost more than the table says. The gaps of
the two in stage 2 moved by 2% and 3% from this setting to the converged one; the plan allowed 5%.

## Stage 2 [estimate]

The two with the lowest rough cost. The two hcp models of H2 are nearly tied, and we took the lower.

| | He hcp | H2 hcp, half V |
|---|---|---|
| DFTK 0.8.2 against our code, 200 Ry, 4×4×3 [tested]: energy; levels | 2.5e-10; 1e-5 | 4e-11; 4e-6 |
| indirect gap (200 Ry, bands on 8×8×5) | 0.719 | 0.287 |
| its change: density grid 4 → 6; 200 → 300 Ry; band grid → 12 | < 0.0001; 0.0003; < 0.0001 | 0.0001; < 0.0001; −0.0002 |
| smallest direct gap on the 12-grid | 0.765 | 0.351 |
| b(a) at a = 0.25, 0.45, 0.65 (400 Ry) | 0.93, 2.19, 4.76 | 0.29, 0.58, 1.29 |
| c_w at t = 0.25, 0.5, 1, 2, 4, 8 | 2.09, 1.64, 1.35, 1.13, 0.96, 0.81 | 2.22, 1.77, 1.46, 1.23, 1.04, 0.88 |
| widest strip (a used) | 0.0715 (0.30 to 0.35) | 0.0446 (0.45) |
| trial vectors: cutoff, <u−l> | 700 Ry, 1.8e-7 | 500 Ry, 1.1e-7 |
| count at 20 Ry: largest n, smallest margin of the 0.010 available | 313, 0.009 | 379, 0.009 |
| measured CPU s per k, mean of three (count alone) | 24.1 (3.9) | 26.3 (6.8) |
| **central**: m, m3, orbits, width, CPU h | 41, 24, 2093, 9.4e-4, **14.0** | 57, 37, 5700, 9.9e-4, **41.7** |
| low: CPU h | 5.9 | 17.4 |
| high: CPU h | **29.4** | 96.8 |

- **Levels N and N + 1 stay apart at every k**, on the grids we tried and with a large margin: even the indirect gap is positive. Bands that stick on zone faces do so
  inside the occupied block.
- **The trial cutoff matters.** (9)' multiplies <u−l>. Helium at 600 Ry (1.2e-6) reaches the target on no grid at all. For H2, 600 Ry instead of 500 costs 46 CPU h.
- **(3)' at k = 0** needs its own proof for each of these cells. Scaled from fcc helium (n = 2229, 2.5 GB, about 195 CPU s for two counts), with n ∝ V and time ∝ V³: helium n ≈ 4460 and about 1.3 CPU h for
  six values of a, H2 half volume n ≈ 5670 and about 2.7 CPU h. The product must be made in blocks, otherwise about 10 GB for helium. This is not in the verdict; with it helium
  is at 15.3 CPU h, still a go. We measured none of it.

## What decides it

**The gap.** At equal a, b of H2 at half volume is about 0.3 times that of helium, which helps. But its gap is 0.40 times helium's, and the strip ends up 0.62 times as wide. For 20 CPU h at
26.3 s per k, H2 at half volume may have 2700 orbits, so a strip 1.28 times wider, which at this b means a gap near 0.36 instead of 0.29 (scaled, not computed).

**Compression is not enough.** It makes each k-point cheaper but lowers the gap (0.330 to 0.279 for the hcp model, 0.367 to 0.346 for Pa3) and shortens the real-space cell, so more
k-points are needed. In the rough numbers the effects nearly cancel for the hcp model; Pa3 falls from 79 to 46 CPU h.

**The count grows like the volume cubed**, as we feared: 282 s per k for Pa3 at ambient volume (n = 1551, scaled, not measured). In the two cells of stage 2 it is a sixth and a quarter of the time.

## Least certain

1. **The time per k-point.** Three points per crystal, on a machine with a load of 9 to 12 on 4 CPUs, in our own rehearsal without the enclosures of a real check. Helium turns no-go
   at 34 s per k, 1.4 times what we measured (about 1.3 times with (3)' included).
2. **(3)' at k = 0** for a cell with twice the volume: scaled, not tried.
3. b(a) of helium moves by more than the plan's 1% from 200 to 400 Ry for a ≥ 0.7. At the a used it moves by 0.4% or less, and b 1% higher gives 14.1 CPU h.
4. Not included in the width: the cut tail of V and the mismatch of the densities. Both make it larger, and the central width of 9.4e-4 leaves little room. A finer grid of 42 × 25 costs 14.7 CPU h.
5. The hydrogen verdicts of stage 1 have a loss of zero and scaled times. Both favour a go as far as stage 2 shows, so we expect the no-go to hold. The volume of Pa3 may be off by 1 to 2%.
6. The gaps are those of the reduced Hartree-Fock model, not of real crystals.

## Sources

Read:
- CP2K, `data/GTH_POTENTIALS`, branch master, 2026-12-28, https://raw.githubusercontent.com/cp2k/cp2k/master/data/GTH_POTENTIALS. The extractor announced more characters than it
  gave (189,978 against 168,219 bytes); all sections are there, the difference is unexplained.
- H2 bond length: NIST CCCBDB, release 22, https://cccbdb.nist.gov/expgeom2x.asp?casno=1333740.
- Ishmaev et al. (1983), Sov. Phys. JETP 57, 228: hcp para-hydrogen, c/a = 1.631, 23.00 cm³/mol. **Read in part**, the text layer of the scan is damaged. By its equation of state
  half the volume is about 12 kbar, as we read the damaged exponents.

Not read: Barrett, Meyer and Wasserman (1966), J. Chem. Phys. 45, 834, title only; it may have the Pa3 lattice constant.

Numbers: [`results.toml`](../experiments/rhfscreen/results.toml) and [`dftk.toml`](../experiments/rhfscreen/dftk.toml). Commands: head of
[`estimate.py`](../experiments/rhfscreen/estimate.py) and of `dftk.jl`. Test: `tests/test_rhfscreen.py`.
