# Recompute 55 rate constants against the collision limit, from the raw files

In this folder: `recompute_rows.csv` (55 rows) and the Chemkin files it names: reactions, thermo (NASA 7-coefficient) and transport.
The DLR file holds all three sections in one file. For each row write your own code (Python 3 standard library; no Cantera or other kinetics
package, nothing downloaded) and compute, at T1 and again at T2:

  ratio = k / k_lim

No expected values are given on purpose. If something in a file is ambiguous, say what you chose. Do not adjust a choice because a number looks odd: large ratios are possible, and so are small ones.

## The row
`line` is the 1-based line of the reaction in the reactions file; `equation in the file` is there so you can check that you have the right line.
`f/r`: f = the forward direction, r = the reverse direction. The two reactants of that direction are A and B.
`quantity`:
- `k`: the printed Arrhenius line. If the line has DUPLICATE, sum k of all lines of the same reaction (also those written the other way round, in the direction asked for), and say so.
- `kinf`: the printed high-pressure Arrhenius line of the falloff reaction, nothing else of it.
- `falloff`: k at the pressure `P atm` in pure N2 as an ideal gas: [M] = P/(RT) times the printed efficiency of N2 (1 if none is printed),
  k = kinf Pr/(1 + Pr) F, with LOW, and TROE or SRI as in the Chemkin manual (F = 1 if neither is printed). If (+X) names a species, only X is the collider: report it.
- `plog`: the entry (or sum of entries, and of duplicate lines) at exactly `P atm`.

## Rates and thermo
- A in mol, cm3, s units, k = A T^n exp(-E/RT). E in cal/mol unless the REACTIONS line says otherwise (read it in each file). R = 8.31446261815324 J/(mol K), 1 cal = 4.184 J.
- Reverse direction: the printed REV rate if the line has one; otherwise kf/Kc, with Kc = Kp (P0/RT)^dn, P0 = 101325 Pa, Kp from the NASA polynomials, dn = moles of products minus moles of reactants.
- Thermo: 14 coefficients in fixed columns, HIGH temperature range first, then low. The common temperature is on the first line of each card (default from the file's header if blank);
  use the low set at and below it, the high set above.
  A species may have a card in the reactions file as well: those override the thermo file. If a species is listed twice in one file, take the first card. Species names: match exactly; if that fails, ignore case, and say so.
- Some cards of the two LLNL files (n-heptane, iso-octane) have numbers shifted by a column; read them sensibly and list the ones you had to repair.

## The limit
  k_lim = N_A sigma^2 sqrt(8 pi kB T/mu) Omega(T/eps), in cm3/(mol s), HALVED if A = B

- sigma = (sigma_A + sigma_B)/2, eps = sqrt(eps_A eps_B) in K, from the transport file (columns: name, geometry index, eps/kB in K, sigma in Angstrom, dipole, polarizability, rotational number). First entry if listed twice.
- mu = m_A m_B/(m_A + m_B), from standard atomic weights and the composition on the thermo card.
- Omega(x) = 1.16145 x^-0.14874 + 0.52487 exp(-0.7732 x) + 2.16178 exp(-2.43787 x).

## Output
`recompute.csv`, one row per input row, in the same order, with the header
`id,k_T1,klim_T1,ratio_T1,k_T2,klim_T2,ratio_T2,note` : six significant digits, k in cm3/(mol s); `note` for duplicates, repaired cards, choices or anything unusual (no commas in it). If a row cannot be computed, leave its numbers empty and say why in the note.
Before you finish, work out one `k` row in reverse and one `falloff` row by hand in separate code, and check that they agree with your table. Keep any single run under a minute.
