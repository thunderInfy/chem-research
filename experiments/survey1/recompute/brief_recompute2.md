# Recompute 7 rate constants against the collision limit, from the raw files

In this folder: `recompute2_rows.csv` (7 rows) and the Chemkin files it names: reactions, thermo (NASA 7-coefficient) and transport.
For each row write your own code (Python 3 standard library; no Cantera or other kinetics
package, nothing downloaded) and compute, at T1 and again at T2:

  ratio = k / k_lim

No expected values are given on purpose. If something in a file is ambiguous, say what you chose. Do not adjust a choice because a number looks odd: large ratios are possible, and so are small ones.

## The row
`line` is the 1-based line of the reaction in the reactions file; `equation in the file` is there so you can check that you have the right line.
`f/r`: f = the forward direction, r = the reverse direction. The two reactants of that direction are A and B.
`quantity`:
- `k`: the printed Arrhenius line. If the line has DUPLICATE, sum k of all lines of the same reaction (also those written the other way round, in the direction asked for), and say so.

## Rates and thermo
- A in mol, cm3, s units, k = A T^n exp(-E/RT). E in cal/mol unless the REACTIONS line says otherwise (read it in each file). R = 8.31446261815324 J/(mol K), 1 cal = 4.184 J.
- Reverse direction: the printed REV rate if the line has one; otherwise kf/Kc, with Kc = Kp (P0/RT)^dn, P0 = 101325 Pa, Kp from the NASA polynomials, dn = moles of products minus moles of reactants.
- Thermo: 14 coefficients in fixed columns, HIGH temperature range first, then low. The common temperature is on the first line of each card (default from the file's header if blank);
  use the low set at and below it, the high set above.
  A species may have a card in the reactions file as well: those override the thermo file. If a species is listed twice in one file, take the first card. Species names: match exactly; if that fails, ignore case, and say so.

## The limit
  k_lim = N_A sigma^2 sqrt(8 pi kB T/mu) Omega(T/eps), in cm3/(mol s), HALVED if A = B

- sigma = (sigma_A + sigma_B)/2, eps = sqrt(eps_A eps_B) in K, from the transport file (columns: name, geometry index, eps/kB in K, sigma in Angstrom, dipole, polarizability, rotational number). A species can be listed several times, with different numbers. Find ALL its entries in the file and see below.
- mu = m_A m_B/(m_A + m_B), from standard atomic weights and the composition on the thermo card.
- Omega(x) = 1.16145 x^-0.14874 + 0.52487 exp(-0.7732 x) + 2.16178 exp(-2.43787 x).

## Species listed several times
Nothing in the file says which entry counts. So compute k_lim for every choice: for each of A and B, sigma from any one of its entries and eps from any one of its entries,
not necessarily the same one. Enumerate all the combinations (no argument about which is largest) and report the smallest and the largest k_lim, and the ratios that belong to them.
Also give the ratio with the first entry of each species.

## Output
`recompute2.csv`, 14 rows: each input row at T1, then at T2, in the same order, with the header
`id,T,k,klim_min,klim_max,ratio_min,ratio_max,ratio_first,entries_A,entries_B,note` : eight significant digits, k in cm3/(mol s); ratio_min = k/klim_max; entries_A and entries_B = the number of
entries found for each reactant, A being the first one written on that side; `note` for duplicates, repaired cards, choices or anything unusual (no commas in it). If a row cannot be computed, leave its numbers empty and say why in the note.
Before you finish, work out one row by hand in separate code, and check that it agrees with your table. Keep any single run under a minute.
