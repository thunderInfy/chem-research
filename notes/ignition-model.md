# The ignition model and the arithmetic of its checkers, written out

[validated-ignition.md](validated-ignition.md) states intervals for three ignition delays and proves them, given what two programs check. This note says what those programs compute:
the vector field f, the initial state and the event (part 1), each inequality of `check.py` and `check_frame.py` (part 2), and what is assumed and not checked (part 3).
A reader with this note and the mechanism files should be able to compute the same delays with another program.

Every statement carries one of three labels, or stands under a heading that carries it. **[code]**: read from the text of the code. **[run]**: tested by a run. **[assumed]**: neither. Section 1.10 also has **[proven]**: a proof by hand that stands there.
Code references have the form `file: function`. `reactor.py`, `check.py` and `check_frame.py` are in [experiments/vign1](../experiments/vign1/); `reader.py`, `mechanism.py` and `source.py` are in [src/chemcert](../src/chemcert/).
Logarithms are natural unless written log10.

# Part 1: the model

All of part 1 is **[code]**, except where a label says otherwise.

## 1.1 Input files

| File | Used for | SHA-256 | Address |
|---|---|---|---|
| `h2_v1b_mech.txt` | hydrogen, reactions | `d4743672e08e0290f0dc6e4f21f1c93a8ba4489e249d5f158a28fb4198dd408b` | https://combustion.llnl.gov/sites/combustion/files/h2_v1b_mech.txt |
| `h2_v1a_therm.txt` | hydrogen, thermo | `f0bcea410d1920f7af8242810cee8c8d4270f24f735de3a5d95e55794113bb58` | https://combustion.llnl.gov/sites/combustion/files/h2_v1a_therm.txt |
| `grimech30.dat` | methane, reactions | `a7726208619d27b50e43b9fb6b27dc0a737003c049cc79e0a849bc75301cd763` | http://combustion.berkeley.edu/gri-mech/version30/files30/grimech30.dat |
| `thermo30.dat` | methane, thermo | `8d918b771aa965fe05e8c8f1f7e926a5326ebc90e7fc923ce129dc118b634dcc` | http://combustion.berkeley.edu/gri-mech/version30/files30/thermo30.dat |

`tools/fetch.py` puts them into `cache/`. The bytes are read once, and the hash is taken from the bytes that are parsed (`source.py: Source.read`). Text from `!` to the end of a line is a comment.

**Numbers.** A decimal in a file is read as the exact rational number it denotes: `1.915e+14` is 1915 · 10^11, and `.6707` is 6707/10000 (`reader.py: parse_number`).
The exponent letter may be E, e, D or d. Nothing is rounded before the first operation in ball arithmetic.

**Units.** The keywords after REACTIONS set the units of A and E for the whole file (`mechanism.py`). Without a keyword they are mol, cm, s, K and cal/mol. The hydrogen file says cal/mole; the GRI file says nothing. So both use A in (cm3/mol)^(m-1) / s,
where m is the number of molecules on the side the rate belongs to, and E in cal/mol. In A T^n, T is the number of kelvins; with units, A also has the factor K^(-n). An M without parentheses is counted, an (+M) is counted for LOW but not for the main line. The readers also accept kcal/mol, J/mol, kJ/mol and K for E. MOLECULES and every other word are refused.

**Reaction lines.** The last three blank-separated words are A, n, E. `=` and `<=>` mean reversible, `=>` means forward only.
The third body and the keywords may be written in either case: `m` and `(+m)` in the hydrogen file are M and (+M). Species names must be spelled exactly as in the SPECIES list, with the same case. An equation that can be split into species in two ways is refused.

**Species cards.** Fixed columns of the CHEMKIN format: name in 1-18; four pairs of element and count in 25-44, a fifth in 74-78; phase 45; Tlow 46-55; Thigh 56-65; Tmid 66-73.
Then 14 coefficients, 15 columns each, five per card: a1 ... a7 of the high range first, then a1 ... a7 of the low range. Points where the cards of these files need a rule (`reader.py`):

- **Name.** It starts in column 1 and ends at the first blank. What follows in columns 1 to 24 is a date or a remark and is ignored: the card that begins `oh         7/13/` is the card of `oh`. A name that runs on into column 19 is refused.
- **Elements.** A count of 0 means that the element is absent. So does a pair of blanks. Element symbols may be in either case.
- **Phase.** The letter must be G or g.
- **Tmid.** On some cards the number runs over from column 73 into 74-78, the place of the fifth element. If column 73 is not blank and column 74 holds a digit or a point, columns 66-78 are read as one number and there is no fifth element.
  The card is refused unless columns 66-73 alone give the same value. So the extra digits can only be zeros.
- **Column 79.** In the hydrogen thermo file the card of `oh` has a digit there; the format gives it no meaning and it is ignored.

## 1.2 Constants

| Constant | Exact value | Where it enters |
|---|---|---|
| R | 8.31446261815324 J/(mol K) | c(0) = p/(R T0); E/R in the rate; P0/(R T) in Kc |
| cal | 4.184 J | E/R in the rate, for energies in cal/mol |
| P0 | 101325 Pa | the standard pressure in Kc |
| 1 m3 | 10^6 cm3 | c(0) and Kc, to get mol/cm3 |

The standard pressure is 1 atm and not 1 bar. It has nothing to do with the pressure of the reactor. The thermo functions are used divided by R, so R does not enter them. All four are exact rationals.

## 1.3 Species and variables

Concentrations c_k are in mol/cm3, T in K, t in s. For reaction r, a_kr and b_kr are the coefficients of species k printed on the left and on the right, and nu_kr = b_kr - a_kr. A species printed twice on a side counts twice (CH2+CH2 is 2 CH2).
All coefficients in the three cases are positive integers; anything else is refused (`reactor.py: _reaction`).

Species fall into three groups (`reactor.py: Reactor.__init__`):

- **active**: nu_kr is not 0 for some r. Every other species has net change 0 in all reactions, also if it is written as a collider, so its concentration is constant;
- **inert**: not active, but it has a given initial amount above 0 or stands on both sides of a reaction. Its concentration is constant. It counts in [M], in the heat capacity and as a written collider. This is N2 in the hydrogen case and AR in the methane cases;
- **dropped**: every other species. This is `ar` in the hydrogen case. It occurs only as an efficiency, and its amount is 0, so it changes nothing.

In the methane cases of section 1.7 AR has the amount 0. The reactions with AR as a written collider therefore have rate 0 there, and in state B of section 1.9. This is not a rule for AR: in state A it has the amount 49e-8 mol/cm3 and counts like every inert species, in [M], in the heat capacity and as a written collider.

## 1.4 Rates

For each reaction r, with k_f and k_b the forward and backward rate coefficients,

    q_r     = k_f * m * PROD_k c_k^a_kr  -  k_b * m * PROD_k c_k^b_kr            mol/(cm3 s)
    omega_k = SUM_r nu_kr q_r                                                    mol/(cm3 s)

The powers a_kr and b_kr are the printed coefficients, not the net ones. A species on both sides, such as the second H2O in `H+O2+H2O<=>HO2+H2O`, multiplies both terms by its concentration and has nu = 0. The sum over r runs over all lines.
Two lines marked DUPLICATE are two reactions, and their rates add. The marks change no rate. Equal reactions without the mark are refused.

**Forward coefficient** (`reactor.py: Evaluator`):

    k(A, n, E; T) = exp( ln A + n ln T - (E cal/R) / T ) = A T^n exp(-E cal/(R T))

T is in K and is not divided by a reference temperature. A must be above 0.

**The factor m and [M].**

- `+M` on both sides: m = [M] = SUM_k eff_k c_k over the active and inert species. eff_k is the number on the efficiency line, or 1 if the species is not named. eff_k = 0 is allowed and takes the species out of the sum.
- `(+M)`: m = 1. [M], from the same formula, enters k_f below.
- otherwise m = 1. A named collider without parentheses, as in `H+O2+N2<=>HO2+N2`, is an ordinary species. A named collider in parentheses, such as `(+H2O)`, is refused; it does not occur.

**Falloff**, for reactions with `(+M)` and a LOW line. The reaction line gives A, n, E of k_inf. LOW gives A, n, E of k_0. Then

    Pr  = k_0 [M] / k_inf
    k_f = k_inf Pr/(1 + Pr) F        computed as k_0 k_inf [M] / (k_inf + k_0 [M]) * F

Without a TROE line (Lindemann) F = 1. The line TROE / a T3 T1 T2 / has its numbers in this order, where T3 is often written T***, T1 is T* and T2 is T**. T2 may be missing.

    Fcent = (1 - a) exp(-T/T3) + a exp(-T/T1) + exp(-T2/T)       (the last term only if T2 is given)
    L  = log10 Fcent
    y  = log10 Pr - 0.4 - 0.67 L
    W  = 0.75 - 1.27 L
    F  = 10^( L / (1 + (y/(W - 0.14 y))^2) )

0.4, 0.67, 0.75, 1.27 and 0.14 are exact decimals. The hydrogen file uses T3 = 1e-30, T1 = 1e+30 and T2 = 1e+100. These are used as they stand, and no term is left out because it is tiny.

**Backward coefficient.** There are three cases:

1. The reaction has a REV line: k_b = k(A, n, E of the REV line; T). It is multiplied by the same m. REV with A = 0 means that there is no backward reaction. REV together with falloff is refused.
2. The arrow is `=>`: k_b = 0.
3. Otherwise k_b = k_f / Kc. Here k_f is the complete forward coefficient, with the falloff and F. So for falloff k_b Kc = k_f at every pressure. At [M] = 0 the Lindemann form gives k_f = k_b = 0, and this equation still holds, while the ratio k_f/k_b has no value. Only the Troe form needs [M] > 0, for the logarithm of Pr.

In the hydrogen file the two falloff reactions have REV lines that are commented out with `!`. They fall under case 3. All others fall under case 1.

**Equilibrium constant.** With g_k from section 1.5 and dn_r = SUM_k nu_kr,

    Kc = exp( - SUM_k nu_kr g_k(T) ) * ( P0 / (R T) / 10^6 )^dn_r        in (mol/cm3)^dn_r

**What is refused.** Any auxiliary line other than LOW, TROE, REV, DUPLICATE and efficiencies: SRI, PLOG, CHEB, HIGH, LT, FORD, RORD and the rest. Also TROE without LOW, `(+M)` without LOW, a TROE line without 3 or 4 numbers, T3 or T1 equal to 0, T2 given as 0, a negative A,
a negative efficiency, a coefficient of M other than 1, a reaction that does not balance in every element. None of these occurs in the three cases.

## 1.5 Thermodynamic functions

With the seven coefficients of the range in use (`reactor.py: Evaluator._u, _cv, _g`):

    cv_k/R = a1 - 1 + a2 T + a3 T^2 + a4 T^3 + a5 T^4
    u_k/R  = (a1 - 1) T + a2 T^2/2 + a3 T^3/3 + a4 T^4/4 + a5 T^5/5 + a6                             in K
    g_k    = h_k/(R T) - s_k/R
           = a1 (1 - ln T) - a2 T/2 - a3 T^2/6 - a4 T^3/12 - a5 T^4/20 + a6/T - a7                   no unit

u is the internal energy, h - R T.

**Range.** One range per species, chosen once at T0: the high one if Tmid <= T0, else the low one. It is not changed during the run. The checkers show that T stays strictly inside the interval where every declared species is in its chosen range:
strictly above every Tmid of a species in the high range and every Tlow of one in the low range, strictly below every Thigh and Tmid in the same way. So the value at a breakpoint is never used, and a run through a breakpoint is refused. No continuity at Tmid is assumed.
Declared means: named in the SPECIES list of the mechanism file. A species that is dropped (section 1.3) counts too. In the hydrogen file this is `ar`; in the methane cases no species is dropped. A declared species without thermo data is refused, also if it takes no part, because its range is not known. A refusal names the species that set the two ends. Until 1 January 2027 the programs did not look at the range of a dropped species ([gap G15](theorems-kinetics.md#gaps-found)). `tests/test_declared_ranges.py` computes the interval apart from the program.

- Hydrogen: `oh` uses its low range (its Tmid is 1710 K). All others use the high range (Tmid 1000 K).
- Methane: all species use the high range. The largest Tmid is 1478 K.

## 1.6 The equations

Adiabatic, constant volume, homogeneous, ideal gas. For all species and T:

    dc_k/dt = omega_k
    dT/dt   = - SUM_k (u_k/R) omega_k / SUM_k (cv_k/R) c_k                       K/s

The sums run over all species, inert ones too: they have omega = 0 but add to the heat capacity. There is no volume, no mass density and no mole fraction in the equations.

**The reduced system.** `reactor.py` does not integrate all of this. It removes some species b_1, ..., b_m, the base, by the conservation of elements and energy. m is the number of elements in the active species plus 1.

- Hydrogen: base h2, o2, h2o (elements H, O).
- Methane: base CH4, O2, H2O, N2, CO2 (elements O, H, C, N).

Let n_ek be the number of atoms of element e in species k. Let `free` be the active species that are not in the base. The conservation laws are

    SUM_(k active) n_ek c_k(t) = SUM_(k active) n_ek c_k(0)                for each element e that occurs in an active species
    SUM_(k active, inert) (u_k(T)/R) c_k(t) = U0 = SUM_(k active, inert) (u_k(T0)/R) c_k(0)

They are solved in two steps (`reactor.py: _solve, Evaluator.amounts`).
First, exact elimination in rational numbers writes c of b_1 ... b_(m-1) by c of b_m and the free species. With s = c of b_m this has the form

    c_b = B_b(free) + N_b s,        B_b = amount_b - SUM_(j free) share_bj c_j,        N_(b_m) = 1,  B_(b_m) = 0

The vector N is the one combination of base species that contains no atoms. Second, the energy gives s:

    s = ( U0 - SUM_(k free, inert) c_k u_k(T)/R - SUM_b B_b u_b(T)/R ) / SUM_b N_b u_b(T)/R

So T enters only through u_k(T). For hydrogen, with s = c_h2o:

    c_h2 = c_h2(0) - s   - (c_h + c_oh + c_ho2)/2 - c_h2o2             N = (-1, -1/2, 1) for h2, o2, h2o
    c_o2 = c_o2(0) - s/2 - (c_o + c_oh)/2 - c_ho2 - c_h2o2

For methane N = (-1, -2, 2, 0, 1) for CH4, O2, H2O, N2, CO2: the denominator is the energy of CH4 + 2 O2 -> CO2 + 2 H2O at T.

The variables are x = (T, c of the free species in the order of the SPECIES list), and f(x) = (dT/dt, omega of the free species), with the base concentrations put in.
Hydrogen: x = (T, h, o, oh, ho2, h2o2). Methane: T and the 47 species that are left when CH4, O2, H2O, N2, CO2 and AR are taken out of the list.

**Why both systems have the same solution.** Every reaction balances exactly in every element; the code checks this in rational numbers. So the full system keeps the element sums. An element that occurs only in inert species, such as N in the hydrogen case and Ar in the methane cases, gives no equation: those concentrations are constant one by one. Their heat stays in the energy equation, and their factors stay in the rates. Its equation for T is d/dt SUM_k u_k(T) c_k = 0, so it keeps U0 too.
A solution of the full system that starts at the initial state of section 1.7 therefore satisfies the linear equations above, whose right sides are the values at that state, and its free part satisfies the reduced system. For a start with other element sums or another U0 this is no longer guaranteed, as B_b and U0 would be others. (It can still hold in special cases.) Conversely, take a solution of the reduced system and define the base concentrations by the linear equations. Their derivatives satisfy
SUM_k n_ek dc_k/dt = 0 and SUM_k u_k dc_k/dt + (SUM_k cv_k c_k) dT/dt = 0. The numbers omega_b satisfy the same equations. The equations have one solution when the base matrix is regular, so dc_b/dt = omega_b.
What is needed is checked: the elimination of the elements is exact and stops if the matrix is singular, and SUM_b N_b u_b(T) and the heat capacity SUM_k cv_k c_k are shown to be nonzero on the whole tube, because ball arithmetic refuses to divide by a ball that contains 0. On the tube the programs do not ask for the sign of the heat capacity, and this proof does not need it. At the start they do. Along the solution it is positive: see point 10 of section 2.3.

## 1.7 Initial state and event

The input is T0, p in Pa, and mole numbers n_k as exact decimals. Then exactly

    c_k(0) = n_k / (SUM_j n_j) * p / (R T0) / 10^6

and c_k(0) = 0 exactly for every species without a mole number.

| Case | T0 / K | p / Pa | Moles | Rise / K |
|---|---|---|---|---|
| hydrogen, 1 atm | 1100 | 101325 | h2 2, o2 1, n2 3.76 | 400 |
| methane, 1 atm (input) | 1500 | 101325 | CH4 1, O2 2, N2 7.52 | 400 |
| methane, 10 atm (input) | 1500 | 1013250 | CH4 1, O2 2, N2 7.52 | 400 |

All free species start at exactly 0, and so do h2o, H2O and CO2. In mol/cm3, rounded to 25 digits **[run]**:

    hydrogen          c_h2  = 3.277728987279240491726958e-6
                      c_o2  = 1.638864493639620245863479e-6
                      c_n2  = 6.162130496084972124446681e-6
    methane, 1 atm    c_CH4 = 7.722811390813825188999258e-7
                      c_O2  = 1.544562278162765037799852e-6
                      c_N2  = 5.807554165891996542127442e-6
    methane, 10 atm   c_CH4 = 7.722811390813825188999258e-6
                      c_O2  = 1.544562278162765037799852e-5
                      c_N2  = 5.807554165891996542127442e-5

**Event.** The delay is tau = min { t >= 0 : T(t) = T0 + rise }. The target is 1500 K for hydrogen and 1900 K for methane. It is the first time, whatever T does later. It is not the time of the steepest rise or of a peak.

## 1.8 The three cases in numbers

**[run]** `uv run python tests/test_ignition_model.py` prints this table and all values of sections 1.7 and 1.9. A test compares them with this note.

| | hydrogen | methane 1 atm | methane 10 atm |
|---|---|---|---|
| declared | 10 | 53 | 53 |
| kept | 9 | 53 | 53 |
| active | 8 | 52 | 52 |
| inert | n2 | AR | AR |
| reactions | 21 | 325 | 325 |
| no third body | 15 | 284 | 284 |
| third body +M | 4 | 12 | 12 |
| falloff, Lindemann | 0 | 3 | 3 |
| falloff, Troe with 4 parameters | 2 | 26 | 26 |
| reverse from REV | 19 | 0 | 0 |
| reverse from equilibrium | 2 | 309 | 309 |
| no reverse | 0 | 16 | 16 |
| marked DUPLICATE | 4 | 6 | 6 |
| a species on both sides | 0 | 18 | 18 |
| an efficiency 0 | 0 | 3 | 3 |
| variables | 6 | 48 | 48 |
| base | h2 o2 h2o | CH4 O2 H2O N2 CO2 | CH4 O2 H2O N2 CO2 |
| range | 1000-1710 K | 1478-3000 K | 1478-3000 K |

"kept" is active plus inert. The four rows from "no third body" to "Troe" add up to "reactions", and so do the three rows on the reverse. No Troe line in these files has 3 parameters. "range" is the open interval in which T has to stay.

## 1.9 Reference values

Two states for each mechanism. All inputs are exact decimals. The temperature ranges of section 1.5 follow from a T0. For state B it is the T0 of its case, 1100 K or 1500 K. State A belongs to no case; there we take T0 = T, 1200 K or 1600 K. The T0 of the case would give the same coefficients. The values are from `reactor.py` with 256 bits, rounded to 25 digits **[run]**. dT/dt is in K/s, omega in mol/(cm3 s), c in mol/cm3.

**State A** tests f alone. Every species has a nonzero amount, so nothing has to be eliminated. The k-th species of the SPECIES list (k = 1, 2, ...) has the concentration k times a unit.

- Hydrogen: T = 1200 K, unit 1e-7. `ar`, the last species, is left out: c_h = 1e-7, c_h2 = 2e-7, c_o = 3e-7, c_o2 = 4e-7, c_oh = 5e-7, c_h2o = 6e-7, c_n2 = 7e-7, c_ho2 = 8e-7, c_h2o2 = 9e-7.
- GRI-Mech 3.0: T = 1600 K, unit 1e-8, all 53 species, AR too: c_H2 = 1e-8, c_H = 2e-8, c_O = 3e-8, and so on to 53e-8.

        hydrogen        dT/dt      =  52963246190.54362903093806
                        omega_h    =  -4.860885178218272261511542
                        omega_o    =  -9.598438678658862512623822
                        omega_oh   =  -2.993846912750441412378326
                        omega_ho2  = -25.75949724139529614356102
                        omega_h2o2 =  -4.560829219205301050498408
        GRI-Mech 3.0    dT/dt      =  26228303414.75152557378162
                        omega_H    = 211.0596127300355917054198
                        omega_OH   =  -3.168258185243300211351967
                        omega_CH3  =   4.005530192957420127755953
                        omega_CO   =  18.46059367838933222593894
                        omega_NO   =  -3.675077134026752604468340

Third bodies, falloff, Troe and reverse rates all count here. Switching one of them off changes dT/dt by these relative amounts (hydrogen, GRI) **[run]**: F = 1 instead of Troe 3.9e-5, 1.2e-1; all efficiencies 1 instead of the printed ones 7.6e-4, 3.3e-4; no reverse rates 5.3e-2, 6.7e-2; falloff at its high-pressure limit 1.1e-1, 1.0e2.

**State B** tests the elimination too. It is a point of the reduced system of a case, with the elements and the energy of its initial state in section 1.7. Given are T and the free species, all with the same amount. The base species follow from section 1.6.

- Hydrogen, 1100 K: T = 1200 K, each of the 5 free species 1e-8.
- Methane, 1 atm: T = 1600 K, each of the 47 free species 1e-10, AR 0.

        hydrogen          c_h2       = 3.124871497793892934487180e-6
                          c_o2       = 1.544935748896946467243590e-6
                          c_h2o      = 1.278574894853475572397785e-7
                          dT/dt      = 27997496.25177704523165784
                          omega_h    =  0.07958610277216659730056220
                          omega_o    = -0.02020881465104986096110901
                          omega_oh   = -0.03897962053517772361079458
                          omega_ho2  = -0.01267338482426448601334885
                          omega_h2o2 = -0.001837253946847635702502576
        methane, 1 atm    c_CH4      = 7.352020387166600855986670e-7
                          c_O2       = 1.476079077433320171197334e-6
                          c_H2O      = 6.960820072944486660251765e-8
                          c_N2       = 5.806554165891996542127442e-6
                          c_CO2      = 3.237910036472243330125883e-8
                          dT/dt      = 57266052.92442948758376902
                          omega_H    = 0.05735269430606576421940015
                          omega_OH   = 0.005462411240556992891572615
                          omega_CH3  = 0.004737771155443992725225000
                          omega_CO   = 0.01843803873545756071786141
                          omega_NO   = 0.0003190875931747238214448062

**[run]** [tests/test_ignition_model.py](../tests/test_ignition_model.py) holds a second evaluation of f. It was written from the formulas of sections 1.4 to 1.6, for all species and without elimination. It shares the file readers and the number type with `reactor.py`.
In the four states it agrees with `reactor.py` to a relative 1e-40 in every free variable. The test also checks that state B has the atoms and the energy of the start.

**[run]** Another program was written from part 1 alone, without our code and our values. All 32 values above agree with its result to the printed digits. See "A blind recomputation" in [validated-ignition.md](validated-ignition.md) and [tests/test_vign1_blind.py](../tests/test_vign1_blind.py).

**[run]** `tests/test_ignition_model.py` also compares our second evaluation with Cantera 3.2.0 for GRI-Mech 3.0: states A and B, dT/dt and omega of all 53 species. Cantera reads its own copy of the mechanism, `gri30.yaml`, with its own reader, and computes in doubles with its own constants.
Relative differences (Cantera minus ours, over ours); `uv run python tests/test_ignition_model.py cantera` prints all 54 for each state:

| State | dT/dt | Largest among the species | Next | AR |
|---|---|---|---|---|
| A | 1.9e-15 | HCCOH 1.3e-14 | CH -8.2e-15, C2H4 7.9e-15, C3H7 -7.7e-15 | 0 in both |
| B | -3.9e-16 | NH3 -1.7e-14 | C2H6 -1.6e-14, HCCOH 1.2e-14, C3H7 -1.2e-14 | 0 in both |

This is round-off of doubles. The two programs use the same R, cal and P0, and the numbers of all 325 reactions in `gri30.yaml` are those of the original file. We converted the original with Cantera's `ck2yaml` and compared. One thing differs: the middle temperature of AR is 1000 K in one
and 5000 K in the other. Both ranges of AR have the same coefficients, so it changes nothing.

The agreement depends on the constants. With other ones in our program the largest difference of a species would be:

| Changed constant | State A | State B |
|---|---|---|
| R = 1.987 cal/(mol K) in the rates | 4.4e-3 (C) | 9.6e-4 (HNO) |
| R = 8.314 J/(mol K) | 2.4e-3 (C) | 4.8e-4 (HNO) |
| P0 = 1 bar | 1.6e-2 (CH3) | 2.3e-2 (CH2CHO) |

Not every reaction is tested well by these sums. We multiplied the rate of one reaction at a time by 1 + 1e-6. For 316 of the 325 some value moves by more than 1e-12, the bound of the test, in at least one of the two states. For the other nine (numbers 2, 31, 39, 40, 41, 42, 242, 243 and 263 in the order of the file) an error
of that size would not be seen in f. Their part in the sums is too small:

| Reaction | Largest share at A | at B | Why it is small | Largest difference in f, A / B, for 1 + 1e-6 |
|---|---|---|---|---|
| 2: H + O + M = OH + M | 4.8e-7 (OH) | 8.6e-8 (O) | three-body, thin gas | 9.1e-13 / 1.7e-14 |
| 31: CO + O2 = CO2 + O | 1.5e-9 (CO2) | 1.0e-1 (CO) | slow, E = 47.8 kcal/mol; at A also near balance; at B see below | 1.3e-14 / 2.2e-13 |
| 39: 2H + M = H2 + M | 7.7e-7 (H) | 2.7e-7 (H) | three-body, thin gas | 7.5e-13 / 2.1e-13 |
| 40: 2H + H2 = 2H2 | 9.1e-10 (H) | 5.4e-12 (H) | the same, one collider | 1.3e-14 / 1.7e-14 |
| 41: 2H + H2O = H2 + H2O | 3.0e-8 (H) | 2.1e-8 (H) | the same | 2.9e-14 / 1.7e-14 |
| 42: 2H + CO2 = H2 + CO2 | 2.9e-9 (H) | 3.5e-10 (H) | the same | 1.3e-14 / 1.7e-14 |
| 242: CH2 + N2 = HCN + NH | 7.0e-6 (HCN) | 3.1e-7 (NH) | slow, E = 74 kcal/mol | 4.3e-14 / 1.7e-14 |
| 243: CH2(S) + N2 = HCN + NH | 3.2e-8 (HCN) | 5.4e-8 (NH) | slow, E = 65 kcal/mol | 1.3e-14 / 1.7e-14 |
| 263: HNCO + O = CO + HNO | 6.5e-6 (HNCO) | 7.3e-6 (HNCO) | slow, E = 44 kcal/mol | 2.3e-13 / 1.1e-13 |

A share is the part of one net rate in the production or in the destruction of a species, whichever is larger. The table has the largest one over all species, from Cantera in doubles. Differences near 1.3e-14 and 1.7e-14 are the round-off of the unchanged
comparison. Reaction 31 at B shows that a large share is not enough: it is a tenth of the destruction of CO, but the production of CO is so much larger that omega_CO does not feel it.

**[run]** So a test compares the reactions one by one: `uv run python tests/test_ignition_model.py reactions` prints all of them. No reaction can hide in a sum there. We take the concentrations of state A, where every species is present, and compare the forward and the reverse
rate of each of the 325 reactions with Cantera's rates of progress. We compare the two rates and not their difference, so nothing cancels. A and B have the same temperature, and at one temperature an error in A of k = A T^b exp(-E/(R T)) can cancel an error in b or E. So we use three temperatures.
The test also requires that the reaction in each place has the same species and coefficients in both programs. Duplicates stay separate. All 16 one-way reactions have the reverse rate 0 in both. Largest relative differences:

| T | Forward | Reverse | Largest of the nine |
|---|---|---|---|
| 1200 K | 5.6e-15 | 3.5e-14 | 1.8e-14 (263, reverse) |
| 1600 K | 1.2e-14 | 2.8e-14 | 1.6e-14 (263, reverse) |
| 2400 K | 1.1e-14 | 3.3e-14 | 1.5e-14 (263, reverse) |

The bound of the test is 1e-12, as for f. It can fail: with one rate constant changed by 1e-6, that reaction differs by 1.0e-6 and the others by at most 3.5e-14. The test does this for the nine; we ran it once for all 325. We did not add a third state for f: this comparison is stricter for the rates, and the sums
over the reactions are tested at A and B. The rates are those of our second evaluation, not of `reactor.py`, which gives only the sums. The two agree in these sums to 1e-40, which is far below the smallest share in the table.

## 1.10 J is the derivative of f

The certificates need J = df/dx. `Evaluator.f(x, True)` of `reactor.py` computes it by rules that are written by hand. This section says what [tests/test_jacobian_identity.py](../tests/test_jacobian_identity.py) shows about them. **[run]** For hydrogen and for methane at both pressures, J agrees with the derivative of f in every entry, in exact arithmetic modulo a prime above 2^127, at points from a random generator with fixed seeds. This is deterministic evidence. For ideal random draws, an identity that fails would pass one such run with a chance below 2^-86; for the fixed seeds no such chance is defined.

**The run.** `f` works over any number type.

- *Numbers.* A prime p is drawn from the primes between 2^127 and 2^128. The numbers are residues modulo p. T and the free species are random residues; the constants of the mechanism are fractions, reduced modulo p.
- *exp and log* are unknown functions. Each keeps a table: an argument that was not seen before gets a random residue, and the same argument gets the same answer again. Nothing else is known about them, neither exp(a + b) = exp(a) exp(b) nor exp(log a) = a. The comparison needs no such relation.
- *The derivative of f* comes from dual numbers v + d eps with eps^2 = 0, which go through the program's own f, called without its Jacobian. They know the rules for sums, products and 1/u, and d exp(u) = exp(u) du, d log(u) = du/u.
- *J* comes from f(x, True) at the same point with the same tables. The test compares every entry, and the values of f of the two calls.
- *Refused.* A denominator that is 0 modulo p stops the run, in a constant and in 1/u.

A cheaper form compares J e with the derivative in one random direction e. It tests all entries at once. For an ideal draw of e, a row of J with a wrong entry at x agrees with probability exactly 1/p, since a linear form that is not 0 vanishes on one p-th of all e. So all wrong rows agree with probability at most 1/p.

**The formal expressions.** Let K be the field of fractions of the polynomials with integer coefficients in x_1..x_n and in symbols s_1, s_2, ..., one symbol for each different pair of an operation, exp or log, and an argument that the program gives to it. "Different" means another operation, or an argument that is another element of K. The program run over K gives f_i and J_ij in K. Let D_j be the derivation of K with D_j x_k = 1 for k = j and 0 otherwise, D_j s = s D_j u for s = exp(u), and D_j s = (D_j u)/u for s = log(u). It is well defined, since u contains only symbols that came before s. Dual numbers over K compute D_j f_i. Let R_ij = J_ij - D_j f_i.

**Proposition.** (a) If R_ij = 0 in K for all i and j, then J(x) is the matrix of the derivatives of f at every real point x where the program is defined: all denominators nonzero and all arguments of log positive. (b) If some R_ij is not 0 in K, one run with ideal random draws of p, x and the tables accepts with a probability of at most

    (d + P d')/2^127 + (b + P b')/(127 * 2^119),    P = m(m - 1)/2,

where m is the number of calls of exp and log. Write R_ij = N/M and the arguments as N_k/M_k, all with integer coefficients. d bounds the degree of N and 2^b the sum of the absolute values of its coefficients; d' and b' do the same for every N_k M_l - N_l M_k.

*Proof of (a).* **[proven]** Fix such a point. Put the real numbers in for x and, in the order of the program, the real values exp(u) and log(u) for the symbols. This is a homomorphism to the real numbers from the subring of K that is generated by the numbers of the run and by the inverses of its denominators, none of which goes to 0. It takes the f_i and J_ij of K to those of the real run, because the program takes the same path in both: its conditions depend on the data of the mechanism and not on x, apart from the tests in `log` and `inverse`, which raise an error or do nothing. By the chain rule, applied step by step, it takes D_j f_i to the partial derivative of f_i at the point; f is differentiable there, as the conditions also hold nearby. It takes R_ij = 0 to 0. If two arguments of the same operation are equal in K, they are equal as functions, so one symbol for both is right.

*Proof of (b).* **[proven]** Give every symbol of K its own random residue. The run does the same unless two arguments of the same operation that differ in K have the same residue. (P counts the pairs of exp with log too, which is more than needed.) So it can accept only if one of these holds: (i) N is 0 at the random point modulo p, or (ii) for some pair k, l, the polynomial N_k M_l - N_l M_k, which is not 0, is 0 at the point modulo p. M and the M_k are products of denominators that the run has inverted, so they are not 0 there. Take one polynomial that is not 0, of degree d and with coefficient sum at most 2^b. Either p divides all its coefficients, or it is a polynomial modulo p that is not 0, and it vanishes at a random point with probability at most d/p <= d/2^127 (Schwartz and Zippel). For the former, one coefficient that is not 0 has at most b/127 prime factors above 2^127, and there are more than 2^119 primes to draw from: pi(2y) - pi(y) > 3y/(5 ln y) for y >= 20.5 (Rosser and Schoenfeld 1962, corollary 3), with y = 2^127. Add up over N and the P pairs. []

So the two accidents are part of the bound: two different arguments with the same residue are case (ii), and a constant whose denominator p divides is refused.

**The numbers.** The test computes d, b, m, d' and b' by running the program over a number type that carries bounds for degrees and coefficient sums, through f, J and the dual numbers. They are crude: nothing is cancelled. **[run]**

| Case | Variables | d | b | m | d' | b' | Chance of a miss, one ideal run |
|---|---|---|---|---|---|---|---|
| hydrogen | 6 | 33829 | 32835613 | 202 | 33 | 31024 | < 2^-96 |
| methane, 1 and 10 atm | 48 | 776397 | 4094611386 | 2352 | 53 | 289948 | < 2^-86 |
| made-up mechanism, see below | 2 | 16586 | 6311467 | 106 | 23 | 8360 | < 2^-100 |

d has 1 added for the random direction. One wrong entry R_ij = N/M is enough as a witness, however many there are: the run in direction e accepts only if N is 0 at x, which has the bound deg N, or if row i of R(x), which is then not 0, gives 0 with e, which has the bound 1. The test makes six runs for hydrogen and for the made-up mechanism, four for methane at 1 atm and three at 10 atm. Every entry is compared one by one in three runs for each of the two small ones and in one for methane at 1 atm; `uv run python tests/test_jacobian_identity.py` does this at 10 atm too, and it agrees.

**What this is not.** It is not a formal proof. The bound (b) is a statement about ideal random draws. The seeds are fixed and the numbers come from the generator of Python, so the test is the same each time, and it either sees a wrong entry or does not. What we have is deterministic evidence: the identity holds at the points tried. To take it for an identity in K is a step that (b) makes plausible and does not prove. The check covers the text of `reactor.py` and the exact data of these cases. For other data the program may take another path.

**Branches.** **[run]** Number of reactions that take each branch of `f` and `_falloff`:

| Branch | Hydrogen | Methane | Made up |
|---|---|---|---|
| no reverse rate; the same with +M; the same with falloff | 0, 0, 0 | 16, 0, 0 | 2, 1, 1 |
| REV; REV with +M | 15, 4 | 0, 0 | 0, 1 |
| reverse from Kc; with +M; with falloff | 0, 0, 2 | 268, 12, 29 | 3, 2, 2 |
| Lindemann; Troe with 3 numbers; with 4 | 0, 0, 2 | 3, 0, 26 | 1, 1, 1 |
| Kc without a power of T | 0 | 251 | 4 |
| [M] without any species | 0 | 0 | 1 |
| an active species on both sides, net change 0; not 0 | 0, 0 | 14, 2 | 1, 2 |
| an inert species on both sides; with an amount that is not 0 | 0, 0 | 2, 0 | 2, 2 |
| a species with order 2; with order 3 | 7, 0 | 24, 0 | 6, 1 |

The two mechanisms do not reach: a one-way reaction with +M or falloff, Troe with 3 numbers, [M] without a species, an inert species with an amount on both sides, order 3. A made-up mechanism of 12 reactions among 4 species reaches them, and J agrees there too. A mechanism in which no reverse rate comes from Kc was not run.

**The test can fail.** **[run]** 18 errors were put into copies of `reactor.py`, one at a time. Each changes J and leaves f as it is. All are noticed:

- by hydrogen, by methane and by the made-up mechanism: the sign of d ln Kc/dT; no derivative of [M] by a species that is also in the rate; its efficiency left out; no dn/T in d ln Kc/dT; h without R T; no slope of cv; a factor 2 for 3 in that slope; no cv omega in dT'/dT; order 2 counted once; no formation term of the base species; no share of the base species in ds/dc; 0.67 in F and 0.76 in its derivative; no T-derivative of k_0; none of exp(-T2/T) in Fcent; no E/(R T^2) in d ln k/dT;
- by methane and not by hydrogen, which has no such reaction: a wrong derivative of the Lindemann form;
- by hydrogen and not by methane, which has no REV line: no T-derivative of a REV rate; no derivative of [M] in a REV rate.

**Balls.** Suppose that all R_ij are 0 in K. The runs above support this and do not prove it. Then, by (a), if `f(x, True)` over the balls of Arb returns for a box x, every denominator was shown to be nonzero and every argument of log positive on the whole box, and the balls for J contain the derivative of f at each of its points. This still trusts FLINT and python-flint, and that `reactor.py` is given balls that contain its constants.

**The rates of the family.** `family.py`, used by `check_family.py` for the bound G, has no derivative; its J is the one above. It does form the rate of every direction again, with formulas of its own. **[run]** In the same arithmetic, the sum of its F_r Q_r over all directions is f, for the same four cases, at three fixed seeds. For ideal draws the chance of a miss is below the ones in the table. Two errors put into it are noticed. The sum does not see how it is divided: two directions with errors that cancel would pass, and G needs each direction by itself.

*Each direction alone.* **[run]** So a second test compares every column F_r Q_r by itself, in the same arithmetic. Its reference is f of `reactor.py` for a mechanism with one line. The forward direction must be f of the line made one-way. The backward direction must be f of the whole line minus that. The state, the species and the conservation laws stay those of the full mechanism, and the T component is compared like the others. All 42 directions of hydrogen agree at three fixed seeds, and so do all 634 of methane, at both pressures, and all 20 of the made-up mechanism. The labels, the line and which way, agree too. For ideal draws the chance of a miss in one run is below 2^-95 for hydrogen, 2^-84 for methane and 2^-99 for the made-up mechanism; the test asserts these three bounds.

**[run]** Five errors put into `family.py` are noticed. The number of wrong directions in hydrogen, methane and the made-up mechanism:

| Error | Wrong directions | Does the sum notice it? |
|---|---|---|
| no (p0/RT)^dn in Kc | 2, 57, 3 | yes |
| net change of a base species left out of the heat | 34, 263, 19 | yes |
| wrong sign of the backward directions | 21, 307, 8 | yes |
| one factor only for A + A | 7, 24, 7 | yes |
| the same amount moved from the backward to the forward direction | 42, 614, 16 | no |

The test shares with the program: the readers of the files, the data of each line and what counts as inert (`Reactor`), and from `Evaluator` the Arrhenius and falloff functions, the thermo functions and the concentrations of the base species. An error there is the same on both sides and is not seen. `family.py` writes by itself, and the test therefore checks: [M], Kc from the thermo functions, the powers of the concentrations, the net changes and their signs, and the heat of each direction. `gross` then adds absolute values; that sum was only read.

# Part 2: what the checkers compute

All of part 2 is **[code]**, except where a label says otherwise. "Condition n" is a condition of section 2 of [validated-ignition.md](validated-ignition.md): 1 to 3 for `check.py`, 1 to 6 for `check_frame.py`.
`check.py` checks a bound w on x - p itself. `check_frame.py` checks a bound w on z, where x - p = S P z. The methane certificates are for `check_frame.py`; hydrogen has certificates of both kinds.

**Arithmetic.** A ball is a midpoint and a radius. An operation on balls gives a ball that contains every result for points of the inputs. A comparison `A < B` of two balls is true only if it holds for all their points; if they overlap, it is false and the check fails.
A quotient by a ball that contains 0, or a logarithm of a ball that is not positive, is not finite or raises an error, and both reject. The upper end of a ball is an exact number.
Numbers of the form integer/2^k are exact. T0, the initial amounts and the numbers of the mechanism are enclosed in balls of the current precision when they are used.

**Both programs first** read each file once, compare the two SHA-256 with those in the certificate, and build the reactor of part 1 (`check.py: reactor_of`).
If the problem of the certificate has the entry `leave_out`, they first leave out the reactions that this rule names (`check.py: kept`). The rule gives elements with a largest number of atoms, for example `{"N": 1, "C": 3}`: a reaction goes if its net change involves a species with at least that many atoms of one of them. The checker applies the rule to the mechanism file itself and prints the rule, the two numbers of reactions and the lines left out. The certificate does not list the reactions. Without the entry every reaction counts, as in part 1. The rule is used in [reduction-error.md](reduction-error.md) only.
They require T0 > 0, p > 0, amounts >= 0 and not all 0, different base species, rise > 0, and integers 0 <= a <= b. Times are integers in units of 2^-tick s (ticks), with 0 <= tick <= 1000. The a and b of the claim are a/2^tick and b/2^tick s.

## 2.1 `check.py`

(Section 2.6 has the names in the file.) The certificate gives, for each piece in order: its length in ticks; for each variable the coefficients of p_i, integers divided by 2^e_i; and a bound w at both ends of each of `parts` equal parts, integers divided by 2^(e_i + 40). `parts` is a power of two.
On a piece, p is a polynomial in the scaled time s in [0, 1], with t = t_piece + h s and h the length in seconds. w is linear on each part. Part j has the middle s_m = (2j+1)/(2 parts) and the half width r = 1/(2 parts), both exact.

For each piece (`check.py: _check`):

1. **Jump.** v := v + |p(0) - x_end|, in balls, where v is w at the end of the piece before and x_end is p there. At t = 0, v = 0 and x_end = x(0), the initial state. (Condition 1.)

For each part:

2. **w > 0** at both ends, so on the whole part, since w is linear. The proof uses it where |e_i| = w_i.
3. **No fall.** w at the left end >= v, for each variable. Afterwards v := w at the right end. (Condition 1, at every boundary.)
4. **Box.** wmax_i is the larger end value of w_i. p is expanded about s_m and evaluated on the ball |s - s_m| <= r. The box is this ball plus or minus wmax. It contains p(t) + e for every t of the part and every e with |e_i| <= w_i(t).
5. **Range.** The T side of the box lies strictly inside the range of section 1.5. (Condition 2.)
6. **J on the box** (`Model.growth`). f and J are evaluated on the box, at 64 bits. Every entry of both must be finite. M_ii is the upper end of the ball for J_ii, with its sign. M_ij, i not j, is the upper end of |J_ij|. (Conditions 2 and 3.)
7. **Defect** (`Model.defect`). D_i >= |p_i' - f_i(p)| on the whole part; see point 1 of section 2.3. (Condition 3.)
8. **Growth.** With slope_i = (w_i,right - w_i,left) parts / h, the check is slope_i > SUM_j M_ij w_j + D_i, once with w at the left end and once with w at the right end. The right side is linear in t on the part, so it holds in between. (Condition 3.)
9. **Event before a.** If the part begins before a: max p_T + wmax_T < T0 + rise; see point 6 of section 2.3.
10. **Event at b.** In the first part with begin <= b <= end: p_T(b) - wmax_T > T0 + rise.

A certificate that ends before b is rejected. The result is the exact pair a, b. The printed decimals are rounded down for a and up for b (`outward.py: below, above`).

J is computed by exact derivative rules together with f, over the same balls. It includes the dependence of the base species on T and on the free species (`reactor.py: Evaluator.f`).

## 2.2 `check_frame.py`

The certificate gives (section 2.6 has the names in the file):

- p as before, with one exponent e_i for all pieces and at most 200 coefficients;
- a cut of each piece into subintervals of length 2^-depth of the piece, each split into `parts` equal parts, a power of two up to 1024;
- the diagonal S_i > 0, a floor_i >= 0 and a tube width, all doubles;
- P at five equally spaced points of each subinterval, integers divided by 2^bits. The last point of a subinterval is stored once and is also the first of the next.

On a part we use s in [-1, 1], with t = t_m + H s. H is half the length of the part in seconds. For each part (`check_frame.py: local`):

1. **p and the tube** (`boxes`). p_i is expanded in s. An enclosure of a polynomial on [-1, 1] is always made like this: it is rewritten in Chebyshev polynomials, SUM_k c_k T_k, with exact weights, and lies in c_0 +- SUM_(k>0) |c_k|, because |T_k| <= 1 (`to_chebyshev`, `ranges`, `largest`).
   This gives a ball X_i with p_i(s) in X_i for all s. Then rho_i = up(width * max(up(|X_i|), floor_i)); `up` is in section 2.4. The tube is |x_i - p_i(t)| <= rho_i, and it lies in the box X +- rho.
2. **Range.** X_T +- rho_T is strictly inside the range of section 1.5. (Condition 2.)
3. **P** (`frame_on`). The polynomial of degree 4 through the five values, rewritten in the s of the part. The interpolation weights are exact rationals, enclosed in balls when they multiply the values.
4. **M and the bounds of |P| and |P^-1|** (`frame_bounds`), at 96 bits; see section 2.2.1. (Conditions 2 and 3.)
5. **Defect.** D_i >= |p_i' - f_i(p)| on the part by the same `Model.defect`, 160 bits. d_i = up(D_i/S_i). If D is above a wanted size, the part is halved, up to 4 times, and the largest d of the pieces is taken. The wanted size decides only how sharp d is. (Condition 3.)

Then the parts are joined in order (`check_frame.py: march`), at 160 bits. v = 0 before t = 0.

6. **Jump.** At the first part of each piece: v := v + |P^-1| up(S^-1 |p(0) - x_end|), with the bound of |P^-1| from step 4. For the first piece x_end is x(0). (Condition 5.)
7. **g** = |P^-1| d, with the same bound of |P^-1|. (Condition 3.)
8. **w on steps.** The part is divided into 8 equal steps. For each, a floating-point routine (`euler`) proposes w at both ends. If it finds none, the step is halved, up to 12 times. The checks are, in balls: w > 0 at both ends; w at the left end >= v; (w_right - w_left)/h_step > M w + g with w at the left end and at the right end, in every component. Then v := w_right. (Condition 4.)
   A proposal that exists but fails a check rejects the certificate.
9. **The steps cover the part.** Positions are integers in units of 1/(8 * 2^12) of the part, and the last one must be exactly 8 * 2^12. (Condition 4.)
10. **Inside the tube.** err_i = S_i SUM_j Pbar_ij wmax_j < rho_i, strictly. Pbar is the bound of |P| on the part, and wmax_j the largest end value of w_j over all steps of the part. (Condition 6.)
11. **Event** before a and at b, as in steps 9 and 10 of section 2.1, with err_T instead of wmax_T.

The cuts are checked in integers when the certificate is read (`Chain`, condition 1); see point 7 of section 2.3.

### 2.2.1 The matrix bound

Let J~ = S^-1 J S, so J~_ij = J_ij S_j / S_i. Let B = J~ P - P', with P' = dP/dt. The matrix in the equation of z is P^-1 B, with J~ at any point y of the tube.

- **J~ along p** (`series`). f and J are evaluated on power series in s with ball coefficients. J~(p(s)) = SUM_(k<10) J_k s^k + s^10 R. Each entry R_ij is the coefficient of order 10 of that entry about some point of [-1, 1]. The point depends on s and may differ from entry to entry; in general there is no common one. Each entry is enclosed over the whole interval, by expanding about the ball [-1, 1] (`remainder`), so no common point is needed.
- **The main part.** V is a polynomial matrix of degree 8 in doubles, meant to be near P^-1. Any V is allowed. Q = V ( SUM_(k<10) J_k s^k P - P' ) is multiplied out, coefficient by coefficient, and only then is each entry enclosed on [-1, 1]: Q_ij in mid_ij +- spread_ij.
- **The inverse.** E = I - V P is multiplied out in the same way, and Ebar >= |E| entry by entry on [-1, 1]. The row sums of Ebar must be below 0.5. Then V P = I - E is invertible, so P is, P^-1 = (I - E)^-1 V, and |(I - E)^-1| <= SUM_k Ebar^k = (I - Ebar)^-1. K is an upper bound of the last matrix, from a ball matrix inverse.
- **The correction.** P^-1 B = (I - E)^-1 (V B) = V B + (I - E)^-1 E (V B). Write Vbar, Pbar, Rbar for the bounds of |V|, |P|, |R|, and rest = Vbar Rbar Pbar. For y = p, V B differs from Q by at most rest, so |V B| <= |mid| + spread + rest, and P^-1 B differs from Q by at most

        extra = rest + K Ebar ( |mid| + spread + rest )

- **The tube** (`tube`). J~(y) - J~(p(s)) is, entry by entry, the derivative of J~ at a point between them in the direction y - p(s) (mean value theorem). One series of order 1 with value X +- rho and slope 0 +- rho encloses that for all y and s. Its coefficient of order 1 gives Tbar. The matrix changes by at most K Vbar Tbar Pbar.
  In the same evaluation all of f and J, value and slope, must be finite.
- **Result.** M_ii = mid_ii + spread_ii + extra_ii + (K Vbar Tbar Pbar)_ii, and M_ij the same with |mid_ij|, each rounded up. |P^-1| <= K Vbar.

## 2.3 Ten points

1. **The defect. Confirmed**, for both checkers (`check.py: Model.defect`). d(s) = p'(s)/h - f(p(s)), with p' the derivative in the scaled time s in [0, 1] of the piece. With n = `order` from the certificate (1 to 60), middle s_m and half width r,

        |d(s)| <= SUM_(k<n) |a_k| r^k + |A| r^n

   a_k are the Taylor coefficients of d about s_m. A encloses the coefficient of order n about every point of the part: it is that coefficient of the series about the ball s_m +- r. This is Taylor's theorem with the Lagrange remainder: n terms and the remainder. A series that comes back shorter than n + 1 terms is refused.
2. **V P is near I, not equal. Confirmed.** Section 2.2.1 has the correction. The condition is that the row sums of the bound of |I - V P| are below 1/2. Below 1 would be enough for the proof, as condition 3 says.
3. **Where P' has its factor. Confirmed.** P' in M is d/dt. P is a polynomial in s on [-1, 1] with t = t_m + H s, so P' = (dP/ds)/H, and the code divides k P_k by H, in seconds. For p the scaled time is that of the piece, so p' = (dp/ds)/h with h the length of the piece in seconds.
4. **The diagonal. Confirmed.** M_ii is the upper end of an enclosure of the signed entry, and may be negative. The other entries are upper bounds of absolute values. The upper end is the right one because it multiplies w_i > 0.
5. **w does not fall. Confirmed at every boundary**: between steps, parts, subintervals and pieces, w at the left end is compared with w at the right end before it, plus the jump of p at the start of a piece. Inside a piece p is one polynomial and has no jump. At t = 0 the "before" is w = 0 and p = x(0).
   In the frame, P has the same value on both sides of every joint, also between pieces, because the value is stored once, and S is the same everywhere. So z changes at a joint only by the jump of p.
6. **T < T0 + rise on all of [0, a]. Confirmed.** Every part that begins before a is checked. If p_T' > 0 is shown on the whole part, the largest p_T up to a is the value at min(end of the part, a), and this one is used. Otherwise it is the upper bound of p_T over the whole part, also beyond a.
   To it the largest bound of |x_T - p_T| over the whole part is added. A part is a closed interval, so t = a itself is included when a > 0. If a is a joint of two parts, only the part that ends there is checked; that is enough, because T is continuous and T(a) is one number. For a = 0 nothing is checked before a, and T(0) = T0 < T0 + rise holds because rise > 0 is required. At b the value p_T(b) is used, less the largest bound over the part that contains b.
7. **Coverage. Confirmed, in integers.** Pieces: each starts where the one before ends, by adding lengths in ticks. Parts of a piece or subinterval: j = 0 ... parts-1, all of them. Subintervals: positions in units of 2^-60 of the piece. Each starts where the one before ends and at a multiple of its own length, and the last must end at exactly 2^60. Steps: step 9 of section 2.2.
   a and b are compared with the ends of parts in units of a tick divided by the number of parts.
8. **Rounding. Confirmed**; section 2.4 has the table and what `nextafter` has to guarantee.
9. **Negative concentrations in the tube.** They occur: at t = 0 the free species are 0 and the bounds are above 0. Nothing in the proof needs a sign. The rates are products of whole powers of c, so f is defined for every sign, apart from the arguments listed in point 10. A tube in which one of those is not shown to be positive, or not 0, is rejected.
   That x itself has no negative concentration is not claimed.
10. **Smoothness.** f has to be smooth on a neighbourhood of the tube for the existence of the solution and for the mean value theorem, and f(p(t)) and J(p(t)) need the derivatives that the Taylor expansions use. f is built from polynomials, exp, ln and division, so it is analytic where the following hold. Each is shown on the whole box or tube:
    - T > 0 and strictly inside one NASA range: one polynomial per species, no kink;
    - for each Troe reaction [M] > 0, so Pr > 0, and Fcent > 0, since a logarithm is taken; and the denominators 0.75 - 1.27 L - 0.14 y and 1 + (...)^2 are not 0;
    - for each falloff reaction k_inf + k_0 [M] is not 0;
    - the heat capacity SUM cv_k c_k and the denominator SUM N_b u_b(T) of section 1.6 are not 0.

    On the tube the programs accept a negative heat capacity: `inverse` takes either sign. For the solution it cannot be negative. H(t) = SUM cv_k(T(t)) c_k(t) is continuous, because each species has one NASA polynomial for the whole run. It is not 0 as long as x(t) stays in the tube, and it is positive at t = 0: `reactor.py` refuses any other start, in exact fractions (since 1 January 2027), and [theorems-kinetics.md](theorems-kinetics.md) prints lower bounds for the three initial states (K4), from exact fractions. So it is positive on [0, b]. At other points of the tube its sign is not claimed.

    A failure raises an error or gives an infinite ball, and both reject. All powers of concentrations are positive integers, so no root of a concentration occurs. The exponent n of T may be any real number: T^n = exp(n ln T) is analytic for T > 0.

## 2.4 Precision and rounding

| Quantity | Arithmetic |
|---|---|
| lengths, positions, a, b, cuts, steps | Python integers |
| p, w of `check.py`, P at its five points | integers divided by a power of two, exact |
| defect, values of p, comparisons of w, event | balls, 160 bits |
| f and J on the box, `check.py` | balls, 64 bits |
| everything in section 2.2.1 | balls, 96 bits |
| M, Pbar, bound of P^-1, d, rho, largest p_T, `check_frame.py` | upper bounds, stored as doubles |
| V, S, w of `check_frame.py` | doubles, then taken as exact numbers |

A ball becomes a double only through `check_frame.py: up`: it takes the exact upper end, converts it to a double and applies one `nextafter` towards +infinity. For the result to be an upper bound, two things have to hold: the conversion ends at most one double below the exact number, and `nextafter` returns the next larger double.
For tiny values this needs subnormal doubles: with flush to zero a small bound could become 0. An infinite or undefined end is refused. A double becomes a ball again exactly, with radius 0. The largest of several doubles is exact.
Other doubles only steer: whether to split a part or halve a step, the margins in the output, the times in messages. The printed interval is rounded outward from the exact fractions in integers (`check_frame.py: decimal`).

**[run]** This command ends with VERIFIED, 101 pieces, 655 parts and [7.82903318798869796546342e-05, 7.82903318798869796546503e-05] s, in 72 CPU s. We did not run the methane certificates for this note. They were checked on 31 December 2026 with the trusted files of that day, and both were accepted; what has changed in these files since is no computation ([result](validated-ignition.md#the-files-today-and-what-was-checked-with-them)).

    uv run python experiments/vign1/check_frame.py experiments/vign1/certificates/hydrogen-1100K.json cache/h2_v1b_mech.txt cache/h2_v1a_therm.txt

## 2.5 Trusted code

**[run]** Lines without blanks, comments and docstrings, by `uv run python tests/test_ignition_model.py lines` at the commit that added this table; the line of `check.py` was counted again when it got the rule `leave_out`.

| File | Trusted for | Lines |
|---|---|---|
| `experiments/vign1/reactor.py` | f, J, the start, the elimination, the range | 328 |
| `experiments/vign1/check.py` | section 2.1; `check_frame.py` takes `reactor_of`, `Model` and small helpers from it | 192 |
| `experiments/vign1/check_frame.py` | section 2.2, without `euler`, `inverse_polynomial`, `Margins`, `pack` | 413 |
| `src/chemcert/source.py` | the bytes, their hash, the text | 88 |
| `src/chemcert/reader.py` | numbers, species cards, the two sides of a reaction | 403 |
| `src/chemcert/mechanism.py` | sections, units, reactions and their auxiliary lines | 395 |
| `src/chemcert/check.py` | only `Rejected`, `require`, `exact` (the decimals of the certificate) | 388 |
| `src/chemcert/balance_check.py` | only the three constants of section 1.2 | 388 |
| `src/chemcert/outward.py` | the printed decimals of `check.py` | 36 |

The counts are for whole files. The libraries, as installed for these runs: Python 3.12.15; python-flint 0.9.0 with FLINT 3.6.0 (all ball arithmetic, series and matrices); NumPy 2.5.5 (`check_frame.py`: storage of doubles, `nextafter`, `maximum`, unpacking of P). NumPy's linear algebra makes only proposals.

## 2.6 The certificate files

A certificate is one JSON object. `check.py` and `check_frame.py` have different formats. n is the number of variables, and every list over the variables has the order of x in section 1.6: T first, then the free species.
Both formats have these keys:

| Key | Content |
|---|---|
| `problem` | `mechanism` and `thermo`: SHA-256 of the two files. `t0` in K, `pressure` in Pa, `rise` in K: strings with a decimal or a fraction. `moles`: an object, species name to such a string. `base`: the list of the base species. Optional: `leave_out`, an object, element to a number of atoms (start of part 2) |
| `tick` | an integer; the unit of time is 2^-tick s |
| `order` | n of point 1 in section 2.3, the order of the Taylor expansion of the defect |
| `a`, `b` | the ends of the interval, integers in ticks |
| `pieces` | a list of objects, in the order of time. In each: `length`, an integer in ticks, and `p`, one list of integers per variable, the coefficients of p_i. The lowest power comes first; the scaled time is s in [0, 1] on the piece |

**`check.py`.** Each piece also has

- `e`: n integers. The coefficients of p_i are the integers of `p` divided by 2^e_i.
- `w`: one entry [left, right] per part. Each side has n integers, and w_i is the integer divided by 2^(e_i + 40). The number of entries is `parts`.

**`check_frame.py`.** Each piece also has `cuts`, a list of [depth, parts], one per subinterval in the order of time. The subinterval has the length 2^-depth of the piece. The other keys are at the top of the object:

- `e`: n integers, for the `p` of all pieces.
- `size`: the diagonal S, n doubles in the units of x. `floor`: floor_i, n doubles. `tube`: the width in rho_i, a double.
- `aim`: a double, the wanted size of d in step 5 of section 2.2. It decides only how sharp d is.
- `frames`: the values of P, an object with `bits` (0 to 62) and `data`, a text.

**How P is packed** (`check_frame.py: pack, unpack`). Number the subintervals of all pieces k = 0 ... K-1 in the order of time. The array has 4K + 1 matrices of n x n integers. Matrix 4k + i is the value of P at the point i = 0 ... 4 of subinterval k, s = -1, -1/2, 0, 1/2, 1; entry [i][j] divided by 2^bits is P_ij.
To pack, each matrix after the first is replaced by its difference from the one before. The differences are written as signed 64-bit integers, little-endian, matrix by matrix and row by row. These bytes are sorted by weight: first the lowest byte of every number, then the second byte of every number, and so on, 8 groups.
The result is compressed as one xz stream and written in base64. Reading it back:

    import base64, lzma
    import numpy as np
    def frames(certificate):
        n, K = len(certificate["e"]), sum(len(piece["cuts"]) for piece in certificate["pieces"])
        data = lzma.decompress(base64.b64decode(certificate["frames"]["data"]))              # 8 (4K + 1) n n bytes
        steps = np.frombuffer(np.frombuffer(data, np.uint8).reshape(8, -1).T.tobytes(), "<i8")
        return np.cumsum(steps.reshape(4 * K + 1, n, n), axis=0)                              # divide by 2^bits

**[run]** On the hydrogen certificate this function gives the same array as `check_frame.py`.

w is not in the files of `check_frame.py`: the checker makes it itself (step 8 of section 2.2). Neither format has a version number. Each checker refuses a file that lacks an entry it needs, and says for which checker the file has the right form. A key that is not named here is not read.

# Part 3: assumed and not checked

If one of these is wrong, a printed interval can be false, and neither program would show it. All are **[assumed]**. Where a test bears on one, it is named.

1. **The constants** R, cal and P0. The files do not state them, and other programs may use other values. The intervals hold for the values in section 1.2 only.
2. **The meaning of the files**: the default units, Kc with 1 atm, efficiency 1 for unnamed species, the order of the TROE numbers, the powers for a species on both sides, that DUPLICATE rates add, the columns of the species cards. Sections 1.1 to 1.5 state our reading. The hash shows which bytes were read, not that they are the right version of a mechanism.
3. **That the readers and `reactor.py` do what part 1 says.** **[run]** The second evaluation of section 1.9 agrees at four states, but it uses the same readers. Cantera has its own readers: [tests/test_vign1.py](../tests/test_vign1.py) compares f with it for hydrogen at three states, and section 1.9 for GRI-Mech 3.0: every species at states A and B, to 1.7e-14, and the forward and reverse rate of each of the 325 reactions at three temperatures, to 3.5e-14. These are tests at single points, in doubles. A program written from part 1 alone, with its own parser, gives the values of section 1.9 too, to 25 digits.
4. **That J is the derivative of f.** Its rules are written by hand, and a wrong entry could make M too small. **[run]** A test compares every entry with a difference quotient at state B, for both mechanisms, to 1e-30 of the largest entry of its column. **[run]** Section 1.10 is about all points: it compares J and the derivative of f as formal expressions, for the three cases, modulo a large prime, and finds no difference. For ideal random draws one run would miss a difference with a chance below 2^-86. The seeds are fixed, so this is deterministic evidence, not a formal proof.
5. **The proofs**: those in section 2 of [validated-ignition.md](validated-ignition.md), the equivalence in section 1.6 and the bounds in section 2.2.1. They are written by hand and not checked by a proof assistant.
6. **FLINT and python-flint**: that every ball contains the exact result, also for series, polynomials and matrix inverses, and that a comparison is true only when it is certain.
7. **Python, NumPy, the compiler and the machine**: integers, fractions, SHA-256, conversion to doubles, `nextafter`, subnormal doubles, no fault of the hardware during the run.
8. **That the code that ran is the code in the repository**, with library versions that behave like those in section 2.5.

Whether the reactor or the mechanism describes a real mixture is outside the claim.
