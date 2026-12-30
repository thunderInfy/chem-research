# The ignition model and the arithmetic of its checkers, written out

[validated-ignition.md](validated-ignition.md) states intervals for three ignition delays and proves them, given what two programs check. This note says what those programs compute:
the vector field f, the initial state and the event (part 1), each inequality of `check.py` and `check_frame.py` (part 2), and what is assumed and not checked (part 3).
A reader with this note and the mechanism files should be able to compute the same delays with another program.

Every statement carries one of three labels, or stands under a heading that carries it. **[code]**: read from the text of the code. **[run]**: tested by a run. **[assumed]**: neither.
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
where m is the number of molecules on the side the rate belongs to, and E in cal/mol. An M without parentheses is counted, an (+M) is counted for LOW but not for the main line. The readers also accept kcal/mol, J/mol, kJ/mol and K for E. MOLECULES and every other word are refused.

**Reaction lines.** The last three blank-separated words are A, n, E. `=` and `<=>` mean reversible, `=>` means forward only.

**Species cards.** Fixed columns of the CHEMKIN format: name 1-18; four pairs of element and count in 25-44, a fifth in 74-78; phase 45; Tlow 46-55; Thigh 56-65; Tmid 66-73.
Then 14 coefficients, 15 columns each, five per card: a1 ... a7 of the high range first, then a1 ... a7 of the low range. A count of 0 means that the element is absent. The phase must be G.
In the hydrogen thermo file the card of `oh` has a digit in column 79; the format gives it no meaning and it is ignored.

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

- **active**: nu_kr is not 0 for some r;
- **inert**: not active, but it has a given initial amount above 0 or stands on both sides of a reaction. Its concentration is constant. It counts in [M], in the heat capacity and as a written collider. This is N2 in the hydrogen case and AR in the methane cases;
- **dropped**: every other species. This is `ar` in the hydrogen case. It occurs only as an efficiency, and its amount is 0, so it changes nothing.

In the methane cases AR has the amount 0. The reactions with AR as a written collider therefore have rate 0.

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
3. Otherwise k_b = k_f / Kc. Here k_f is the complete forward coefficient, with the falloff and F. So for falloff the ratio k_f/k_b is Kc at every pressure.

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

**Range.** One range per species, chosen once at T0: the high one if Tmid <= T0, else the low one. It is not changed during the run. The checkers show that T stays strictly inside the interval where every species of the reactor is in its chosen range:
strictly above every Tmid of a species in the high range and every Tlow of one in the low range, strictly below every Thigh and Tmid in the same way. So the value at a breakpoint is never used, and a run through a breakpoint is refused. No continuity at Tmid is assumed.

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

    SUM_(k active) n_ek c_k(t) = SUM_(k active) n_ek c_k(0)                for each element e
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

**Why both systems have the same solution.** Every reaction balances exactly in every element; the code checks this in rational numbers. So the full system keeps the element sums. Its equation for T is d/dt SUM_k u_k(T) c_k = 0, so it keeps U0 too.
A solution of the full system therefore satisfies the linear equations above, and its free part satisfies the reduced system. Conversely, take a solution of the reduced system and define the base concentrations by the linear equations. Their derivatives satisfy
SUM_k n_ek dc_k/dt = 0 and SUM_k u_k dc_k/dt + (SUM_k cv_k c_k) dT/dt = 0. The numbers omega_b satisfy the same equations. The equations have one solution when the base matrix is regular, so dc_b/dt = omega_b.
What is needed is checked: the elimination of the elements is exact and stops if the matrix is singular, and SUM_b N_b u_b(T) and the heat capacity SUM_k cv_k c_k are shown to be nonzero on the whole tube, because ball arithmetic refuses to divide by a ball that contains 0.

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

Two states for each mechanism. All inputs are exact decimals. The values are from `reactor.py` with 256 bits, rounded to 25 digits **[run]**. dT/dt is in K/s, omega in mol/(cm3 s), c in mol/cm3.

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
