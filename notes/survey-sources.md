# Findings of the survey, compared with their sources

2026-12-28. [survey.md](survey.md) lists rates far above the Lennard-Jones collision rate and names some likely causes
("inferred"). Sections 1 to 4 compare four of these places with the literature and with other versions of the files. Section 5
looks for the sources of four PLOG lines and for the temperatures they were fitted to. The first version of the survey had a
guess for some of these places; it now says what we found here. The certified results do not change; this note is only about
causes. A difference between a file and a paper may be deliberate, and we have not asked the
authors.

| place | first guess in the survey | verdict |
|---|---|---|
| DLR 2012, line 611, `CH4(+M)=CH3+H(+M)` | a number or an exponent may be missing | **not supported by what we found.** The A printed is, to its four digits, the evaluated k_inf of Baulch et al. (1994, unchanged in 2005) times Avogadro's number; the other numbers of its three lines agree with both editions. That the authors took them from one of the two is inferred |
| CRECK 2003, line 24180, `OH+C18H10` | A may have a wrong exponent | **not settled.** Every version we found prints the same A; we found no source for it |
| CRECK 2003, line 7410, `CHOCH2CHO=HCO+CH2CHO` | none, only that line 7412 has the same numbers | **not settled.** Same numbers in every version we found; no source found |
| CRECK 2003, thermo card of CH3OCHO | none | **not settled.** Other files of the same group print another card, with cp/R = 7.5 at 300 K; we found no source for the card in this file |
| AramcoMech 3.0, lines 4741 and 4696, `C4H71-3+HO2` | PLOG fits used below the range they were made for | **not settled.** No source and no fitted range found |
| AramcoMech 3.0, line 2029, `C3H6OOH1-2=HO2+C3H6` | the jumps between pressures come from the fits | **not settled.** One candidate paper; its numbers and range not seen |
| CRECK 2003, line 19885, `O2+CH3C6H4` | a PLOG fit used below the range it was made for | **not settled.** One candidate paper, for 800-2400 K, which would support the guess; its numbers not seen |

Everything was retrieved on 2026-12-28. "What-if" marks a run on a scratch copy with one number, or one card, changed. It is not a result
about the published file.

## 1. DLR 2012, line 611: CH4(+M) = CH3+H(+M)

**The file** (`DLR_Kathrotia2012_c1-c4.txt`, sha256 `437a684b...`, lines 611-613; kJ/mol, mol, cm3, s):

    CH4     (+M)      = CH3     + H       (+M)        1.445E+40  0.000   439.000
     LOW / 4.698E+47 -8.2     492.180 /
     TROE / 0.0    1350.0     1.0  7834.0 /

No comment in the file gives a source for this line.

**The evaluation.** Two editions have these numbers. The first is Baulch et al. (1994), Supplement I, J. Phys. Chem. Ref. Data
23, 847: Table 2 (p. 868) and the preferred values of the data sheet (p. 909). The second is Baulch et al. (2005), J. Phys.
Chem. Ref. Data 34, 757, Table 4.3 (p. 800), row CH4(+M) -> CH3+H(+M). The units are 1/s for k_inf and cm3 molecule-1 s-1
for k0. We checked 2005 on the page image. We read 1994 only in the text layer, which garbles some symbols, not on an image.

    k0(Ar) = 7.8e23 T^-8.2 exp(-59200/T)          1700-5000 K   +-0.3 in log k
    k_inf  = 2.4e16 exp(-52800/T)                 1000-3000 K   +-0.3 (2005), +-0.5 (1994)
    Fc(Ar) = exp(-T/1350) + exp(-7834/T)          1000-5000 K   +-0.1 in Fc (1994)

Both editions have a second k0(Ar), 7.5e-7 exp(-45700/T) for 1000-1700 K. The numbers in the file are those for 1700-5000 K, and they are for argon.
So the three fits are recommended together only on 1700-3000 K.
In the text layer, Table 2 of 1994 has 7830 in Fc; its data sheet has 7834, like the file.

**The conversion**, with N_A = 6.02214e23 1/mol and R = 8.31446 J/(mol K):

| number in the file | from the evaluation | result | printed |
|---|---|---|---|
| A of LOW | 7.8e23 x N_A | 4.697e47 | 4.698E+47 |
| exponent of LOW | as is | -8.2 | -8.2 |
| E of LOW | 59200 x R | 492.2 kJ/mol | 492.180 |
| TROE | as is (first parameter 0, so Fc = exp(-T/1350) + exp(-7834/T)) | 1350, 7834 | 1350.0, 7834.0 |
| E of the high-pressure limit | 52800 x R | 439.0 kJ/mol | 439.000 |
| **A of the high-pressure limit** | **2.4e16 as is** | **2.4e16 1/s** | **1.445E+40** |
| the same, times N_A | 2.4e16 x N_A | 1.4453e40 | 1.445E+40 |

k0 is per molecule and needs the factor N_A to become cm3 mol-1 s-1. k_inf is a first-order constant in 1/s. It contains no
amount of substance, so the change from molecules to moles leaves it as it is. The A printed agrees in all four digits with
k_inf multiplied by N_A as well.

**Why we think this is more than two similar numbers.**
- Seven numbers of the three lines agree with one set of recommended values, six of them as they should be and the seventh
  with, to the four digits printed, the factor used for its neighbour. Another k_inf in the literature does not fit: 2.46e16, which the data sheet
  of 2005 (p. 962) lists for Cobos and Troe (1992) and for "CEC, 1992; 1994", would give 1.481e40.
- Two other decompositions in the same file agree with Table 4.3 of 2005, and their k_inf have no factor N_A:

| line of the file | k_inf in Table 4.3 | printed | k0(N2) in Table 4.3, x N_A / 0.40 | LOW printed |
|---|---|---|---|---|
| 541, CH2OH(+M)=CH2O+H(+M) | 2.8e14 T^-0.73 exp(-16515/T) | 2.800E+14 -0.730 137.306 | 1e10 T^-5.39: 1.506e34 | 1.500E+34 -5.39 |
| 586, CH3O(+M)=CH2O+H(+M) | 6.8e13 exp(-13170/T) | 6.800E+13 0.000 109.490 | 31 T^-3.0: 4.667e25 | 4.660E+25 -3.0 |

  0.40 is the efficiency of N2 in the file. In line 611 the k0 is that for Ar, without a division by the efficiency of Ar
  (0.35). The TROE lines agree less well. That of 541 prints 67.2 where the table has 67.6; its other numbers agree. That
  of 586, a constant 0.45, is not the Fc of the table, 0.97 - T/1950.

**1994 or 2005?** Line 611 cannot tell them apart. Its two neighbours fit 1994 worse, as far as the text layer shows:
- CH3O(+M): 1994 (pp. 868 and 997) recommends only k0 = 9.0e-11 exp(-6790/T) cm3 molecule-1 s-1 for 300-1700 K. That is not
  the T^-3.0 of the file, and we found no k_inf and no Fc. So 1994 does not explain the 0.45 either.
- CH2OH(+M): we found no decomposition of CH2OH in the 1994 text, so 1994 does not explain the 67.2.

Inferred: lines 541 and 586 go back to the 2005 edition or to something with the same numbers, so line 611 may too. The likely
cause does not depend on it: both editions recommend 2.4e16 1/s, and the factor agrees with N_A to the four digits printed.

What is *not* established: neither the file nor a paper that we read says that line 611 was taken from either edition. The
manuscript of the 2012 paper refers for the base mechanism to a dissertation that we did not read (below).

The earlier evaluation, Baulch et al. (1992), J. Phys. Chem. Ref. Data 21, 411, p. 674, has the same k_inf = 2.4e16
exp(-52800/T) 1/s for 1000-3000 K, there with +-0.5, but another k0(Ar), 1.2e-6 exp(-47000/T), and another Fc. So
the LOW and TROE lines rule out the 1992 paper as the source of all three lines.

An earlier version of this note left open which k_inf the 1994 supplement prints, because the data sheet of 2005 (p. 962) lists
2.46e16 for "CEC, 1992; 1994". The supplement recommends 2.4e16, in its table and in its data sheet. That agrees with p. 963
of 2005, where the values "remain unchanged from our previous evaluation". The 1994 data sheet has 2.46e16 only in its list of
earlier work (p. 908); from the order of the entries we take it to be the value of Cobos and Troe (1992).

**k_inf of the dissociation, 1/s.** At 500 K the evaluation is used outside its range (1000-3000 K).

| T/K | as printed | Baulch et al. | ratio |
|---|---|---|---|
| 500 | 1.99e-6 | 3.30e-30 | 6.03e23 |
| 1000 | 1.70e17 | 2.81e-7 | 6.02e23 |
| 1500 | 7.46e24 | 12.4 | 6.02e23 |
| 2000 | 4.95e28 | 8.22e4 | 6.02e23 |

**Other files.** The three links to the 2012 mechanism on the DLR pages give the same bytes. Two later mechanisms of the group
print the reaction in the other direction, with energies in K:
- DLR Concise v1 (2021), line 2348: `CH3+H(+M)=CH4(+M) 1.270E+16 -0.63 192.46 ! [k29,GRI3]`; its reference k29 is
  AramcoMech 1.3.
- DLR Concise v2 (2024), line 9208: the same three numbers.

So the later versions have another number and name another source for it. Why it was changed they do not say. The recombination
limits in our other files are of the same size (k at 1000 K in cm3 mol-1 s-1):

| file | printed (cal/mol; DLR in K) | k(1000 K) |
|---|---|---|
| CRECK, AramcoMech 3.0, JetSurF 2.0 | 1.27e16 -0.63 383 | 1.35e14 |
| DLR Concise v1, v2 | 1.27e16 -0.63 192.46 K | 1.35e14 |
| GRI-Mech 3.0 | 13.90e15 -0.534 536 | 2.65e14 |
| San Diego | 1.351e14 0.091 87.721 | 2.42e14 |
| FFCM-1 | 1.801e14 0 0 | 1.80e14 |
| LLNL n-heptane, iso-octane | 1.27e16 -0.6 383 | 1.66e14 |
| value of the study in comment (l) of Baulch et al. (pp. 961-962), which has the same k_inf | 3.5e-10 cm3 molecule-1 s-1 | 2.1e14 |

**What-if.** With `2.400E+16` in line 611, `chemcert collision` on 500-2000 K gives at most 0.60 times the limit for the
reverse (at 500 K; at least 0.593), and VERIFIED for F = 1. As printed it is 3.57e23. The other findings for this file stay.

**What it does to k (our estimate, floating point, not certified).** The effective rate from the three lines, with
[M] = p/(RT) and efficiency 1, is at most the low-pressure rate times the broadening factor. As printed it follows the
low-pressure line at every pressure of the table, because k0 [M] is far below the printed k_inf there. With 2.4e16 it falls off. Ratio of the two:

| p | 1000 K | 1500 K | 2000 K |
|---|---|---|---|
| 1 atm | 1.6 | 1.6 | 1.6 |
| 10 atm | 4.0 | 2.7 | 2.3 |
| 100 atm | 17 | 8.4 | 5.0 |

We did not compute a flame or an ignition delay.

## 2. CRECK 2003, line 24180: OH+C18H10

**The file** (`CRECK_2003_TOT_HT.CKI`, sha256 `7671a248...`; cal/mol, mol, cm3, s). n = 2 in all these lines:

| aromatic | H atoms | H + aromatic (E = 10480.03) | OH + aromatic (E = 2267.44) |
|---|---|---|---|
| C12H8 | 8 | 3.8510e+07 (24166) | 6.3900e+06 (24168) |
| C14H10 | 10 | 4.8130e+07 (24170) | 7.9880e+06 (24172) |
| C16H10 | 10 | 6.7390e+07 (24174) | 1.1180e+07 (24176) |
| C18H10 | 10 | 8.4000e+07 (24178) | **4.2000e+10** (24180) |

**Versions.** The public repository of the group, github.com/CRECKMODELING/Kinetic-Mechanisms, starts on 2023-11-06 (commit
7f7393f); we read it up to 640d5b4 (2026-06-17). There the line is in 13 files: 11 gas-phase mechanisms, `CVICVD_2210.cki`
and the biomass file `Solid_Gas/BIO.gas`. It has 4.2000e+10 in each, and no commit changes it. We found no older version on
the group's page, which now links to this repository. A soot version of 2003 in the public repository steineman/SkelKIN
(`CRECK_2003_TOT_HT_SOOT_pyro_COMSOL.CKI.txt`, sha256 `1f7d3813...`) has been cut down for pyrolysis. It has
`H+C18H10=>H2+C18H9 8.4000e+07`, as above, and no line with OH.

**What the file itself shows.** C16H10 and C18H10 each lose an H atom to the same 44 attacking species. For 42 of them the
two lines have identical numbers. Only H and OH differ. For H the A of C18H10 is 1.25 times that of C16H10,
for OH it is 3757 times. So the OH line is unusual next to the other lines of C18H10 as well as next to the other aromatics.
This supports the guess that something differs in this line. It does not show what: another exponent of ten, an A that
belongs to another n, and an intended value all remain open. 4.2000e+10 is not 1.1180e+07 times a power of ten.

**Papers.** We searched two open papers of the group on PAH for this rate and found no value for OH+C18H10: the one with
PII S1540748918302876, whose mechanism is in a supplement that we did not have, and `PAH_CAF.pdf` (links below). Both were
searched by keyword, not read in full.

**What-if.** With the A of C16H10, 1.1180e+07, taken from the pattern in the file and *not* from a source, the ratio at
2000 K is 0.038 instead of 143.

## 3. CRECK 2003, line 7410: CHOCH2CHO = HCO+CH2CHO

**The file:** line 7410, `CHOCH2CHO=HCO+CH2CHO 1.0000e+16 0.000 78000.00`; line 7412, `CHOCH2CHO=HCO+CH3CO`, the same three
numbers. No comment.

**Versions.** Both lines are in 17 files of the repository (15 gas-phase mechanisms, `CVICVD_2210.cki`, `BIO.gas`), with these
numbers in each, and no commit changes them.

**Source.** We found none in what we read. Identical round numbers for two channels look like an estimate by class. That is
our conjecture. From the cards, dH(500 K) = 91.1 kcal/mol for 7410 and 85.4 for 7412, while E is 78 for both: 13 and 7 kcal/mol below.
The size of the ratio (397) depends on A, on E and on the cards of all three species together, their entropies included,
and we cannot say which of them the authors would change. We made no what-if, because we have no other number.

## 4. CRECK 2003, thermo card of CH3OCHO

**The file** (`CRECK_2003_TOT_HT.CKT`, line 239, 300-3500 K, Tmid 700 K). The low-temperature coefficients are

    a1 = 2.12034974e-07   a2 = -1.31715123e-09   a3 = 2.87530013e-12   a4 = 2.88411189e-08   a5 = -1.66481344e-11

The first three contribute nothing visible to cp, which is then a4 T^3 + a5 T^4. A nonlinear molecule has at least cp/R = 4
from translation, rotation and the pV term, if its rotation is classical, which is a good approximation for this molecule at 300 K and above. The last row is another card of the same group, see below.

| T/K | 300 | 400 | 500 | 600 | 700 | 1000 | 1500 | 2000 | 3000 |
|---|---|---|---|---|---|---|---|---|---|
| CRECK | 0.64 | 1.42 | 2.56 | 4.07 | 5.90 | 12.4 | 21.6 | 24.2 | 16.4 |
| AramcoMech 3.0 | 7.77 | 9.43 | 11.0 | 12.5 | 13.8 | 16.6 | 18.8 | 19.8 | 20.5 |
| CRECK, plastics files | 7.54 | 9.03 | 10.6 | 12.0 | 13.1 | 15.7 | 18.1 | 19.4 | 20.5 |

The high-temperature branch differs as well: it has a maximum near 2000 K, and 24.2 is above the harmonic limit
of 4 + 18 = 22 for eight atoms. The two CRECK branches agree with each other at 700 K (5.895). At 298 K, just below the range of the card (300 K), so extrapolated, the CRECK card gives
dHf = -332.2 kJ/mol and S = 340.3 J/(mol K), the AramcoMech card -358.5 and 289.1.

**Versions.** The repository (640d5b4) has CH3OCHO cards of three kinds.

1. The card above, 300-3500 K: in 17 gas-phase files and `CVICVD_2210.CKT` with the same a1, and with slightly different
   digits in `CH4-H2S_141_2224/therm.CKT` (a1 = 2.12906508e-07) and in the biomass files `Solid_Gas/BIO.CKT` and
   `Solid_only/BIO.CKT` (a1 = 3.04007016e-07, a2 = -1.95406361e-09, a3 = 4.40443198e-12).
2. The same curve with a1, a2 and a3 printed as `.000000000E+00`, 300-4000 K: `COAL_2003.tdc` line 452, `PVC.tdc` line 646
   and line 254 of the two files `Char2101.tdc`. There a4 = .288411216E-07 and a5 = -.166481354E-10.
3. A different card, 200-6000 K, Tmid 1000 K. The 14 files for the plastics PE, PP, PS and PET have it as their only active
   card, with the comment `!test MP da Glarborg, Goos, Burcat, Ruscic` (for example `PET_multistep/PET.tdc`, line 516):

        6.33360880E+00 1.34851485E-02-4.84305805E-06 7.81719241E-10-4.67917447E-14    2
       -4.61313237E+04-6.91542601E+00 5.96757028E+00-9.38085425E-03 7.07648417E-05    3
       -8.29932227E-08 3.13522917E-11-4.48709982E+04 7.50341113E-01-4.30327223E+04    4

   The coal, PVC and char files have the same cp in a second card, marked `T 6/08C`, with another a6. At 298 K the first gives
   dHf = -357.8 kJ/mol, the second -363.6, and both S = 286.3 J/(mol K).

So the group has another card for this name, close to that of AramcoMech, and uses it in its plastics files; the gas-phase files
at the same commit still print the first. The comment names no publication in full and gives no reason for the change.

Inferred: the head of the CRECK thermo file says that its cards were fitted to those of an older file, `TOT2003.THERM`. The
cards of kind 2 look like such an older form. Then a1 to a3 were zero before the fit, and the tiny values are what the fit left.
This would explain the size of the three numbers, but not why they were zero.

**Source.** The card names none and we found none. The AramcoMech card has the comment `REF: DAMES, CNF, 2016`.

**What-if.** With the plastics card in place of line 239 and the three after it, `chemcert collision` on 500-2000 K gives the
same counts and the same 40 largest ratios as with the published file. So with this replacement and on this range our findings on collision rates
do not depend on this card.

## 5. For which temperatures were four PLOG lines fitted?

The survey inferred that some PLOG rates exceed the limit because fits for low pressure are used below the temperatures they
were made for. To test that, we looked for the papers behind four of these lines. The files have no comment at these lines. We
searched for the reactions and read public abstracts, article previews and one open manuscript. **We established the source of
none of the four, and we could compare no numbers.** "T of the excess" is the temperature of the largest ratio that the search found on 500-2000 K,
then on 300-2500 K; "-" means no finding above F = 10 there.

| line | T of the excess | source | numbers | range stated for the fit | is T inside? |
|---|---|---|---|---|---|
| AramcoMech 4741, `C4H71-3+HO2=C4H71-3OOH` | -; 300 K, 0.01 atm | not found | - | not found | unknown |
| AramcoMech 4696, `C4H71-3+HO2=C4H72-1OOH` | -; 300 K, 0.01 atm | not found | - | not found | unknown |
| AramcoMech 2029, `C3H6OOH1-2=HO2+C3H6` | -; 2500 K, 0.1 atm (reverse) | candidate: Goldsmith et al. (2012) | not seen | none in the abstract | unknown |
| CRECK 19885, `O2+CH3C6H4=>O2C6H4CH3` | 500 K, 0.1 atm; 300 K, 0.01 atm | candidate: da Silva et al. (2007) | not seen | 800-2400 K, 1e-4 to 1e3 atm (abstract) | no, if this is the source |

- **Lines 4741 and 4696.** The public page of the AramcoMech 3.0 paper, Zhou et al. (2018), refers for the butenes to
  earlier papers of the group. The public pages of those give no range for these two rates. The two lines are not copies of the
  allyl rates in the same file: C3H5-A+HO2 and IC4H7+HO2 share one set of numbers at five pressures, and 4741 and 4696 have
  other numbers at eight. So a range for allyl + HO2, which Goldsmith et al. (2011) treat, would not settle these lines.
- **Line 2029.** Goldsmith et al. (2012) treat the low-temperature oxidation of propane. We read only the abstract. The excess
  is at the high end of our range, so the guess about low temperatures does not concern this line.
- **Line 19885.** Da Silva et al. (2007) treat 2-methylphenyl + O2 with a master equation. The page of the paper says that its
  supplement has rate parameters at several pressures; we did not see them. If the numbers are from there, 500 K and 300 K
  are both below the 800 K of the abstract. That would support the guess. It does not establish it, because we have not
  matched the numbers.

So the guess is neither confirmed nor contradicted. We found no stated range that contains the temperature of an excess, but we
found only one range at all.

## Read and not read

Read, as far as stated above:
- Baulch et al. (2005), https://srd.nist.gov/jpcrdreprint/1.1748524.pdf, sha256 `8e536d01...`: pp. 800, 961, 962 and
  963 as images.
- Baulch et al. (1992), https://srd.nist.gov/jpcrdreprint/1.555908.pdf, sha256 `2bc35ea4...`: pp. 673 and 674 as images.
- Baulch et al. (1994), https://srd.nist.gov/jpcrdreprint/1.555953.pdf: pp. 868, 907-910 and 997 in the text layer, and a
  search of the whole text. No page image: we could not save the PDF, so we have no sha256 of it. The extracted text has
  sha256 `90b954ce...`.
- Author manuscript of the 2012 paper of the DLR group, https://elib.dlr.de/76454/1/Prabasena_Katrhotia2012apb561_manuscript.pdf,
  sha256 `85b4c726...`. It prints no rate for this reaction and gives the dissertation as the documentation of the base mechanism.
- Dissertations by Muharam and by Quiceno (Heidelberg; copies at www.itcp.kit.edu), searched as text. Quiceno prints a list of
  efficiencies (H2 1.0, H2O 6.5, O2 0.4, Ar 0.35, N2 0.4, CO 0.75, CO2 1.5, CH4 0.66) for this reaction (p. 57) that is the one
  in the DLR file, but the rates are on a CD that is not in the PDF. We found no rate for this reaction in either.
- Two papers of the CRECK group on PAH, searched by keyword:
  https://re.public.polimi.it/retrieve/e0c31c0c-bb8a-4599-e053-1705fe0aef77/1-s2.0-S1540748918302876-main.pdf, sha256
  `1ac56589...`, and https://re.public.polimi.it/bitstream/11311/1202688/4/PAH_CAF.pdf, sha256 `dd042ddd...`.
- The CRECK repository, commits 7f7393f to 640d5b4, searched for the reactions and the card above.
- DLR Concise v1, sha256 `4bc20578...`, and v2, sha256 `f2fee7c7...`, from the mechanism pages of the DLR Institute of Combustion
  Technology.
- For section 5, only abstracts or public article pages, without a sha256 because we saved no file:
  - da Silva, Chen and Bozzelli (2007), J. Phys. Chem. A 111, 8663, https://doi.org/10.1021/jp068640x; abstract at
    https://digitalcommons.njit.edu/fac_pubs/13321.
  - Goldsmith, Green and Klippenstein (2012), J. Phys. Chem. A 116, 3325, https://doi.org/10.1021/jp210722w.
  - Goldsmith, Klippenstein and Green (2011), Proc. Combust. Inst. 33, 273 (allyl + HO2).
  - Zhou et al. (2018), Combust. Flame 197, 423, https://doi.org/10.1016/j.combustflame.2018.08.006 (AramcoMech 3.0).
  - Li et al. (2017) on 2-butene, https://doi.org/10.1016/j.proci.2016.05.052, and on 1-butene,
    https://www.sciencedirect.com/science/article/pii/S0010218017301153.
- Welz et al. (2015), manuscript on propane oxidation, https://www.osti.gov/pages/servlets/purl/1235294, sha256 of the
  extracted text `a077c555...`: searched by keyword; we saw no PLOG table and no fitted range.

Not read:
- T. Kathrotia, "Reaction Kinetics Modeling of OH*, CH*, and C2* Chemiluminescence", PhD thesis, Heidelberg. It documents the
  base mechanism and is the first place to look for item 1. The archive answers automated requests with a bot check, which we
  did not try to get around.
- C. Hegheş, dissertation, Heidelberg 2006: only its catalogue record.
- The full texts and supplements of the papers for section 5. The first to look at are the supplements of da Silva et al.
  (2007), for line 19885, and of Goldsmith et al. (2012), for line 2029. The public copy of the latter refused our request.
- The published version of the 2012 paper; Cobos and Troe (1990, the study in comment (l), and 1992), quoted here from the
  data sheet.
- DLR SynNG (2020): downloaded, archive not opened.
- The supplement of the PAH paper above, and Ranzi et al. (2012, 2014), so we do not know what they print for items 2 to 4.
- The NIST Chemical Kinetics Database.
- The public collection jiweiqi/CollectionOfMechanisms: only its list of files. By name it holds one CRECK mechanism, for NH3.

## Reproduce the what-ifs

Change the one number (for item 4 the four lines of the card) in a copy outside the repository, and then:

    uv run --locked python -m chemcert collision COPY cache/DLR_Kathrotia2012_c1-c4.txt cache/DLR_Kathrotia2012_c1-c4.txt \
        --range 500 2000 --factor 1/2 1 2
    uv run --locked python -m chemcert collision COPY cache/CRECK_2003_TOT_HT.CKT cache/CRECK_2003_TOT_HT.TRC \
        --range 500 2000 --factor 1/100 1
    uv run --locked python -m chemcert collision cache/CRECK_2003_TOT_HT.CKI COPY cache/CRECK_2003_TOT_HT.TRC \
        --range 500 2000 --factor 1/100 1/10 1/2 1 2 10 --top 40
