# All rows

Written by `compare.py` from `results.json` and `intervals.json`; do not edit.
The errors are proven for the printed numbers, rounded outwards. The columns marked [float] are estimates.

## Summary

V = VERIFIED, R = REFUTED, U = UNKNOWN, – = failed.

| | method | cc-pV D T Q 5 | aug-cc-pV D T Q 5 | error in the largest basis (mHa) | basis limit − middle (mHa) [float] |
|---|---|---|---|---|---|
| He | HF | R R R R | R R R R | [42.097, 42.133] | +42.07 |
| He | MP2 | R R R R | R R R R | [5.562, 5.599] | +4.68 |
| He | FCI | R R V V | R R V V | [0.523, 0.560] | -0.10 |
| He | SVWN5 | R R R R | R R R R | [68.938, 68.974] | +68.92 |
| He | PBE | R R R R | R R R R | [10.841, 10.877] | +10.82 |
| He | BLYP | R R R R | R R R R | [-3.289, -3.253] | -3.31 |
| He | B3LYP | R R R R | R R R R | [-11.442, -11.405] | -11.47 |
| He | PBE0 | R R R R | R R R R | [8.596, 8.633] | +8.57 |
| He | r2SCAN | R V V V | R V V V | [-1.180, -1.143] | -1.21 |
| Li+ | HF | R R R R | R R R – | [43.528, 43.551] | +43.54 |
| Li+ | MP2 | R R R R | R R R – | [29.588, 29.612] | +27.41 |
| Li+ | FCI | R R R R | R R R – | [27.339, 27.362] | +25.05 |
| Li+ | SVWN5 | R R R R | R R R – | [137.518, 137.541] | +137.52 |
| Li+ | PBE | R R R R | R R R – | [23.960, 23.983] | +23.80 |
| Li+ | BLYP | R R V V | R R V – | [1.542, 1.565] | +0.86 |
| Li+ | B3LYP | R R R R | R R R – | [-5.605, -5.582] | -5.69 |
| Li+ | PBE0 | R R R R | R R R – | [17.824, 17.847] | +17.81 |
| Li+ | r2SCAN | V V V R | V V V – | [-1.403, -1.380] | -1.40 |
| H2 | HF | R R R R | R R R R | [40.864, 40.907] | +40.82 |
| H2 | MP2 | R R R R | R R R R | [7.124, 7.166] | +6.57 |
| H2 | FCI | R R V V | R R V V | [0.223, 0.266] | -0.08 |
| H2 | SVWN5 | R R R R | R R R R | [37.011, 37.054] | +36.98 |
| H2 | PBE | R R R R | R R R R | [7.801, 7.844] | +7.76 |
| H2 | BLYP | R R R R | R R R R | [4.184, 4.227] | +4.15 |
| H2 | B3LYP | V R R R | V R R R | [-6.214, -6.171] | -6.25 |
| H2 | PBE0 | R R R R | R R R R | [5.432, 5.475] | +5.39 |
| H2 | r2SCAN | R R R R | R R R R | [2.579, 2.621] | +2.54 |
| D | HF | R R R R | R R R R | [-40.897, -40.854] | -40.87 |
| D | MP2 | R R R R | R R R R | [-7.156, -7.113] | -6.61 |
| D | FCI | R R V V | R V V V | [-0.255, -0.213] | +0.03 |
| D | SVWN5 | R R R R | V R R R | [5.616, 5.658] | +5.64 |
| D | PBE | R R R R | R R R R | [-7.813, -7.770] | -7.80 |
| D | BLYP | R V V V | R V V V | [-0.043, 0.000] | -0.01 |
| D | B3LYP | R V V V | R V V V | [1.296, 1.339] | +1.33 |
| D | PBE0 | R R R R | R R R R | [-8.110, -8.067] | -8.09 |
| D | r2SCAN | R R R R | R R R R | [-2.956, -2.913] | -2.93 |

## H

| method | basis | printed energy (Ha) | error (mHa) | within 1.6 mHa | basis limit − middle of interval (mHa) [float] |
|---|---|---|---|---|---|
| HF | cc-pVDZ | -0.499278403 | [0.721, 0.722] | VERIFIED |  |
| HF | cc-pVTZ | -0.499809811 | [0.190, 0.191] | VERIFIED |  |
| HF | cc-pVQZ | -0.499945569 | [0.054, 0.055] | VERIFIED |  |
| HF | cc-pV5Z | -0.499994535 | [0.005, 0.006] | VERIFIED | -0.02 |
| HF | aug-cc-pVDZ | -0.499334315 | [0.665, 0.666] | VERIFIED |  |
| HF | aug-cc-pVTZ | -0.499821176 | [0.178, 0.179] | VERIFIED |  |
| HF | aug-cc-pVQZ | -0.499948321 | [0.051, 0.052] | VERIFIED |  |
| HF | aug-cc-pV5Z | -0.499994785 | [0.005, 0.006] | VERIFIED | -0.02 |
| MP2 | cc-pVDZ | -0.499278403 | [0.721, 0.722] | VERIFIED |  |
| MP2 | cc-pVTZ | -0.499809811 | [0.190, 0.191] | VERIFIED |  |
| MP2 | cc-pVQZ | -0.499945569 | [0.054, 0.055] | VERIFIED |  |
| MP2 | cc-pV5Z | -0.499994535 | [0.005, 0.006] | VERIFIED | -0.02 |
| MP2 | aug-cc-pVDZ | -0.499334315 | [0.665, 0.666] | VERIFIED |  |
| MP2 | aug-cc-pVTZ | -0.499821176 | [0.178, 0.179] | VERIFIED |  |
| MP2 | aug-cc-pVQZ | -0.499948321 | [0.051, 0.052] | VERIFIED |  |
| MP2 | aug-cc-pV5Z | -0.499994785 | [0.005, 0.006] | VERIFIED | -0.02 |
| FCI | cc-pVDZ | -0.499278403 | [0.721, 0.722] | VERIFIED |  |
| FCI | cc-pVTZ | -0.499809811 | [0.190, 0.191] | VERIFIED |  |
| FCI | cc-pVQZ | -0.499945569 | [0.054, 0.055] | VERIFIED |  |
| FCI | cc-pV5Z | -0.499994535 | [0.005, 0.006] | VERIFIED | -0.02 |
| FCI | aug-cc-pVDZ | -0.499334315 | [0.665, 0.666] | VERIFIED |  |
| FCI | aug-cc-pVTZ | -0.499821176 | [0.178, 0.179] | VERIFIED |  |
| FCI | aug-cc-pVQZ | -0.499948321 | [0.051, 0.052] | VERIFIED |  |
| FCI | aug-cc-pV5Z | -0.499994785 | [0.005, 0.006] | VERIFIED | -0.02 |
| SVWN5 | cc-pVDZ | -0.477466856 | [22.533, 22.534] | REFUTED |  |
| SVWN5 | cc-pVTZ | -0.478347509 | [21.652, 21.653] | REFUTED |  |
| SVWN5 | cc-pVQZ | -0.478552553 | [21.447, 21.448] | REFUTED |  |
| SVWN5 | cc-pV5Z | -0.478647916 | [21.352, 21.353] | REFUTED | +21.27 |
| SVWN5 | aug-cc-pVDZ | -0.478009988 | [21.990, 21.991] | REFUTED |  |
| SVWN5 | aug-cc-pVTZ | -0.478507531 | [21.492, 21.493] | REFUTED |  |
| SVWN5 | aug-cc-pVQZ | -0.478623814 | [21.376, 21.377] | REFUTED |  |
| SVWN5 | aug-cc-pV5Z | -0.478665385 | [21.334, 21.335] | REFUTED | +21.31 |
| PBE | cc-pVDZ | -0.498628118 | [1.371, 1.372] | VERIFIED |  |
| PBE | cc-pVTZ | -0.499619348 | [0.380, 0.381] | VERIFIED |  |
| PBE | cc-pVQZ | -0.499854838 | [0.145, 0.146] | VERIFIED |  |
| PBE | cc-pV5Z | -0.499971639 | [0.028, 0.029] | VERIFIED | -0.09 |
| PBE | aug-cc-pVDZ | -0.499224421 | [0.775, 0.776] | VERIFIED |  |
| PBE | aug-cc-pVTZ | -0.499804401 | [0.195, 0.196] | VERIFIED |  |
| PBE | aug-cc-pVQZ | -0.499934113 | [0.065, 0.066] | VERIFIED |  |
| PBE | aug-cc-pV5Z | -0.499984805 | [0.015, 0.016] | VERIFIED | -0.02 |
| BLYP | cc-pVDZ | -0.496403255 | [3.596, 3.597] | REFUTED |  |
| BLYP | cc-pVTZ | -0.497555421 | [2.444, 2.445] | REFUTED |  |
| BLYP | cc-pVQZ | -0.497780637 | [2.219, 2.220] | REFUTED |  |
| BLYP | cc-pV5Z | -0.497888664 | [2.111, 2.112] | REFUTED | +2.01 |
| BLYP | aug-cc-pVDZ | -0.497006563 | [2.993, 2.994] | REFUTED |  |
| BLYP | aug-cc-pVTZ | -0.497721796 | [2.278, 2.279] | REFUTED |  |
| BLYP | aug-cc-pVQZ | -0.497860134 | [2.139, 2.140] | REFUTED |  |
| BLYP | aug-cc-pV5Z | -0.497908016 | [2.091, 2.092] | REFUTED | +2.07 |
| B3LYP | cc-pVDZ | -0.501257937 | [-1.258, -1.257] | VERIFIED |  |
| B3LYP | cc-pVTZ | -0.502156339 | [-2.157, -2.156] | REFUTED |  |
| B3LYP | cc-pVQZ | -0.502346047 | [-2.347, -2.346] | REFUTED |  |
| B3LYP | cc-pV5Z | -0.502427915 | [-2.428, -2.427] | REFUTED | -2.49 |
| B3LYP | aug-cc-pVDZ | -0.501657291 | [-1.658, -1.657] | REFUTED |  |
| B3LYP | aug-cc-pVTZ | -0.502259676 | [-2.260, -2.259] | REFUTED |  |
| B3LYP | aug-cc-pVQZ | -0.502391544 | [-2.392, -2.391] | REFUTED |  |
| B3LYP | aug-cc-pV5Z | -0.502437662 | [-2.438, -2.437] | REFUTED | -2.46 |
| PBE0 | cc-pVDZ | -0.500289864 | [-0.290, -0.289] | VERIFIED |  |
| PBE0 | cc-pVTZ | -0.501038466 | [-1.039, -1.038] | VERIFIED |  |
| PBE0 | cc-pVQZ | -0.501227669 | [-1.228, -1.227] | VERIFIED |  |
| PBE0 | cc-pV5Z | -0.501311348 | [-1.312, -1.311] | VERIFIED | -1.38 |
| PBE0 | aug-cc-pVDZ | -0.500651196 | [-0.652, -0.651] | VERIFIED |  |
| PBE0 | aug-cc-pVTZ | -0.501146392 | [-1.147, -1.146] | VERIFIED |  |
| PBE0 | aug-cc-pVQZ | -0.501270211 | [-1.271, -1.270] | VERIFIED |  |
| PBE0 | aug-cc-pV5Z | -0.501317198 | [-1.318, -1.317] | VERIFIED | -1.35 |
| r2SCAN | cc-pVDZ | -0.499208461 | [0.791, 0.792] | VERIFIED |  |
| r2SCAN | cc-pVTZ | -0.499927969 | [0.072, 0.073] | VERIFIED |  |
| r2SCAN | cc-pVQZ | -0.500092723 | [-0.093, -0.092] | VERIFIED |  |
| r2SCAN | cc-pV5Z | -0.500160120 | [-0.161, -0.160] | VERIFIED | -0.21 |
| r2SCAN | aug-cc-pVDZ | -0.499470647 | [0.529, 0.530] | VERIFIED |  |
| r2SCAN | aug-cc-pVTZ | -0.499997654 | [0.002, 0.003] | VERIFIED |  |
| r2SCAN | aug-cc-pVQZ | -0.500121741 | [-0.122, -0.121] | VERIFIED |  |
| r2SCAN | aug-cc-pV5Z | -0.500167353 | [-0.168, -0.167] | VERIFIED | -0.19 |

## He

| method | basis | printed energy (Ha) | error (mHa) | within 1.6 mHa | basis limit − middle of interval (mHa) [float] |
|---|---|---|---|---|---|
| HF | cc-pVDZ | -2.855160477 | [48.563, 48.600] | REFUTED |  |
| HF | cc-pVTZ | -2.861153345 | [42.570, 42.607] | REFUTED |  |
| HF | cc-pVQZ | -2.861514227 | [42.209, 42.246] | REFUTED |  |
| HF | cc-pV5Z | -2.861624835 | [42.099, 42.135] | REFUTED | +42.07 |
| HF | aug-cc-pVDZ | -2.855704668 | [48.019, 48.055] | REFUTED |  |
| HF | aug-cc-pVTZ | -2.861183426 | [42.540, 42.577] | REFUTED |  |
| HF | aug-cc-pVQZ | -2.861521996 | [42.202, 42.238] | REFUTED |  |
| HF | aug-cc-pV5Z | -2.861626929 | [42.097, 42.133] | REFUTED | +42.07 |
| MP2 | cc-pVDZ | -2.880988817 | [22.735, 22.771] | REFUTED |  |
| MP2 | cc-pVTZ | -2.894290907 | [9.433, 9.469] | REFUTED |  |
| MP2 | cc-pVQZ | -2.896992231 | [6.731, 6.768] | REFUTED |  |
| MP2 | cc-pV5Z | -2.898031347 | [5.692, 5.729] | REFUTED | +4.69 |
| MP2 | aug-cc-pVDZ | -2.882667179 | [21.056, 21.093] | REFUTED |  |
| MP2 | aug-cc-pVTZ | -2.894804241 | [8.919, 8.956] | REFUTED |  |
| MP2 | aug-cc-pVQZ | -2.897246125 | [6.477, 6.514] | REFUTED |  |
| MP2 | aug-cc-pV5Z | -2.898161154 | [5.562, 5.599] | REFUTED | +4.68 |
| FCI | cc-pVDZ | -2.887594831 | [16.129, 16.165] | REFUTED |  |
| FCI | cc-pVTZ | -2.900232169 | [3.491, 3.528] | REFUTED |  |
| FCI | cc-pVQZ | -2.902410878 | [1.313, 1.349] | VERIFIED |  |
| FCI | cc-pV5Z | -2.903151884 | [0.572, 0.608] | VERIFIED | -0.12 |
| FCI | aug-cc-pVDZ | -2.889548485 | [14.175, 14.212] | REFUTED |  |
| FCI | aug-cc-pVTZ | -2.900597923 | [3.126, 3.162] | REFUTED |  |
| FCI | aug-cc-pVQZ | -2.902533599 | [1.190, 1.226] | VERIFIED |  |
| FCI | aug-cc-pV5Z | -2.903200530 | [0.523, 0.560] | VERIFIED | -0.10 |
| SVWN5 | cc-pVDZ | -2.826706554 | [77.017, 77.054] | REFUTED |  |
| SVWN5 | cc-pVTZ | -2.834078797 | [69.645, 69.681] | REFUTED |  |
| SVWN5 | cc-pVQZ | -2.834564743 | [69.159, 69.195] | REFUTED |  |
| SVWN5 | cc-pV5Z | -2.834727603 | [68.996, 69.032] | REFUTED | +68.93 |
| SVWN5 | aug-cc-pVDZ | -2.829151623 | [74.572, 74.608] | REFUTED |  |
| SVWN5 | aug-cc-pVTZ | -2.834348909 | [69.375, 69.411] | REFUTED |  |
| SVWN5 | aug-cc-pVQZ | -2.834689123 | [69.034, 69.071] | REFUTED |  |
| SVWN5 | aug-cc-pV5Z | -2.834785919 | [68.938, 68.974] | REFUTED | +68.92 |
| PBE | cc-pVDZ | -2.884462949 | [19.261, 19.297] | REFUTED |  |
| PBE | cc-pVTZ | -2.892135903 | [11.588, 11.624] | REFUTED |  |
| PBE | cc-pVQZ | -2.892650317 | [11.073, 11.110] | REFUTED |  |
| PBE | cc-pV5Z | -2.892829462 | [10.894, 10.931] | REFUTED | +10.82 |
| PBE | aug-cc-pVDZ | -2.886955971 | [16.768, 16.804] | REFUTED |  |
| PBE | aug-cc-pVTZ | -2.892425595 | [11.298, 11.334] | REFUTED |  |
| PBE | aug-cc-pVQZ | -2.892779590 | [10.944, 10.980] | REFUTED |  |
| PBE | aug-cc-pV5Z | -2.892883091 | [10.841, 10.877] | REFUTED | +10.82 |
| BLYP | cc-pVDZ | -2.897851840 | [5.872, 5.908] | REFUTED |  |
| BLYP | cc-pVTZ | -2.906217591 | [-2.494, -2.458] | REFUTED |  |
| BLYP | cc-pVQZ | -2.906769864 | [-3.046, -3.010] | REFUTED |  |
| BLYP | cc-pV5Z | -2.906957523 | [-3.234, -3.197] | REFUTED | -3.31 |
| BLYP | aug-cc-pVDZ | -2.900664954 | [3.059, 3.095] | REFUTED |  |
| BLYP | aug-cc-pVTZ | -2.906511608 | [-2.788, -2.752] | REFUTED |  |
| BLYP | aug-cc-pVQZ | -2.906905059 | [-3.181, -3.145] | REFUTED |  |
| BLYP | aug-cc-pV5Z | -2.907012957 | [-3.289, -3.253] | REFUTED | -3.31 |
| B3LYP | cc-pVDZ | -2.907054094 | [-3.330, -3.294] | REFUTED |  |
| B3LYP | cc-pVTZ | -2.914506555 | [-10.783, -10.746] | REFUTED |  |
| B3LYP | cc-pVQZ | -2.914981381 | [-11.258, -11.221] | REFUTED |  |
| B3LYP | cc-pV5Z | -2.915135573 | [-11.412, -11.375] | REFUTED | -11.47 |
| B3LYP | aug-cc-pVDZ | -2.909095970 | [-5.372, -5.336] | REFUTED |  |
| B3LYP | aug-cc-pVTZ | -2.914693818 | [-10.970, -10.934] | REFUTED |  |
| B3LYP | aug-cc-pVQZ | -2.915060249 | [-11.337, -11.300] | REFUTED |  |
| B3LYP | aug-cc-pV5Z | -2.915165355 | [-11.442, -11.405] | REFUTED | -11.47 |
| PBE0 | cc-pVDZ | -2.887698801 | [16.025, 16.061] | REFUTED |  |
| PBE0 | cc-pVTZ | -2.894515627 | [9.208, 9.244] | REFUTED |  |
| PBE0 | cc-pVQZ | -2.894954799 | [8.769, 8.805] | REFUTED |  |
| PBE0 | cc-pV5Z | -2.895099812 | [8.624, 8.660] | REFUTED | +8.57 |
| PBE0 | aug-cc-pVDZ | -2.889361752 | [14.362, 14.398] | REFUTED |  |
| PBE0 | aug-cc-pVTZ | -2.894687050 | [9.037, 9.073] | REFUTED |  |
| PBE0 | aug-cc-pVQZ | -2.895025460 | [8.698, 8.735] | REFUTED |  |
| PBE0 | aug-cc-pV5Z | -2.895127160 | [8.596, 8.633] | REFUTED | +8.57 |
| r2SCAN | cc-pVDZ | -2.897496089 | [6.228, 6.264] | REFUTED |  |
| r2SCAN | cc-pVTZ | -2.904315441 | [-0.592, -0.555] | VERIFIED |  |
| r2SCAN | cc-pVQZ | -2.904739399 | [-1.016, -0.979] | VERIFIED |  |
| r2SCAN | cc-pV5Z | -2.904874635 | [-1.151, -1.115] | VERIFIED | -1.20 |
| r2SCAN | aug-cc-pVDZ | -2.898986685 | [4.737, 4.773] | REFUTED |  |
| r2SCAN | aug-cc-pVTZ | -2.904453717 | [-0.730, -0.694] | VERIFIED |  |
| r2SCAN | aug-cc-pVQZ | -2.904799834 | [-1.076, -1.040] | VERIFIED |  |
| r2SCAN | aug-cc-pV5Z | -2.904903251 | [-1.180, -1.143] | VERIFIED | -1.21 |

## Li+

| method | basis | printed energy (Ha) | error (mHa) | within 1.6 mHa | basis limit − middle of interval (mHa) [float] |
|---|---|---|---|---|---|
| HF | cc-pVDZ | -7.236118642 | [43.794, 43.817] | REFUTED |  |
| HF | cc-pVTZ | -7.236380068 | [43.533, 43.556] | REFUTED |  |
| HF | cc-pVQZ | -7.236384379 | [43.528, 43.551] | REFUTED |  |
| HF | cc-pV5Z | -7.236411042 | [43.502, 43.525] | REFUTED | none |
| HF | aug-cc-pVDZ | -7.236121047 | [43.792, 43.815] | REFUTED |  |
| HF | aug-cc-pVTZ | -7.236380386 | [43.532, 43.555] | REFUTED |  |
| HF | aug-cc-pVQZ | -7.236384484 | [43.528, 43.551] | REFUTED | +43.54 |
| HF | aug-cc-pV5Z | failed | | | |
| MP2 | cc-pVDZ | -7.236234277 | [43.678, 43.702] | REFUTED |  |
| MP2 | cc-pVTZ | -7.247260288 | [32.652, 32.676] | REFUTED |  |
| MP2 | cc-pVQZ | -7.250252439 | [29.660, 29.683] | REFUTED |  |
| MP2 | cc-pV5Z | -7.258796212 | [21.116, 21.140] | REFUTED | none |
| MP2 | aug-cc-pVDZ | -7.236241769 | [43.671, 43.694] | REFUTED |  |
| MP2 | aug-cc-pVTZ | -7.247323804 | [32.589, 32.612] | REFUTED |  |
| MP2 | aug-cc-pVQZ | -7.250324328 | [29.588, 29.612] | REFUTED | +27.41 |
| MP2 | aug-cc-pV5Z | failed | | | |
| FCI | cc-pVDZ | -7.236223746 | [43.689, 43.712] | REFUTED |  |
| FCI | cc-pVTZ | -7.249353390 | [30.559, 30.582] | REFUTED |  |
| FCI | cc-pVQZ | -7.252492832 | [27.420, 27.443] | REFUTED |  |
| FCI | cc-pV5Z | -7.262177085 | [17.736, 17.759] | REFUTED | none |
| FCI | aug-cc-pVDZ | -7.236230822 | [43.682, 43.705] | REFUTED |  |
| FCI | aug-cc-pVTZ | -7.249419294 | [30.493, 30.517] | REFUTED |  |
| FCI | aug-cc-pVQZ | -7.252573528 | [27.339, 27.362] | REFUTED | +25.05 |
| FCI | aug-cc-pV5Z | failed | | | |
| SVWN5 | cc-pVDZ | -7.141051830 | [138.861, 138.884] | REFUTED |  |
| SVWN5 | cc-pVTZ | -7.142289057 | [137.624, 137.647] | REFUTED |  |
| SVWN5 | cc-pVQZ | -7.142388122 | [137.525, 137.548] | REFUTED |  |
| SVWN5 | cc-pV5Z | -7.142744084 | [137.169, 137.192] | REFUTED | none |
| SVWN5 | aug-cc-pVDZ | -7.141071174 | [138.841, 138.865] | REFUTED |  |
| SVWN5 | aug-cc-pVTZ | -7.142301351 | [137.611, 137.635] | REFUTED |  |
| SVWN5 | aug-cc-pVQZ | -7.142394615 | [137.518, 137.541] | REFUTED | +137.52 |
| SVWN5 | aug-cc-pV5Z | failed | | | |
| PBE | cc-pVDZ | -7.255500310 | [24.412, 24.436] | REFUTED |  |
| PBE | cc-pVTZ | -7.255784979 | [24.128, 24.151] | REFUTED |  |
| PBE | cc-pVQZ | -7.255940190 | [23.972, 23.996] | REFUTED |  |
| PBE | cc-pV5Z | -7.256696082 | [23.217, 23.240] | REFUTED | none |
| PBE | aug-cc-pVDZ | -7.255534309 | [24.378, 24.402] | REFUTED |  |
| PBE | aug-cc-pVTZ | -7.255805687 | [24.107, 24.130] | REFUTED |  |
| PBE | aug-cc-pVQZ | -7.255953005 | [23.960, 23.983] | REFUTED | +23.80 |
| PBE | aug-cc-pV5Z | failed | | | |
| BLYP | cc-pVDZ | -7.277865269 | [2.047, 2.071] | REFUTED |  |
| BLYP | cc-pVTZ | -7.278141545 | [1.771, 1.794] | REFUTED |  |
| BLYP | cc-pVQZ | -7.278353242 | [1.559, 1.583] | VERIFIED |  |
| BLYP | cc-pV5Z | -7.279352330 | [0.560, 0.584] | VERIFIED | none |
| BLYP | aug-cc-pVDZ | -7.277909620 | [2.003, 2.026] | REFUTED |  |
| BLYP | aug-cc-pVTZ | -7.278169377 | [1.743, 1.766] | REFUTED |  |
| BLYP | aug-cc-pVQZ | -7.278370731 | [1.542, 1.565] | VERIFIED | +0.86 |
| BLYP | aug-cc-pV5Z | failed | | | |
| B3LYP | cc-pVDZ | -7.285113317 | [-5.201, -5.177] | REFUTED |  |
| B3LYP | cc-pVTZ | -7.285384422 | [-5.472, -5.449] | REFUTED |  |
| B3LYP | cc-pVQZ | -7.285506906 | [-5.594, -5.571] | REFUTED |  |
| B3LYP | cc-pV5Z | -7.286098127 | [-6.185, -6.162] | REFUTED | none |
| B3LYP | aug-cc-pVDZ | -7.285142470 | [-5.230, -5.207] | REFUTED |  |
| B3LYP | aug-cc-pVTZ | -7.285401424 | [-5.489, -5.466] | REFUTED |  |
| B3LYP | aug-cc-pVQZ | -7.285517458 | [-5.605, -5.582] | REFUTED | -5.69 |
| B3LYP | aug-cc-pV5Z | failed | | | |
| PBE0 | cc-pVDZ | -7.261734225 | [18.178, 18.202] | REFUTED |  |
| PBE0 | cc-pVTZ | -7.262007284 | [17.905, 17.929] | REFUTED |  |
| PBE0 | cc-pVQZ | -7.262082065 | [17.831, 17.854] | REFUTED |  |
| PBE0 | cc-pV5Z | -7.262452188 | [17.460, 17.484] | REFUTED | none |
| PBE0 | aug-cc-pVDZ | -7.261754553 | [18.158, 18.181] | REFUTED |  |
| PBE0 | aug-cc-pVTZ | -7.262018278 | [17.894, 17.918] | REFUTED |  |
| PBE0 | aug-cc-pVQZ | -7.262088679 | [17.824, 17.847] | REFUTED | +17.81 |
| PBE0 | aug-cc-pV5Z | failed | | | |
| r2SCAN | cc-pVDZ | -7.280987432 | [-1.075, -1.052] | VERIFIED |  |
| r2SCAN | cc-pVTZ | -7.281262530 | [-1.350, -1.327] | VERIFIED |  |
| r2SCAN | cc-pVQZ | -7.281311248 | [-1.399, -1.375] | VERIFIED |  |
| r2SCAN | cc-pV5Z | -7.281577705 | [-1.665, -1.642] | REFUTED | none |
| r2SCAN | aug-cc-pVDZ | -7.281003252 | [-1.091, -1.067] | VERIFIED |  |
| r2SCAN | aug-cc-pVTZ | -7.281270403 | [-1.358, -1.335] | VERIFIED |  |
| r2SCAN | aug-cc-pVQZ | -7.281315804 | [-1.403, -1.380] | VERIFIED | -1.40 |
| r2SCAN | aug-cc-pV5Z | failed | | | |

## H2

| method | basis | printed energy (Ha) | error (mHa) | within 1.6 mHa | basis limit − middle of interval (mHa) [float] |
|---|---|---|---|---|---|
| HF | cc-pVDZ | -1.128709449 | [45.765, 45.808] | REFUTED |  |
| HF | cc-pVTZ | -1.132960525 | [41.514, 41.557] | REFUTED |  |
| HF | cc-pVQZ | -1.133459034 | [41.016, 41.059] | REFUTED |  |
| HF | cc-pV5Z | -1.133608187 | [40.867, 40.910] | REFUTED | +40.82 |
| HF | aug-cc-pVDZ | -1.128787753 | [45.687, 45.730] | REFUTED |  |
| HF | aug-cc-pVTZ | -1.133026847 | [41.448, 41.491] | REFUTED |  |
| HF | aug-cc-pVQZ | -1.133473021 | [41.002, 41.045] | REFUTED |  |
| HF | aug-cc-pV5Z | -1.133610655 | [40.864, 40.907] | REFUTED | +40.82 |
| MP2 | cc-pVDZ | -1.155088688 | [19.386, 19.429] | REFUTED |  |
| MP2 | cc-pVTZ | -1.164639619 | [9.835, 9.878] | REFUTED |  |
| MP2 | cc-pVQZ | -1.166573009 | [7.902, 7.945] | REFUTED |  |
| MP2 | cc-pV5Z | -1.167263410 | [7.212, 7.254] | REFUTED | +6.60 |
| MP2 | aug-cc-pVDZ | -1.156077901 | [18.397, 18.440] | REFUTED |  |
| MP2 | aug-cc-pVTZ | -1.165015061 | [9.460, 9.503] | REFUTED |  |
| MP2 | aug-cc-pVQZ | -1.166725568 | [7.749, 7.792] | REFUTED |  |
| MP2 | aug-cc-pV5Z | -1.167351202 | [7.124, 7.166] | REFUTED | +6.57 |
| FCI | cc-pVDZ | -1.163398732 | [11.076, 11.119] | REFUTED |  |
| FCI | cc-pVTZ | -1.172334594 | [2.140, 2.183] | REFUTED |  |
| FCI | cc-pVQZ | -1.173795792 | [0.679, 0.722] | VERIFIED |  |
| FCI | cc-pV5Z | -1.174222670 | [0.252, 0.295] | VERIFIED | -0.08 |
| FCI | aug-cc-pVDZ | -1.164607791 | [9.867, 9.910] | REFUTED |  |
| FCI | aug-cc-pVTZ | -1.172632571 | [1.842, 1.885] | REFUTED |  |
| FCI | aug-cc-pVQZ | -1.173866580 | [0.608, 0.651] | VERIFIED |  |
| FCI | aug-cc-pV5Z | -1.174251828 | [0.223, 0.266] | VERIFIED | -0.08 |
| SVWN5 | cc-pVDZ | -1.131458098 | [43.017, 43.060] | REFUTED |  |
| SVWN5 | cc-pVTZ | -1.136855191 | [37.620, 37.662] | REFUTED |  |
| SVWN5 | cc-pVQZ | -1.137326718 | [37.148, 37.191] | REFUTED |  |
| SVWN5 | cc-pV5Z | -1.137462815 | [37.012, 37.055] | REFUTED | +36.98 |
| SVWN5 | aug-cc-pVDZ | -1.131855589 | [42.619, 42.662] | REFUTED |  |
| SVWN5 | aug-cc-pVTZ | -1.136882208 | [37.593, 37.635] | REFUTED |  |
| SVWN5 | aug-cc-pVQZ | -1.137332702 | [37.142, 37.185] | REFUTED |  |
| SVWN5 | aug-cc-pV5Z | -1.137464006 | [37.011, 37.054] | REFUTED | +36.98 |
| PBE | cc-pVDZ | -1.159880345 | [14.595, 14.637] | REFUTED |  |
| PBE | cc-pVTZ | -1.166083667 | [8.391, 8.434] | REFUTED |  |
| PBE | cc-pVQZ | -1.166534891 | [7.940, 7.983] | REFUTED |  |
| PBE | cc-pV5Z | -1.166673397 | [7.802, 7.844] | REFUTED | +7.76 |
| PBE | aug-cc-pVDZ | -1.160428879 | [14.046, 14.089] | REFUTED |  |
| PBE | aug-cc-pVTZ | -1.166098247 | [8.377, 8.419] | REFUTED |  |
| PBE | aug-cc-pVQZ | -1.166540880 | [7.934, 7.977] | REFUTED |  |
| PBE | aug-cc-pV5Z | -1.166674101 | [7.801, 7.844] | REFUTED | +7.76 |
| BLYP | cc-pVDZ | -1.161718314 | [12.757, 12.799] | REFUTED |  |
| BLYP | cc-pVTZ | -1.169564042 | [4.911, 4.954] | REFUTED |  |
| BLYP | cc-pVQZ | -1.170132743 | [4.342, 4.385] | REFUTED |  |
| BLYP | cc-pV5Z | -1.170290003 | [4.185, 4.228] | REFUTED | +4.15 |
| BLYP | aug-cc-pVDZ | -1.162455202 | [12.020, 12.062] | REFUTED |  |
| BLYP | aug-cc-pVTZ | -1.169585466 | [4.889, 4.932] | REFUTED |  |
| BLYP | aug-cc-pVQZ | -1.170138751 | [4.336, 4.379] | REFUTED |  |
| BLYP | aug-cc-pV5Z | -1.170290930 | [4.184, 4.227] | REFUTED | +4.15 |
| B3LYP | cc-pVDZ | -1.173306226 | [1.169, 1.211] | VERIFIED |  |
| B3LYP | cc-pVTZ | -1.179995959 | [-5.521, -5.478] | REFUTED |  |
| B3LYP | cc-pVQZ | -1.180535446 | [-6.061, -6.018] | REFUTED |  |
| B3LYP | cc-pV5Z | -1.180688041 | [-6.213, -6.170] | REFUTED | -6.25 |
| B3LYP | aug-cc-pVDZ | -1.173756165 | [0.719, 0.762] | VERIFIED |  |
| B3LYP | aug-cc-pVTZ | -1.180021161 | [-5.546, -5.503] | REFUTED |  |
| B3LYP | aug-cc-pVQZ | -1.180540821 | [-6.066, -6.023] | REFUTED |  |
| B3LYP | aug-cc-pV5Z | -1.180688949 | [-6.214, -6.171] | REFUTED | -6.25 |
| PBE0 | cc-pVDZ | -1.163321749 | [11.153, 11.196] | REFUTED |  |
| PBE0 | cc-pVTZ | -1.168468550 | [6.006, 6.049] | REFUTED |  |
| PBE0 | cc-pVQZ | -1.168905552 | [5.569, 5.612] | REFUTED |  |
| PBE0 | cc-pV5Z | -1.169041484 | [5.433, 5.476] | REFUTED | +5.39 |
| PBE0 | aug-cc-pVDZ | -1.163613718 | [10.861, 10.904] | REFUTED |  |
| PBE0 | aug-cc-pVTZ | -1.168484997 | [5.990, 6.033] | REFUTED |  |
| PBE0 | aug-cc-pVQZ | -1.168910843 | [5.564, 5.607] | REFUTED |  |
| PBE0 | aug-cc-pV5Z | -1.169042447 | [5.432, 5.475] | REFUTED | +5.39 |
| r2SCAN | cc-pVDZ | -1.165883712 | [8.591, 8.634] | REFUTED |  |
| r2SCAN | cc-pVTZ | -1.171281105 | [3.194, 3.237] | REFUTED |  |
| r2SCAN | cc-pVQZ | -1.171754830 | [2.720, 2.763] | REFUTED |  |
| r2SCAN | cc-pV5Z | -1.171895511 | [2.579, 2.622] | REFUTED | +2.54 |
| r2SCAN | aug-cc-pVDZ | -1.166143492 | [8.331, 8.374] | REFUTED |  |
| r2SCAN | aug-cc-pVTZ | -1.171307242 | [3.168, 3.210] | REFUTED |  |
| r2SCAN | aug-cc-pVQZ | -1.171759303 | [2.716, 2.758] | REFUTED |  |
| r2SCAN | aug-cc-pV5Z | -1.171896354 | [2.579, 2.621] | REFUTED | +2.54 |

## D = 2 E(H) − E(H2)

| method | basis | D (Ha) | error of D (mHa) | D within 1.6 mHa | 2 × error of E(H) (mHa) | −error of E(H2) (mHa) | E(H2) within 1.6 mHa |
|---|---|---|---|---|---|---|---|
| HF | cc-pVDZ | 0.130152643 | [-44.365, -44.322] | REFUTED | 1.443 | [-45.808, -45.765] | REFUTED |
| HF | cc-pVTZ | 0.133340903 | [-41.177, -41.134] | REFUTED | 0.380 | [-41.557, -41.514] | REFUTED |
| HF | cc-pVQZ | 0.133567896 | [-40.950, -40.907] | REFUTED | 0.109 | [-41.059, -41.016] | REFUTED |
| HF | cc-pV5Z | 0.133619117 | [-40.899, -40.856] | REFUTED | 0.011 | [-40.910, -40.867] | REFUTED |
| HF | aug-cc-pVDZ | 0.130119123 | [-44.399, -44.356] | REFUTED | 1.331 | [-45.730, -45.687] | REFUTED |
| HF | aug-cc-pVTZ | 0.133384495 | [-41.133, -41.090] | REFUTED | 0.358 | [-41.491, -41.448] | REFUTED |
| HF | aug-cc-pVQZ | 0.133576379 | [-40.941, -40.899] | REFUTED | 0.103 | [-41.045, -41.002] | REFUTED |
| HF | aug-cc-pV5Z | 0.133621085 | [-40.897, -40.854] | REFUTED | 0.010 | [-40.907, -40.864] | REFUTED |
| MP2 | cc-pVDZ | 0.156531882 | [-17.986, -17.943] | REFUTED | 1.443 | [-19.429, -19.386] | REFUTED |
| MP2 | cc-pVTZ | 0.165019997 | [-9.498, -9.455] | REFUTED | 0.380 | [-9.878, -9.835] | REFUTED |
| MP2 | cc-pVQZ | 0.166681871 | [-7.836, -7.793] | REFUTED | 0.109 | [-7.945, -7.902] | REFUTED |
| MP2 | cc-pV5Z | 0.167274340 | [-7.243, -7.201] | REFUTED | 0.011 | [-7.254, -7.212] | REFUTED |
| MP2 | aug-cc-pVDZ | 0.157409271 | [-17.108, -17.066] | REFUTED | 1.331 | [-18.440, -18.397] | REFUTED |
| MP2 | aug-cc-pVTZ | 0.165372709 | [-9.145, -9.102] | REFUTED | 0.358 | [-9.503, -9.460] | REFUTED |
| MP2 | aug-cc-pVQZ | 0.166828926 | [-7.689, -7.646] | REFUTED | 0.103 | [-7.792, -7.749] | REFUTED |
| MP2 | aug-cc-pV5Z | 0.167361632 | [-7.156, -7.113] | REFUTED | 0.010 | [-7.166, -7.124] | REFUTED |
| FCI | cc-pVDZ | 0.164841926 | [-9.676, -9.633] | REFUTED | 1.443 | [-11.119, -11.076] | REFUTED |
| FCI | cc-pVTZ | 0.172714972 | [-1.803, -1.760] | REFUTED | 0.380 | [-2.183, -2.140] | REFUTED |
| FCI | cc-pVQZ | 0.173904654 | [-0.613, -0.570] | VERIFIED | 0.109 | [-0.722, -0.679] | VERIFIED |
| FCI | cc-pV5Z | 0.174233600 | [-0.284, -0.241] | VERIFIED | 0.011 | [-0.295, -0.252] | VERIFIED |
| FCI | aug-cc-pVDZ | 0.165939161 | [-8.579, -8.536] | REFUTED | 1.331 | [-9.910, -9.867] | REFUTED |
| FCI | aug-cc-pVTZ | 0.172990219 | [-1.527, -1.485] | VERIFIED | 0.358 | [-1.885, -1.842] | REFUTED |
| FCI | aug-cc-pVQZ | 0.173969938 | [-0.548, -0.505] | VERIFIED | 0.103 | [-0.651, -0.608] | VERIFIED |
| FCI | aug-cc-pV5Z | 0.174262258 | [-0.255, -0.213] | VERIFIED | 0.010 | [-0.266, -0.223] | VERIFIED |
| SVWN5 | cc-pVDZ | 0.176524386 | [2.007, 2.049] | REFUTED | 45.066 | [-43.060, -43.017] | REFUTED |
| SVWN5 | cc-pVTZ | 0.180160173 | [5.642, 5.685] | REFUTED | 43.305 | [-37.662, -37.620] | REFUTED |
| SVWN5 | cc-pVQZ | 0.180221612 | [5.704, 5.747] | REFUTED | 42.895 | [-37.191, -37.148] | REFUTED |
| SVWN5 | cc-pV5Z | 0.180166983 | [5.649, 5.692] | REFUTED | 42.704 | [-37.055, -37.012] | REFUTED |
| SVWN5 | aug-cc-pVDZ | 0.175835613 | [1.318, 1.361] | VERIFIED | 43.980 | [-42.662, -42.619] | REFUTED |
| SVWN5 | aug-cc-pVTZ | 0.179867146 | [5.349, 5.392] | REFUTED | 42.985 | [-37.635, -37.593] | REFUTED |
| SVWN5 | aug-cc-pVQZ | 0.180085074 | [5.567, 5.610] | REFUTED | 42.752 | [-37.185, -37.142] | REFUTED |
| SVWN5 | aug-cc-pV5Z | 0.180133236 | [5.616, 5.658] | REFUTED | 42.669 | [-37.054, -37.011] | REFUTED |
| PBE | cc-pVDZ | 0.162624109 | [-11.894, -11.851] | REFUTED | 2.744 | [-14.637, -14.595] | REFUTED |
| PBE | cc-pVTZ | 0.166844971 | [-7.673, -7.630] | REFUTED | 0.761 | [-8.434, -8.391] | REFUTED |
| PBE | cc-pVQZ | 0.166825215 | [-7.692, -7.650] | REFUTED | 0.290 | [-7.983, -7.940] | REFUTED |
| PBE | cc-pV5Z | 0.166730119 | [-7.788, -7.745] | REFUTED | 0.057 | [-7.844, -7.802] | REFUTED |
| PBE | aug-cc-pVDZ | 0.161980037 | [-12.538, -12.495] | REFUTED | 1.551 | [-14.089, -14.046] | REFUTED |
| PBE | aug-cc-pVTZ | 0.166489445 | [-8.028, -7.985] | REFUTED | 0.391 | [-8.419, -8.377] | REFUTED |
| PBE | aug-cc-pVQZ | 0.166672654 | [-7.845, -7.802] | REFUTED | 0.132 | [-7.977, -7.934] | REFUTED |
| PBE | aug-cc-pV5Z | 0.166704491 | [-7.813, -7.770] | REFUTED | 0.030 | [-7.844, -7.801] | REFUTED |
| BLYP | cc-pVDZ | 0.168911804 | [-5.606, -5.563] | REFUTED | 7.193 | [-12.799, -12.757] | REFUTED |
| BLYP | cc-pVTZ | 0.174453200 | [-0.064, -0.022] | VERIFIED | 4.889 | [-4.954, -4.911] | REFUTED |
| BLYP | cc-pVQZ | 0.174571469 | [0.054, 0.097] | VERIFIED | 4.439 | [-4.385, -4.342] | REFUTED |
| BLYP | cc-pV5Z | 0.174512675 | [-0.005, 0.038] | VERIFIED | 4.223 | [-4.228, -4.185] | REFUTED |
| BLYP | aug-cc-pVDZ | 0.168442076 | [-6.076, -6.033] | REFUTED | 5.987 | [-12.062, -12.020] | REFUTED |
| BLYP | aug-cc-pVTZ | 0.174141874 | [-0.376, -0.333] | VERIFIED | 4.556 | [-4.932, -4.889] | REFUTED |
| BLYP | aug-cc-pVQZ | 0.174418483 | [-0.099, -0.056] | VERIFIED | 4.280 | [-4.379, -4.336] | REFUTED |
| BLYP | aug-cc-pV5Z | 0.174474898 | [-0.043, 0.000] | VERIFIED | 4.184 | [-4.227, -4.184] | REFUTED |
| B3LYP | cc-pVDZ | 0.170790352 | [-3.727, -3.685] | REFUTED | -2.516 | [-1.211, -1.169] | VERIFIED |
| B3LYP | cc-pVTZ | 0.175683281 | [1.166, 1.208] | VERIFIED | -4.313 | [5.478, 5.521] | REFUTED |
| B3LYP | cc-pVQZ | 0.175843352 | [1.326, 1.368] | VERIFIED | -4.692 | [6.018, 6.061] | REFUTED |
| B3LYP | cc-pV5Z | 0.175832211 | [1.315, 1.357] | VERIFIED | -4.856 | [6.170, 6.213] | REFUTED |
| B3LYP | aug-cc-pVDZ | 0.170441583 | [-4.076, -4.033] | REFUTED | -3.315 | [-0.762, -0.719] | VERIFIED |
| B3LYP | aug-cc-pVTZ | 0.175501809 | [0.984, 1.027] | VERIFIED | -4.519 | [5.503, 5.546] | REFUTED |
| B3LYP | aug-cc-pVQZ | 0.175757733 | [1.240, 1.283] | VERIFIED | -4.783 | [6.023, 6.066] | REFUTED |
| B3LYP | aug-cc-pV5Z | 0.175813625 | [1.296, 1.339] | VERIFIED | -4.875 | [6.171, 6.214] | REFUTED |
| PBE0 | cc-pVDZ | 0.162742021 | [-11.776, -11.733] | REFUTED | -0.580 | [-11.196, -11.153] | REFUTED |
| PBE0 | cc-pVTZ | 0.166391618 | [-8.126, -8.083] | REFUTED | -2.077 | [-6.049, -6.006] | REFUTED |
| PBE0 | cc-pVQZ | 0.166450214 | [-8.067, -8.025] | REFUTED | -2.455 | [-5.612, -5.569] | REFUTED |
| PBE0 | cc-pV5Z | 0.166418788 | [-8.099, -8.056] | REFUTED | -2.623 | [-5.476, -5.433] | REFUTED |
| PBE0 | aug-cc-pVDZ | 0.162311326 | [-12.206, -12.164] | REFUTED | -1.302 | [-10.904, -10.861] | REFUTED |
| PBE0 | aug-cc-pVTZ | 0.166192213 | [-8.325, -8.283] | REFUTED | -2.293 | [-6.033, -5.990] | REFUTED |
| PBE0 | aug-cc-pVQZ | 0.166370421 | [-8.147, -8.105] | REFUTED | -2.540 | [-5.607, -5.564] | REFUTED |
| PBE0 | aug-cc-pV5Z | 0.166408051 | [-8.110, -8.067] | REFUTED | -2.634 | [-5.475, -5.432] | REFUTED |
| r2SCAN | cc-pVDZ | 0.167466790 | [-7.051, -7.008] | REFUTED | 1.583 | [-8.634, -8.591] | REFUTED |
| r2SCAN | cc-pVTZ | 0.171425167 | [-3.093, -3.050] | REFUTED | 0.144 | [-3.237, -3.194] | REFUTED |
| r2SCAN | cc-pVQZ | 0.171569384 | [-2.948, -2.906] | REFUTED | -0.185 | [-2.763, -2.720] | REFUTED |
| r2SCAN | cc-pV5Z | 0.171575271 | [-2.942, -2.900] | REFUTED | -0.320 | [-2.622, -2.579] | REFUTED |
| r2SCAN | aug-cc-pVDZ | 0.167202198 | [-7.315, -7.273] | REFUTED | 1.059 | [-8.374, -8.331] | REFUTED |
| r2SCAN | aug-cc-pVTZ | 0.171311934 | [-3.206, -3.163] | REFUTED | 0.005 | [-3.210, -3.168] | REFUTED |
| r2SCAN | aug-cc-pVQZ | 0.171515821 | [-3.002, -2.959] | REFUTED | -0.243 | [-2.758, -2.716] | REFUTED |
| r2SCAN | aug-cc-pV5Z | 0.171561648 | [-2.956, -2.913] | REFUTED | -0.335 | [-2.621, -2.579] | REFUTED |

## Finer grid minus usual grid, aug-cc-pVTZ

| system | functional | change (µHa) |
|---|---|---|
| H | SVWN5 | -0.0000 |
| H | PBE | -0.0000 |
| H | BLYP | -0.0000 |
| H | B3LYP | -0.0000 |
| H | PBE0 | -0.0000 |
| H | r2SCAN | -0.0000 |
| He | SVWN5 | +0.0000 |
| He | PBE | -0.0000 |
| He | BLYP | +0.0000 |
| He | B3LYP | +0.0000 |
| He | PBE0 | +0.0000 |
| He | r2SCAN | -0.0000 |
| Li+ | SVWN5 | -0.0000 |
| Li+ | PBE | -0.0001 |
| Li+ | BLYP | -0.0023 |
| Li+ | B3LYP | +0.0005 |
| Li+ | PBE0 | +0.0000 |
| Li+ | r2SCAN | -0.0002 |
| H2 | SVWN5 | +0.0001 |
| H2 | PBE | +0.0002 |
| H2 | BLYP | +0.0005 |
| H2 | B3LYP | +0.0003 |
| H2 | PBE0 | +0.0001 |
| H2 | r2SCAN | +0.0001 |
