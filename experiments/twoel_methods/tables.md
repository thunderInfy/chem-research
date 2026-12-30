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
| H2 | HF | R R R R | R R R R | [40.863, 41.104] | +40.92 |
| H2 | MP2 | R R R R | R R R R | [7.122, 7.363] | +6.67 |
| H2 | FCI | R R V V | R R V V | [0.221, 0.463] | +0.02 |
| H2 | SVWN5 | R R R R | R R R R | [37.009, 37.251] | +37.08 |
| H2 | PBE | R R R R | R R R R | [7.799, 8.040] | +7.86 |
| H2 | BLYP | R R R R | R R R R | [4.182, 4.424] | +4.25 |
| H2 | B3LYP | V R R R | V R R R | [-6.216, -5.974] | -6.15 |
| H2 | PBE0 | R R R R | R R R R | [5.431, 5.672] | +5.49 |
| H2 | r2SCAN | R R R R | R R R R | [2.577, 2.818] | +2.64 |
| D | HF | R R R R | R R R R | [-41.094, -40.852] | -40.96 |
| D | MP2 | R R R R | R R R R | [-7.353, -7.112] | -6.71 |
| D | FCI | R R V V | R U V V | [-0.452, -0.211] | -0.06 |
| D | SVWN5 | R R R R | V R R R | [5.419, 5.660] | +5.55 |
| D | PBE | R R R R | R R R R | [-8.010, -7.769] | -7.90 |
| D | BLYP | R V V V | R V V V | [-0.240, 0.002] | -0.11 |
| D | B3LYP | R V V V | R V V V | [1.099, 1.340] | +1.23 |
| D | PBE0 | R R R R | R R R R | [-8.307, -8.065] | -8.18 |
| D | r2SCAN | R R R R | R R R R | [-3.153, -2.912] | -3.03 |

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
| HF | cc-pVDZ | -1.128709449 | [45.764, 46.005] | REFUTED |  |
| HF | cc-pVTZ | -1.132960525 | [41.513, 41.754] | REFUTED |  |
| HF | cc-pVQZ | -1.133459034 | [41.014, 41.256] | REFUTED |  |
| HF | cc-pV5Z | -1.133608187 | [40.865, 41.106] | REFUTED | +40.92 |
| HF | aug-cc-pVDZ | -1.128787753 | [45.685, 45.927] | REFUTED |  |
| HF | aug-cc-pVTZ | -1.133026847 | [41.446, 41.688] | REFUTED |  |
| HF | aug-cc-pVQZ | -1.133473021 | [41.000, 41.242] | REFUTED |  |
| HF | aug-cc-pV5Z | -1.133610655 | [40.863, 41.104] | REFUTED | +40.92 |
| MP2 | cc-pVDZ | -1.155088688 | [19.385, 19.626] | REFUTED |  |
| MP2 | cc-pVTZ | -1.164639619 | [9.834, 10.075] | REFUTED |  |
| MP2 | cc-pVQZ | -1.166573009 | [7.900, 8.142] | REFUTED |  |
| MP2 | cc-pV5Z | -1.167263410 | [7.210, 7.451] | REFUTED | +6.70 |
| MP2 | aug-cc-pVDZ | -1.156077901 | [18.395, 18.637] | REFUTED |  |
| MP2 | aug-cc-pVTZ | -1.165015061 | [9.458, 9.700] | REFUTED |  |
| MP2 | aug-cc-pVQZ | -1.166725568 | [7.748, 7.989] | REFUTED |  |
| MP2 | aug-cc-pV5Z | -1.167351202 | [7.122, 7.363] | REFUTED | +6.67 |
| FCI | cc-pVDZ | -1.163398732 | [11.074, 11.316] | REFUTED |  |
| FCI | cc-pVTZ | -1.172334594 | [2.139, 2.380] | REFUTED |  |
| FCI | cc-pVQZ | -1.173795792 | [0.677, 0.919] | VERIFIED |  |
| FCI | cc-pV5Z | -1.174222670 | [0.251, 0.492] | VERIFIED | +0.02 |
| FCI | aug-cc-pVDZ | -1.164607791 | [9.865, 10.107] | REFUTED |  |
| FCI | aug-cc-pVTZ | -1.172632571 | [1.841, 2.082] | REFUTED |  |
| FCI | aug-cc-pVQZ | -1.173866580 | [0.607, 0.848] | VERIFIED |  |
| FCI | aug-cc-pV5Z | -1.174251828 | [0.221, 0.463] | VERIFIED | +0.02 |
| SVWN5 | cc-pVDZ | -1.131458098 | [43.015, 43.257] | REFUTED |  |
| SVWN5 | cc-pVTZ | -1.136855191 | [37.618, 37.859] | REFUTED |  |
| SVWN5 | cc-pVQZ | -1.137326718 | [37.146, 37.388] | REFUTED |  |
| SVWN5 | cc-pV5Z | -1.137462815 | [37.010, 37.252] | REFUTED | +37.08 |
| SVWN5 | aug-cc-pVDZ | -1.131855589 | [42.618, 42.859] | REFUTED |  |
| SVWN5 | aug-cc-pVTZ | -1.136882208 | [37.591, 37.832] | REFUTED |  |
| SVWN5 | aug-cc-pVQZ | -1.137332702 | [37.140, 37.382] | REFUTED |  |
| SVWN5 | aug-cc-pV5Z | -1.137464006 | [37.009, 37.251] | REFUTED | +37.08 |
| PBE | cc-pVDZ | -1.159880345 | [14.593, 14.834] | REFUTED |  |
| PBE | cc-pVTZ | -1.166083667 | [8.390, 8.631] | REFUTED |  |
| PBE | cc-pVQZ | -1.166534891 | [7.938, 8.180] | REFUTED |  |
| PBE | cc-pV5Z | -1.166673397 | [7.800, 8.041] | REFUTED | +7.86 |
| PBE | aug-cc-pVDZ | -1.160428879 | [14.044, 14.286] | REFUTED |  |
| PBE | aug-cc-pVTZ | -1.166098247 | [8.375, 8.616] | REFUTED |  |
| PBE | aug-cc-pVQZ | -1.166540880 | [7.932, 8.174] | REFUTED |  |
| PBE | aug-cc-pV5Z | -1.166674101 | [7.799, 8.040] | REFUTED | +7.86 |
| BLYP | cc-pVDZ | -1.161718314 | [12.755, 12.996] | REFUTED |  |
| BLYP | cc-pVTZ | -1.169564042 | [4.909, 5.151] | REFUTED |  |
| BLYP | cc-pVQZ | -1.170132743 | [4.340, 4.582] | REFUTED |  |
| BLYP | cc-pV5Z | -1.170290003 | [4.183, 4.425] | REFUTED | +4.24 |
| BLYP | aug-cc-pVDZ | -1.162455202 | [12.018, 12.259] | REFUTED |  |
| BLYP | aug-cc-pVTZ | -1.169585466 | [4.888, 5.129] | REFUTED |  |
| BLYP | aug-cc-pVQZ | -1.170138751 | [4.334, 4.576] | REFUTED |  |
| BLYP | aug-cc-pV5Z | -1.170290930 | [4.182, 4.424] | REFUTED | +4.25 |
| B3LYP | cc-pVDZ | -1.173306226 | [1.167, 1.408] | VERIFIED |  |
| B3LYP | cc-pVTZ | -1.179995959 | [-5.523, -5.281] | REFUTED |  |
| B3LYP | cc-pVQZ | -1.180535446 | [-6.062, -5.821] | REFUTED |  |
| B3LYP | cc-pV5Z | -1.180688041 | [-6.215, -5.973] | REFUTED | -6.15 |
| B3LYP | aug-cc-pVDZ | -1.173756165 | [0.717, 0.958] | VERIFIED |  |
| B3LYP | aug-cc-pVTZ | -1.180021161 | [-5.548, -5.307] | REFUTED |  |
| B3LYP | aug-cc-pVQZ | -1.180540821 | [-6.068, -5.826] | REFUTED |  |
| B3LYP | aug-cc-pV5Z | -1.180688949 | [-6.216, -5.974] | REFUTED | -6.15 |
| PBE0 | cc-pVDZ | -1.163321749 | [11.151, 11.393] | REFUTED |  |
| PBE0 | cc-pVTZ | -1.168468550 | [6.005, 6.246] | REFUTED |  |
| PBE0 | cc-pVQZ | -1.168905552 | [5.568, 5.809] | REFUTED |  |
| PBE0 | cc-pV5Z | -1.169041484 | [5.432, 5.673] | REFUTED | +5.49 |
| PBE0 | aug-cc-pVDZ | -1.163613718 | [10.859, 11.101] | REFUTED |  |
| PBE0 | aug-cc-pVTZ | -1.168484997 | [5.988, 6.230] | REFUTED |  |
| PBE0 | aug-cc-pVQZ | -1.168910843 | [5.562, 5.804] | REFUTED |  |
| PBE0 | aug-cc-pV5Z | -1.169042447 | [5.431, 5.672] | REFUTED | +5.49 |
| r2SCAN | cc-pVDZ | -1.165883712 | [8.589, 8.831] | REFUTED |  |
| r2SCAN | cc-pVTZ | -1.171281105 | [3.192, 3.433] | REFUTED |  |
| r2SCAN | cc-pVQZ | -1.171754830 | [2.718, 2.960] | REFUTED |  |
| r2SCAN | cc-pV5Z | -1.171895511 | [2.578, 2.819] | REFUTED | +2.64 |
| r2SCAN | aug-cc-pVDZ | -1.166143492 | [8.330, 8.571] | REFUTED |  |
| r2SCAN | aug-cc-pVTZ | -1.171307242 | [3.166, 3.407] | REFUTED |  |
| r2SCAN | aug-cc-pVQZ | -1.171759303 | [2.714, 2.955] | REFUTED |  |
| r2SCAN | aug-cc-pV5Z | -1.171896354 | [2.577, 2.818] | REFUTED | +2.64 |

## D = 2 E(H) − E(H2)

| method | basis | D (Ha) | error of D (mHa) | D within 1.6 mHa | 2 × error of E(H) (mHa) | −error of E(H2) (mHa) | E(H2) within 1.6 mHa |
|---|---|---|---|---|---|---|---|
| HF | cc-pVDZ | 0.130152643 | [-44.562, -44.321] | REFUTED | 1.443 | [-46.005, -45.764] | REFUTED |
| HF | cc-pVTZ | 0.133340903 | [-41.374, -41.132] | REFUTED | 0.380 | [-41.754, -41.513] | REFUTED |
| HF | cc-pVQZ | 0.133567896 | [-41.147, -40.905] | REFUTED | 0.109 | [-41.256, -41.014] | REFUTED |
| HF | cc-pV5Z | 0.133619117 | [-41.095, -40.854] | REFUTED | 0.011 | [-41.106, -40.865] | REFUTED |
| HF | aug-cc-pVDZ | 0.130119123 | [-44.595, -44.354] | REFUTED | 1.331 | [-45.927, -45.685] | REFUTED |
| HF | aug-cc-pVTZ | 0.133384495 | [-41.330, -41.089] | REFUTED | 0.358 | [-41.688, -41.446] | REFUTED |
| HF | aug-cc-pVQZ | 0.133576379 | [-41.138, -40.897] | REFUTED | 0.103 | [-41.242, -41.000] | REFUTED |
| HF | aug-cc-pV5Z | 0.133621085 | [-41.094, -40.852] | REFUTED | 0.010 | [-41.104, -40.863] | REFUTED |
| MP2 | cc-pVDZ | 0.156531882 | [-18.183, -17.941] | REFUTED | 1.443 | [-19.626, -19.385] | REFUTED |
| MP2 | cc-pVTZ | 0.165019997 | [-9.695, -9.453] | REFUTED | 0.380 | [-10.075, -9.834] | REFUTED |
| MP2 | cc-pVQZ | 0.166681871 | [-8.033, -7.791] | REFUTED | 0.109 | [-8.142, -7.900] | REFUTED |
| MP2 | cc-pV5Z | 0.167274340 | [-7.440, -7.199] | REFUTED | 0.011 | [-7.451, -7.210] | REFUTED |
| MP2 | aug-cc-pVDZ | 0.157409271 | [-17.305, -17.064] | REFUTED | 1.331 | [-18.637, -18.395] | REFUTED |
| MP2 | aug-cc-pVTZ | 0.165372709 | [-9.342, -9.100] | REFUTED | 0.358 | [-9.700, -9.458] | REFUTED |
| MP2 | aug-cc-pVQZ | 0.166828926 | [-7.886, -7.644] | REFUTED | 0.103 | [-7.989, -7.748] | REFUTED |
| MP2 | aug-cc-pV5Z | 0.167361632 | [-7.353, -7.112] | REFUTED | 0.010 | [-7.363, -7.122] | REFUTED |
| FCI | cc-pVDZ | 0.164841926 | [-9.873, -9.631] | REFUTED | 1.443 | [-11.316, -11.074] | REFUTED |
| FCI | cc-pVTZ | 0.172714972 | [-2.000, -1.758] | REFUTED | 0.380 | [-2.380, -2.139] | REFUTED |
| FCI | cc-pVQZ | 0.173904654 | [-0.810, -0.569] | VERIFIED | 0.109 | [-0.919, -0.677] | VERIFIED |
| FCI | cc-pV5Z | 0.174233600 | [-0.481, -0.240] | VERIFIED | 0.011 | [-0.492, -0.251] | VERIFIED |
| FCI | aug-cc-pVDZ | 0.165939161 | [-8.775, -8.534] | REFUTED | 1.331 | [-10.107, -9.865] | REFUTED |
| FCI | aug-cc-pVTZ | 0.172990219 | [-1.724, -1.483] | UNKNOWN | 0.358 | [-2.082, -1.841] | REFUTED |
| FCI | aug-cc-pVQZ | 0.173969938 | [-0.745, -0.503] | VERIFIED | 0.103 | [-0.848, -0.607] | VERIFIED |
| FCI | aug-cc-pV5Z | 0.174262258 | [-0.452, -0.211] | VERIFIED | 0.010 | [-0.463, -0.221] | VERIFIED |
| SVWN5 | cc-pVDZ | 0.176524386 | [1.810, 2.051] | REFUTED | 45.066 | [-43.257, -43.015] | REFUTED |
| SVWN5 | cc-pVTZ | 0.180160173 | [5.446, 5.687] | REFUTED | 43.305 | [-37.859, -37.618] | REFUTED |
| SVWN5 | cc-pVQZ | 0.180221612 | [5.507, 5.748] | REFUTED | 42.895 | [-37.388, -37.146] | REFUTED |
| SVWN5 | cc-pV5Z | 0.180166983 | [5.452, 5.694] | REFUTED | 42.704 | [-37.252, -37.010] | REFUTED |
| SVWN5 | aug-cc-pVDZ | 0.175835613 | [1.121, 1.362] | VERIFIED | 43.980 | [-42.859, -42.618] | REFUTED |
| SVWN5 | aug-cc-pVTZ | 0.179867146 | [5.153, 5.394] | REFUTED | 42.985 | [-37.832, -37.591] | REFUTED |
| SVWN5 | aug-cc-pVQZ | 0.180085074 | [5.370, 5.612] | REFUTED | 42.752 | [-37.382, -37.140] | REFUTED |
| SVWN5 | aug-cc-pV5Z | 0.180133236 | [5.419, 5.660] | REFUTED | 42.669 | [-37.251, -37.009] | REFUTED |
| PBE | cc-pVDZ | 0.162624109 | [-12.090, -11.849] | REFUTED | 2.744 | [-14.834, -14.593] | REFUTED |
| PBE | cc-pVTZ | 0.166844971 | [-7.870, -7.628] | REFUTED | 0.761 | [-8.631, -8.390] | REFUTED |
| PBE | cc-pVQZ | 0.166825215 | [-7.889, -7.648] | REFUTED | 0.290 | [-8.180, -7.938] | REFUTED |
| PBE | cc-pV5Z | 0.166730119 | [-7.984, -7.743] | REFUTED | 0.057 | [-8.041, -7.800] | REFUTED |
| PBE | aug-cc-pVDZ | 0.161980037 | [-12.735, -12.493] | REFUTED | 1.551 | [-14.286, -14.044] | REFUTED |
| PBE | aug-cc-pVTZ | 0.166489445 | [-8.225, -7.984] | REFUTED | 0.391 | [-8.616, -8.375] | REFUTED |
| PBE | aug-cc-pVQZ | 0.166672654 | [-8.042, -7.801] | REFUTED | 0.132 | [-8.174, -7.932] | REFUTED |
| PBE | aug-cc-pV5Z | 0.166704491 | [-8.010, -7.769] | REFUTED | 0.030 | [-8.040, -7.799] | REFUTED |
| BLYP | cc-pVDZ | 0.168911804 | [-5.803, -5.561] | REFUTED | 7.193 | [-12.996, -12.755] | REFUTED |
| BLYP | cc-pVTZ | 0.174453200 | [-0.261, -0.020] | VERIFIED | 4.889 | [-5.151, -4.909] | REFUTED |
| BLYP | cc-pVQZ | 0.174571469 | [-0.143, 0.098] | VERIFIED | 4.439 | [-4.582, -4.340] | REFUTED |
| BLYP | cc-pV5Z | 0.174512675 | [-0.202, 0.039] | VERIFIED | 4.223 | [-4.425, -4.183] | REFUTED |
| BLYP | aug-cc-pVDZ | 0.168442076 | [-6.273, -6.031] | REFUTED | 5.987 | [-12.259, -12.018] | REFUTED |
| BLYP | aug-cc-pVTZ | 0.174141874 | [-0.573, -0.331] | VERIFIED | 4.556 | [-5.129, -4.888] | REFUTED |
| BLYP | aug-cc-pVQZ | 0.174418483 | [-0.296, -0.055] | VERIFIED | 4.280 | [-4.576, -4.334] | REFUTED |
| BLYP | aug-cc-pV5Z | 0.174474898 | [-0.240, 0.002] | VERIFIED | 4.184 | [-4.424, -4.182] | REFUTED |
| B3LYP | cc-pVDZ | 0.170790352 | [-3.924, -3.683] | REFUTED | -2.516 | [-1.408, -1.167] | VERIFIED |
| B3LYP | cc-pVTZ | 0.175683281 | [0.969, 1.210] | VERIFIED | -4.313 | [5.281, 5.523] | REFUTED |
| B3LYP | cc-pVQZ | 0.175843352 | [1.129, 1.370] | VERIFIED | -4.692 | [5.821, 6.062] | REFUTED |
| B3LYP | cc-pV5Z | 0.175832211 | [1.118, 1.359] | VERIFIED | -4.856 | [5.973, 6.215] | REFUTED |
| B3LYP | aug-cc-pVDZ | 0.170441583 | [-4.273, -4.032] | REFUTED | -3.315 | [-0.958, -0.717] | VERIFIED |
| B3LYP | aug-cc-pVTZ | 0.175501809 | [0.787, 1.029] | VERIFIED | -4.519 | [5.307, 5.548] | REFUTED |
| B3LYP | aug-cc-pVQZ | 0.175757733 | [1.043, 1.285] | VERIFIED | -4.783 | [5.826, 6.068] | REFUTED |
| B3LYP | aug-cc-pV5Z | 0.175813625 | [1.099, 1.340] | VERIFIED | -4.875 | [5.974, 6.216] | REFUTED |
| PBE0 | cc-pVDZ | 0.162742021 | [-11.973, -11.731] | REFUTED | -0.580 | [-11.393, -11.151] | REFUTED |
| PBE0 | cc-pVTZ | 0.166391618 | [-8.323, -8.082] | REFUTED | -2.077 | [-6.246, -6.005] | REFUTED |
| PBE0 | cc-pVQZ | 0.166450214 | [-8.264, -8.023] | REFUTED | -2.455 | [-5.809, -5.568] | REFUTED |
| PBE0 | cc-pV5Z | 0.166418788 | [-8.296, -8.054] | REFUTED | -2.623 | [-5.673, -5.432] | REFUTED |
| PBE0 | aug-cc-pVDZ | 0.162311326 | [-12.403, -12.162] | REFUTED | -1.302 | [-11.101, -10.859] | REFUTED |
| PBE0 | aug-cc-pVTZ | 0.166192213 | [-8.522, -8.281] | REFUTED | -2.293 | [-6.230, -5.988] | REFUTED |
| PBE0 | aug-cc-pVQZ | 0.166370421 | [-8.344, -8.103] | REFUTED | -2.540 | [-5.804, -5.562] | REFUTED |
| PBE0 | aug-cc-pV5Z | 0.166408051 | [-8.307, -8.065] | REFUTED | -2.634 | [-5.672, -5.431] | REFUTED |
| r2SCAN | cc-pVDZ | 0.167466790 | [-7.248, -7.006] | REFUTED | 1.583 | [-8.831, -8.589] | REFUTED |
| r2SCAN | cc-pVTZ | 0.171425167 | [-3.289, -3.048] | REFUTED | 0.144 | [-3.433, -3.192] | REFUTED |
| r2SCAN | cc-pVQZ | 0.171569384 | [-3.145, -2.904] | REFUTED | -0.185 | [-2.960, -2.718] | REFUTED |
| r2SCAN | cc-pV5Z | 0.171575271 | [-3.139, -2.898] | REFUTED | -0.320 | [-2.819, -2.578] | REFUTED |
| r2SCAN | aug-cc-pVDZ | 0.167202198 | [-7.512, -7.271] | REFUTED | 1.059 | [-8.571, -8.330] | REFUTED |
| r2SCAN | aug-cc-pVTZ | 0.171311934 | [-3.403, -3.161] | REFUTED | 0.005 | [-3.407, -3.166] | REFUTED |
| r2SCAN | aug-cc-pVQZ | 0.171515821 | [-3.199, -2.957] | REFUTED | -0.243 | [-2.955, -2.714] | REFUTED |
| r2SCAN | aug-cc-pV5Z | 0.171561648 | [-3.153, -2.912] | REFUTED | -0.335 | [-2.818, -2.577] | REFUTED |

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
