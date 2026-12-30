# All rows

Written by `judge.py` from `results.json` and `intervals.json`; do not edit.
The errors are proven for the printed numbers, rounded outwards. The columns marked [float] are estimates.

## Summary

V = VERIFIED, R = REFUTED, U = UNKNOWN, – = failed.

| | method | cc-pV D T Q 5 | aug-cc-pV D T Q 5 | error in the largest basis (mHa) | basis limit − middle (mHa) [float] |
|---|---|---|---|---|---|
| HeH+ | HF | R R R R | R R R R | [45.668, 45.967] | +45.77 |
| HeH+ | MP2 | R R R R | R R R R | [6.580, 6.878] | +5.87 |
| HeH+ | FCI | R R V V | R R V V | [0.485, 0.783] | +0.03 |
| HeH+ | SVWN5 | R R R R | R R R R | [69.145, 69.443] | +69.24 |
| HeH+ | PBE | R R R R | R R R R | [9.534, 9.832] | +9.63 |
| HeH+ | BLYP | R V R R | R U R R | [-2.400, -2.102] | -2.31 |
| HeH+ | B3LYP | V R R R | V R R R | [-10.105, -9.807] | -10.02 |
| HeH+ | PBE0 | R R R R | R R R R | [7.969, 8.267] | +8.06 |
| HeH+ | r2SCAN | R V U U | R V U U | [-1.890, -1.592] | -1.80 |
| dE | HF | R R R R | R R R R | [3.536, 3.870] | +3.70 |
| dE | MP2 | R V V V | R V V V | [0.981, 1.315] | +1.18 |
| dE | FCI | R V V V | R V V V | [-0.074, 0.260] | +0.12 |
| dE | SVWN5 | U V V V | R V V V | [0.171, 0.505] | +0.32 |
| dE | PBE | V V V V | R V V V | [-1.343, -1.009] | -1.19 |
| dE | BLYP | R V V V | R V V V | [0.853, 1.187] | +1.00 |
| dE | B3LYP | R U U U | R R U U | [1.301, 1.635] | +1.45 |
| dE | PBE0 | U V V V | R V V V | [-0.663, -0.330] | -0.51 |
| dE | r2SCAN | U V V V | R V V V | [-0.747, -0.413] | -0.59 |
| dE, ghost | HF | R R R R | R R R R | [3.539, 3.873] | +3.70 |
| dE, ghost | MP2 | R V V V | R U V V | [1.064, 1.397] | +1.21 |
| dE, ghost | FCI | R V V V | R V V V | [-0.031, 0.302] | +0.12 |
| dE, ghost | SVWN5 | R V V V | R V V V | [0.173, 0.506] | +0.32 |
| dE, ghost | PBE | R V V V | R V V V | [-1.341, -1.008] | -1.19 |
| dE, ghost | BLYP | R V V V | R V V V | [0.855, 1.189] | +1.00 |
| dE, ghost | B3LYP | R U U U | R R U U | [1.302, 1.636] | +1.45 |
| dE, ghost | PBE0 | R V V V | R V V V | [-0.662, -0.328] | -0.51 |
| dE, ghost | r2SCAN | R V V V | R V V V | [-0.745, -0.411] | -0.59 |

## dE, He own basis

| method | basis | dE (Ha) | error of dE (mHa) | dE within 1.6 mHa | error of E(HeH+) (mHa) | within | error of E(He) (mHa) | within | a good dE: why |
|---|---|---|---|---|---|---|---|---|---|
| HF | cc-pVDZ | -0.068439717 | [6.504, 6.838] | REFUTED | [55.104, 55.402] | REFUTED | [48.563, 48.600] | REFUTED |  |
| HF | cc-pVTZ | -0.071098843 | [3.845, 4.179] | REFUTED | [46.452, 46.750] | REFUTED | [42.570, 42.607] | REFUTED |  |
| HF | cc-pVQZ | -0.071362153 | [3.582, 3.916] | REFUTED | [45.827, 46.126] | REFUTED | [42.209, 42.246] | REFUTED |  |
| HF | cc-pV5Z | -0.071407913 | [3.536, 3.870] | REFUTED | [45.671, 45.969] | REFUTED | [42.099, 42.135] | REFUTED |  |
| HF | aug-cc-pVDZ | -0.068401711 | [6.542, 6.876] | REFUTED | [54.597, 54.896] | REFUTED | [48.019, 48.055] | REFUTED |  |
| HF | aug-cc-pVTZ | -0.071091529 | [3.853, 4.186] | REFUTED | [46.429, 46.727] | REFUTED | [42.540, 42.577] | REFUTED |  |
| HF | aug-cc-pVQZ | -0.071361676 | [3.582, 3.916] | REFUTED | [45.820, 46.118] | REFUTED | [42.202, 42.238] | REFUTED |  |
| HF | aug-cc-pV5Z | -0.071408271 | [3.536, 3.870] | REFUTED | [45.668, 45.967] | REFUTED | [42.097, 42.133] | REFUTED |  |
| MP2 | cc-pVDZ | -0.071907366 | [3.037, 3.371] | REFUTED | [25.808, 26.106] | REFUTED | [22.735, 22.771] | REFUTED |  |
| MP2 | cc-pVTZ | -0.074039232 | [0.905, 1.239] | VERIFIED | [10.374, 10.672] | REFUTED | [9.433, 9.469] | REFUTED | cancels |
| MP2 | cc-pVQZ | -0.074116100 | [0.828, 1.162] | VERIFIED | [7.595, 7.894] | REFUTED | [6.731, 6.768] | REFUTED | cancels |
| MP2 | cc-pV5Z | -0.074048511 | [0.896, 1.229] | VERIFIED | [6.624, 6.922] | REFUTED | [5.692, 5.729] | REFUTED | cancels |
| MP2 | aug-cc-pVDZ | -0.071222089 | [3.722, 4.056] | REFUTED | [24.814, 25.113] | REFUTED | [21.056, 21.093] | REFUTED |  |
| MP2 | aug-cc-pVTZ | -0.073761833 | [1.182, 1.516] | VERIFIED | [10.138, 10.436] | REFUTED | [8.919, 8.956] | REFUTED | cancels |
| MP2 | aug-cc-pVQZ | -0.073951934 | [0.992, 1.326] | VERIFIED | [7.506, 7.804] | REFUTED | [6.477, 6.514] | REFUTED | cancels |
| MP2 | aug-cc-pV5Z | -0.073962648 | [0.981, 1.315] | VERIFIED | [6.580, 6.878] | REFUTED | [5.562, 5.599] | REFUTED | cancels |
| FCI | cc-pVDZ | -0.073159134 | [1.785, 2.119] | REFUTED | [17.950, 18.248] | REFUTED | [16.129, 16.165] | REFUTED |  |
| FCI | cc-pVTZ | -0.074948342 | [-0.004, 0.330] | VERIFIED | [3.523, 3.821] | REFUTED | [3.491, 3.528] | REFUTED | cancels |
| FCI | cc-pVQZ | -0.075072107 | [-0.128, 0.206] | VERIFIED | [1.221, 1.519] | VERIFIED | [1.313, 1.349] | VERIFIED | both small |
| FCI | cc-pV5Z | -0.075044937 | [-0.101, 0.233] | VERIFIED | [0.507, 0.805] | VERIFIED | [0.572, 0.608] | VERIFIED | both small |
| FCI | aug-cc-pVDZ | -0.072138407 | [2.806, 3.139] | REFUTED | [17.017, 17.315] | REFUTED | [14.175, 14.212] | REFUTED |  |
| FCI | aug-cc-pVTZ | -0.074788239 | [0.156, 0.490] | VERIFIED | [3.318, 3.616] | REFUTED | [3.126, 3.162] | REFUTED | cancels |
| FCI | aug-cc-pVQZ | -0.075002648 | [-0.059, 0.275] | VERIFIED | [1.167, 1.466] | VERIFIED | [1.190, 1.226] | VERIFIED | both small |
| FCI | aug-cc-pV5Z | -0.075018326 | [-0.074, 0.260] | VERIFIED | [0.485, 0.783] | VERIFIED | [0.523, 0.560] | VERIFIED | both small |
| SVWN5 | cc-pVDZ | -0.073650400 | [1.294, 1.627] | UNKNOWN | [78.347, 78.645] | REFUTED | [77.017, 77.054] | REFUTED |  |
| SVWN5 | cc-pVTZ | -0.074762569 | [0.182, 0.515] | VERIFIED | [69.862, 70.161] | REFUTED | [69.645, 69.681] | REFUTED | cancels |
| SVWN5 | cc-pVQZ | -0.074840208 | [0.104, 0.438] | VERIFIED | [69.299, 69.597] | REFUTED | [69.159, 69.195] | REFUTED | cancels |
| SVWN5 | cc-pV5Z | -0.074829503 | [0.115, 0.448] | VERIFIED | [69.147, 69.445] | REFUTED | [68.996, 69.032] | REFUTED | cancels |
| SVWN5 | aug-cc-pVDZ | -0.071816452 | [3.128, 3.461] | REFUTED | [77.736, 78.034] | REFUTED | [74.572, 74.608] | REFUTED |  |
| SVWN5 | aug-cc-pVTZ | -0.074512971 | [0.431, 0.765] | VERIFIED | [69.842, 70.140] | REFUTED | [69.375, 69.411] | REFUTED | cancels |
| SVWN5 | aug-cc-pVQZ | -0.074720846 | [0.223, 0.557] | VERIFIED | [69.294, 69.592] | REFUTED | [69.034, 69.071] | REFUTED | cancels |
| SVWN5 | aug-cc-pV5Z | -0.074772855 | [0.171, 0.505] | VERIFIED | [69.145, 69.443] | REFUTED | [68.938, 68.974] | REFUTED | cancels |
| PBE | cc-pVDZ | -0.074640159 | [0.304, 0.638] | VERIFIED | [19.601, 19.899] | REFUTED | [19.261, 19.297] | REFUTED | cancels |
| PBE | cc-pVTZ | -0.076281695 | [-1.338, -1.004] | VERIFIED | [10.286, 10.584] | REFUTED | [11.588, 11.624] | REFUTED | cancels |
| PBE | cc-pVQZ | -0.076357714 | [-1.414, -1.080] | VERIFIED | [9.696, 9.994] | REFUTED | [11.073, 11.110] | REFUTED | cancels |
| PBE | cc-pV5Z | -0.076338522 | [-1.394, -1.061] | VERIFIED | [9.536, 9.834] | REFUTED | [10.894, 10.931] | REFUTED | cancels |
| PBE | aug-cc-pVDZ | -0.073033303 | [1.911, 2.245] | REFUTED | [18.714, 19.013] | REFUTED | [16.768, 16.804] | REFUTED |  |
| PBE | aug-cc-pVTZ | -0.076009631 | [-1.066, -0.732] | VERIFIED | [10.268, 10.567] | REFUTED | [11.298, 11.334] | REFUTED | cancels |
| PBE | aug-cc-pVQZ | -0.076234829 | [-1.291, -0.957] | VERIFIED | [9.689, 9.988] | REFUTED | [10.944, 10.980] | REFUTED | cancels |
| PBE | aug-cc-pV5Z | -0.076286912 | [-1.343, -1.009] | VERIFIED | [9.534, 9.832] | REFUTED | [10.841, 10.877] | REFUTED | cancels |
| BLYP | cc-pVDZ | -0.072728402 | [2.216, 2.549] | REFUTED | [8.123, 8.422] | REFUTED | [5.872, 5.908] | REFUTED |  |
| BLYP | cc-pVTZ | -0.074076575 | [0.868, 1.201] | VERIFIED | [-1.590, -1.292] | VERIFIED | [-2.494, -2.458] | REFUTED | cancels |
| BLYP | cc-pVQZ | -0.074156962 | [0.787, 1.121] | VERIFIED | [-2.223, -1.925] | REFUTED | [-3.046, -3.010] | REFUTED | cancels |
| BLYP | cc-pV5Z | -0.074143233 | [0.801, 1.135] | VERIFIED | [-2.397, -2.099] | REFUTED | [-3.234, -3.197] | REFUTED | cancels |
| BLYP | aug-cc-pVDZ | -0.070849498 | [4.095, 4.428] | REFUTED | [7.189, 7.488] | REFUTED | [3.059, 3.095] | REFUTED |  |
| BLYP | aug-cc-pVTZ | -0.073795830 | [1.148, 1.482] | VERIFIED | [-1.604, -1.305] | UNKNOWN | [-2.788, -2.752] | REFUTED | cancels |
| BLYP | aug-cc-pVQZ | -0.074028091 | [0.916, 1.250] | VERIFIED | [-2.229, -1.931] | REFUTED | [-3.181, -3.145] | REFUTED | cancels |
| BLYP | aug-cc-pV5Z | -0.074090706 | [0.853, 1.187] | VERIFIED | [-2.400, -2.102] | REFUTED | [-3.289, -3.253] | REFUTED | cancels |
| B3LYP | cc-pVDZ | -0.071722054 | [3.222, 3.556] | REFUTED | [-0.072, 0.226] | VERIFIED | [-3.330, -3.294] | REFUTED |  |
| B3LYP | cc-pVTZ | -0.073509763 | [1.434, 1.768] | UNKNOWN | [-9.313, -9.014] | REFUTED | [-10.783, -10.746] | REFUTED |  |
| B3LYP | cc-pVQZ | -0.073654872 | [1.289, 1.623] | UNKNOWN | [-9.933, -9.634] | REFUTED | [-11.258, -11.221] | REFUTED |  |
| B3LYP | cc-pV5Z | -0.073670315 | [1.274, 1.608] | UNKNOWN | [-10.102, -9.804] | REFUTED | [-11.412, -11.375] | REFUTED |  |
| B3LYP | aug-cc-pVDZ | -0.070432019 | [4.512, 4.846] | REFUTED | [-0.824, -0.526] | VERIFIED | [-5.372, -5.336] | REFUTED |  |
| B3LYP | aug-cc-pVTZ | -0.073338370 | [1.606, 1.940] | REFUTED | [-9.328, -9.030] | REFUTED | [-10.970, -10.934] | REFUTED |  |
| B3LYP | aug-cc-pVQZ | -0.073582791 | [1.361, 1.695] | UNKNOWN | [-9.939, -9.641] | REFUTED | [-11.337, -11.300] | REFUTED |  |
| B3LYP | aug-cc-pV5Z | -0.073643287 | [1.301, 1.635] | UNKNOWN | [-10.105, -9.807] | REFUTED | [-11.442, -11.405] | REFUTED |  |
| PBE0 | cc-pVDZ | -0.073377708 | [1.566, 1.900] | UNKNOWN | [17.627, 17.925] | REFUTED | [16.025, 16.061] | REFUTED |  |
| PBE0 | cc-pVTZ | -0.075469658 | [-0.526, -0.192] | VERIFIED | [8.718, 9.017] | REFUTED | [9.208, 9.244] | REFUTED | cancels |
| PBE0 | cc-pVQZ | -0.075619657 | [-0.676, -0.342] | VERIFIED | [8.129, 8.428] | REFUTED | [8.769, 8.805] | REFUTED | cancels |
| PBE0 | cc-pV5Z | -0.075632838 | [-0.689, -0.355] | VERIFIED | [7.971, 8.269] | REFUTED | [8.624, 8.660] | REFUTED | cancels |
| PBE0 | aug-cc-pVDZ | -0.072426210 | [2.518, 2.852] | REFUTED | [16.916, 17.214] | REFUTED | [14.362, 14.398] | REFUTED |  |
| PBE0 | aug-cc-pVTZ | -0.075319127 | [-0.375, -0.041] | VERIFIED | [8.698, 8.996] | REFUTED | [9.037, 9.073] | REFUTED | cancels |
| PBE0 | aug-cc-pVQZ | -0.075555578 | [-0.611, -0.278] | VERIFIED | [8.123, 8.421] | REFUTED | [8.698, 8.735] | REFUTED | cancels |
| PBE0 | aug-cc-pV5Z | -0.075607486 | [-0.663, -0.330] | VERIFIED | [7.969, 8.267] | REFUTED | [8.596, 8.633] | REFUTED | cancels |
| r2SCAN | cc-pVDZ | -0.073529131 | [1.415, 1.749] | UNKNOWN | [7.678, 7.977] | REFUTED | [6.228, 6.264] | REFUTED |  |
| r2SCAN | cc-pVTZ | -0.075527382 | [-0.583, -0.249] | VERIFIED | [-1.139, -0.841] | VERIFIED | [-0.592, -0.555] | VERIFIED | both small |
| r2SCAN | cc-pVQZ | -0.075695913 | [-0.752, -0.418] | VERIFIED | [-1.732, -1.433] | UNKNOWN | [-1.016, -0.979] | VERIFIED | open |
| r2SCAN | cc-pV5Z | -0.075717533 | [-0.773, -0.440] | VERIFIED | [-1.888, -1.590] | UNKNOWN | [-1.151, -1.115] | VERIFIED | open |
| r2SCAN | aug-cc-pVDZ | -0.072660829 | [2.283, 2.617] | REFUTED | [7.056, 7.354] | REFUTED | [4.737, 4.773] | REFUTED |  |
| r2SCAN | aug-cc-pVTZ | -0.075411507 | [-0.467, -0.134] | VERIFIED | [-1.162, -0.863] | VERIFIED | [-0.730, -0.694] | VERIFIED | both small |
| r2SCAN | aug-cc-pVQZ | -0.075640213 | [-0.696, -0.362] | VERIFIED | [-1.736, -1.438] | UNKNOWN | [-1.076, -1.040] | VERIFIED | open |
| r2SCAN | aug-cc-pV5Z | -0.075690704 | [-0.747, -0.413] | VERIFIED | [-1.890, -1.592] | UNKNOWN | [-1.180, -1.143] | VERIFIED | open |

## dE, He with ghost H

| method | basis | dE (Ha) | error of dE (mHa) | dE within 1.6 mHa | error of E(HeH+) (mHa) | within | error of E(He) (mHa) | within | a good dE: why |
|---|---|---|---|---|---|---|---|---|---|
| HF | cc-pVDZ | -0.068107630 | [6.836, 7.170] | REFUTED | [55.104, 55.402] | REFUTED | [48.231, 48.268] | REFUTED |  |
| HF | cc-pVTZ | -0.071086534 | [3.858, 4.191] | REFUTED | [46.452, 46.750] | REFUTED | [42.558, 42.594] | REFUTED |  |
| HF | cc-pVQZ | -0.071357104 | [3.587, 3.921] | REFUTED | [45.827, 46.126] | REFUTED | [42.204, 42.241] | REFUTED |  |
| HF | cc-pV5Z | -0.071405737 | [3.538, 3.872] | REFUTED | [45.671, 45.969] | REFUTED | [42.097, 42.133] | REFUTED |  |
| HF | aug-cc-pVDZ | -0.068128173 | [6.816, 7.150] | REFUTED | [54.597, 54.896] | REFUTED | [47.745, 47.782] | REFUTED |  |
| HF | aug-cc-pVTZ | -0.071067373 | [3.877, 4.211] | REFUTED | [46.429, 46.727] | REFUTED | [42.516, 42.552] | REFUTED |  |
| HF | aug-cc-pVQZ | -0.071352145 | [3.592, 3.926] | REFUTED | [45.820, 46.118] | REFUTED | [42.192, 42.229] | REFUTED |  |
| HF | aug-cc-pV5Z | -0.071404890 | [3.539, 3.873] | REFUTED | [45.668, 45.967] | REFUTED | [42.093, 42.130] | REFUTED |  |
| MP2 | cc-pVDZ | -0.070879490 | [4.065, 4.398] | REFUTED | [25.808, 26.106] | REFUTED | [21.707, 21.743] | REFUTED |  |
| MP2 | cc-pVTZ | -0.073697926 | [1.246, 1.580] | VERIFIED | [10.374, 10.672] | REFUTED | [9.091, 9.128] | REFUTED | cancels |
| MP2 | cc-pVQZ | -0.073915329 | [1.029, 1.363] | VERIFIED | [7.595, 7.894] | REFUTED | [6.531, 6.567] | REFUTED | cancels |
| MP2 | cc-pV5Z | -0.073932662 | [1.011, 1.345] | VERIFIED | [6.624, 6.922] | REFUTED | [5.576, 5.613] | REFUTED | cancels |
| MP2 | aug-cc-pVDZ | -0.070406288 | [4.538, 4.872] | REFUTED | [24.814, 25.113] | REFUTED | [20.241, 20.277] | REFUTED |  |
| MP2 | aug-cc-pVTZ | -0.073489678 | [1.454, 1.788] | UNKNOWN | [10.138, 10.436] | REFUTED | [8.647, 8.684] | REFUTED |  |
| MP2 | aug-cc-pVQZ | -0.073811721 | [1.132, 1.466] | VERIFIED | [7.506, 7.804] | REFUTED | [6.337, 6.374] | REFUTED | cancels |
| MP2 | aug-cc-pV5Z | -0.073880482 | [1.064, 1.397] | VERIFIED | [6.580, 6.878] | REFUTED | [5.480, 5.517] | REFUTED | cancels |
| FCI | cc-pVDZ | -0.072146975 | [2.797, 3.131] | REFUTED | [17.950, 18.248] | REFUTED | [15.117, 15.153] | REFUTED |  |
| FCI | cc-pVTZ | -0.074696015 | [0.248, 0.582] | VERIFIED | [3.523, 3.821] | REFUTED | [3.239, 3.276] | REFUTED | cancels |
| FCI | cc-pVQZ | -0.074959392 | [-0.015, 0.319] | VERIFIED | [1.221, 1.519] | VERIFIED | [1.200, 1.236] | VERIFIED | both small |
| FCI | cc-pV5Z | -0.074992644 | [-0.049, 0.285] | VERIFIED | [0.507, 0.805] | VERIFIED | [0.519, 0.556] | VERIFIED | both small |
| FCI | aug-cc-pVDZ | -0.071467842 | [3.476, 3.810] | REFUTED | [17.017, 17.315] | REFUTED | [13.505, 13.541] | REFUTED |  |
| FCI | aug-cc-pVTZ | -0.074572153 | [0.372, 0.706] | VERIFIED | [3.318, 3.616] | REFUTED | [2.910, 2.946] | REFUTED | cancels |
| FCI | aug-cc-pVQZ | -0.074914640 | [0.029, 0.363] | VERIFIED | [1.167, 1.466] | VERIFIED | [1.102, 1.138] | VERIFIED | both small |
| FCI | aug-cc-pV5Z | -0.074975462 | [-0.031, 0.302] | VERIFIED | [0.485, 0.783] | VERIFIED | [0.480, 0.517] | VERIFIED | both small |
| SVWN5 | cc-pVDZ | -0.072260960 | [2.683, 3.017] | REFUTED | [78.347, 78.645] | REFUTED | [75.628, 75.664] | REFUTED |  |
| SVWN5 | cc-pVTZ | -0.074618451 | [0.326, 0.659] | VERIFIED | [69.862, 70.161] | REFUTED | [69.501, 69.537] | REFUTED | cancels |
| SVWN5 | cc-pVQZ | -0.074758952 | [0.185, 0.519] | VERIFIED | [69.299, 69.597] | REFUTED | [69.078, 69.114] | REFUTED | cancels |
| SVWN5 | cc-pV5Z | -0.074784103 | [0.160, 0.494] | VERIFIED | [69.147, 69.445] | REFUTED | [68.951, 68.987] | REFUTED | cancels |
| SVWN5 | aug-cc-pVDZ | -0.071773733 | [3.170, 3.504] | REFUTED | [77.736, 78.034] | REFUTED | [74.529, 74.566] | REFUTED |  |
| SVWN5 | aug-cc-pVTZ | -0.074494080 | [0.450, 0.784] | VERIFIED | [69.842, 70.140] | REFUTED | [69.356, 69.392] | REFUTED | cancels |
| SVWN5 | aug-cc-pVQZ | -0.074716960 | [0.227, 0.561] | VERIFIED | [69.294, 69.592] | REFUTED | [69.031, 69.067] | REFUTED | cancels |
| SVWN5 | aug-cc-pV5Z | -0.074771436 | [0.173, 0.506] | VERIFIED | [69.145, 69.443] | REFUTED | [68.936, 68.973] | REFUTED | cancels |
| PBE | cc-pVDZ | -0.073211756 | [1.732, 2.066] | REFUTED | [19.601, 19.899] | REFUTED | [17.832, 17.869] | REFUTED |  |
| PBE | cc-pVTZ | -0.076119591 | [-1.175, -0.842] | VERIFIED | [10.286, 10.584] | REFUTED | [11.426, 11.462] | REFUTED | cancels |
| PBE | cc-pVQZ | -0.076271561 | [-1.327, -0.994] | VERIFIED | [9.696, 9.994] | REFUTED | [10.987, 11.024] | REFUTED | cancels |
| PBE | cc-pV5Z | -0.076296583 | [-1.352, -1.019] | VERIFIED | [9.536, 9.834] | REFUTED | [10.852, 10.889] | REFUTED | cancels |
| PBE | aug-cc-pVDZ | -0.073003872 | [1.940, 2.274] | REFUTED | [18.714, 19.013] | REFUTED | [16.738, 16.775] | REFUTED |  |
| PBE | aug-cc-pVTZ | -0.075997866 | [-1.054, -0.720] | VERIFIED | [10.268, 10.567] | REFUTED | [11.286, 11.323] | REFUTED | cancels |
| PBE | aug-cc-pVQZ | -0.076231584 | [-1.287, -0.954] | VERIFIED | [9.689, 9.988] | REFUTED | [10.941, 10.977] | REFUTED | cancels |
| PBE | aug-cc-pV5Z | -0.076285473 | [-1.341, -1.008] | VERIFIED | [9.534, 9.832] | REFUTED | [10.839, 10.876] | REFUTED | cancels |
| BLYP | cc-pVDZ | -0.071090120 | [3.854, 4.188] | REFUTED | [8.123, 8.422] | REFUTED | [4.233, 4.270] | REFUTED |  |
| BLYP | cc-pVTZ | -0.073913878 | [1.030, 1.364] | VERIFIED | [-1.590, -1.292] | VERIFIED | [-2.657, -2.620] | REFUTED | cancels |
| BLYP | cc-pVQZ | -0.074067000 | [0.877, 1.211] | VERIFIED | [-2.223, -1.925] | REFUTED | [-3.136, -3.100] | REFUTED | cancels |
| BLYP | cc-pV5Z | -0.074100016 | [0.844, 1.178] | VERIFIED | [-2.397, -2.099] | REFUTED | [-3.277, -3.241] | REFUTED | cancels |
| BLYP | aug-cc-pVDZ | -0.070820581 | [4.124, 4.457] | REFUTED | [7.189, 7.488] | REFUTED | [3.030, 3.066] | REFUTED |  |
| BLYP | aug-cc-pVTZ | -0.073778615 | [1.166, 1.499] | VERIFIED | [-1.604, -1.305] | UNKNOWN | [-2.805, -2.769] | REFUTED | cancels |
| BLYP | aug-cc-pVQZ | -0.074024824 | [0.919, 1.253] | VERIFIED | [-2.229, -1.931] | REFUTED | [-3.185, -3.148] | REFUTED | cancels |
| BLYP | aug-cc-pV5Z | -0.074089237 | [0.855, 1.189] | VERIFIED | [-2.400, -2.102] | REFUTED | [-3.291, -3.254] | REFUTED | cancels |
| B3LYP | cc-pVDZ | -0.070566662 | [4.377, 4.711] | REFUTED | [-0.072, 0.226] | VERIFIED | [-4.486, -4.449] | REFUTED |  |
| B3LYP | cc-pVTZ | -0.073411784 | [1.532, 1.866] | UNKNOWN | [-9.313, -9.014] | REFUTED | [-10.881, -10.844] | REFUTED |  |
| B3LYP | cc-pVQZ | -0.073604633 | [1.339, 1.673] | UNKNOWN | [-9.933, -9.634] | REFUTED | [-11.308, -11.272] | REFUTED |  |
| B3LYP | cc-pV5Z | -0.073647344 | [1.297, 1.631] | UNKNOWN | [-10.102, -9.804] | REFUTED | [-11.435, -11.398] | REFUTED |  |
| B3LYP | aug-cc-pVDZ | -0.070399345 | [4.545, 4.879] | REFUTED | [-0.824, -0.526] | VERIFIED | [-5.405, -5.369] | REFUTED |  |
| B3LYP | aug-cc-pVTZ | -0.073323167 | [1.621, 1.955] | REFUTED | [-9.328, -9.030] | REFUTED | [-10.985, -10.949] | REFUTED |  |
| B3LYP | aug-cc-pVQZ | -0.073580006 | [1.364, 1.698] | UNKNOWN | [-9.939, -9.641] | REFUTED | [-11.339, -11.303] | REFUTED |  |
| B3LYP | aug-cc-pV5Z | -0.073641674 | [1.302, 1.636] | UNKNOWN | [-10.105, -9.807] | REFUTED | [-11.443, -11.407] | REFUTED |  |
| PBE0 | cc-pVDZ | -0.072452950 | [2.491, 2.825] | REFUTED | [17.627, 17.925] | REFUTED | [15.100, 15.137] | REFUTED |  |
| PBE0 | cc-pVTZ | -0.075380085 | [-0.436, -0.102] | VERIFIED | [8.718, 9.017] | REFUTED | [9.118, 9.155] | REFUTED | cancels |
| PBE0 | cc-pVQZ | -0.075574759 | [-0.631, -0.297] | VERIFIED | [8.129, 8.428] | REFUTED | [8.724, 8.760] | REFUTED | cancels |
| PBE0 | cc-pV5Z | -0.075611616 | [-0.667, -0.334] | VERIFIED | [7.971, 8.269] | REFUTED | [8.603, 8.639] | REFUTED | cancels |
| PBE0 | aug-cc-pVDZ | -0.072361114 | [2.583, 2.917] | REFUTED | [16.916, 17.214] | REFUTED | [14.297, 14.333] | REFUTED |  |
| PBE0 | aug-cc-pVTZ | -0.075308499 | [-0.364, -0.031] | VERIFIED | [8.698, 8.996] | REFUTED | [9.026, 9.062] | REFUTED | cancels |
| PBE0 | aug-cc-pVQZ | -0.075552909 | [-0.609, -0.275] | VERIFIED | [8.123, 8.421] | REFUTED | [8.695, 8.732] | REFUTED | cancels |
| PBE0 | aug-cc-pV5Z | -0.075606028 | [-0.662, -0.328] | VERIFIED | [7.969, 8.267] | REFUTED | [8.595, 8.631] | REFUTED | cancels |
| r2SCAN | cc-pVDZ | -0.072712275 | [2.232, 2.566] | REFUTED | [7.678, 7.977] | REFUTED | [5.411, 5.447] | REFUTED |  |
| r2SCAN | cc-pVTZ | -0.075459820 | [-0.516, -0.182] | VERIFIED | [-1.139, -0.841] | VERIFIED | [-0.659, -0.623] | VERIFIED | both small |
| r2SCAN | cc-pVQZ | -0.075657550 | [-0.713, -0.380] | VERIFIED | [-1.732, -1.433] | UNKNOWN | [-1.054, -1.018] | VERIFIED | open |
| r2SCAN | cc-pV5Z | -0.075695338 | [-0.751, -0.417] | VERIFIED | [-1.888, -1.590] | UNKNOWN | [-1.173, -1.137] | VERIFIED | open |
| r2SCAN | aug-cc-pVDZ | -0.072593288 | [2.351, 2.685] | REFUTED | [7.056, 7.354] | REFUTED | [4.669, 4.706] | REFUTED |  |
| r2SCAN | aug-cc-pVTZ | -0.075391878 | [-0.448, -0.114] | VERIFIED | [-1.162, -0.863] | VERIFIED | [-0.750, -0.713] | VERIFIED | both small |
| r2SCAN | aug-cc-pVQZ | -0.075635161 | [-0.691, -0.357] | VERIFIED | [-1.736, -1.438] | UNKNOWN | [-1.081, -1.045] | VERIFIED | open |
| r2SCAN | aug-cc-pV5Z | -0.075689260 | [-0.745, -0.411] | VERIFIED | [-1.890, -1.592] | UNKNOWN | [-1.181, -1.145] | VERIFIED | open |

## HeH+

| method | basis | printed energy (Ha) | error (mHa) | within 1.6 mHa | basis limit − middle of interval (mHa) [float] |
|---|---|---|---|---|---|
| HF | cc-pVDZ | -2.923600194 | [55.104, 55.402] | REFUTED |  |
| HF | cc-pVTZ | -2.932252188 | [46.452, 46.750] | REFUTED |  |
| HF | cc-pVQZ | -2.932876380 | [45.827, 46.126] | REFUTED |  |
| HF | cc-pV5Z | -2.933032748 | [45.671, 45.969] | REFUTED | +45.77 |
| HF | aug-cc-pVDZ | -2.924106379 | [54.597, 54.896] | REFUTED |  |
| HF | aug-cc-pVTZ | -2.932274955 | [46.429, 46.727] | REFUTED |  |
| HF | aug-cc-pVQZ | -2.932883672 | [45.820, 46.118] | REFUTED |  |
| HF | aug-cc-pV5Z | -2.933035200 | [45.668, 45.967] | REFUTED | +45.77 |
| MP2 | cc-pVDZ | -2.952896183 | [25.808, 26.106] | REFUTED |  |
| MP2 | cc-pVTZ | -2.968330139 | [10.374, 10.672] | REFUTED |  |
| MP2 | cc-pVQZ | -2.971108331 | [7.595, 7.894] | REFUTED |  |
| MP2 | cc-pV5Z | -2.972079858 | [6.624, 6.922] | REFUTED | +5.87 |
| MP2 | aug-cc-pVDZ | -2.953889268 | [24.814, 25.113] | REFUTED |  |
| MP2 | aug-cc-pVTZ | -2.968566074 | [10.138, 10.436] | REFUTED |  |
| MP2 | aug-cc-pVQZ | -2.971198059 | [7.506, 7.804] | REFUTED |  |
| MP2 | aug-cc-pV5Z | -2.972123802 | [6.580, 6.878] | REFUTED | +5.87 |
| FCI | cc-pVDZ | -2.960753965 | [17.950, 18.248] | REFUTED |  |
| FCI | cc-pVTZ | -2.975180511 | [3.523, 3.821] | REFUTED |  |
| FCI | cc-pVQZ | -2.977482985 | [1.221, 1.519] | VERIFIED |  |
| FCI | cc-pV5Z | -2.978196821 | [0.507, 0.805] | VERIFIED | +0.02 |
| FCI | aug-cc-pVDZ | -2.961686892 | [17.017, 17.315] | REFUTED |  |
| FCI | aug-cc-pVTZ | -2.975386162 | [3.318, 3.616] | REFUTED |  |
| FCI | aug-cc-pVQZ | -2.977536247 | [1.167, 1.466] | VERIFIED |  |
| FCI | aug-cc-pV5Z | -2.978218856 | [0.485, 0.783] | VERIFIED | +0.03 |
| SVWN5 | cc-pVDZ | -2.900356954 | [78.347, 78.645] | REFUTED |  |
| SVWN5 | cc-pVTZ | -2.908841366 | [69.862, 70.161] | REFUTED |  |
| SVWN5 | cc-pVQZ | -2.909404951 | [69.299, 69.597] | REFUTED |  |
| SVWN5 | cc-pV5Z | -2.909557106 | [69.147, 69.445] | REFUTED | +69.24 |
| SVWN5 | aug-cc-pVDZ | -2.900968075 | [77.736, 78.034] | REFUTED |  |
| SVWN5 | aug-cc-pVTZ | -2.908861880 | [69.842, 70.140] | REFUTED |  |
| SVWN5 | aug-cc-pVQZ | -2.909409969 | [69.294, 69.592] | REFUTED |  |
| SVWN5 | aug-cc-pV5Z | -2.909558774 | [69.145, 69.443] | REFUTED | +69.24 |
| PBE | cc-pVDZ | -2.959103108 | [19.601, 19.899] | REFUTED |  |
| PBE | cc-pVTZ | -2.968417598 | [10.286, 10.584] | REFUTED |  |
| PBE | cc-pVQZ | -2.969008031 | [9.696, 9.994] | REFUTED |  |
| PBE | cc-pV5Z | -2.969167984 | [9.536, 9.834] | REFUTED | +9.63 |
| PBE | aug-cc-pVDZ | -2.959989274 | [18.714, 19.013] | REFUTED |  |
| PBE | aug-cc-pVTZ | -2.968435226 | [10.268, 10.567] | REFUTED |  |
| PBE | aug-cc-pVQZ | -2.969014419 | [9.689, 9.988] | REFUTED |  |
| PBE | aug-cc-pV5Z | -2.969170003 | [9.534, 9.832] | REFUTED | +9.63 |
| BLYP | cc-pVDZ | -2.970580242 | [8.123, 8.422] | REFUTED |  |
| BLYP | cc-pVTZ | -2.980294166 | [-1.590, -1.292] | VERIFIED |  |
| BLYP | cc-pVQZ | -2.980926826 | [-2.223, -1.925] | REFUTED |  |
| BLYP | cc-pV5Z | -2.981100756 | [-2.397, -2.099] | REFUTED | -2.31 |
| BLYP | aug-cc-pVDZ | -2.971514452 | [7.189, 7.488] | REFUTED |  |
| BLYP | aug-cc-pVTZ | -2.980307438 | [-1.604, -1.305] | UNKNOWN |  |
| BLYP | aug-cc-pVQZ | -2.980933150 | [-2.229, -1.931] | REFUTED |  |
| BLYP | aug-cc-pV5Z | -2.981103663 | [-2.400, -2.102] | REFUTED | -2.31 |
| B3LYP | cc-pVDZ | -2.978776148 | [-0.072, 0.226] | VERIFIED |  |
| B3LYP | cc-pVTZ | -2.988016318 | [-9.313, -9.014] | REFUTED |  |
| B3LYP | cc-pVQZ | -2.988636253 | [-9.933, -9.634] | REFUTED |  |
| B3LYP | cc-pV5Z | -2.988805888 | [-10.102, -9.804] | REFUTED | -10.02 |
| B3LYP | aug-cc-pVDZ | -2.979527989 | [-0.824, -0.526] | VERIFIED |  |
| B3LYP | aug-cc-pVTZ | -2.988032188 | [-9.328, -9.030] | REFUTED |  |
| B3LYP | aug-cc-pVQZ | -2.988643040 | [-9.939, -9.641] | REFUTED |  |
| B3LYP | aug-cc-pV5Z | -2.988808642 | [-10.105, -9.807] | REFUTED | -10.02 |
| PBE0 | cc-pVDZ | -2.961076509 | [17.627, 17.925] | REFUTED |  |
| PBE0 | cc-pVTZ | -2.969985285 | [8.718, 9.017] | REFUTED |  |
| PBE0 | cc-pVQZ | -2.970574456 | [8.129, 8.428] | REFUTED |  |
| PBE0 | cc-pV5Z | -2.970732650 | [7.971, 8.269] | REFUTED | +8.06 |
| PBE0 | aug-cc-pVDZ | -2.961787962 | [16.916, 17.214] | REFUTED |  |
| PBE0 | aug-cc-pVTZ | -2.970006177 | [8.698, 8.996] | REFUTED |  |
| PBE0 | aug-cc-pVQZ | -2.970581038 | [8.123, 8.421] | REFUTED |  |
| PBE0 | aug-cc-pV5Z | -2.970734646 | [7.969, 8.267] | REFUTED | +8.06 |
| r2SCAN | cc-pVDZ | -2.971025220 | [7.678, 7.977] | REFUTED |  |
| r2SCAN | cc-pVTZ | -2.979842823 | [-1.139, -0.841] | VERIFIED |  |
| r2SCAN | cc-pVQZ | -2.980435312 | [-1.732, -1.433] | UNKNOWN |  |
| r2SCAN | cc-pV5Z | -2.980592168 | [-1.888, -1.590] | UNKNOWN | -1.80 |
| r2SCAN | aug-cc-pVDZ | -2.971647514 | [7.056, 7.354] | REFUTED |  |
| r2SCAN | aug-cc-pVTZ | -2.979865224 | [-1.162, -0.863] | VERIFIED |  |
| r2SCAN | aug-cc-pVQZ | -2.980440047 | [-1.736, -1.438] | UNKNOWN |  |
| r2SCAN | aug-cc-pV5Z | -2.980593955 | [-1.890, -1.592] | UNKNOWN | -1.80 |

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

## He+gH

| method | basis | printed energy (Ha) | error (mHa) | within 1.6 mHa | basis limit − middle of interval (mHa) [float] |
|---|---|---|---|---|---|
| HF | cc-pVDZ | -2.855492564 | [48.231, 48.268] | REFUTED |  |
| HF | cc-pVTZ | -2.861165654 | [42.558, 42.594] | REFUTED |  |
| HF | cc-pVQZ | -2.861519276 | [42.204, 42.241] | REFUTED |  |
| HF | cc-pV5Z | -2.861627011 | [42.097, 42.133] | REFUTED | +42.07 |
| HF | aug-cc-pVDZ | -2.855978206 | [47.745, 47.782] | REFUTED |  |
| HF | aug-cc-pVTZ | -2.861207582 | [42.516, 42.552] | REFUTED |  |
| HF | aug-cc-pVQZ | -2.861531527 | [42.192, 42.229] | REFUTED |  |
| HF | aug-cc-pV5Z | -2.861630310 | [42.093, 42.130] | REFUTED | +42.07 |
| MP2 | cc-pVDZ | -2.882016693 | [21.707, 21.743] | REFUTED |  |
| MP2 | cc-pVTZ | -2.894632213 | [9.091, 9.128] | REFUTED |  |
| MP2 | cc-pVQZ | -2.897193002 | [6.531, 6.567] | REFUTED |  |
| MP2 | cc-pV5Z | -2.898147196 | [5.576, 5.613] | REFUTED | +4.66 |
| MP2 | aug-cc-pVDZ | -2.883482980 | [20.241, 20.277] | REFUTED |  |
| MP2 | aug-cc-pVTZ | -2.895076396 | [8.647, 8.684] | REFUTED |  |
| MP2 | aug-cc-pVQZ | -2.897386338 | [6.337, 6.374] | REFUTED |  |
| MP2 | aug-cc-pV5Z | -2.898243320 | [5.480, 5.517] | REFUTED | +4.66 |
| FCI | cc-pVDZ | -2.888606990 | [15.117, 15.153] | REFUTED |  |
| FCI | cc-pVTZ | -2.900484496 | [3.239, 3.276] | REFUTED |  |
| FCI | cc-pVQZ | -2.902523593 | [1.200, 1.236] | VERIFIED |  |
| FCI | cc-pV5Z | -2.903204177 | [0.519, 0.556] | VERIFIED | -0.11 |
| FCI | aug-cc-pVDZ | -2.890219050 | [13.505, 13.541] | REFUTED |  |
| FCI | aug-cc-pVTZ | -2.900814009 | [2.910, 2.946] | REFUTED |  |
| FCI | aug-cc-pVQZ | -2.902621607 | [1.102, 1.138] | VERIFIED |  |
| FCI | aug-cc-pV5Z | -2.903243394 | [0.480, 0.517] | VERIFIED | -0.09 |
| SVWN5 | cc-pVDZ | -2.828095994 | [75.628, 75.664] | REFUTED |  |
| SVWN5 | cc-pVTZ | -2.834222915 | [69.501, 69.537] | REFUTED |  |
| SVWN5 | cc-pVQZ | -2.834645999 | [69.078, 69.114] | REFUTED |  |
| SVWN5 | cc-pV5Z | -2.834773003 | [68.951, 68.987] | REFUTED | +68.91 |
| SVWN5 | aug-cc-pVDZ | -2.829194342 | [74.529, 74.566] | REFUTED |  |
| SVWN5 | aug-cc-pVTZ | -2.834367800 | [69.356, 69.392] | REFUTED |  |
| SVWN5 | aug-cc-pVQZ | -2.834693009 | [69.031, 69.067] | REFUTED |  |
| SVWN5 | aug-cc-pV5Z | -2.834787338 | [68.936, 68.973] | REFUTED | +68.92 |
| PBE | cc-pVDZ | -2.885891352 | [17.832, 17.869] | REFUTED |  |
| PBE | cc-pVTZ | -2.892298007 | [11.426, 11.462] | REFUTED |  |
| PBE | cc-pVQZ | -2.892736470 | [10.987, 11.024] | REFUTED |  |
| PBE | cc-pV5Z | -2.892871401 | [10.852, 10.889] | REFUTED | +10.81 |
| PBE | aug-cc-pVDZ | -2.886985402 | [16.738, 16.775] | REFUTED |  |
| PBE | aug-cc-pVTZ | -2.892437360 | [11.286, 11.323] | REFUTED |  |
| PBE | aug-cc-pVQZ | -2.892782835 | [10.941, 10.977] | REFUTED |  |
| PBE | aug-cc-pV5Z | -2.892884530 | [10.839, 10.876] | REFUTED | +10.81 |
| BLYP | cc-pVDZ | -2.899490122 | [4.233, 4.270] | REFUTED |  |
| BLYP | cc-pVTZ | -2.906380288 | [-2.657, -2.620] | REFUTED |  |
| BLYP | cc-pVQZ | -2.906859826 | [-3.136, -3.100] | REFUTED |  |
| BLYP | cc-pV5Z | -2.907000740 | [-3.277, -3.241] | REFUTED | -3.32 |
| BLYP | aug-cc-pVDZ | -2.900693871 | [3.030, 3.066] | REFUTED |  |
| BLYP | aug-cc-pVTZ | -2.906528823 | [-2.805, -2.769] | REFUTED |  |
| BLYP | aug-cc-pVQZ | -2.906908326 | [-3.185, -3.148] | REFUTED |  |
| BLYP | aug-cc-pV5Z | -2.907014426 | [-3.291, -3.254] | REFUTED | -3.31 |
| B3LYP | cc-pVDZ | -2.908209486 | [-4.486, -4.449] | REFUTED |  |
| B3LYP | cc-pVTZ | -2.914604534 | [-10.881, -10.844] | REFUTED |  |
| B3LYP | cc-pVQZ | -2.915031620 | [-11.308, -11.272] | REFUTED |  |
| B3LYP | cc-pV5Z | -2.915158544 | [-11.435, -11.398] | REFUTED | -11.47 |
| B3LYP | aug-cc-pVDZ | -2.909128644 | [-5.405, -5.369] | REFUTED |  |
| B3LYP | aug-cc-pVTZ | -2.914709021 | [-10.985, -10.949] | REFUTED |  |
| B3LYP | aug-cc-pVQZ | -2.915063034 | [-11.339, -11.303] | REFUTED |  |
| B3LYP | aug-cc-pV5Z | -2.915166968 | [-11.443, -11.407] | REFUTED | -11.47 |
| PBE0 | cc-pVDZ | -2.888623559 | [15.100, 15.137] | REFUTED |  |
| PBE0 | cc-pVTZ | -2.894605200 | [9.118, 9.155] | REFUTED |  |
| PBE0 | cc-pVQZ | -2.894999697 | [8.724, 8.760] | REFUTED |  |
| PBE0 | cc-pV5Z | -2.895121034 | [8.603, 8.639] | REFUTED | +8.57 |
| PBE0 | aug-cc-pVDZ | -2.889426848 | [14.297, 14.333] | REFUTED |  |
| PBE0 | aug-cc-pVTZ | -2.894697678 | [9.026, 9.062] | REFUTED |  |
| PBE0 | aug-cc-pVQZ | -2.895028129 | [8.695, 8.732] | REFUTED |  |
| PBE0 | aug-cc-pV5Z | -2.895128618 | [8.595, 8.631] | REFUTED | +8.57 |
| r2SCAN | cc-pVDZ | -2.898312945 | [5.411, 5.447] | REFUTED |  |
| r2SCAN | cc-pVTZ | -2.904383003 | [-0.659, -0.623] | VERIFIED |  |
| r2SCAN | cc-pVQZ | -2.904777762 | [-1.054, -1.018] | VERIFIED |  |
| r2SCAN | cc-pV5Z | -2.904896830 | [-1.173, -1.137] | VERIFIED | -1.21 |
| r2SCAN | aug-cc-pVDZ | -2.899054226 | [4.669, 4.706] | REFUTED |  |
| r2SCAN | aug-cc-pVTZ | -2.904473346 | [-0.750, -0.713] | VERIFIED |  |
| r2SCAN | aug-cc-pVQZ | -2.904804886 | [-1.081, -1.045] | VERIFIED |  |
| r2SCAN | aug-cc-pV5Z | -2.904904695 | [-1.181, -1.145] | VERIFIED | -1.21 |

## E(He) in its own basis minus E(He) with ghost H (mHa)

| method | cc-pVDZ | cc-pVTZ | cc-pVQZ | cc-pV5Z | aug-cc-pVDZ | aug-cc-pVTZ | aug-cc-pVQZ | aug-cc-pV5Z |
|---|---|---|---|---|---|---|---|---|
| HF | 0.332 | 0.012 | 0.005 | 0.002 | 0.274 | 0.024 | 0.010 | 0.003 |
| MP2 | 1.028 | 0.341 | 0.201 | 0.116 | 0.816 | 0.272 | 0.140 | 0.082 |
| FCI | 1.012 | 0.252 | 0.113 | 0.052 | 0.671 | 0.216 | 0.088 | 0.043 |
| SVWN5 | 1.389 | 0.144 | 0.081 | 0.045 | 0.043 | 0.019 | 0.004 | 0.001 |
| PBE | 1.428 | 0.162 | 0.086 | 0.042 | 0.029 | 0.012 | 0.003 | 0.001 |
| BLYP | 1.638 | 0.163 | 0.090 | 0.043 | 0.029 | 0.017 | 0.003 | 0.001 |
| B3LYP | 1.155 | 0.098 | 0.050 | 0.023 | 0.033 | 0.015 | 0.003 | 0.002 |
| PBE0 | 0.925 | 0.090 | 0.045 | 0.021 | 0.065 | 0.011 | 0.003 | 0.001 |
| r2SCAN | 0.817 | 0.068 | 0.038 | 0.022 | 0.068 | 0.020 | 0.005 | 0.001 |

## Finer grid minus usual grid, aug-cc-pVTZ

| system | functional | change (µHa) |
|---|---|---|
| HeH+ | SVWN5 | -0.0018 |
| HeH+ | PBE | +0.0006 |
| HeH+ | BLYP | +0.0011 |
| HeH+ | B3LYP | +0.0006 |
| HeH+ | PBE0 | +0.0001 |
| HeH+ | r2SCAN | -0.0023 |
| He | SVWN5 | +0.0000 |
| He | PBE | -0.0000 |
| He | BLYP | +0.0000 |
| He | B3LYP | +0.0000 |
| He | PBE0 | +0.0000 |
| He | r2SCAN | -0.0000 |
| He+gH | SVWN5 | +0.0000 |
| He+gH | PBE | +0.0000 |
| He+gH | BLYP | +0.0000 |
| He+gH | B3LYP | +0.0000 |
| He+gH | PBE0 | +0.0000 |
| He+gH | r2SCAN | -0.0000 |
