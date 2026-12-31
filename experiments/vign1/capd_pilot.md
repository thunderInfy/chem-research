# CAPD on methane: every run of the pilot

Made by `capd_pilot.py full` from the logs; the logs are not in the repo. What the columns mean, what we read from the table and the rules of the counted runs are in [the note](../../notes/prior-art-ignition.md#capd-on-methane).

- One line for each run, the bad ones and the stopped ones too. Two runs with the same settings have two lines.
- None of these runs is a result about the full problem. "Start" is where on the computed path the run began; at 0 % it began at the exact initial values.
- "Stopped by us" means that the log ends without a reason given by the program.
- The CPU times are upper values. They were measured on a shared machine with 4 CPUs while other processes were running, up to ten of our own, and the load of each run was not recorded. The run with 48 variables from 0 % and 1875 steps is the measurement of the chosen settings (load average 9 to 15).
- Not in the table: runs on hydrogen.

| Variables | Unit of a species | Start | Order | Tolerance | Steps | Time units done | Step, first and last | CPU s per step | CPU s per time unit | Width of T, K | End |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 48 | maximum | 5 % | 4 | 1e-10 | 199 | 0.808 | 0.0039, 0.0044 | 0.045 | 10 | 5.4e-10 | budget used |
| 48 | maximum | 25 % | 4 | 1e-10 | 196 | 0.79 | 0.0039, 0.0042 | 0.046 | 11 | 7e-10 | budget used |
| 48 | maximum | 45 % | 3 | 1e-10 | 308 | 0.911 | 0.0029, 0.0029 | 0.029 | 9.9 | 1.9e-08 | budget used |
| 48 | maximum | 45 % | 3 | 1e-08 | 309 | 1.04 | 0.0034, 0.0033 | 0.029 | 8.8 | 1.1e-07 | budget used |
| 48 | maximum | 45 % | 4 | 1e-12 | 187 | 0.32 | 0.0018, 0.0017 | 0.043 | 25 | 2.1e-10 | budget used |
| 48 | maximum | 45 % | 4 | 1e-10, set=horect2 | 121 | 0.49 | 0.0042, 0.0039 | 0.065 | 17 | 8.5e-10 | budget used |
| 48 | maximum | 45 % | 4 | 1e-10, set=hotriple | 102 | 0.413 | 0.0042, 0.0042 | 0.078 | 19 | 7.1e-10 | budget used |
| 48 | maximum | 45 % | 4 | 1e-10, set=intv2 | 206 | 0.764 | 0.0042, 0.0037 | 0.039 | 11 | 4.3e-09 | budget used |
| 48 | maximum | 45 % | 4 | 1e-10 | 180 | 0.668 | 0.0042, 0.0038 | 0.044 | 12 | 3.7e-09 | budget used |
| 48 | maximum | 45 % | 4 | 1e-10, set=pped2 | 181 | 0.672 | 0.0042, 0.0037 | 0.044 | 12 | 3.8e-09 | budget used |
| 48 | maximum | 45 % | 4 | 1e-10, terms=2 | 185 | 0.61 | 0.0032, 0.0033 | 0.043 | 13 | 1.9e-09 | budget used |
| 48 | maximum | 45 % | 4 | 1e-10, set=triple | 161 | 0.598 | 0.0042, 0.0037 | 0.05 | 14 | 3.3e-09 | budget used |
| 48 | maximum | 45 % | 4 | 1e-08 | 181 | 0.725 | 0.0056, 0.0039 | 0.044 | 11 | 4.6e-08 | budget used |
| 48 | maximum | 45 % | 4 | 1e-06 | 186 | 0.747 | 0.0059, 0.0042 | 0.043 | 10 | 4e-06 | budget used |
| 48 | maximum | 45 % | 5 | 1e-12 | 129 | 0.299 | 0.0023, 0.0023 | 0.062 | 27 | 1.4e-10 | budget used |
| 48 | maximum | 45 % | 5 | 1e-10 | 127 | 0.574 | 0.0054, 0.0046 | 0.063 | 13 | 1.1e-09 | budget used |
| 48 | maximum | 45 % | 5 | 1e-08 | 129 | 0.626 | 0.0069, 0.0046 | 0.062 | 13 | 3.2e-08 | budget used |
| 48 | maximum | 45 % | 5 | 1e-06 | 131 | 0.64 | 0.0069, 0.0049 | 0.061 | 12 | 2.8e-06 | budget used |
| 48 | maximum | 45 % | 6 | 1e-18 | 186 | 0.0794 | 0.00043, 0.00043 | 0.08 | 1.9e+02 | 1.3e-10 | budget used |
| 48 | maximum | 45 % | 6 | 1e-12 | 98 | 0.299 | 0.0031, 0.0031 | 0.082 | 27 | 1.1e-10 | budget used |
| 48 | maximum | 45 % | 6 | 1e-10 | 98 | 0.514 | 0.0063, 0.0051 | 0.082 | 16 | 4.2e-10 | budget used |
| 48 | maximum | 45 % | 6 | 1e-08 | 97 | 0.536 | 0.0074, 0.0056 | 0.082 | 15 | 2.1e-08 | budget used |
| 48 | maximum | 45 % | 6 | 1e-06 | 95 | 0.525 | 0.0074, 0.0059 | 0.084 | 14 | 2.1e-06 | budget used |
| 48 | maximum | 45 % | 7 | 1e-12 | 75 | 0.284 | 0.0038, 0.0038 | 0.11 | 28 | 8.4e-11 | budget used |
| 48 | maximum | 45 % | 7 | 1e-10 | 75 | 0.452 | 0.0073, 0.0059 | 0.11 | 18 | 2.3e-10 | budget used |
| 48 | maximum | 45 % | 7 | 1e-08 | 75 | 0.472 | 0.0081, 0.0068 | 0.11 | 16 | 1.9e-08 | budget used |
| 48 | maximum | 45 % | 7 | 1e-06 | 72 | 0.453 | 0.0081, 0.0059 | 0.11 | 19 | 1.7e-06 | budget used |
| 48 | maximum | 45 % | 8 | 1e-18 | 116 | 0.113 | 0.00098, 0.00098 | 0.13 | 1.3e+02 | 8e-11 | budget used |
| 48 | maximum | 45 % | 8 | 1e-15 | 62 | 0.129 | 0.0021, 0.0021 | 0.13 | 62 | 4.5e-11 | budget used |
| 48 | maximum | 45 % | 8 | 1e-12 | 61 | 0.268 | 0.0046, 0.0044 | 0.13 | 30 | 6.8e-11 | budget used |
| 48 | maximum | 45 % | 8 | 1e-09 | 60 | 0.416 | 0.0081, 0.0073 | 0.13 | 18 | 1.3e-09 | budget used |
| 48 | maximum | 45 % | 10 | 1e-18 | 80 | 0.137 | 0.0017, 0.0017 | 0.19 | 1.1e+02 | 5.6e-11 | budget used |
| 48 | maximum | 45 % | 12 | 1e-18 | 53 | 0.136 | 0.0026, 0.0026 | 0.28 | 1.1e+02 | 3.7e-11 | budget used |
| 48 | maximum | 45 % | 12 | 1e-15 | 29 | 0.127 | 0.0044, 0.0044 | 0.27 | 62 | 2.2e-11 | budget used |
| 48 | maximum | 45 % | 12 | 1e-12 | 29 | 0.216 | 0.0078, 0.0076 | 0.28 | 37 | 3.2e-11 | budget used |
| 48 | maximum | 45 % | 12 | 1e-09 | 29 | 0.279 | 0.0081, 0.01 | 0.28 | 27 | 5.5e-10 | budget used |
| 48 | maximum | 45 % | 16 | 1e-18 | 33 | 0.153 | 0.0046, 0.0046 | 0.45 | 98 | 2.3e-11 | budget used |
| 48 | maximum | 45 % | 16 | 1e-15 | 18 | 0.125 | 0.0076, 0.0071 | 0.46 | 65 | 1.4e-11 | budget used |
| 48 | maximum | 45 % | 16 | 1e-12 | 17 | 0.173 | 0.0081, 0.011 | 0.48 | 45 | 1.9e-11 | budget used |
| 48 | maximum | 45 % | 16 | 1e-09 | 17 | 0.203 | 0.0081, 0.013 | 0.49 | 37 | 3.6e-10 | budget used |
| 48 | maximum | 45 % | 20 | 1e-18 | 22 | 0.158 | 0.0073, 0.0073 | 0.69 | 94 | 1.6e-11 | budget used |
| 48 | maximum | 45 % | 20 | 1e-15 | 12 | 0.115 | 0.0081, 0.01 | 0.69 | 67 | 9.6e-12 | budget used |
| 48 | maximum | 45 % | 20 | 1e-12 | 12 | 0.154 | 0.0081, 0.014 | 0.71 | 50 | 1.3e-11 | budget used |
| 48 | maximum | 45 % | 20 | 1e-09 | 12 | 0.168 | 0.0081, 0.015 | 0.71 | 47 | 1.4e-10 | budget used |
| 48 | maximum | 45 % | 24 | 1e-18 | 16 | 0.149 | 0.0098, 0.0098 | 0.98 | 1e+02 | 1.2e-11 | budget used |
| 48 | maximum | 45 % | 30 | 1e-18 | 11 | 0.14 | 0.014, 0.014 | 1.5 | 1e+02 | 8.9e-12 | budget used |
| 48 | maximum | 60 % | 4 | 1e-10 | 199 | 0.438 | 0.0022, 0.0022 | 0.045 | 21 | 8.4e-09 | budget used |
| 48 | maximum | 75 % | 3 | 1e-10 | 294 | 0.238 | 0.00082, 0.00082 | 0.031 | 37 | 3.3e-08 | budget used |
| 48 | maximum | 75 % | 3 | 1e-08 | 299 | 0.694 | 0.0023, 0.0023 | 0.03 | 13 | 7.8e-06 | budget used |
| 48 | maximum | 75 % | 4 | 1e-10 | 23681 | 19 | 0.0013, 0.00024 | 0.046 | 1.9e+02 | 0.29 | crossed |
| 48 | maximum | 75 % | 4 | 1e-10 | 202 | 0.259 | 0.0013, 0.0013 | 0.044 | 35 | 9.2e-09 | budget used |
| 48 | maximum | 75 % | 6 | 1e-10 | 97 | 0.237 | 0.0024, 0.0024 | 0.092 | 38 | 8.6e-10 | budget used |
| 48 | maximum | 75 % | 8 | 1e-12 | 10095 | 19 | 0.0022, 0.0015 | 0.14 | 99 | 0.0005 | crossed |
| 48 | maximum | 90 % | 4 | 1e-10 | 207 | 0.177 | 0.00085, 0.00085 | 0.043 | 51 | 1e-08 | budget used |
| 48 | maximum, -march=native | 45 % | 4 | 1e-10 | 212 | 0.787 | 0.0037, 0.0037 | 0.047 | 13 | 4.5e-09 | budget used |
| 48 | maximum/2^10 | 5 % | 8 | 1e-13 | 104 | 0.292 | 0.0028, 0.0028 | 0.14 | 51 | 7.2e-11 | budget used |
| 48 | maximum/2^10 | 5 % | 8 | 1e-12 | 103 | 0.365 | 0.0035, 0.0035 | 0.15 | 41 | 7.8e-11 | budget used |
| 48 | maximum/2^10 | 5 % | 8 | 1e-11 | 104 | 0.482 | 0.0046, 0.0046 | 0.14 | 31 | 1.2e-10 | budget used |
| 48 | maximum/2^10 | 5 % | 10 | 1e-13 | 70 | 0.282 | 0.0039, 0.0039 | 0.19 | 49 | 4.9e-11 | stopped by us |
| 48 | maximum/2^10 | 45 % | 8 | 1e-13 | 95 | 0.154 | 0.0016, 0.0016 | 0.16 | 1e+02 | 1e-10 | budget used |
| 48 | maximum/2^10 | 45 % | 8 | 1e-12 | 98 | 0.203 | 0.0021, 0.0021 | 0.15 | 74 | 1.1e-10 | budget used |
| 48 | maximum/2^10 | 45 % | 8 | 1e-11 | 95 | 0.255 | 0.0027, 0.0027 | 0.16 | 59 | 1e-10 | budget used |
| 48 | maximum/2^10 | 45 % | 10 | 1e-13 | 74 | 0.19 | 0.0026, 0.0026 | 0.2 | 79 | 8e-11 | budget used |
| 48 | maximum/2^10 | 45 % | 12 | 1e-14 | 51 | 0.162 | 0.0032, 0.0032 | 0.29 | 93 | 5.6e-11 | budget used |
| 48 | maximum/2^10 | 45 % | 12 | 1e-13 | 53 | 0.201 | 0.0038, 0.0038 | 0.28 | 75 | 5.7e-11 | budget used |
| 48 | maximum/2^10 | 75 % | 8 | 1e-10 | 1475 | 2.52 | 0.0017, 0.0016 | 0.14 | 87 | 1.7e-09 | stopped by us |
| 48 | maximum/2^10 | 75 % | 12 | 1e-12 | 1625 | 4.25 | 0.0027, 0.0026 | 0.27 | 1.1e+02 | 2.3e-09 | stopped by us |
| 48 | maximum/2^10 | 90 % | 8 | 1e-13 | 105 | 0.0641 | 0.00061, 0.00061 | 0.14 | 2.3e+02 | 1.2e-10 | budget used |
| 48 | maximum/2^10 | 90 % | 8 | 1e-12 | 104 | 0.0825 | 0.00079, 0.00079 | 0.14 | 1.8e+02 | 1.2e-10 | budget used |
| 48 | maximum/2^10 | 90 % | 8 | 1e-11 | 93 | 0.0964 | 0.001, 0.001 | 0.16 | 1.6e+02 | 1.1e-10 | budget used |
| 48 | maximum/2^10 | 90 % | 10 | 1e-13 | 72 | 0.0835 | 0.0012, 0.0012 | 0.21 | 1.8e+02 | 8.7e-11 | budget used |
| 48 | maximum/2^10 | 90 % | 12 | 1e-14 | 40 | 0.0611 | 0.0015, 0.0015 | 0.38 | 2.5e+02 | 4.9e-11 | budget used |
| 48 | maximum/2^10 | 90 % | 12 | 1e-13 | 53 | 0.0971 | 0.0018, 0.0018 | 0.29 | 1.6e+02 | 6.5e-11 | budget used |
| 48 | maximum/2^10, T - T0 | 0 % | 10 | 1e-07, rel 1e-13 | 1875 | 14 | 0.0051, 0.0078 | 0.19 | 25 | 2.1e-12 | stopped by us |
| 48 | maximum/2^10, T - T0 | 0 % | 10 | 1e-07, rel 1e-13 | 265 | 1.61 | 0.0051, 0.0071 | 0.21 | 29 | 2.2e-13 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 6 | 1e-05, rel 1e-13 | 110 | 0.612 | 0.0051, 0.0056 | 0.1 | 18 | 1.5e-11 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 8 | 1e-08, rel 1e-13 | 74 | 0.325 | 0.0044, 0.0044 | 0.15 | 34 | 8.4e-15 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 8 | 1e-07, rel 1e-13 | 72 | 0.403 | 0.0056, 0.0056 | 0.15 | 27 | 6.7e-14 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 8 | 1e-06, rel 1e-13 | 70 | 0.476 | 0.0063, 0.0068 | 0.16 | 23 | 7.2e-13 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 8 | 1e-05, rel 1e-13 | 70 | 0.492 | 0.0066, 0.0071 | 0.16 | 22 | 8.9e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 10 | 1e-09, rel 1e-13 | 51 | 0.248 | 0.0049, 0.0049 | 0.22 | 44 | 3.2e-15 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 10 | 1e-08, rel 1e-13 | 45 | 0.262 | 0.0059, 0.0059 | 0.24 | 42 | 5.5e-15 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 10 | 1e-06, rel 1e-13 | 49 | 0.403 | 0.0078, 0.0083 | 0.22 | 27 | 3.7e-13 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 10 | 1e-05, rel 1e-13 | 50 | 0.42 | 0.0078, 0.0083 | 0.22 | 27 | 6.2e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 12 | 1e-10, rel 1e-13 | 36 | 0.188 | 0.0051, 0.0054 | 0.31 | 58 | 2.3e-15 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 12 | 1e-09, rel 1e-13 | 36 | 0.227 | 0.0063, 0.0063 | 0.31 | 49 | 2.6e-15 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 12 | 1e-08, rel 1e-13 | 36 | 0.269 | 0.0076, 0.0076 | 0.31 | 41 | 5.7e-15 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 12 | 1e-07, rel 1e-13 | 27 | 0.232 | 0.0088, 0.0088 | 0.41 | 47 | 2.2e-14 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 12 | 1e-06, rel 1e-13 | 36 | 0.346 | 0.0093, 0.0098 | 0.31 | 31 | 3e-13 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 12 | 1e-05, rel 1e-13 | 36 | 0.352 | 0.0093, 0.011 | 0.31 | 29 | 4e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 16 | 1e-09, rel 1e-13 | 22 | 0.198 | 0.0093, 0.0093 | 0.5 | 53 | 1.9e-15 | budget used |
| 48 | maximum/2^10, T - T0 | 5 % | 20 | 1e-10, rel 1e-13 | 13 | 0.136 | 0.011, 0.011 | 0.87 | 77 | 1.2e-15 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 6 | 1e-05, rel 1e-13 | 102 | 0.399 | 0.0039, 0.0039 | 0.11 | 28 | 3e-11 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 8 | 1e-10, rel 1e-18 | 67 | 0.102 | 0.0015, 0.0015 | 0.15 | 98 | 2.2e-12 | stopped by us |
| 48 | maximum/2^10, T - T0 | 45 % | 8 | 1e-08, rel 1e-13 | 72 | 0.185 | 0.0026, 0.0026 | 0.15 | 59 | 2.6e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 8 | 1e-07, rel 1e-13 | 72 | 0.238 | 0.0033, 0.0033 | 0.15 | 46 | 2.8e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 8 | 1e-06, rel 1e-13 | 76 | 0.316 | 0.0042, 0.0042 | 0.14 | 35 | 2.9e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 8 | 1e-05, rel 1e-13 | 79 | 0.433 | 0.0056, 0.0056 | 0.14 | 25 | 1.1e-11 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 10 | 1e-09, rel 1e-13 | 51 | 0.156 | 0.0031, 0.0031 | 0.21 | 70 | 1.8e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 10 | 1e-08, rel 1e-13 | 51 | 0.193 | 0.0038, 0.0038 | 0.21 | 57 | 1.9e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 10 | 1e-07, rel 1e-13 | 1850 | 8.58 | 0.0046, 0.0046 | 0.21 | 46 | 7.3e-11 | stopped by us |
| 48 | maximum/2^10, T - T0 | 45 % | 10 | 1e-06, rel 1e-13 | 51 | 0.297 | 0.0059, 0.0059 | 0.22 | 37 | 2e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 10 | 1e-05, rel 1e-13 | 50 | 0.351 | 0.0071, 0.0071 | 0.22 | 31 | 6.3e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 12 | 1e-10, rel 1e-13 | 34 | 0.125 | 0.0037, 0.0037 | 0.33 | 89 | 1.2e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 12 | 1e-09, rel 1e-13 | 37 | 0.158 | 0.0042, 0.0042 | 0.3 | 72 | 1.4e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 12 | 1e-08, rel 1e-13 | 37 | 0.189 | 0.0051, 0.0051 | 0.3 | 59 | 1.4e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 12 | 1e-07, rel 1e-13 | 36 | 0.218 | 0.0061, 0.0061 | 0.3 | 50 | 1.4e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 12 | 1e-06, rel 1e-13 | 38 | 0.276 | 0.0073, 0.0073 | 0.29 | 40 | 1.6e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 12 | 1e-05, rel 1e-13 | 32 | 0.272 | 0.0088, 0.0088 | 0.35 | 39 | 3.9e-12 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 16 | 1e-09, rel 1e-13 | 23 | 0.16 | 0.0071, 0.0071 | 0.49 | 70 | 9e-13 | budget used |
| 48 | maximum/2^10, T - T0 | 45 % | 20 | 1e-10, rel 1e-13 | 16 | 0.135 | 0.0088, 0.0088 | 0.7 | 80 | 6.5e-13 | budget used |
| 48 | maximum/2^10, T - T0 | 75 % | 8 | 1e-08, rel 1e-13 | 73 | 0.0935 | 0.0013, 0.0013 | 0.15 | 1.2e+02 | 1.2e-11 | budget used |
| 48 | maximum/2^10, T - T0 | 75 % | 8 | 1e-07, rel 1e-13 | 72 | 0.119 | 0.0016, 0.0016 | 0.15 | 93 | 1.3e-11 | budget used |
| 48 | maximum/2^10, T - T0 | 75 % | 8 | 1e-06, rel 1e-13 | 925 | 1.92 | 0.0021, 0.0021 | 0.15 | 71 | 2.1e-10 | stopped by us |
| 48 | maximum/2^10, T - T0 | 75 % | 10 | 1e-08, rel 1e-13 | no step logged | | | | | | stopped by us |
| 48 | maximum/2^10, T - T0 | 75 % | 10 | 1e-07, rel 1e-13 | 1850 | 4.64 | 0.0026, 0.0024 | 0.21 | 87 | 9.4e-10 | stopped by us |
| 48 | maximum/2^10, T - T0 | 75 % | 12 | 1e-12 | 100 | 0.256 | 0.0026, 0.0026 | 0.29 | 1.1e+02 | 2e-11 | stopped by us |
| 29 | maximum | 5 % | 3 | 1e-12 | 423 | 4.03 | 0.0098, 0.0093 | 0.014 | 1.5 | 7.9e-08 | budget used |
| 29 | maximum | 5 % | 4 | 1e-12 | 273 | 3.16 | 0.012, 0.012 | 0.022 | 1.9 | 5e-08 | budget used |
| 29 | maximum | 5 % | 4 | 1e-10 | 410 | 4.8 | 0.012, 0.012 | 0.022 | 1.9 | 8e-06 | budget used |
| 29 | maximum | 5 % | 5 | 1e-12 | 187 | 2.64 | 0.014, 0.014 | 0.032 | 2.3 | 3.4e-08 | budget used |
| 29 | maximum | 5 % | 6 | 1e-12 | 146 | 2.35 | 0.016, 0.016 | 0.041 | 2.6 | 2.5e-08 | budget used |
| 29 | maximum | 5 % | 6 | 1e-10 | 144 | 2.34 | 0.016, 0.017 | 0.042 | 2.5 | 2.4e-06 | budget used |
| 29 | maximum | 5 % | 8 | 1e-12 | 89 | 1.82 | 0.021, 0.021 | 0.067 | 3.3 | 1.5e-08 | budget used |
| 29 | maximum | 25 % | 4 | 1e-10 | 411 | 4.77 | 0.012, 0.011 | 0.022 | 1.9 | 8.2e-06 | budget used |
| 29 | maximum | 45 % | 4 | 1e-12 | 3945 | 17.9 | 0.0046, 0.0044 | 0.022 | 4.9 | 5.6e-07 | budget used |
| 29 | maximum | 45 % | 4 | 1e-10 | 27343 | 102 | 0.01, 0.00032 | 0.02 | 63 | 10 | T wider than 10 K |
| 29 | maximum | 45 % | 4 | 1e-10 | 373 | 3.83 | 0.01, 0.01 | 0.024 | 2.3 | 6e-06 | budget used |
| 29 | maximum | 45 % | 4 | 1e-10, set=fixed2 | 1100 | 11.2 | 0.01, 0.01 | 0.021 | 2 | 2.3e-05 | stopped by us |
| 29 | maximum | 45 % | 4 | 1e-10, set=norm2 | 1150 | 11.7 | 0.01, 0.0098 | 0.021 | 2.1 | 2.5e-05 | stopped by us |
| 29 | maximum | 45 % | 6 | 1e-12 | 1958 | 16.3 | 0.0083, 0.0083 | 0.043 | 5.2 | 3.1e-07 | budget used |
| 29 | maximum | 45 % | 8 | 1e-14 | 1231 | 9.32 | 0.0076, 0.0076 | 0.069 | 9.1 | 1.9e-09 | budget used |
| 29 | maximum | 45 % | 8 | 1e-12 | 1293 | 16.1 | 0.013, 0.012 | 0.066 | 5.4 | 2.5e-07 | budget used |
| 29 | maximum | 45 % | 12 | 1e-14 | 629 | 9.52 | 0.015, 0.015 | 0.14 | 8.9 | 1.3e-09 | budget used |
| 29 | maximum | 45 % | 20 | 1e-18 | 271 | 5.55 | 0.021, 0.021 | 0.31 | 15 | 2.7e-10 | budget used |
| 29 | maximum | 60 % | 4 | 1e-10 | 415 | 2.23 | 0.0054, 0.0054 | 0.022 | 4 | 4.9e-06 | budget used |
| 29 | maximum | 75 % | 3 | 1e-12 | 272 | 0.141 | 0.00052, 0.00052 | 0.022 | 42 | 3.4e-09 | budget used |
| 29 | maximum | 75 % | 4 | 1e-12 | 279 | 0.319 | 0.0012, 0.0011 | 0.021 | 20 | 6.8e-09 | budget used |
| 29 | maximum | 75 % | 4 | 1e-10 | 431 | 1.22 | 0.0029, 0.0028 | 0.021 | 7.4 | 3e-06 | budget used |
| 29 | maximum | 75 % | 4 | 1e-10, set=norm2 | 1225 | 3.38 | 0.0028, 0.0027 | 0.022 | 8.2 | 1.5e-05 | stopped by us |
| 29 | maximum | 75 % | 4 | 1e-10 | 3000 | 7.75 | 0.0028, 0.0023 | 0.02 | 8.8 | 0.00024 | stopped by us |
| 29 | maximum | 75 % | 5 | 1e-12 | 124 | 0.242 | 0.002, 0.002 | 0.048 | 25 | 3.6e-09 | budget used |
| 29 | maximum | 75 % | 6 | 1e-12 | 143 | 0.436 | 0.0031, 0.0031 | 0.042 | 14 | 6.8e-09 | budget used |
| 29 | maximum | 75 % | 6 | 1e-10 | 142 | 0.832 | 0.0059, 0.0059 | 0.042 | 7.2 | 1.4e-06 | budget used |
| 29 | maximum | 75 % | 8 | 1e-12 | 4140 | 18.9 | 0.0056, 0.0034 | 0.067 | 20 | 0.0084 | crossed |
| 29 | maximum | 75 % | 8 | 1e-12 | 88 | 0.494 | 0.0056, 0.0056 | 0.068 | 12 | 6.1e-09 | budget used |
| 29 | maximum | 90 % | 4 | 1e-10 | 435 | 0.768 | 0.0018, 0.0017 | 0.021 | 12 | 2.3e-06 | budget used |
| 29 | maximum/2^10 | 45 % | 8 | 1e-12 | 11325 | 62.3 | 0.0059, 0.0051 | 0.051 | 10 | 6.9e-08 | stopped by us |
| 29 | maximum/2^10 | 45 % | 8 | 1e-12 | 171 | 1 | 0.0059, 0.0059 | 0.053 | 9 | 1.9e-10 | budget used |
| 29 | maximum/2^10 | 45 % | 8 | 1e-11 | 156 | 1.18 | 0.0076, 0.0076 | 0.057 | 7.6 | 1.8e-10 | budget used |
| 29 | maximum/2^10 | 45 % | 12 | 1e-14 | 3075 | 26.7 | 0.0088, 0.0083 | 0.1 | 12 | 3.5e-09 | stopped by us |
| 29 | maximum/2^10 | 45 % | 12 | 1e-14 | 79 | 0.694 | 0.0088, 0.0088 | 0.11 | 13 | 7.5e-11 | budget used |
| 29 | maximum/2^10 | 45 % | 12 | 1e-13 | 77 | 0.827 | 0.011, 0.011 | 0.12 | 11 | 8.6e-11 | budget used |
| 29 | maximum/2^10 | 45 % | 12 | 1e-12 | 77 | 0.978 | 0.013, 0.013 | 0.12 | 9.2 | 8.8e-11 | budget used |
| 29 | maximum/2^10 | 45 % | 16 | 1e-15 | 46 | 0.629 | 0.014, 0.014 | 0.19 | 14 | 4.6e-11 | budget used |
| 29 | maximum/2^10 | 45 % | 16 | 1e-14 | 46 | 0.717 | 0.016, 0.016 | 0.2 | 13 | 5.2e-11 | budget used |
| 29 | maximum/2^10 | 45 % | 20 | 1e-16 | 30 | 0.552 | 0.019, 0.019 | 0.3 | 16 | 3.4e-11 | budget used |
| 29 | maximum/2^10 | 75 % | 8 | 1e-10 | 5340 | 18.9 | 0.0042, 0.0027 | 0.058 | 22 | 0.0015 | crossed |
| 29 | maximum/2^10 | 75 % | 12 | 1e-14 | 1325 | 6.22 | 0.0049, 0.0044 | 0.11 | 24 | 3.4e-09 | stopped by us |
| 29 | maximum/2^10 | 75 % | 12 | 1e-12 | 3149 | 18.9 | 0.0068, 0.0049 | 0.11 | 22 | 8.4e-06 | crossed |
| 29 | maximum/2^10 | 75 % | 12 | 1e-12, set=triple | 400 | 2.74 | 0.0068, 0.0068 | 0.11 | 17 | 5.7e-10 | stopped by us |
| 29 | maximum/2^10, T - T0 | 0 % | 12 | 1e-09, rel 1e-13 | 2850 | 69.7 | 0.028, 0.022 | 0.097 | 4.3 | 2.7e-10 | stopped by us |
| 29 | maximum/2^10, T - T0 | 0 % | 12 | 1e-09, rel 1e-13 | 140 | 3.91 | 0.028, 0.028 | 0.11 | 3.8 | 1.2e-11 | budget used |
| 29 | maximum/2^10, T - T0 | 25 % | 12 | 1e-09, rel 1e-13 | 2925 | 45.7 | 0.016, 0.016 | 0.095 | 6.1 | 2.1e-10 | stopped by us |
| 29 | maximum/2^10, T - T0 | 45 % | 12 | 1e-12 | 7450 | 82.2 | 0.012, 0.01 | 0.1 | 10 | 1.1e-07 | stopped by us |
| 29 | maximum/2^10, T - T0 | 60 % | 12 | 1e-09, rel 1e-13, set=fixed2 | 1150 | 9.92 | 0.0088, 0.0083 | 0.096 | 12 | 4.4e-10 | stopped by us |
| 29 | maximum/2^10, T - T0 | 60 % | 12 | 1e-09, rel 1e-13 | 8960 | 63.2 | 0.0088, 0.0046 | 0.13 | 28 | 3.8e-05 | crossed |
| 29 | maximum/2^10, T - T0 | 60 % | 12 | 1e-09, rel 1e-13 | 3575 | 29.3 | 0.0088, 0.0076 | 0.1 | 13 | 1.9e-07 | stopped by us |
| 29 | maximum/2^10, T - T0 | 60 % | 12 | 1e-09, rel 1e-13, factor=1 | 775 | 6.8 | 0.0088, 0.0088 | 0.1 | 12 | 1.9e-10 | stopped by us |
| 29 | maximum/2^10, T - T0 | 60 % | 12 | 1e-09, rel 1e-13, factor=1e9 | 775 | 6.8 | 0.0088, 0.0088 | 0.1 | 12 | 1.9e-10 | stopped by us |
| 29 | maximum/2^10, T - T0 | 75 % | 12 | 1e-12 | 3264 | 18.9 | 0.0068, 0.0046 | 0.11 | 23 | 6.3e-06 | crossed |

171 configurations, 3.50 CPU hours
