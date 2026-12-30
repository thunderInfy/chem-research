"""The runs of scan.py behind scan.txt, in two halves that can run side by side.

    uv run python experiments/h2_depth/scan_all.py near > near.txt
    uv run python experiments/h2_depth/scan_all.py far > far.txt         (scan.txt is the two together)
"""
import sys

import scan

NEAR = [0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.25, 1.3, 1.35, 1.4, 1.45, 1.5, 1.55, 1.6, 1.7, 1.8, 1.9, 2.0]
FAR = {2.2: (1, 0.95), 2.5: (1, 0.95, 0.9), 3.0: (0.95, 0.9, 0.85), 3.5: (0.7, 0.65), 4.0: (0.6, 0.55, 0.5),
       4.5: (0.44, 0.4, 0.36), 5.0: (0.3, 0.28, 0.26), 5.5: (0.22, 0.2, 0.18, 0.16), 6.0: (0.14, 0.11, 0.08),
       6.5: (0.09, 0.06, 0.03)}

if sys.argv[1] == "near":
    print("    R size   n     s     a  E_s                  tau                    e0       rho       bound     width/mHa")
    for R in NEAR:
        scan.main(R, "6", [1.0])
else:
    for R, strengths in FAR.items():
        scan.main(R, "7:2", strengths)
