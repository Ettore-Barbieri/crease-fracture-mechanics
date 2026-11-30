"""Reply to Reviewer 1, comment 4: membrane, bending and hinge parts of the code's domain integral.

data/curvami/CB_n80_t0.5_GD_split.csv: form _s, per ring and tip, from the corrected runs.
Printed: the mean over rings and tips of each part, as a fraction of the mean G_D.
"""
import os
import csv
import numpy as np
from _common import CODEDATA

rows = list(csv.DictReader(l for l in open(os.path.join(CODEDATA, "CB_n80_t0.5_GD_split.csv"))
                           if not l.startswith("#")))
print("xi, a, rings x tips | membrane, bending, hinge (fractions of G_D)")
for xi in ["1", "10", "100"]:
    for a in [0.25, 0.3, 0.35, 0.4]:
        R = [r for r in rows if r["xi"] == xi and abs(float(r["a"]) - a) < 1e-9]
        G = np.mean([float(r["G_D"]) for r in R])
        f = [np.mean([float(r[k]) for r in R]) / G for k in ["membrane", "bending", "hinge"]]
        print(f"{xi:>4} {a:.2f} {len(R):3d} | {f[0]:+.3f}  {f[1]:.2f}  {f[2]:.2f}")
