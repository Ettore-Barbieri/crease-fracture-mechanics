"""Section 7.6 and the reply to Reviewer 1: the code's G_f past the crossing, two routes.

Extended runs (crease to a = 0.65) for xi = 10 and 100: domain integral (form _s, mean over rings and
both tips) and energy route (form "energy": -dU/dl, l = 2a, quadratic fit over a +/- 0.05).
The crossing is found by linear interpolation between the last negative and first positive value.
Also: the two routes of the base runs and of the 120 x 120 run, a = 0.25-0.4.
"""
import os
import csv
import numpy as np
from _common import CODEDATA


def load(name):
    rows = list(csv.reader(l for l in open(os.path.join(CODEDATA, name)) if not l.startswith("#")))[1:]
    out = {}
    for r in rows:
        xi, a, form, g = int(r[0]), float(r[1]), r[5], float(r[6])
        out.setdefault((xi, round(a, 4), form), []).append(g)
    return {k: np.mean(v) for k, v in out.items()}


def crossing(a, g):
    a, g = np.asarray(a), np.asarray(g)
    i = np.where((g[:-1] < 0) & (g[1:] >= 0))[0][0]
    return a[i] - g[i] * (a[i + 1] - a[i]) / (g[i + 1] - g[i])


for xi in [10, 100]:
    T = load(f"CB_n80_t0.5_xi{xi}_ext_GD_table.csv")
    A = sorted({k[1] for k in T if k[0] == xi and k[2] == "_s"})
    As = [a for a in A if (xi, a, "energy") in T]
    print(f"xi = {xi}: a, G_D (_s), energy route, ratio")
    for a in As:
        print(f"  {a:.3f}  {T[(xi, a, '_s')]:+.3e}  {T[(xi, a, 'energy')]:+.3e}  {T[(xi, a, '_s')] / T[(xi, a, 'energy')]:.2f}")
    print(f"  crossing: domain integral a/W = {crossing(A, [T[(xi, a, '_s')] for a in A]):.3f}, "
          f"energy route a/W = {crossing(As, [T[(xi, a, 'energy')] for a in As]):.3f}")

for name, label in [("CB_n80_t0.5_GD_table.csv", "80 x 80"), ("CB_n120_t0.5_xi100_GD_table.csv", "120 x 120")]:
    T = load(name)
    print(f"xi = 100, {label}: a, G_D (_s), G_D / energy route")
    for a in [0.25, 0.3, 0.35, 0.4]:
        if (100, a, "_s") in T:
            e = T.get((100, a, "energy"))
            print(f"  {a:.3f}  {T[(100, a, '_s')]:+.3e}  " + (f"{T[(100, a, '_s')] / e:.2f}" if e else "-"))
