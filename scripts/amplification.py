"""Table 3 (Section 7.7): how the free edges change the fold energy release rate, at a/W = 0.4.

Irwin's relation gives G_f/(k theta_r^2/2) = P - 1, with P = K_M^2/(k Lam theta_r^2) the ratio of the
plate part to the hinge part. P is obtained from G_f, which is computed from the stored energy
(well converged), not from the slowly converging Glauert sum for K_M.
The edges change P by dP, and G_f by the relative amount dG_f/|G_f| = [P/(1-P)] dP/P.
D = 1, W = 1, theta_r = 1, k = xi D / W.
"""
from _common import NU, FiniteSheet
from creasefm import fold_energy_release_rate

D, th, a = 1.0, 1.0, 0.4
fs = FiniteSheet(D=D, nu=NU, P=20, nb=61, nedge=240, ntau=200)
print("xi | P (infinite plate) | dP/P | dG_f/|G_f| | P/(1-P)")
for xi in [1, 10, 100]:
    k = xi * D
    u = 0.5 * k * th ** 2
    G_inf = fold_energy_release_rate(a, k, D, NU, th, N=1600)["Gf"] / u
    U = lambda aa: fs.energy(aa, k, th, N=800)[0]
    G_fin = -0.5 * (U(a + 1e-3) - U(a - 1e-3)) / 2e-3 / u
    P = 1 + G_inf
    dP = G_fin - G_inf
    print(f"{xi:4d} | {P:.3f} | {100 * dP / P:.2f} % | {100 * dP / abs(G_inf):.1f} % | {P / (1 - P):.1f}")
