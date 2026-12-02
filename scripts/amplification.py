"""Table 3 (Section 7.7): how the free edges change K_M, P and G_f, at a/W = 0.4.

Irwin's relation, Eq. (22): G_f/(k theta_r^2/2) = P - 1, with P = K_M^2/(k Lam theta_r^2) the ratio of
the plate part to the hinge part. K_M is computed directly from the Glauert coefficients (sum of n A_n,
N = 3200 modes, 2N quadrature points for the projection of the edge moment), in the infinite plate and in
the finite sheet. As a check, P is also obtained from G_f through Eq. (22), with G_f = -1/2 dU/da from the
stored energy (Appendix D). The edges change K_M by dK_M and P by dP; G_f then changes by
  dG_f/|G_f_inf| = [P_inf/(1-P_inf)] dP/P_inf.
The amplification factor uses P_inf from Eq. (22), which converges faster than the direct sum
(at xi = 100: 211.2 with 3200 modes, 211.5 with 6400, against 211.6).
The rows xi = 300 and 1000 are not in Table 3; they give the values quoted in the text of Section 7.7, which show that dG_f/|G_f| and the zero crossing of G_f saturate.
D = 1, W = 1, theta_r = 1, k = xi D / W. Run time: a few minutes.
"""
import numpy as np
from scipy.optimize import brentq
from _common import NU, FiniteSheet
from creasefm import line_stiffness, glauert_coefficients, moment_intensity, fold_energy_release_rate

D, th, a, N = 1.0, 1.0, 0.4, 3200
Lam = line_stiffness(D, NU)
fs = FiniteSheet(D=D, nu=NU, P=20, nb=61, nedge=240, ntau=200)


def G_fin(aa, k, Ne):
    """Finite sheet: G_f = -1/2 dU/da (central difference)."""
    U = lambda x: fs.energy(x, k, th, N=Ne)[0]
    return -0.5 * (U(aa + 1e-3) - U(aa - 1e-3)) / 2e-3


print("xi | P_inf | dK_M/K_M | dP/P (direct) | dP/P (Eq. 22) | P_inf/(1-P_inf) | dG_f/|G_f| | G_f = 0 at a/W")
for xi in [1, 10, 100, 300, 1000]:
    k = xi * D
    u = 0.5 * k * th ** 2
    Ne = 800 if xi <= 100 else 1600
    # direct K_M, infinite plate and finite sheet
    n, A = glauert_coefficients(a, k, D, NU, theta_r=th, N=N)
    K_inf = moment_intensity(a, n, A, D, NU)
    n, A = fs.solve(a, k, th, N=N, ntau=2 * N)
    K_fin = moment_intensity(a, n, A, D, NU)
    P_inf, P_fin = K_inf ** 2 / (k * Lam * th ** 2), K_fin ** 2 / (k * Lam * th ** 2)
    # P from G_f through Eq. (22)
    Gi = fold_energy_release_rate(a, k, D, NU, th, N=1600)["Gf"] / u
    Gf = G_fin(a, k, Ne) / u
    dPe = (Gf - Gi) / (1 + Gi)
    P_e = 1 + Gi                      # P_inf through Eq. (22): converges faster than the direct sum
    amp = P_e / (1 - P_e)
    cross = brentq(lambda x: G_fin(x, k, Ne), 0.45, 0.9, xtol=1e-5)
    print(f"{xi:4d} | {P_e:.4f} | {100 * (K_fin / K_inf - 1):.3f} % | {100 * (P_fin / P_inf - 1):.3f} % | "
          f"{100 * dPe:.3f} % | {amp:.1f} | {100 * (Gf - Gi) / abs(Gi):.1f} % | {cross:.3f}", flush=True)
