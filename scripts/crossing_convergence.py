"""Section 7.6: the finite-sheet crossing G_f = 0, and its convergence with the Ritz order and the step in a.

For xi = 1, 10, 100 the crossing is found by root finding on G_f = -1/2 dU/da (central difference with
step da), for Ritz orders P = 20, 28, 36 and steps da/W = 0.002, 0.001, 0.0005. On the bracket a +/- 0.02 W,
G_f has opposite signs. Run time: about 10 minutes.
"""
from scipy.optimize import brentq
from _common import NU, FiniteSheet

D, th = 1.0, 1.0
SIZES = {20: (61, 240, 200), 28: (121, 400, 300), 36: (161, 600, 450)}
GUESS = {1: 0.74, 10: 0.56, 100: 0.51}


def G(fs, a, k, da):
    U = lambda aa: fs.energy(aa, k, th, N=800)[0]
    return -0.5 * (U(a + da) - U(a - da)) / (2 * da)


for xi in [1, 10, 100]:
    k = xi * D
    for P, (nb, ne, nt) in SIZES.items():
        fs = FiniteSheet(D=D, nu=NU, P=P, nb=nb, nedge=ne, ntau=nt)
        for da in [2e-3, 1e-3, 5e-4]:
            r = brentq(lambda a: G(fs, a, k, da), GUESS[xi] - 0.04, GUESS[xi] + 0.04, xtol=1e-5)
            lo, hi = G(fs, r - 0.02, k, da) / (0.5 * k), G(fs, r + 0.02, k, da) / (0.5 * k)
            print(f"xi={xi:3d} P={P} da={da:g}: crossing a/W = {r:.4f}; "
                  f"G_f/(k th^2/2) at a-0.02: {lo:+.2e}, at a+0.02: {hi:+.2e}", flush=True)
