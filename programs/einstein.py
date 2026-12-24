"""Mean action (four layers) of the slab 0 <= t <= T in the Einstein static universe R x S^3 (radius 1), floating point, not certified.
For T > pi the slab contains pairs y <= x, not y << x, that are conjugate: antipodal points at the time distance pi. There all light rays
from y meet again, so the pair is of none of the types A_1, A_3, A_5, A_7, X_9, and Theorems A and 5 say nothing. Question: is there a term rho^(3/14)?
Volume of the interval between points at the time distance t and the angle chi (elementary integral over S^3 with the foci y, x):
  V = (pi/sin chi) [ sin chi s^2/2 - chi (cos chi (1 - cos s) + sin chi (sin s - s)) ],  s = t - chi,  if chi <= t <= 2 pi - chi,
  V = 2 pi^2 (t - pi)  if t >= 2 pi - chi.
Value of the conjectured formula: int R/2 dvol = 3 * 2 pi^2 T, as R = 6 and the joint is empty.
Usage: python3 einstein.py          the values must approach 6 pi^2 T, for T < pi and for T > pi
       python3 einstein.py wrong    control: layer coefficient -9.01 instead of -9; the values must run away
No theorem depends on this program."""
import sys
import numpy as np

WRONG = sys.argv[1:] == ["wrong"]
C = (1.0, -9.01 if WRONG else -9.0, 8.0, -4.0 / 3.0)
GX, GW = np.polynomial.legendre.leggauss(16)


def f(v):
    return (C[0] + v * (C[1] + v * (C[2] + v * C[3]))) * np.exp(-np.minimum(v, 700.0))


def one_minus_cos(s):
    return 2 * np.sin(s / 2) ** 2


def sin_minus_id(s):
    small = -s ** 3 / 6 * (1 - s ** 2 / 20 * (1 - s ** 2 / 42 * (1 - s ** 2 / 72 * (1 - s ** 2 / 110))))
    return np.where(s < 0.5, small, np.sin(s) - s)


def bracket(chi, s):
    """V for chi <= t <= 2 pi - chi. For small chi the terms cancel to the order chi^2, so sin chi - chi cos chi is expanded."""
    c2 = chi * chi
    a = np.where(chi < 0.5, chi * c2 / 3 * (1 - c2 / 10 * (1 - c2 / 28 * (1 - c2 / 54 * (1 - c2 / 88)))), np.sin(chi) - chi * np.cos(chi))
    # sin chi s^2/2 - chi cos chi (1 - cos s) = a s^2/2 + chi cos chi (s^2/2 - 1 + cos s)
    q = np.where(s < 0.5, s ** 4 / 24 * (1 - s ** 2 / 30 * (1 - s ** 2 / 56 * (1 - s ** 2 / 90))), s ** 2 / 2 - one_minus_cos(s))
    return np.pi / np.sin(chi) * (a * s ** 2 / 2 + chi * np.cos(chi) * q - chi * np.sin(chi) * sin_minus_id(s))


def panels(ends):
    ends = np.asarray(ends)
    mid, rad = (ends[1:] + ends[:-1]) / 2, (ends[1:] - ends[:-1]) / 2
    return (mid[:, None] + rad[:, None] * GX).ravel(), (rad[:, None] * GW).ravel()


def action(rho, T, fine=1):
    ell = rho ** -0.25
    low = np.geomspace(1e-3 * ell, 0.5, 30 * fine)
    top = min(T, np.pi)
    ends = np.concatenate([[0], low, np.linspace(0.5, top - 0.5, 12 * fine)[1:], top - np.geomspace(0.5, 1e-7, 60 * fine)[1:], [top]])
    chi, wchi = panels(ends)
    total = 0.0
    for x, w in zip(chi, wchi):
        k = np.pi / 2 * max(1 - x / np.tan(x), x * x / 3)        # V ~ k s^2 for small s
        width = min((rho * k) ** -0.5, ell)
        edge = min(T, 2 * np.pi - x) - x
        s_ends = np.unique(np.concatenate([[0], np.geomspace(1e-2 * width, 100 * width, 26 * fine)]))
        s_ends = np.unique(np.concatenate([s_ends[s_ends < edge], [edge]]))
        s, ws = panels(s_ends)
        inner = np.sum(ws * (T - x - s) * f(rho * bracket(x, s)))
        if x + edge < T:                                         # x beyond the focus of y
            a = 2 * np.pi - x
            u_ends = np.concatenate([[a], a + np.geomspace(1e-3, 60, 24 * fine) / (2 * np.pi ** 2 * rho)])
            u, wu = panels(np.unique(np.concatenate([u_ends[u_ends < T], [T]])))
            inner += np.sum(wu * (T - u) * f(rho * 2 * np.pi ** 2 * (u - np.pi)))
        total += w * 4 * np.pi * np.sin(x) ** 2 * inner
    c1, vol = 4 / np.sqrt(6), 2 * np.pi ** 2
    return -(-c1 * np.sqrt(rho) * vol * T + c1 * rho ** 1.5 * vol * total)


good = True
for T in (2.0, 4.5):
    value = 6 * np.pi ** 2 * T
    densities = (1e2, 1e3, 1e4, 1e5, 1e6)
    a = [action(r, T) for r in densities]
    b = action(densities[-1], T, 2)
    err = [x - value for x in a]
    print("T = %.1f (%s)  6 pi^2 T = %.4f" % (T, "no conjugate pairs" if T < np.pi else "antipodal pairs in the slab", value))
    print("   " + "   ".join("rho %.0e: %.4f" % p for p in zip(densities, a)) + "   last value, finer grid: %.4f" % b)
    print("   difference times rho^(1/2): " + ", ".join("%.3f" % (e * np.sqrt(r)) for e, r in zip(err, densities)))
    good = good and ((abs(err[-1]) > 100 and abs(err[-1]) > 5 * abs(err[-3])) if WRONG else (abs(err[-1]) < 0.02 * value and abs(err[-1]) < abs(err[-2]) < abs(err[-3]) and abs(b - a[-1]) < 0.1 * abs(err[-1]) + 0.01))
if WRONG:
    print("RESULT einstein control: " + ("the values run away, as they must" if good else "UNEXPECTED"))
else:
    print("RESULT einstein " + ("the mean action approaches the value without a cusp term, also with antipodal pairs" if good else "FAILED"))
sys.exit(0 if good else 1)
