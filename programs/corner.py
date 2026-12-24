"""Mean action (four layers) of regions with a corner in the joint, flat space, dimension four, floating point, not certified.
Region: t >= 0 below the union, or the intersection, of the past cones of the tips (h, a, 0, 0) and (h, -a, 0, 0); one cone for comparison.
Expected limit for rho -> infinity: the area of the joint, 4 pi h (h + a), 4 pi h (h - a), 4 pi h^2.
Method: with y = x - xi the number of pairs is W(h - xi^0), W(s) = int_0^s U, U(r) = volume of the union (intersection) of two balls of
radius r at the distance 2a. Then  action = 4 sqrt(rho/6) [ W(h) - rho int_0^h k(s) W(h - s) ds ],
k(s) = int_0^(s^2) 2 pi sqrt(s^2 - v) f(rho pi v^2 / 24) dv.  Gauss-Legendre quadrature on graded panels.
Usage: python3 corner.py          the values must approach the areas
       python3 corner.py wrong    control: layer coefficient -9.01 instead of -9; the values must run away
No theorem depends on this program. The region was calculated before in the repository q5m-ai/causal-sets (pull requests 168 and 170)."""
import sys
import numpy as np

WRONG = sys.argv[1:] == ["wrong"]
COEFF = (1.0, -9.01 if WRONG else -9.0, 8.0, -4.0 / 3.0)
GX, GW = np.polynomial.legendre.leggauss(40)


def panels(ends):
    ends = np.asarray(ends)
    mid, rad = (ends[1:] + ends[:-1]) / 2, (ends[1:] - ends[:-1]) / 2
    return (mid[:, None] + rad[:, None] * GX).ravel(), (rad[:, None] * GW).ravel()


def f(v):
    return (COEFF[0] + COEFF[1] * v + COEFF[2] * v * v + COEFF[3] * v ** 3) * np.exp(-v)


def W(s, a, kind):
    one = np.pi / 3 * s ** 4
    x = np.maximum(s - a, 0)
    both = 2 * np.pi / 3 * (x ** 4 / 2 + a * x ** 3)
    return {"one cone": one, "union": 2 * one - both, "intersection": both}[kind]


def action(rho, h, a, kind):
    ell = rho ** -0.25
    ends = np.unique(np.concatenate([[0, h - a, h], ell * np.linspace(0, 12, 25), np.geomspace(12 * ell, h, 25)]))
    s, ws = panels(ends[(ends >= 0) & (ends <= h)])
    q, wq = panels(np.unique(np.concatenate([1 - np.geomspace(1, 1e-9, 28), [1.0]])))
    v = (s[:, None] ** 2) * (1 - q) * (1 + q)
    k = (2 * np.pi * s[:, None] * q * f(rho * np.pi / 24 * v * v) * 2 * s[:, None] ** 2 * q) @ wq
    return 4 * np.sqrt(rho / 6) * (W(h, a, kind) - rho * np.sum(ws * k * W(h - s, a, kind)))


h, a, densities = 1.0, 0.5, (1e4, 1e6, 1e8)
areas = {"one cone": 4 * np.pi * h * h, "union": 4 * np.pi * h * (h + a), "intersection": 4 * np.pi * h * (h - a)}
good = True
for kind, area in areas.items():
    values = [action(rho, h, a, kind) for rho in densities]
    errors = [abs(x - area) for x in values]
    print("%-13s area %.4f   " % (kind, area) + "   ".join("rho %.0e: %.4f" % p for p in zip(densities, values)))
    # criterion: the error falls at least by the factor 5 for each factor 100 in rho, and is below 0.02 at rho = 1e8
    approaches = errors[1] < errors[0] / 5 and errors[2] < errors[1] / 5 and errors[2] < 0.02
    runs_away = errors[2] > 10 * errors[1] > 100 * errors[0] / 10 and errors[2] > 1000
    good = good and (runs_away if WRONG else approaches)
if WRONG:
    print("RESULT corner control: " + ("the values run away, as they must" if good else "UNEXPECTED"))
else:
    print("RESULT corner " + ("the mean action approaches the area of the joint, also with a corner" if good else "FAILED"))
sys.exit(0 if good else 1)
