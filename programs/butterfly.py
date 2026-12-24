"""The model near a pair of type A_5 (Section 16 of the paper), floating point, not certified.
V = int (tau - th^6 - a4 th^4 - a3 th^3 - a2 th^2 - a1 th)_+^(3/2) dth,   H(a4, a3) = int int int f(V) dtau da1 da2.
By scaling rho^(3/2) int int int f(rho V) = H(rho^(1/5) a4, rho^(3/10) a3). The law says that H - K * sum C^(15/14) is bounded, where the sum
is over the quartic global minima that occur, C is the leading coefficient there, and K = (J_0/7) M(9/7).
Method: the position z of the lowest minimum is used instead of a1, and tau - min instead of tau; integrals over a2, z and tau by Gauss-Legendre
quadrature on graded panels, no random numbers. The domain is cut at |z| = L, and the omitted part c L^(-5) is removed by extrapolation.
Usage: python3 butterfly.py          four layers at a4 = 0 (exact value known) and a4 = 5, five layers at a4 = 5; a3 = 0
       python3 butterfly.py wrong    control: layer coefficient -9.01 instead of -9; the values must run away with the cut L
This is a model, not a calculation in a curved region. No theorem depends on this program."""
import sys
from math import gamma, pi, sqrt
import numpy as np
from scipy.special import roots_jacobi

KERNELS = {"four": [1, -9, 8, -4 / 3], "wrong": [1, -9.01, 8, -4 / 3], "five": [1, -151 / 9, 247 / 9, -32 / 3, 28 / 27]}
jx, jw = roots_jacobi(24, 1.5, 1.5)
gx, gw = np.polynomial.legendre.leggauss(10); gx = (gx + 1) / 2; gw = gw / 2
tx, tw = np.polynomial.legendre.leggauss(14); tx = (tx + 1) / 2; tw = tw / 2
J0 = 2.366                                            # floating point value from the paper on caustics


def f(s):
    return np.polynomial.polynomial.polyval(s, KERNELS[KERNEL]) * np.exp(-s)


def M(z):
    return sum(c * gamma(z + j) for j, c in enumerate(KERNELS[KERNEL]))


def setup(a4, kernel):
    """a4 >= 0, a3 = 0: one quartic minimum, at th = 0, with C = a4, on the line a2 = 0; none for a4 = 0."""
    global A4, A3, X, KERNEL, a2s, ray
    A4, A3, X, KERNEL, a2s, ray = a4, 0.0, a4, kernel, [0.0], "plus"


def comp(c):  # batched companion matrices of monic polynomials, c[...,k] = coefficient of s^k
    n = c.shape[-1]; A = np.zeros(c.shape[:-1] + (n, n)); i = np.arange(n - 1); A[..., i + 1, i] = 1; A[..., :, -1] = -c; return A
def G(R, t):   # R: (N,5) coefficients of the quartic R, P = s^2 R(s), t: (N,)
    c = np.zeros((len(t), 6)); c[:, 0] = -t; c[:, 2:6] = R[:, 0:4]
    r = np.linalg.eigvals(comp(c)); real = r.imag == 0
    key = np.where(real, r.real, np.inf); o = np.argsort(key, axis=1); r = np.take_along_axis(r, o, 1); nr = real.sum(1)
    out = np.zeros(len(t))
    for k in (0, 2, 4):
        m = nr >= k + 2
        if not m.any(): continue
        q = r[m]; a = q[:, k].real; b = q[:, k + 1].real; h = (b - a) / 2; th_ = (a + b)[:, None] / 2 + h[:, None] * jx
        rest = [j for j in range(6) if j not in (k, k + 1)]
        g = np.ones(th_.shape, complex)
        for j in rest: g = g * (th_ - q[:, j][:, None])
        out[m] += h**4 * (np.maximum(g.real, 0)**1.5 @ jw)
    return out
def J(z, a2):  # vector z, scalar or vector a2
    z = np.asarray(z); a2 = np.broadcast_to(a2, z.shape)
    R = np.stack([15 * z**4 + 6 * A4 * z**2 + 3 * A3 * z + a2, 20 * z**3 + 4 * A4 * z + A3, 15 * z**2 + A4, 6 * z, np.ones_like(z)], 1)
    # derivative / s : 2R0 + 3R1 s + 4R2 s^2 + 5R3 s^3 + 6 s^4
    cr = np.linalg.eigvals(comp(np.stack([2 * R[:, 0], 3 * R[:, 1], 4 * R[:, 2], 5 * R[:, 3]], 1) / 6))
    cv = np.where(cr.imag == 0, cr.real, 0.0); r0, r1, r2, r3 = (R[:, k:k+1] for k in range(4)); cv = cv**2 * (r0 + cv * (r1 + cv * (r2 + cv * (r3 + cv))))
    lo = np.full(len(z), -30.0); hi = np.full(len(z), 40.0)
    for _ in range(14):
        mid = (lo + hi) / 2; big = G(R, np.exp(mid)) > 45; hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
    T = np.exp(hi)
    br = np.concatenate([T[:, None] * np.array([0, 1/64, 1/16, 1/5, 0.45, 0.7, 1.0]), np.clip(cv, 0, T[:, None])], 1); br.sort(axis=1)
    L = np.diff(br, axis=1); t = (br[:, :-1, None] + L[:, :, None] * tx).reshape(-1); w = (L[:, :, None] * tw).reshape(-1)
    n = L.shape[1] * len(tx); keep = w > 0; val = np.zeros(len(t)); RR = np.repeat(R, n, 0)
    val[keep] = f(G(RR[keep], t[keep])) * w[keep]
    return val.reshape(len(z), n).sum(1)
LAM = 4.0


def contact(a2):  # intervals of the contact set of Q with its convex hull
    s = LAM   # cut |z| <= LAM
    Q = lambda t: t**2 * (a2 + t * (A3 + t * (A4 + t * t))); dQ = lambda t: t * (2 * a2 + t * (3 * A3 + t * (4 * A4 + 6 * t * t))); ddQ = lambda t: 2 * a2 + 6 * A3 * t + 12 * A4 * t * t + 30 * t**4
    g = np.linspace(-s, s, 6001); v = Q(g); h = []
    for i in range(len(g)):
        while len(h) > 1 and (v[h[-1]] - v[h[-2]]) * (g[i] - g[h[-1]]) >= (v[i] - v[h[-1]]) * (g[h[-1]] - g[h[-2]]): h.pop()
        h.append(i)
    cuts = []
    for i, j in zip(h[:-1], h[1:]):
        if j - i > 3:
            p, q = g[i], g[j]
            for _ in range(30):
                F = np.array([dQ(p) - dQ(q), Q(q) - Q(p) - dQ(p) * (q - p)]); D = np.array([[ddQ(p), -ddQ(q)], [-ddQ(p) * (q - p), dQ(q) - dQ(p)]])
                d = np.linalg.solve(D, F); p, q = p - d[0], q - d[1]
                if abs(d).max() < 1e-14 * s: break
            cuts.append((p, q))
    e = [-s] + [c for pq in cuts for c in pq] + [s]
    return [(e[2 * i], e[2 * i + 1]) for i in range(len(e) // 2)], ddQ
def inner(a2):   # panels graded geometrically towards ties, uniform towards the cut |z| = LAM
    iv, ddQ = contact(a2); zs, ws = [], []
    for k, (p, q) in enumerate(iv):
        tl, tr = k > 0, k < len(iv) - 1; l = q - p; gr = 0.5 / 1.8 ** np.arange(17, 0, -1); un = np.arange(1, 8) / 16
        b = p + l * np.concatenate([[0], gr if tl else un, [0.5], 1 - (gr if tr else un)[::-1], [1]])
        d = np.diff(b); zs.append((b[:-1, None] + d[:, None] * gx).ravel()); ws.append((d[:, None] * gw).ravel())
    z = np.concatenate(zs); w = np.concatenate(ws); return float((w * ddQ(z) * J(z, a2)).sum())
def total(L):
    """domain |z| <= L, -0.35 L^4 <= a2 <= 3 L^4 (no tie meets the cut |z| = L); the omitted part is c L^-5 (1 + O(x/L^2))"""
    global LAM; LAM = L; A2 = 3 * L**4; AN = 0.35 * L**4; w2 = max(1.0, X)**0.5 * 1.5
    br = {-AN, A2, 0.0} | {A2 * u for u in (.01, .03, .1, .3, .6)} | {-AN * u for u in (.05, .15, .3, .6)}
    for c in a2s:
        for u in (0, .1, .3, .7, 1.4, 2.5, 4, 7, 12, 20, 40, 80, 160, 320): br |= {c + u * w2, c - u * w2}
    if ray == "minus": br |= {X * X / 4 + u * X * X for u in (0, .003, -.003, .015, -.015, .05, -.05)}
    b = np.array(sorted(v for v in br if -AN <= v <= A2)); nx, nw = np.polynomial.legendre.leggauss(6); tot = 0.0
    for p, q in zip(b[:-1], b[1:]):
        if q - p > 1e-12: tot += sum(wi * inner((p + q) / 2 + (q - p) / 2 * xi) for xi, wi in zip(nx, nw)) * (q - p) / 2
    return tot


def run(a4, kernel, L):
    setup(a4, kernel)
    H1, H2 = total(L / 1.25), total(L)
    H = H2 + (H2 - H1) / (1.25 ** 5 - 1)
    law = J0 / 7 * M(9 / 7) * a4 ** (15 / 14)
    print("a4 = %4.1f  kernel %-5s  cut %.2f: %.6f   cut %.2f: %.6f   extrapolated H = %.6f   K sum C^(15/14) = %.6f" % (a4, kernel, L / 1.25, H1, L, H2, H, law), flush=True)
    return H1, H2, H, law


if __name__ == "__main__":
    if sys.argv[1:] == ["wrong"]:
        H1, H2, H, law = run(0.0, "wrong", 3.0)
        good = abs(H2) > 5 * abs(H1) > 1000
        print("RESULT butterfly control: " + ("the values run away, as they must" if good else "UNEXPECTED"))
    else:
        exact = 805 / 2808 * 12 ** -0.25 * (8 / (3 * pi)) ** 1.5 / 10 * pi ** 0.5 * sqrt(2 / 3) * sqrt(6) / 4
        H = run(0.0, "four", 3.6)[2]
        print("exact value at a4 = 0: %.6f" % exact)
        good = abs(H - exact) < 2e-4
        H, law = run(5.0, "four", 2.2 * sqrt(5.0))[2:]
        good = good and abs(H - law) < 0.03 and H > 0.08
        H, law = run(5.0, "five", 2.2 * sqrt(5.0))[2:]
        good = good and abs(H) < 0.01 and abs(law) < 1e-9
        print("RESULT butterfly " + ("the model agrees with the constant, and there is no cusp term for five layers" if good else "FAILED"))
    sys.exit(0 if good else 1)
