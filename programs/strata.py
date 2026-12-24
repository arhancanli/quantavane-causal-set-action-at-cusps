"""Exact checks (rational arithmetic) for Sections 9 and 14 of the paper: the table of the types A_1, A_3, A_5, A_7, X_9, all their
combinations of codimension at most 8, and the orders in the example with two lenses.
Usage: python3 strata.py          all identities must hold
       python3 strata.py wrong    control: a type A_5 of which only three parameters are moved, and one lens instead of two; must fail
No theorem depends on this program."""
import sys
from fractions import Fraction as F
from itertools import product

WRONG = sys.argv[1:] == ["wrong"]
failed = []


def ok(name, condition):
    print(("OK    " if condition else "FAIL  ") + name)
    if not condition:
        failed.append(name)


# weights of the list; d = weight of D; W = weight of the volume: 3d/2 + 1 (one direction), d + 2 (two directions)
types = {"A_%d" % (2 * k - 1): (2 * k, [2 * k] + [2 * k - i for i in range(1, 2 * k - 1)], F(3 * k + 1)) for k in range(1, 5)}
types["X_9"] = (4, [4, 3, 3, 2, 2, 2, 1, 1], F(6))
if WRONG:
    types["A_5"] = (6, [6, 5, 4], F(10))                 # only 1, theta, theta^2 are unfolded
codim = {"A_1": 1, "A_3": 3, "A_5": 5, "A_7": 7, "X_9": 8}
z = {}
print("type  codim  d   W  omega  omega/W   3/2-omega/W   omega-3W/2   omega-9W/7")
for t, (d, w, W) in types.items():
    om = sum(w)
    z[t] = om / W
    print("%-5s %3d   %3d %3s  %4d   %7s   %9s   %9s   %9s" % (t, len(w), d, W, om, z[t], F(3, 2) - z[t], om - F(3, 2) * W, om - F(9, 7) * W))
ok("codimensions 1, 3, 5, 7, 8", all(len(types[t][1]) == codim[t] for t in types))
ok("omega/W = 1/2, 9/7, 2, 35/13, 3", [z[t] for t in types] == [F(1, 2), F(9, 7), 2, F(35, 13), 3])
ok("omega - 3W/2 = 5, 31/2, 9 for A_5, A_7, X_9", [sum(types[t][1]) - F(3, 2) * types[t][2] for t in ("A_5", "A_7", "X_9")] == [5, F(31, 2), 9])
ok("omega - W = 2, 10, 22 and omega - W/2 - d > 0 for A_3, A_5, A_7", [sum(types[t][1]) - types[t][2] for t in ("A_3", "A_5", "A_7")] == [2, 10, 22]
   and all(sum(types[t][1]) - types[t][2] / 2 - types[t][0] > 0 for t in ("A_3", "A_5", "A_7")))
names = list(codim)
combos = [m for m in product(*[range(8 // codim[t] + 1) for t in names]) if 0 < sum(k * codim[t] for k, t in zip(m, names)) <= 8]
value = {m: sum(k * z[t] for k, t in zip(m, names)) for m in combos}
low = sorted((v, "+".join(t for k, t in zip(m, names) for _ in range(k))) for m, v in value.items())
print("combinations of codimension at most 8:", len(combos), "  smallest omega/W:", ", ".join("%s: %s" % (b, a) for a, b in low[:6]))
ok("below 3/2 there are only A_1 and A_1+A_1 (zeros 1/2 and 1 of M) and A_3", [b for a, b in low if a < F(3, 2)] == ["A_1", "A_1+A_1", "A_3"])
ok("next: A_1+A_1+A_1 (3/2, a zero of M) and A_1+A_3 (25/14)", low[3:5] == [(F(3, 2), "A_1+A_1+A_1"), (F(25, 14), "A_1+A_3")])

# two lenses: power series in s up to s^7, B = 1, C' = 9 (C' > 8 B^2)
N = 8
B, C1 = F(0) if WRONG else F(1), F(9)


def mul(a, b):
    c = [F(0)] * N
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i + j < N:
                c[i + j] += x * y
    return c


def add(*terms):
    return [sum(k * a[i] for k, a in terms) for i in range(N)]


one, s = [F(int(i == 0)) for i in range(N)], [F(int(i == 1)) for i in range(N)]
r = s
for _ in range(N):                                       # the minimum over r: r = s - 4 B r^3
    r = add((1, s), (-4 * B, mul(r, mul(r, r))))
r2, s2 = mul(r, r), mul(s, s)
u = add((1, r), (-1, s))
Phi = add((F(1, 2), mul(u, u)), (B, mul(r2, r2)))        # (r-s)^2/2 + h_2(r)/2 + r^2/2 with h_2/2 = -r^2/2 + B r^4
Pi = add((-B, mul(s2, s2)), (C1, mul(s2, mul(s2, s2))), (1, Phi))
ok("two lenses: Pi = (C' - 8 B^2) s^6 + O(s^8), a minimum of type A_5", Pi[:6] == [0] * 6 and Pi[6] == C1 - 8 * B * B > 0 and Pi[7] == 0)
rows = [one[:5], add((-1, s))[:5], add((F(-1, 2), s2))[:5], add((-1, r))[:5], add((F(-1, 2), r2))[:5]]


def rank(m):
    m, k = [list(x) for x in m], 0
    for c in range(len(m[0])):
        p = next((i for i in range(k, len(m)) if m[i][c] != 0), None)
        if p is not None:
            m[k], m[p] = m[p], m[k]
            for i in range(k + 1, len(m)):
                q = m[i][c] / m[k][c]
                m[i] = [x - q * y for x, y in zip(m[i], m[k])]
            k += 1
    return k


ok("two lenses: the derivatives of Pi reach 1, s, s^2, s^3, s^4 (rank 5)", rank(rows) == 5)
if WRONG:
    good = "two lenses: the derivatives of Pi reach 1, s, s^2, s^3, s^4 (rank 5)" in failed and "omega/W = 1/2, 9/7, 2, 35/13, 3" in failed
    print("RESULT strata control: " + ("the changed identities fail, as they must" if good else "UNEXPECTED"))
else:
    good = not failed
    print("RESULT strata " + ("all identities hold" if good else str(len(failed)) + " FAILED"))
sys.exit(0 if good else 1)
