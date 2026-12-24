"""Ranks in Lemma 5 of the paper (type X_9), floating point, not certified. F >= 0 is a polynomial of degree four in two variables with zeros of
types A_(2j-1). At a zero the ring T is R[theta]/(theta^(2j-1)), theta a parameter on the curve on which the derivative of F in a direction
transversal to the kernel of the Hessian vanishes. The conditions of all zeros together must be independent on the polynomials of degree at most three.
Usage: python3 links.py          the ranks must be equal to the numbers of conditions
       python3 links.py wrong    control: polynomials of degree at most two; the rank must be too small for at least one example
No theorem depends on this program."""
import sys
import numpy as np

WRONG = sys.argv[1:] == ["wrong"]
DEGREE = 2 if WRONG else 3
NODES, RADIUS = 32, 0.05


def value(F, x, y):
    return sum(c * x ** i * y ** j for (i, j), c in F.items())


def derivative(F, k):
    return {((i - 1, j) if k == 0 else (i, j - 1)): c * (i, j)[k] for (i, j), c in F.items() if (i, j)[k] > 0}


def squares(*qs):
    out = {}
    for q in qs:
        for (a, b), c in q.items():
            for (i, j), e in q.items():
                out[(a + i, b + j)] = out.get((a + i, b + j), 0.0) + c * e
    return out


def conditions(F, zeros):
    monomials = [(i, j) for i in range(DEGREE + 1) for j in range(DEGREE + 1 - i)]
    rows = []
    for point, j in zeros:
        first = [derivative(F, 0), derivative(F, 1)]
        hessian = np.array([[value(derivative(G, k), *point) for k in (0, 1)] for G in first])
        kernel, normal = np.linalg.eigh(hessian)[1].T
        G = {m: normal[0] * first[0].get(m, 0.0) + normal[1] * first[1].get(m, 0.0) for m in set(first[0]) | set(first[1])}
        dG = [derivative(G, 0), derivative(G, 1)]
        theta = RADIUS * np.exp(2j * np.pi * np.arange(NODES) / NODES)
        Y = np.zeros(NODES, complex)
        for _ in range(40):                              # Newton's method for the curve G = 0 over the circle |theta| = RADIUS
            x, y = point[0] + theta * kernel[0] + Y * normal[0], point[1] + theta * kernel[1] + Y * normal[1]
            Y = Y - value(G, x, y) / (value(dG[0], x, y) * normal[0] + value(dG[1], x, y) * normal[1])
        x, y = point[0] + theta * kernel[0] + Y * normal[0], point[1] + theta * kernel[1] + Y * normal[1]
        taylor = np.fft.fft(value(F, x, y)) / NODES      # Taylor coefficients of F on the curve, times powers of RADIUS
        if not (np.max(np.abs(taylor[:2 * j])) < 1e-9 and taylor[2 * j].real > 1e-6 * RADIUS ** (2 * j)):
            sys.exit("the zero %s is not of type A_%d" % (point, 2 * j - 1))
        for n in range(2 * j - 1):
            rows.append([(np.fft.fft(x ** a * y ** b) / NODES)[n].real / RADIUS ** n for a, b in monomials])
    singular = np.linalg.svd(np.array(rows), compute_uv=False)
    return len(rows), int((singular > 1e-7 * singular[0]).sum())


parabola = {(0, 1): 1.0, (2, 0): -1.0}
examples = {
    "A_7": (squares(parabola, {(0, 2): 1.0}), [((0.0, 0.0), 4)]),
    "A_3, A_3": (squares(parabola, {(0, 0): 1.0, (0, 1): -2.0, (0, 2): 1.0}), [((1.0, 1.0), 2), ((-1.0, 1.0), 2)]),
    "A_5, A_1": (squares(parabola, {(1, 1): 1.0, (0, 2): -1.0}), [((0.0, 0.0), 3), ((1.0, 1.0), 1)]),
    "A_3, A_1, A_1": (squares(parabola, {(0, 2): 1.0, (0, 1): -1.0}), [((0.0, 0.0), 2), ((1.0, 1.0), 1), ((-1.0, 1.0), 1)]),
    "A_1, A_1, A_1, A_1": (squares({(2, 0): 1.0, (0, 0): -1.0}, {(0, 2): 1.0, (0, 0): -1.0}), [((a, b), 1) for a in (1.0, -1.0) for b in (1.0, -1.0)]),
}
full = True
for name, (F, zeros) in examples.items():
    count, rank = conditions(F, zeros)
    print("%-20s conditions %d   rank %d" % (name, count, rank))
    full = full and count == rank
if WRONG:
    print("RESULT links control: " + ("the rank is too small, as it must be" if not full else "UNEXPECTED"))
else:
    print("RESULT links " + ("all conditions are independent" if full else "FAILED"))
sys.exit(0 if full != WRONG else 1)
