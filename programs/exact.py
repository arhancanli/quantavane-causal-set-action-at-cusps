"""Exact checks (rational arithmetic) for the parts of the paper that were in version 1 (Sections 1 to 8, Remarks 1 and 2).
Usage: python3 exact.py          all identities must hold
       python3 exact.py wrong    control: one coefficient of the five-layer kernel is changed and beta = 0 is put at the joint;
                                 the checks that belong to them must fail
No theorem depends on this program."""
import sys
from fractions import Fraction as F

WRONG = sys.argv[1:] == ["wrong"]
failed = []


def ok(name, condition):
    print(("OK    " if condition else "FAIL  ") + name)
    if not condition:
        failed.append(name)


def mellin(b, z):
    """M(z)/Gamma(z) for f(s) = sum b_j s^j exp(-s): sum b_j z(z+1)...(z+j-1)."""
    total, factor = F(0), F(1)
    for j, c in enumerate(b):
        total += c * factor
        factor *= z + j
    return total


def rank(rows):
    m = [[F(x) for x in r] for r in rows]
    r = 0
    for c in range(len(m[0])):
        p = next((i for i in range(r, len(m)) if m[i][c] != 0), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        for i in range(len(m)):
            if i != r and m[i][c] != 0:
                q = m[i][c] / m[r][c]
                m[i] = [x - q * y for x, y in zip(m[i], m[r])]
        r += 1
    return r


# 1. the kernels
f4 = [F(1), F(-9), F(8), F(-4, 3)]
f5 = [F(1), F(-151, 9), F(247, 9), F(-32, 3), F(28, 27)]
if WRONG:
    f5[1] = F(-150, 9)
half, one, cusp = F(1, 2), F(1), F(9, 7)
ok("four layers: M = 0 at 1/2, 1, 3/2", all(mellin(f4, z) == 0 for z in (half, one, half + 1)))
ok("four layers: M(9/7)/Gamma(9/7) = 22/343", mellin(f4, cusp) == F(22, 343))
ok("five layers: M = 0 at 1/2, 1, 9/7, 3/2", all(mellin(f5, z) == 0 for z in (half, one, cusp, half + 1)))

# 2. exponents and units
ok("weights 4 + 2 + 3 against the volume 7 give 9/7, and 3/2 - 9/7 = 3/14", F(4 + 2 + 3, 7) == cusp and F(3, 2) - cusp == F(3, 14))
ok("9/7 + 11/42 = 65/42 and 3/2 - 65/42 = -1/21", cusp + F(11, 42) == F(65, 42) and F(3, 2) - F(65, 42) == F(-1, 21))
ok("a cusp and one more sheet: 1/2 + 9/7 = 25/14 > 65/42", half + cusp == F(25, 14) > F(65, 42))
ok("exponents 8 - 7j/2 are 9/2 and 1 for j = 1, 2, and 10 - 21/2 > -1", [8 - F(7 * j, 2) for j in (1, 2)] == [F(9, 2), 1] and 10 - F(21, 2) > -1)
ok("rho^(3/14) kappa is an area if kappa has the dimension length^(20/7)", -4 * F(3, 14) + F(20, 7) == 2)
ok("butterfly points: 20/10 = 2 > 3/2 and 20 - 90/7 = 50/7", F(6 + 5 + 4 + 3 + 2, 10) == 2 and 20 - 10 * cusp == F(50, 7))

# 3. unfolding from both ends in a thin lens (Lemma 1). Points y = (-s, v, z1, z2), x = (t, v, z1, z2) at z1 = 0, second direction defocused:
#    tau = v_y - v_x - Q(z2_y, z2_x), a = (1/s + 1/t - const)/2, b = -z1_y/s - z1_x/t (up to constant factors)
s, t = F(1, 2), F(1)
A, B, C, e1, e2 = F(3), F(-1), F(2), F(1, 10), F(1, 7)
dw = [[0, 1, 0, -(A * e1 + B * e2), 0, -1, 0, -(B * e1 + C * e2)],
      [-1 / (2 * s * s), 0, 0, 0, -1 / (2 * t * t), 0, 0, 0],
      [0, 0, -1 / s, 0, 0, 0, -1 / t, 0]]
ok("d(tau, a, b) has rank 3 in y alone and in x alone", rank([r[:4] for r in dw]) == 3 and rank([r[4:] for r in dw]) == 3)

# 4. hypothesis (J) on R x S^1 x R^2, coordinates (time, circle, radius); alpha^2 + beta^2 = 1
al, be = (F(1), F(0)) if WRONG else (F(3, 5), F(4, 5))
ok("face t = 0 and two sheets of one cone: independent, (J) holds", rank([[1, 0, 0], [1, al, be], [1, -al, be]]) == 3)
four = [[1, al, be], [1, -al, be], [-1, al, be], [-1, -al, be]]
ok("q straight above p: four covectors of rank 3, so (J) fails", rank(four) == 3)
ok("... and any three of the four are independent", all(rank(four[:i] + four[i + 1:]) == 3 for i in range(4)))

if WRONG:
    expected = {"five layers: M = 0 at 1/2, 1, 9/7, 3/2", "face t = 0 and two sheets of one cone: independent, (J) holds",
                "q straight above p: four covectors of rank 3, so (J) fails", "... and any three of the four are independent"}
    good = set(failed) == expected
    print("RESULT exact control: " + ("the changed identities fail, as they must" if good else "UNEXPECTED " + str(failed)))
else:
    good = not failed
    print("RESULT exact " + ("all identities hold" if good else str(len(failed)) + " FAILED"))
sys.exit(0 if good else 1)
