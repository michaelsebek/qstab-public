"""Section 5.1. Exact coefficient proof for the simplex gain threshold.

All algebra uses fractions.Fraction. Exponents are ordered a1,...,a5,u.
The test expands the quartic with the five rows in equation (29) directly.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
import csv


def basis(j):
    return tuple(int(k == j) for k in range(6))


def add(*polys):
    out = defaultdict(F)
    for p in polys:
        for index, value in p.items():
            out[index] += value
    return {i: x for i, x in out.items() if x}


def scale(p, factor):
    return {i: x*factor for i, x in p.items()}


def mul(p, q):
    out = defaultdict(F)
    for i, x in p.items():
        for j, y in q.items():
            out[tuple(a+b for a, b in zip(i, j))] += x*y
    return dict(out)


def power(p, n):
    out = {(0,)*6: F(1)}
    for _ in range(n):
        out = mul(out, p)
    return out


def H(t):
    return 8*t**4 - 4*t**3 - 10*t**2 - 3*t - 4


def check(write=False):
    if not __debug__:
        raise RuntimeError("Enable assertions (omit -O).")
    rows = [(3,5,0,0), (2,0,5,0), (2,0,0,5), (2,-5,-5,-5), (1,0,0,0)]
    S = {basis(j): F(1) for j in range(5)}
    u = {basis(5): F(1)}
    c, b, y, z = [{basis(j): F(row[k],10) for j,row in enumerate(rows)}
                   for k in range(4)]
    d = add(c, scale(S, F(137,100)), mul(u, S))
    B = add(power(d, 2), power(b, 2))
    G = add(mul(mul(d, add(d, b)), add(B, power(y, 2), power(z, 2))),
            scale(mul(power(S, 2), B), -2))
    exceptional = (0,0,0,4,0)
    monomials = [tuple(a.count(j) for j in range(5))
                 for a in combinations_with_replacement(range(5), 4)]
    assert len(set(monomials)) == 70
    assert set(G) == {a+(k,) for a in monomials for k in range(5)}
    # Polynomial identity of degree at most four, verified at five points.
    for t in range(5):
        val = sum(G[exceptional+(k,)]*t**k for k in range(5))
        assert 8*val == H(F(157,100)+t)
    mins = [min(G[a+(k,)] for a in monomials if a != exceptional)
            for k in range(5)]
    assert mins == list(map(F, ["0.04753854","6.826092","10.9654","5.88","1"]))
    # H has exactly one positive root by Descartes' rule and continuity.
    lower, upper = F("1.3738654350605"), F("1.3738654350606")
    assert H(F("1.57")) < 0 and H(lower+F(1,5)) < 0 < H(upper+F(1,5))
    # d>1.47 and b<=1/2 give 2d>0 and d^3+2d-2b>0.
    assert F("1.47")**3 + 2*F("1.47") - 1 > 0
    table = [['alpha'+str(i) for i in range(1,6)]+['u^'+str(i) for i in range(5)]]
    table += [[str(x) for x in a]+[str(G[a+(k,)]) for k in range(5)] for a in monomials]
    path = Path(__file__).with_name("gain_coefficients.csv")
    if write:
        with path.open('w',newline='', encoding='utf-8') as f:
            csv.writer(f).writerows(table)
    with path.open(newline='',encoding='utf-8') as f:
        assert list(csv.reader(f)) == table
    return {"minimum_coefficients_excluding_alpha4_power4": list(map(str, mins)),
            "critical_gain_open_bracket": [str(lower), str(upper)],
            "exceptional_term": "H(k_D + 1/5) / 8",
            "checks": "70 monomials x 5 powers, vertex 4 identity and signs passed"}


if __name__ == "__main__":
    import json, sys
    print(json.dumps(check("--write" in sys.argv),indent=2))
