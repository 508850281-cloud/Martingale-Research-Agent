"""Check the local quadratic fit and an exact tangency between two market vertices."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import expm1, log, log2


def check_fit():
    h = 0.01
    # In the centered coordinate t=p-log2(3), F=9*(exp(t*ln(2))-1)^2.
    left, right = (9*expm1(t*log(2))**2 for t in (-h, h))
    quadratic = (left+right)/(2*h*h)
    linear = (right-left)/(2*h)
    offset = -linear/quadratic
    print(f"True root {log2(3):.12f}; extra root of quadratic fit {log2(3)+offset:.12f}")


def check_market():
    # Conditional on the block, the two joint tables have common marginals.
    low = ((8, 18, 4), (10, 0, 20))
    high = ((18, 3, 9), (0, 15, 15))
    blocks = ((0, 1, 9), (5, 2, 6), (15, 4, 1))  # shift, scale, mass in sixteenths
    curves = {}
    for choices in product("LU", repeat=3):
        coeffs = defaultdict(Q)
        for (shift, scale, weight), choice in zip(blocks, choices):
            table = low if choice == "L" else high
            x = [shift+scale*i for i in (1, 2)]
            y = [shift+scale*j for j in (0, 1, 3)]
            assert [sum(row) for row in table] == [30, 30]
            assert [sum(col) for col in zip(*table)] == [18, 18, 24]
            for xi, row in zip(x, table):
                assert sum(n*(yj-xi) for yj, n in zip(y, row)) == 0
                for yj, n in zip(y, row):
                    assert n >= 0
                    if yj != xi:
                        coeffs[abs(yj-xi)] += Q(n*weight, 60*16)
        curves["".join(choices)] = coeffs
    radii = (1, 2, 4, 8)
    assert all(set(curve) <= set(radii) for curve in curves.values())
    diff = [curves["ULU"][r]-curves["LUL"][r] for r in radii]
    assert diff == [Q(n, 192) for n in (36, -33, 10, -1)]
    values = {key: sum(curve[r]*3**i for i, r in enumerate(radii))
              for key, curve in curves.items()}
    assert values["ULU"] == values["LUL"]
    assert max(values.values()) == values["UUU"]
    assert values["UUU"] - values["ULU"] == Q(3, 32)
    print("Exact difference in powers of 2^p:", [str(v) for v in diff])
    print("At 2^p=3: both vertices tie; UUU improves on both by 3/32.")


if __name__ == "__main__":
    check_fit()
    check_market()
