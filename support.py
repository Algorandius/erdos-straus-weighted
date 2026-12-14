"""Independent finite checks of the minimal-support theorem (Theorem 2)."""

from itertools import combinations_with_replacement
from math import gcd, prod
import csv

from weighted import factor, witness


def minimal(m, red, blue):
    """Work in C_m. Test if a signed solution uses every copy essentially."""
    # For each reachable pair retain the fewest selected copies.
    states = {(0, 0): 0}
    for sign, entries in [(1, red), (0, blue)]:
        for a in entries:
            new = dict(states)
            for (t, z), length in states.items():
                for d in (a, -a):
                    key = (t ^ sign, (z+d) % m)
                    new[key] = min(length+1, new.get(key, length+1))
            states = new
    return states.get((1, 0)) == len(red)+len(blue)


def sweep():
    for m, cap in [(3, 4), (5, 6), (7, 8), (9, 10), (11, 8), (15, 6)]:
        tested = success = sharp = 0
        reps = range(1, m//2+1)
        for r in range(1, cap+1, 2):
            for red in combinations_with_replacement(reps, r):
                for b in range(cap-r+1):
                    for blue in combinations_with_replacement(reps, b):
                        tested += 1
                        if not minimal(m, red, blue):
                            continue
                        success += 1
                        if r+2*b > m:
                            raise AssertionError((m, red, blue))
                        if r+2*b == m:
                            sharp += 1
                            a = red[0]
                            if (gcd(m, a) != 1 or any(v != a for v in red)
                                    or any(v not in (2*a % m, -2*a % m) for v in blue)):
                                raise AssertionError((m, red, blue))
        yield m, cap, tested, success, sharp


def worked_example():
    # These are concrete prime factors of x, not just formal residues.
    # For c=11 take a=3 (order 5), so -a=8 and a^(-2)=5.
    c = 11
    packet = (19, 5, 71)
    if not all(list(factor(q)) == [q] for q in packet):
        raise ArithmeticError("bad packet")
    A, B = packet[0], prod(packet[1:])
    if (A+B) % c:
        raise ArithmeticError("expected a signed solution")
    for flags in range(1, 1 << len(packet)):
        term = prod(q for i, q in enumerate(packet) if flags & (1 << i))
        if term % c == c-1:
            raise ArithmeticError("unexpected ordinary subset")
    if not minimal(5, (1,), (2, 2)):
        raise ArithmeticError("not minimal")
    for t in range(1, 10000):
        x = 3*A*B*t
        p = 4*x-c
        if p % 24 == 1 and list(factor(p)) == [p]:
            N = p*x
            y, z = N*(A+B)//(c*B), N*(A+B)//(c*A)
            if 4*x*y*z != p*(x*y+x*z+y*z):
                raise ArithmeticError("incorrect triple")
            print("Sharp sublist (c,p,x,y,z):", c, p, x, y, z)
            return
    raise ArithmeticError("no example in the search range")


def gaps():
    for p in [496609, 532249, 940801]:
        for c in range(3, 100, 4):
            sol = witness(p, c, [p]+list(factor((p+c)//4)))
            if sol:
                print("First shift and triple:", p, c, sol)
                break
        else:
            raise ArithmeticError(p)


if __name__ == "__main__":
    worked_example()
    gaps()
    with open("support.csv", "w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["m", "cap", "tested", "minimal", "equality"])
        for row in sweep():
            print(*row)
            writer.writerow(row)
