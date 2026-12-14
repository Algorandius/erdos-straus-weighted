"""Independent tests of the composite support-length theorem in sequel.pdf.

The enumeration identifies a residue and its inverse, and counts multiplicities.
A branch is pruned as soon as any sublist succeeds. Signed-product states
store the least number of selected copies. No factorization data are needed.
"""
from math import factorial, gcd, prod
from collections import Counter
from experiment import check, write
from weighted import factor


def units(c):
    return [a for a in range(1, c) if gcd(a, c) == 1]


def canon(a, c):
    return min(a % c, pow(a, -1, c))


def extend(states, a, c):
    opt = states.copy()
    for w in {a, pow(a, -1, c)}:
        for z, k in states.items():
            j = z*w % c
            if opt.get(j, k+2) > k+1:
                opt[j] = k+1
    return opt


def size(seq, c):
    st = {1: 0}
    for a in seq:
        st = extend(st, a, c)
    return st.get(c-1)


def predicted(c):
    """Generate all extremal inverse-class multisets from the theorem."""
    G = units(c)
    s = len(G)//4
    classes = set()
    for w in G:
        if w in (1, c-1) or w*w % c != 1:
            continue
        kernel = {1, w, c-1, c-w}
        for u in G:
            if next(i for i in range(1, s+1) if pow(u, i, c) in kernel) != s:
                continue
            for j in range(s+1):
                if pow(u, s, c)*pow(w, j+1, c) % c != c-1:
                    continue
                seq = [w]+[canon(u, c)]*(s-j)+[canon(w*u, c)]*j
                classes.add(tuple(sorted(seq)))
    return classes


def tuple_count(multisets, c):
    """Count ordered, already oriented residue tuples for formula (10)."""
    total = 0
    for seq in multisets:
        permutations = factorial(len(seq)) // prod(factorial(n) for n in Counter(seq).values())
        counts = {1: 1}
        for v in seq:
            nxt = Counter()
            for g in {v, pow(v, -1, c)}:
                for a, n in counts.items():
                    nxt[a*g % c] += n
            counts = nxt
        total += permutations*counts[c-1]
    return total


def sweep(c, cap):
    G = units(c)
    check(c % 4 == 3 and len(set(factor(c))) >= 2, c)
    s = len(G)//4
    targets = predicted(c)
    cyclic = any(next(j for j in range(1, 2*s+1)
                      if pow(a, j, c) in (1, c-1)) == 2*s for a in G)
    phi = len(units(s))
    check(len(targets) == (phi*(s//2+1) if cyclic else 0), (c, targets))
    W = tuple_count(targets, c) if cyclic else None
    if cyclic:
        check(W == phi*(s+1)*2**s, (c, W))
    for seq in targets:
        check(size(seq, c) == len(seq) == s+1, (c, seq))
    reps = sorted({canon(a, c) for a in G} - {1, c-1})
    counts = Counter()
    found = set()

    def visit(states, seq, first):
        for i in range(first, len(reps)):
            v = reps[i]
            extended = seq+(v,)
            new = extend(states, v, c)
            counts["examined"] += 1
            if c-1 in new:
                if new[c-1] == len(extended):
                    counts["minimal"] += 1
                    check(len(extended) <= s+1, (c, extended))
                    if len(extended) == s+1:
                        found.add(extended)
                continue
            if len(extended) < cap:
                visit(new, extended, i)

    visit({1: 0}, (), 0)
    if cap >= s+1:
        check(found == targets, (c, found ^ targets))
    return (c, s, cap, int(cyclic), counts["examined"], counts["minimal"],
            len(targets), len(found) if cap >= s+1 else None, W)


if __name__ == "__main__":
    write("lengths.csv", ["c", "s", "cap", "quotient_cyclic", "visited",
          "minimal", "constructed_extremal", "exhaustive_extremal", "W_if_cyclic"],
          (sweep(c, d) for c, d in [(15, 4), (35, 8), (39, 8), (51, 9),
                                    (55, 5), (63, 6), (99, 4), (231, 3)]))
