"""Rebuild transfer tables. The denominator of each percentage is in the CSV."""
from collections import Counter
from math import prod

from experiment import check, primes, write
from transfer import divisors, exact, from_seven, from_three, inherit, marker, recycle, splits
from weighted import factor


def sweep(limit=10_000_000):
    counts, examples = Counter(), {}
    shifts = list(range(11, 120, 12))
    qs = [q for q in range(7, 101, 6) if list(factor(q)) == [q]]
    blocks = [a for a in range(2, 101) if all(q % 3 == 1 for q in factor(a))]
    targets = [19, 27, 31]
    for p in primes(limit):
        counts["inputs"] += 1
        n = (p+3)//4
        fs = list(factor(n))
        three = all(q % 3 == 1 for q in fs)
        seven = exact(p, 7) is None
        check(three == (exact(p, 3) is None), p)
        if seven:
            counts["7 misses"] += 1
            d = next(d for d in targets if (p+d) % 7 == 0)
            seven_ds = divisors(factor(n+1))
            hit = from_seven(p, seven_ds, d)
            ok = exact(p, d) is not None
            counts[7, d, "inputs"] += 1
            counts[7, d, "exact"] += ok
            if hit:
                check(ok, (p, d))
                counts[7, d, "hit"] += 1
                examples.setdefault((7, d), (p, hit))
        if not three:
            continue
        counts["3 misses"] += 1
        counts["3 and 7 miss"] += seven
        counts["3 prime source"] += len(fs) == 1
        pairs = list(splits(fs))
        methods = set()
        for d in shifts:
            if d >= p:
                continue
            counts[3, d, "inputs"] += 1
            hit = from_three(p, pairs, d)
            ok = exact(p, d) is not None
            counts[3, d, "exact"] += ok
            if hit:
                check(ok, (p, d))
                counts[3, d, "hit"] += 1
                counts[3, d, "plain"] += int("plain" in hit)
                counts[3, d, "earlier"] += seven
                examples.setdefault((3, d), (p, hit["split"]))
                methods.update(hit)
        counts["any plain"] += "plain" in methods
        counts["any split"] += "split" in methods
        counts["any split after 3 and 7"] += seven and "split" in methods
        for a in blocks:
            d = 4*a+3
            if n % a or d >= p:
                continue
            counts[a, "divisible"] += 1
            direct = exact(p, d)
            counts[a, "unrestricted"] += direct is not None
            if take := inherit(p, 3, a, 1):
                check(direct is not None, (p, a))
                counts[a, "retained"] += 1
                methods.add("inherit")
                examples.setdefault(("retained", a), (p, take))
                if ("plain" not in methods and "split" not in methods and seven):
                    counts[a, "extra"] += 1
                if min(take[1]) > d or inherit(p, 3, a, 1, minimum=d):
                    counts[a, "large"] += 1
        counts["any inherited"] += "inherit" in methods
        for q in sorted(set(fs) & set(qs)):
            m, k, d = marker(q)
            if d >= p:
                continue
            counts[q, "eligible"] += 1
            hit = recycle(p, q)
            if hit:
                check(hit[0] == d and hit[1] == m and prod([q, n//q+k]) == (p+d)//4, (p, q))
                counts[q, "success"] += 1
                methods.add("reuse")
                if hit[2] > 1:
                    examples.setdefault(("long", q), (p, hit))
                examples.setdefault(("reuse", q), (p, hit))
        counts["any reuse"] += "reuse" in methods
    def rows():
        for c, ds in [(3, shifts), (7, targets)]:
            for d in ds:
                yield (c, d, counts[c, d, "inputs"], counts[c, d, "exact"],
                       counts[c, d, "plain"] if c == 3 else None, counts[c, d, "hit"],
                       counts[c, d, "earlier"] if c == 3 else None,
                       examples.get((c, d), (None,))[0])

    write("transfer.csv", ["source", "target", "eligible", "exact_target_hits",
          "three_plain", "gcd_hits", "gcd_hits_also_missing_seven", "first_example"], rows())
    write("recycle.csv", ["source_factor", "marker", "k", "target", "eligible", "hits", "first_example"],
          ((q, *marker(q), counts[q, "eligible"], counts[q, "success"],
            examples.get(("reuse", q), (None,))[0]) for q in qs))
    write("inherit.csv", ["a", "target", "eligible", "unrestricted", "retained", "new_primes_above_target",
                          "retained_missing_seven_no_gcd_hit", "first_example"],
          ((a, 4*a+3, counts[a, "divisible"], counts[a, "unrestricted"], counts[a, "retained"],
            counts[a, "large"], counts[a, "extra"], examples.get(("retained", a), (None,))[0])
           for a in blocks))
    for name in counts:
        if isinstance(name, str):
            print(name, counts[name])
    for key, value in examples.items():
        if key[0] in ("long", 7) or key == ("reuse", 13):
            print(key, value)


if __name__ == "__main__":
    sweep()
