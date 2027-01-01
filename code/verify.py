"""Check the four certificates and independently test the one-level comparison.

Usage: python -I -B code/verify.py
No compiled program is required. To reproduce the large certificates use block.cs.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
H = 1 << 15
U = H * H
# file, n_a, n_b, T, s, K, displayed lower bounds, 10000P, 10000Q
ROWS = [
    ("p0631", 20676, 11993, 180, 9, 3, 754631300, 907591062, 7028, 8452),
    ("p0636", 20840, 11862, 120, 10, 2, 733158140, 940447977, 6828, 8758),
    ("p0639", 20938, 11730, 120, 10, 2, 754895402, 956320079, 7030, 8900),
    ("p0642", 21037, 10922, 120, 10, 2, 751232277, 954856148, 6990, 8890),
]


def check(ok, item):
    if not ok:
        raise ValueError(item)


def certificates():
    left = [F(row[1], H) for row in ROWS] + [F(2, 3)]
    check(left[0] == F(5169, 8192), "initial endpoint")
    for i, (name, x, y, height, s, k, u, v, r, q) in enumerate(ROWS):
        lines = (ROOT / "certificates" / (name + ".txt")).read_text().splitlines()
        family = sum(mask.bit_count() >= k and mask >> (12 - s) > 0
                     for mask in range(2**12))
        check(lines[0] == (f"lattice {x} {y} N=26 T={height} w=12 s={s} K={k} "
                           f"G=0 K2=99 members={family}"), name + " arguments")
        match = re.fullmatch(r"alpha1L (\d+) alpha1R (\d+) alpha2 (\d+)  \(units 2\^-30\)", lines[1])
        check(match is not None, name + " integers")
        l1, r1, a2 = map(int, match.groups())
        check((min(l1, r1), a2) == (u, v), name + " minima")
        P, Q = F(r, 10000), F(q, 10000)
        check(F(1, 2) < P <= Q <= 1 and 4*P*(1-P) <= Q, name + " survival")
        check(P <= F(u, U) and Q <= F(v, U), name + " lower bounds")
        # P times the singleton survival bound is (2P-Q+sqrt(D))/(2P).
        goal = F(46, 100) if k == 3 else F(425, 1000)
        delta = Q*(Q-4*P*(1-P))
        rhs = 2*P*goal - 2*P + Q
        check(rhs < 0 or delta > rhs**2, name + " quantitative comparison")
        start, end = left[i:i+2]
        check(F(1, 2) < start < end <= 1 and start == F(x, H), name + " endpoints")
        margin = end*(1-end) - F(x*y, U)
        check(margin >= 0, name + " product comparison")
        scale = U if i < 3 else 9*U
        check((margin * scale).denominator == 1, name + " scaling")
        if i >= 2:
            rho = F(667, 1000)
            check(rho > F(2, 3) and rho <= F(u, U)
                  and rho*(2-rho) <= F(v, U), name + " bond comparison")
        print(f"{name} [{start}, {end}] scaled product margin {margin*scale}"
              f" survival margin {Q-4*P*(1-P)}")


def starting_step():
    """Enumerate the arcs used before the first block, including the central gap."""
    a, c = F(63, 100), F(2, 9)
    b = c / a
    check(a < F(5169, 8192) and c == F(2, 3)*(1-F(2, 3)), "initial parameters")
    matrix = []
    for seeds in (1, 2):
        # Lower labels are 0..seeds-1. Upper labels run from -1 to seeds+1.
        # Outward triples give one direct forward arc and a return/forward pair.
        probs = [a, b, a, a, b, a] + ([a, a] if seeds == 2 else [])
        weights = [F(0) for _ in range(4)]
        for bits in product((0, 1), repeat=len(probs)):
            mass = F(1)
            for present, p in zip(bits, probs):
                mass *= p if present else 1-p
            upper = set()
            if bits[0]:
                upper.add(0)
                if bits[1] and bits[2]:
                    upper.add(-1)
            if bits[3]:
                upper.add(seeds)
                if bits[4] and bits[5]:
                    upper.add(seeds+1)
            if any(bits[6:]):
                upper.add(1)
            state = min(len(upper), 3)
            if state == 2 and max(upper)-min(upper) != 1:
                state = 1
            weights[state] += mass
        check(sum(weights) == 1 and weights[0] > 0, "absorption")
        matrix.append(weights)
    check(matrix == [[F(x) for x in row] for row in (
          ("0.1369", "0.3626", "0.3437", "0.1568"),
          ("0.01874161", "0.20066802", "0.32714290", "0.45344747"))], "start table")
    value = [0, F(1, 3), F(409, 1000), F(46, 100)]
    for i, row in enumerate(matrix, 1):
        drift = sum(x*y for x, y in zip(row, value)) - value[i]
        check(drift > 0, "start drift")
        print("three required, state", i, "drift", drift)
    _, stay, two, three = matrix[0]
    drift = stay/3 + (two+three)*F(425, 1000) - F(1, 3)
    check(drift > 0, "two required")
    print("two required, state 1 drift", drift)
    P, Q = F(2, 3), F(8, 9)
    check(Q == P*(2-P) == 4*P*(1-P) and (2*P-Q)/(2*P*P) == F(1, 2), "tail")


def arc_counts(n, parity):
    """All directed graphs on two adjacent levels, observed from all inputs.

    Vertices 0..n-1 are on the lower level, n..2n-1 on the upper.
    Store only the two arc counts and the sets reached, with multiplicities.
    """
    first = lambda t: (t+1)//2 - n//2
    bottom = range(first(parity), first(parity)+n)
    top = range(first(parity+1), first(parity+1)+n)
    edges = [(i, n+j) for i, x in enumerate(bottom) for j, y in enumerate(top)
             if y-x in (0, 1)]
    e = len(edges)
    check(e == 2*n-1, "edges between levels")
    counts = {}
    for graph in range(1 << (2*e)):
        reach = [1 << i for i in range(2*n)]
        for k, (i, j) in enumerate(edges):
            if graph >> k & 1:
                reach[i] |= 1 << j
            if graph >> (k+e) & 1:
                reach[j] |= 1 << i
        for k in range(2*n):
            for i in range(2*n):
                if reach[i] >> k & 1:
                    reach[i] |= reach[k]
        images = [0]
        for i in range(n):
            images += [s | (reach[i] >> n) for s in images]
        key = ((graph % (1 << e)).bit_count(), (graph >> e).bit_count(), tuple(images))
        counts[key] = counts.get(key, 0) + 1
    return counts


def run_law(n, A, a, b, parity):
    """Combine independent prefix lengths, stopping at the next input or boundary."""
    seeds = [i for i in range(n) if A >> i & 1]
    law = {0: F(1)}
    for i in seeds:
        for direction in (1, -1):
            j = i
            prefix = [0]
            while True:
                upper = j + parity - int(direction < 0)
                if not 0 <= upper < n:
                    break
                prefix.append(prefix[-1] | (1 << upper))
                j += direction
                if j in seeds or not 0 <= j < n:
                    break
            tail = [F(1)] + [a*(a*b)**k for k in range(len(prefix)-1)] + [F(0)]
            new = {}
            for mask, weight in law.items():
                for k, reached in enumerate(prefix):
                    out = mask | reached
                    new[out] = new.get(out, F(0)) + weight*(tail[k]-tail[k+1])
            law = new
    return [law.get(mask, F(0)) for mask in range(1 << n)]


def one_level():
    n, d = 3, 8
    e = 2*n-1
    masks = range(1 << n)
    pairs = list(product(range(d+1), repeat=2))
    upsets = [tuple(x for x in masks if u >> x & 1) for u in range(1 << len(masks))
              if all(not (u >> x & 1) or u >> (x | (1 << j)) & 1
                     for x in masks for j in range(n))]
    check(len(upsets) == 20, "increasing events on three sites")
    observed = 0
    for parity in (0, 1):
        counts = arc_counts(n, parity)
        cumulative = {}
        for x, y in pairs:
            freq = [[0 for B in masks] for A in masks]
            for (i, j, images), count in counts.items():
                mass = count*x**i*(d-x)**(e-i)*y**j*(d-y)**(e-j)
                for A, B in enumerate(images):
                    freq[A][B] += mass
            for A in masks:
                check(sum(freq[A]) == d**(2*e), "total mass")
                check([F(v, d**(2*e)) for v in freq[A]] ==
                      run_law(n, A, F(x, d), F(y, d), parity), "independent runs")
            cumulative[x, y] = [sum(freq[A][B] for B in event)
                                for A in masks for event in upsets]
        for (x, y), (u, v) in product(pairs, repeat=2):
            ordered = all(i <= j for i, j in zip(cumulative[x, y], cumulative[u, v]))
            tail_order = all(x*(x*y)**k <= u*(u*v)**k for k in range(n))
            check(ordered == tail_order, "stochastic comparison")
            observed += 1
    print(f"width {n}, {2*len(pairs)*len(masks)} exact laws,"
          f" {observed} comparisons with all {len(upsets)} increasing events")


if __name__ == "__main__":
    certificates()
    starting_step()
    one_level()
