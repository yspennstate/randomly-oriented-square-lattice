"""Exact-rational check of block.exe on small blocks, written from the definitions in Z^2 coordinates.

Usage: python brute.py lattice A B N T w s K G K2   (the arguments of block.exe, which must sit beside this file)
Compares every value V_0(input) with the exact one: computed <= exact <= computed + 1e-6.
"""
import itertools
import os
import subprocess
import sys
from fractions import Fraction

mode, p1, p2 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
N, T, w, s, K, G, K2 = map(int, sys.argv[4:11])
D = N // 2
e = int(sys.argv[11]) if len(sys.argv) > 11 else 0
here = os.path.dirname(os.path.abspath(__file__))


def o(t):
    """first label of the window at level t"""
    if mode == "lattice":
        return (t + 1) // 2 - D
    return -(t // 2) - D


def lattice_step(t):
    """P(next set = B | set = A), by enumerating every arc between levels t and t+1"""
    a, b = Fraction(p1, 32768), Fraction(p2, 32768)
    low = [(x, t - x) for x in range(o(t), o(t) + N)]
    up = [(x, t + 1 - x) for x in range(o(t + 1), o(t + 1) + N)]
    edges = [(u, v) for u in low for v in up if (v[0] - u[0], v[1] - u[1]) in ((1, 0), (0, 1))]
    res = {}
    for A in range(1 << N):
        cnt = {}
        for f in range(1 << len(edges)):
            for g in range(1 << len(edges)):
                seen = {low[i] for i in range(N) if A >> i & 1}
                grow = True
                while grow:
                    grow = False
                    for k, (u, v) in enumerate(edges):
                        if f >> k & 1 and u in seen and v not in seen:
                            seen.add(v)
                            grow = True
                        if g >> k & 1 and v in seen and u not in seen:
                            seen.add(u)
                            grow = True
                B = sum(1 << j for j in range(N) if up[j] in seen)
                key = (B, bin(f).count("1"), bin(g).count("1"))
                cnt[key] = cnt.get(key, 0) + 1
        n = len(edges)
        law = {}
        for (B, i, j), c in cnt.items():
            law[B] = law.get(B, 0) + c * a ** i * (1 - a) ** (n - i) * b ** j * (1 - b) ** (n - j)
        res[A] = law
    return res


def chain_step(t):
    P, Q = Fraction(p1, 1 << 30), Fraction(p2, 1 << 30)
    res = {}
    for A in range(1 << N):
        occ = {o(t) + i for i in range(N) if A >> i & 1}
        # symmetric coordinate: site x at time t+1 has parents x and x+1
        pr = [[0, P, Q][(x in occ) + (x + 1 in occ)] for x in range(o(t + 1), o(t + 1) + N)]
        law = {}
        for B in range(1 << N):
            z = Fraction(1)
            for j in range(N):
                z *= pr[j] if B >> j & 1 else 1 - pr[j]
            if z:
                law[B] = z
        res[A] = law
    return res


def admissible(places):
    """places: distances from the centre, 1 = nearest"""
    if not places or min(places) > s:
        return False
    return len(places) >= K2 or (len(places) >= K and max(places) - min(places) >= G)


def good_final(A):
    """both children get an admissible input"""
    if mode == "lattice":
        cur = {(x, T - x) for x in range(o(T), o(T) + N) if A >> (x - o(T)) & 1}
        for (tx, ty), side in [((T // 2 + D, T // 2 - D), -1), ((T // 2 - D, T // 2 + D), 1)]:
            xs = range(-w - e, -e) if side < 0 else range(e, e + w)
            if not admissible([-x - e if side < 0 else x - e + 1 for x in xs if (tx + x, ty - x) in cur]):
                return False
        return True
    cur = {o(T) + i for i in range(N) if A >> i & 1}
    for shift, side in ((-T // 2 + D, -1), (-T // 2 - D, 1)):
        xs = range(-w - e, -e) if side < 0 else range(e, e + w)
        if not admissible([-x - e if side < 0 else x - e + 1 for x in xs if x + shift in cur]):
            return False
    return True


steps = [lattice_step, chain_step][mode == "chain"]
cache = {}
V = [Fraction(int(good_final(A))) for A in range(1 << N)]
for t in range(T - 1, -1, -1):
    par = t % 2
    if par not in cache:
        cache[par] = steps(par)
    V = [sum(pr * V[B] for B, pr in cache[par][A].items()) for A in range(1 << N)]

dump = os.path.join(here, "dump_test.txt")
subprocess.run([os.path.join(here, "block.exe"), mode, str(p1), str(p2), str(N), str(T), str(w), str(s), str(K), str(G), str(K2), "dump", dump, "e=%d" % e],
               check=True, capture_output=True)
got = [Fraction(int(x), 1 << 30) for x in open(dump).read().split()]
assert len(got) == len(V)
low = min(e - g for g, e in zip(got, V))
high = max(e - g for g, e in zip(got, V))
print(mode, p1, p2, N, T, w, s, K, G, K2, "min(exact-computed)=%.3g max=%.3g" % (float(low), float(high)),
      "max exact value %.4f" % float(max(V)), "OK" if low >= 0 and high < Fraction(1, 10 ** 6) else "FAIL")
