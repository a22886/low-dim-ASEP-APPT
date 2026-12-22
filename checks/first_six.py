"""Section 8. Last three state eigenvalues equal."""
from moments import bounds, dom, S, N
from itertools import combinations


def proof(G, f):
    a = [(j, f[j - 1]) for j in G]
    if 4 in G or G[-1] > 4:
        a = [(j, v) for j, v in a if j != 4] + [(4, max((v for j, v in a if j >= 4)))]
        a.sort()
    if 1 in G and f[0] * 1000 >= 395 * S:
        z = 3 * f[0] - (22 * (S - 2 * f[0]) ** 2 + 10 * S - 1) // (10 * S) - S
        aa = dict(a)
        for i in [4, 6]:
            aa[i] = max(aa.get(i, 0), z)
        a = sorted(aa.items())
    H = [(0, 0)]
    for i, z in a + [(9, -S)]:
        while len(H) > 1:
            j, w = H[-1]
            k, v = H[-2]
            if (w - v) * (i - j) > (z - w) * (j - k):
                break
            H.pop()
        H.append((i, z))
    T, F = (0, 0)
    for (j, u), (i, v) in zip(H, H[1:]):
        d = i - j
        r = (v - u) ** 2
        if 2 * abs(v - u) > d * S:
            return False
        T += r // d
        F += r * (7 * d * d * S * S - 4 * r) // (4 * d ** 3)
    return T > 74 * S ** 2 // 100 and F > 1195 * S ** 4 // 1000


def run(G, two=False):
    dominated = dom(G)
    todo = [(0, 0, 0, N)]
    steps = 0
    minh = N
    while todo:
        a, b, c, h = todo.pop()
        oldb = b
        A = a + h
        B = b + h
        C = c + h
        steps += 1
        minh = min(minh, h)
        if A < b or 100 * (A * A + B * B) < 66 * N * N:
            continue
        a = max(a, b)
        B = min(B, A)
        if not two:
            if A * (A + B) < N * N and (G[-1] != 6 or B * N < a * a):
                continue
        else:
            if B * N < a * a or C * C < N * N // 2:
                continue
            b = max(b, a * a // N)
            e = max(0, 2 * a * c // N - B)
            E = min(C, (C * C + N - 1) // N, (2 * A * C + N - 1) // N - b)
            if e > E or C * (C + E) < N * N:
                continue
        lo, hi = bounds(a, A, b, B)
        if dominated(hi):
            continue
        if two:
            l2, h2 = bounds(c, C, e, E)
            if dominated(h2):
                continue
            lo = tuple(map(min, lo, l2))
        if G[0] == 1 and lo[0] >= S // 2:
            continue
        if proof(G, lo):
            continue
        if h <= 1:
            raise ArithmeticError((G, two, a, b, c, h))
        i = h // 2
        # Restore the original box before bisection.
        a = A - h
        c = C - h
        b = oldb
        for aa in (a, a + i):
            for bb in (b, b + i):
                for cc in (c, c + i) if two else (0,):
                    todo.append((aa, bb, cc, i))
    return (steps, N // minh)
PROFILES = [(two, G) for two in (False, True) for length in range(1,
    6 if two else 4) for G in combinations(range(1, 7), length) if (not two or G[-1] == 6) and G not in ((2,),
    (1, 2), (5,))]
if __name__ == '__main__':
    total = depth = 0
    for two, G in PROFILES:
        boxes, den = run(G, two)
        total += boxes
        depth = max(depth, den)
    print('PASS', len(PROFILES), total, depth)
