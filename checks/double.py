"""Two active kernels. The centred comparison is shared with single.py."""
from moments import quartic, exclusion, topbound

from moments import S, d, u, sq, qu, up, rt, updiv, bounds, N, dom, moments
from itertools import combinations


def tilted(lo, hi, st):
    m, s, j = st
    X = S + hi[7]
    x = S + lo[7]
    if x <= 0 or X >= S:
        return False
    e = (S - X) * S // X
    E = updiv(S - x, x)
    if e <= 0:
        return False
    for a, b, h, d0, k in [(90, 210, 1150, 160, 2400), (100, 300, 1160, 180, 2240),
        (150, 375, 1144, 221, 2150), (210, 375, 1300, 190, 2080)]:
        if e * 1000 >= a * S and E * 1000 <= b * S and (1000 * m >= h * s) and (1000 * j >= d0 * s) and (1000 * (m + j * S // E) >= k * s):
            return True
    if E * 1000 <= 375 * S and (1000 * m >= 1202 * s):
        k = max(222 * S // 100, up(updiv(2*S,3*e)))
        if m + j * S // E >= u(k, s):
            return True
    return False


def state(G, z):
    # coords V,q,C,B.  The integer S represents the number one.
    a, A, b, B, c, C, l, L = z
    v = a * S * S // (S * S + 2 * a * B)
    V = updiv(A * S, S * S + 2 * A * b)
    C = min(C, updiv(2 * A * (S - b), S * S + a * v))
    if C < c:
        return None
    x = max(0, S - u(C, V))
    X = S - d(c, v)
    k = 2 * d(v, a)
    K = 2 * u(V, A)
    z0 = d(d(a, b), x)
    z1 = u(u(A, B), X)
    l = max(l, S + 2 * d(a, b))
    L = min(L, S + 2 * A)
    for _ in range(4):
        if l > L:
            return None
        nl = max(3 * d(l, v), 4 * d(l, v) - C)
        nh = 4 * u(L, V) - c
        if nh <= 0:
            return None
        h = 2 * d(b, x) * S // nh
        H = min(S, updiv(2 * u(B, X), nl))
        if h > H:
            return None
        w = max(sq(v), d(k, S + h) // 2)
        W = min(V, (u(K, S + H) + 1) // 2)
        y = max(0, d(k, S - H) // 2, d(v, 2 * a - S))
        Y = min(qu(A), (u(K, S - h) + 1) // 2)
        if w > W or y > Y:
            return None
        # t,T bound Z=2BvVh=Vqu(1+C/(4Bv-C)) in Section 10.
        t = max(2 * d(l, d(v, d(a, h))), d(z0, S + c * S // nh))
        T = min(2 * u(L, u(V, u(A, H))), u(z1, S + updiv(C, nl)))
        if t > T:
            return None
        el = 2 * d(a, b) + d(c, d(a, h))
        eh = 2 * u(A, B) + u(C, u(A, H))
        al = max(0, 2 * a - u(C, Y), 2 * d(S + el, v) - u(C, W))
        ah = min(2 * S, 2 * A - d(c, y), 2 * u(S + eh, V) - d(c, w))
        if al > ah:
            return None
        if 2 not in G and 3 not in G or (2 not in G and 4 not in G):
            # Xgap=0 or C, (1-2vV)B=u-Xgap+Z
            n, j = (0, 0) if 3 not in G else (c, C)
            zmin = x - j + t
            zmax = X - n + T
            if K < S:
                l = max(l, zmin * S // (S - k))
                L = min(L, updiv(zmax, S - K))
            if k > S:
                l = max(l, -zmax * S // (K - S))
                L = min(L, updiv(-zmin, k - S))
        if 5 not in G and (4 not in G or 3 not in G):
            # B=1+H+(0 if 4 not in G else C)
            l = max(l, S + el + (0 if 4 not in G else c))
            L = min(L, S + eh + (0 if 4 not in G else C))
        if 2 not in G and 5 not in G:
            # Q=C
            l = max(l, (d(c, S + a) + t) * S // K)
            L = min(L, updiv(u(C, S + A) + T, k))
        if 1 not in G and 7 not in G:
            l = max(l, (al + d(c, v) - T) * S // K)
        L = min(L, updiv(ah + u(C, V) - t, k))
        if l > L:
            return None
        # J=lambda2-1=Q+H, Q=lambda2-lambda6
        Q0 = max(c, 2 * d(l, y) - u(C, A), d(l, k) - T - u(C, A))
        Q1 = min(ah - el, 2 * u(L, Y) - d(c, a), u(L, K) - t - d(c, a))
        J0 = max(l - S, el + Q0, 2 * d(l, w) - u(C, V), d(l, k) + t - u(C, V))
        J1 = min(ah, eh + Q1, 2 * u(L, W) - d(c, v), u(L, K) + T - d(c, v))
        if 1 not in G and 7 not in G:
            J0 = max(J0, al)
            J1 = min(J1, ah)
        if Q0 > Q1 or J0 > J1:
            return None
        dl = max(sq(a), (d(al, a) + d(Q0, y)) // 2, (d(al, v) + d(J0, w)) // 2)
        dh = min(S, (u(ah, A) + u(Q1, Y) + 1) // 2, (u(ah, V) + u(J1, W) + 1) // 2)
        if 8 not in G:
            r = max(dl, S+J0-ah)
            R = min(dh,S+J1-al) if 1 not in G else dh
        elif 7 in G:
            r = max(dl, S+J0-ah)
            R = min(S,4*dh,S+J1-al)
        else:
            r=R=S
        if r > R or dl > dh or 4 * dh <= r:
            return None
        if 2 not in G:
            K0, K1 = (S + J0, S + J1)
        elif 3 not in G:
            K0, K1 = (l, L)
        elif 4 not in G:
            K0, K1 = (l + c, L + C)
        else:
            K0, K1 = (S + el + c, S + eh + C)
        O0, O1 = (K0 - C, K1 - c)
        if 4 not in G:
            O0, O1 = (l, L)
        if 5 not in G:
            O0, O1 = (S + el, S + eh)
        p = [[r + al, R + ah], [S + J0, S + J1], [K0, K1],
            [l, L], [O0, O1], [S + el, S + eh], [S, S], [r, R]]
        for i in range(6, -1, -1):
            p[i][0] = max(p[i][0], p[i + 1][0])
            if i + 1 not in G:
                p[i + 1][1] = min(p[i + 1][1], p[i][1])
        for i in range(1, 8):
            p[i][1] = min(p[i][1], p[i - 1][1])
            if i not in G:
                p[i][0] = max(p[i][0], p[i - 1][0])
        if any((m > n for m, n in p)):
            return None
        l, L = p[3]
    m = sum((a for a, A in p)) // 8
    var = sum(((p[i][1] - p[j][0]) ** 2 for i in range(8) for j in range(i + 1,
        8) if any((k in G for k in range(i + 1, j + 1)))))
    return (v, V, w, W, a, A, y, Y, m, up((var + 8 * S - 1) // (8 * S)), dl, l, L)


def support(tuples):
    H = [(0, 0)]
    for i, z in tuples:
        while len(H) > 1:
            j, w = H[-1]
            k, v = H[-2]
            if (w - v) * (i - j) > (z - w) * (j - k):
                break
            H.pop()
        H.append((i, z))
    Y = Q = 0
    for (j, w), (i, z) in zip(H, H[1:]):
        r = (w - z) ** 2
        k = i - j
        if 4 * r > k * k * S * S:
            return None
        Y += r // (S * k)
        Q += (r * r + (S * k) ** 3 - 1) // (S * k) ** 3
    return (Y, Q)


def caps(G, lo, hi):
    if 1 in G and lo[0] >= S // 2 or (3 in G and lo[2] >= 95 * S // 100):
        return True
    b = [None] + [lo[k - 1] if k in G else None for k in range(1, 8)]
    b[4] = max(b[4] or 0, b[5] or 0, b[6])
    if 1 in G and lo[0] * 1000 >= 395 * S:
        z = 3 * lo[0] - (22 * (S - 2 * lo[0]) ** 2 + 10 * S - 1) // (10 * S) - S
        for i in [4, 6]:
            b[i] = max(b[i] or 0, z)
    tb = support([(i, z) for i, z in enumerate(b) if i and z != None])
    if not tb:
        return False
    t0, Q0 = tb
    U = S + lo[6]
    A = S + hi[6]
    if U <= 0:
        return False
    # Top split after (42). The seventh ordinate is bounded below by U-1.
    V = max(0, S + hi[7] - U // 2)
    t = t0 + sq(U) // 2 - max(0, u(S - U, A - U))
    if t < 64 * S // 100:
        return False
    Q = Q0 + 2 * quartic((A + 1) // 2) + A - U

    def solve(l, h, depth):
        m = U // 2 + l
        M = min(S + hi[7], (A + 1) // 2 + h)
        if m > M:
            return True
        t1 = t + 2 * sq(l)
        if t1 > S:
            return True
        K, z = topbound(t1, m, M)
        Q2 = Q + 3 * u(qu(A), qu(l)) + 2 * quartic(l) + 4
        C = max(3 * S // 2, (3 * qu(A) + 1) // 2 + qu(h) + qu(l))
        if exclusion(t1, S, Q2, C, K, z, M, 2):
            return True
        if depth == 0:
            return False
        return solve(l, (l + h) // 2, depth - 1) and solve((l + h) // 2, h, depth - 1)
    return solve(0, V, 3)


def run(G, limit=500000):
    f = dom(G)

    def trybox(data):
        a, A, b, B, x, X, y, Y, m, st, j, _, _ = data

        def bound(a, A, b, B):
            return bounds(a * N // S, (A * N + S - 1) // S, b * N // S, (B * N + S - 1) // S)
        L, H = bound(a, A, b, B)
        l, h = bound(x, X, y, Y)
        if f(H) or f(h):
            return True
        todo = [(0, S, 0)]
        while todo:
            g, r, z = todo.pop()
            lo = tuple((min(e + (p - e) * g // S, e + (p - e) * r // S) for e, p in zip(L, l)))
            hi = tuple((max(e + ((p - e) * g + S - 1) // S, e + ((p - e) * r + S - 1) // S) for e,
                p in zip(H, h)))
            if 8 in G:
                if tilted(lo, hi, (m, st, j)) or moments(G, lo, hi, S+hi[7]):
                    continue
            elif caps(G,lo,hi):
                continue
            if z >= 4:
                return False
            mid = (g + r) // 2
            todo.extend([(g, mid, z + 1), (mid, r, z + 1)])
        return True
    stack = [([S // 4, S, 0, S, 0, S * int(3 in G or 4 in G), S, 3 * S], 0)]
    c = q = 0
    while stack:
        z, k = stack.pop()
        c += 1
        q = max(k, q)
        state0 = state(G, z)
        if state0 is None or trybox(state0):
            continue
        z[-2:] = state0[-2:]
        i = max((0, 2, 4, 6), key=lambda j: (z[j + 1] - z[j]) * (9, 0, 4, 0, 2, 0, 1)[j])
        m = (z[i] + z[i + 1]) // 2
        if c >= limit or k >= 50 or m == z[i]:
            print(state0, flush=True)
            raise ArithmeticError(G, c, z)
        for j in (i, i + 1):
            stack.append((z[:j] + [m] + z[j + 1:], k + 1))
    print('PASS', G, c, q, flush=True)
    return c
PROFILES = [J + end for end in ((6,7),(6,8),(6,7,8))
            for i in range(6-len(end))
            for J in combinations(range(2 if len(end)==3 else 1,6),i)]
if __name__ == '__main__':
    import sys
    selected = [tuple(map(int, item)) for item in sys.argv[1:]] or PROFILES
    if not all((G in PROFILES for G in selected)):
        raise ValueError(selected)
    print('PASS', len(selected), 'profiles', sum((run(G) for G in selected)), 'boxes')
