"""Shared exact inequalities. Sections 7, 9 and 10 of main.tex."""
from math import isqrt
from functools import lru_cache
from conditional import PROFILE, PROF, extra

N = 2 ** 14
S = 10 ** 7


def rt(x):
    return isqrt(x * S)


def up(x):
    return rt(x) + 1


def d(x, y):
    return x * y // S


def u(x, y):
    return (x * y + S - 1) // S


def sq(x):
    return x * x // S


def qu(x):
    return (x * x + S - 1) // S


def updiv(x, y):
    return (x * S + y - 1) // y


@lru_cache(None)
def bounds(a, A, b, B):
    """Outward degree-two Bernstein ratios for the pure prefixes (Section 7)."""
    lo = [S] * 8
    hi = [-S] * 8
    l6 = S
    for v, vv in ((2 * a, 2 * a * a), (a + A, 2 * a * A), (2 * A, 2 * A * A)):
        for w, ww in ((2 * b, 2 * b * b), (b + B, 2 * b * B), (2 * B, 2 * B * B)):
            den = 4 * N * N + 2 * (vv + ww)
            p = 2 * v * N
            q = p + 2 * w * N
            h = v * w
            z = q - 2 * ww
            for i, r in enumerate((p, q, q + h, z + h, z,
                p - 2 * ww, p - 2 * ww - 2 * vv, -2 * ww - 2 * vv, z - 2 * vv)):
                x = S * r // den
                if i == 8:
                    l6 = min(l6, x)
                    hi[5] = max(hi[5], x + 1)
                else:
                    lo[i] = min(lo[i], x)
                    hi[i] = max(hi[i], x + 1)
    lo[5] = max(lo[5], l6)
    return (tuple(lo), tuple(hi))


def table(n):
    return [bounds(i * N // n, i * N // n, j * N // n, j * N // n)[0] for i in range(n + 1) for j in range(i + 1)]
REF = table(16)


def dom(G):
    I = tuple((i - 1 for i in G))
    P = [tuple((q[i] for i in I)) for q in REF]

    def f(hi):
        for q in P:
            for k, i in enumerate(I):
                if q[k] <= hi[i]:
                    break
            else:
                return True
        return False
    return f


def hull(b):
    # Delete a middle point precisely when its incident slopes do not decrease.
    pts = [(0, 0)]
    for i, h in enumerate(b[1:], 1):
        if h is None:
            continue
        while len(pts) > 1:
            j, w = pts[-1]
            k, v = pts[-2]
            if (w - v) * (i - j) > (h - w) * (j - k):
                break
            pts.pop()
        pts.append((i, h))
    xs = []
    for (j, w), (i, h) in zip(pts, pts[1:]):
        for k in range(i - j):
            xs.append(w + k * (h - w) // (i - j))
    return (xs + [-S], pts)


def support(G, lo, hi):
    """Lower barriers followed by their least concave majorant."""
    b = [0] + [lo[k - 1] if k in G else None for k in range(1, 9)] + [-S]
    if max(G) > 4:
        b[4] = max((z for z in b[4:-1] if z is not None))
    if 1 in G and lo[0] >= 395 * S // 1000 and (lo[0] <= S // 2):
        b[6] = max(b[6] or -S, 3 * lo[0] - (22 * qu(S - 2 * lo[0]) + 9) // 10 - S)
    xs, pts = hull(b)
    return (xs, pts)


@lru_cache(65536)
def kcap(P, M, p=0):
    """Conditional norm bound at Schmidt weight in [p,P] and eigenvalue <= M."""
    if P * 171 <= S * 100:
        return 368 * S // 100
    if P * 151 <= S * 100:
        return 402 * S // 100
    if P >= S:
        return None
    K = 462 * S // 100
    if P * 100 > 83 * S:
        K = max(K, 2 * S + (updiv(P, S - P) + updiv(S - P, P) + 1) // 2)
    for a, b, e, k in LIMITS:
        if (M * (1000 + e) <= 1000 * S and (10**6 + a*a) * P <= 10**6 * S
                and (b is None or (10**6 + b*b) * p >= 10**6 * S)):
            K = min(K, k * S // 1000)
    return K


LIMITS = [(v, None, e, k) for v, e, k in PROFILE + PROF] + extra


def product(p, m):
    if 2 * p <= S:
        return max(0, d(m, p) - u(S - m, S - p))
    f = max(up(u(p, S - p)), (S + 2) // 3)
    return max(0, d(m, p) - u(S - m, u(S - p, updiv(f, S - f))))


def inv(y, p):
    if 2 * p <= S:
        return S
    f = max(up(u(p, S - p)), (S + 2) // 3)
    return min(S, updiv(y * (S - f) + f * (S - p), p * (S - f) + f * (S - p)))


def gram(k, z, T):
    f = max(0, k - (T + 2) // 3)
    e = max(0, sq(z) - (T + 8) // 9)
    if 4 * f < 3 * e:
        return 9 * sq(e) // 8
    return sq(f) + 9 * sq(max(0, e - (2 * f + 2) // 3)) // 4


def quartic(z):
    return qu(qu(z))


@lru_cache(65536)
def topbound(t, m, M):
    """Lower bounds for a marginal eigenvalue and a product expectation (Section 5)."""
    if M >= S or m < 0:
        return (0, 0)
    k = (t - qu(M)) * S // qu(S - m)
    # A failed threshold excludes the entire interval from 1/3 to that point.
    # Binary search merely selects which sufficient tests to try.
    x, hi = S // 3, S
    for _ in range(11):
        y = (x + hi) // 2
        if k > kcap(y, M):
            x = y
        else:
            hi = y
    z = product(x, m)
    return max(sq(z), d(sq(m), x)), z


def rank_five(l, r, P, n):
    """Use the five-term prefix of the six-rank certificate, even with gap 8."""
    if not n or 13 * l < 10 * S or 100 * P > 82 * S:
        return False
    # For p<=P, F5 <= min(.5851, .54 + (1/(4*.54)+1/(4*1.54)-.54)*P).
    slope = 25 * 77 * 25 + 25 * 27 * 25 - 27 * 27 * 77
    m = min(5851 * S // 10000, 54 * S // 100 + (slope * P + 27*77*50 - 1) // (27*77*50))
    return all(3 * 4965 * S * n > (13*z - 10*S)*4965*m + 13*(S-z)*2894*S
               for z in (l, r))


@lru_cache(4096)
def gm(p):
    if p <= S // 2:
        return 8 * S
    g = updiv(S - p, p)
    if g >= S:
        return 8 * S
    return max(14 * S // 10, S + updiv(g, S - g) + g // 2 + 1)


@lru_cache(120000)
def minY(k, n, m, M, p, P):
    """Necessary squared deviation from Section 7. The rational choices of a exceed one."""
    if m < S // 2:
        return 0
    q = rt(min(d(p, S - p), d(P, S - P)))
    cmin = 0 if p < S // 2 or P == S or m <= M else max(0, (m - M) * S // (2 * (S - p)) - m + S // 2)
    cmax = S - m
    if p > S // 2:
        f = max(up(u(p, S - p)), (S + 2) // 3)
        cmax = min(cmax, updiv((S - m) * S, 2 * (S - f) * S))
    if cmin > cmax:
        return S

    def calc(c):
        h = sq(2 * d(q, c + m - S // 2))
        a = 2 * n + c
        ans = 0
        for t in [1001, 1010, 1040, 1100, 1200, 1350, 1550,
            1850, 2200, 2800, 3700, 5500, 8000, 13000, 24000]:
            val = h * 1000 // t - updiv(k * qu(a) * 1000,
                2 * ((t - 1000) * k + 2000) * S) - updiv(qu(c) * 1000,
                2 * (t - 1000) * S)
            ans = max(ans, val)
        return ans
    return min(calc(cmin), calc(cmax))


# Upper bounds on mu outside the open exclusions of Section 4, ordered by p.
ALL = [(770, 100, 125), (803, 100, 121), (856, 100, 117),
       (878, 200, 223), (1000, 1, 1)]


def exclusion(t, T, Q, C, k0, y, M, deep=8, *,
              zeta=None, n5=0, spread=None):
    """Universal affine test from Section 7.

    Input: t <= purity <= T, fourth moment <= Q + C*(purity-t).
    y bounds the maximum product expectation below. M bounds it above.
    k0 bounds a largest squared marginal eigenvalue below.
    """
    if t > T:
        return True
    if M < y:
        return True

    def test(l, r, p, P, depth):
        if r < l or rank_five(l, r, P, n5):
            return True
        B = T
        if l:
            cap = kcap(P, r, p)
            if cap is not None:
                B = min(B, max(qu(z) + u(cap, qu(S-z)) for z in (l, r)))
        if B < t:
            return True
        a0, a1 = sq(l), qu(r)
        a = max(S//2, a1)
        v = max(y, product(p, l))
        if v > M:
            return True
        w = max(k0, d(a0, p), sq(v))
        H = gram(w, v, B)

        def basic(x):
            return sq(x)//9 - 2*qu(S-x) - Q - u(C, x-t)

        if all(basic(x) + H + 2*d(a, x-a) > 0 for x in (t, B)):
            return True

        if zeta:
            b, q, Z, c1, c2, coeff = zeta
            if B < b:
                return True
            if all(sq(x)//9 - (7*qu(S-x)+5)//6 - q - u(3*S//2, Z)
                   - u(c1, x-b) + 2*d(a, x-a) + H > 0 for x in (b, B)):
                return True
            # For the second bound w holds on both parties. Section 3 also retains
            # half the norm of X - Y/t before completing the last square.
            corr = d(b, sq(max(0, w-(B+2)//3))) // 2
            if all(sq(x)//9 - (8*qu(S-x)+8)//9 - q - u(coeff, Z-sq(S-x)//9)
                   - u(c2, x-b) + 2*d(a, x-a) + corr > 0 for x in (b, B)):
                return True

        if spread:
            k, n, t0, y1 = spread
            other = min(a1, max(S//4, qu(12071068-l)))
            if l:
                disc = 7 * (8*(B-a0) - sq(S-r))
                if disc < 0:
                    return True
                other = min(other, qu((S-l+up(disc)+7)//8))

            def refined(low):
                weight = w
                if l:
                    loss = u(gm(p), qu(S-l))
                    weight = max(w, d(a0, p) + max(0, low-a1-loss)//2)
                gain = gram(weight, v, B)
                ends = (low, B)
                if all(basic(x) + gain + 2*d(a, x-a) > 0 for x in ends):
                    return True
                if all(basic(x) + gain + d(x, x-a1) > 0 for x in ends):
                    return True
                tail = d(max(0, low-a1), max(0, low-a1-other))
                return all(basic(x) + gain + tail + 2*min(d(a0, x-a0), d(a1, x-a1)) > 0
                           for x in ends)

            if refined(t):
                return True
            if l:
                needed = minY(k, n, l, M, p, P) if k >= 2 else 0
                if needed > y1 or t0 + needed > B:
                    return True
                if t0 + needed > t and refined(t0 + needed):
                    return True

        if depth == 0:
            return False
        if r-l > (P-p)//(3 if spread else 4):
            mid = (l+r)//2
            return test(l, mid, p, P, depth-1) and test(mid, r, p, P, depth-1)
        mid = (p+P)//2
        return (test(l, r, p, mid, depth-1) and
                test(l, min(r, inv(M, mid)), mid, P, depth-1))

    cut = 56*S//100 if spread else 70*S//100
    if not test(0, cut, 0, S, 0):
        return False
    p = S//3
    for P, num, den in ALL:
        r = min(updiv(num, den), inv(M, p))
        if not test(cut, r, p, P*S//1000, deep):
            return False
        p = P*S//1000
    return True


def moments(G, lo, hi, M, zeta=None):
    """One hull estimate for all inputs with the eighth height prescribed."""
    if M >= S:
        return False
    xs, pts = support(G, lo, hi)
    if any(x > y for x, y in zip(xs[1:9], hi)):
        return True
    if xs[1] >= S//2 or xs[3] >= 95*S//100:
        return True
    t = Q = 0
    slopes = []
    for (j, y), (i, x) in zip(pts, pts[1:]):
        k = i-j
        z = (y-x)**2
        if j < 8 and 4*z > (k*S)**2:
            return False
        t += z//(S*k)
        Q += (z*z + (S*k)**3 - 1)//(S*k)**3
        slopes.extend([(y-x, k)]*k)
    if t <= 64*S//100:
        return False
    # Exact endpoint remainder for 1.5*s^2-s^4 on the top entry.
    (a, k), (b, l) = slopes[7:]
    T = S*k*l
    A, B, P = a*l, b*k, M*k*l
    if B > P:
        return True
    num = (P-B)*((P+B)*(2*P*P + 2*B*B - 3*T*T) + 6*A*T*T - 8*A**3)
    R = max(0, (S*num + 2*T**4 - 1)//(2*T**4))
    m = max(S + lo[7], b//l)
    K, Z = topbound(t, m, M)
    depth = 16 if 1000*(M-m) <= S else 9 if 100*(M-m) <= S else 3
    return exclusion(t, S, Q+R, 3*S//2, K, Z, M, depth,
                     zeta=zeta, n5=lo[4] if 5 in G else 0)
