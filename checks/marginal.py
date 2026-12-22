"""Fourth-moment and squared-residual estimates for groups of equal state levels."""
from moments import S, d, u, sq, qu, updiv


def remainder(U):
    """Each row contains size, comparison range, entry range, state range.
    Alpha is computed from midpoints. Any value would give a valid test.
    """
    numer = den = 0
    for size, m, x, i, I, v, V in U:
        numer += size * (v + V) * (m + x) ** 2 * (2 * S - m - x)
        den += size * (v + V) ** 2 * (m + x) ** 2
    if den == 0:
        return None
    alpha = numer * S // den
    Z = R1 = R2 = t = Q = 0
    if alpha < 0:
        return None

    def sqm(l, h):
        return min(sq(l), sq(h)) if l * h > 0 else 0
    for size, m, x, i, I, v, V in U:
        t += size * sqm(m, x)
        Q += size * qu(max(qu(m), qu(x)))
    if t <= 64 * S // 100:
        return None
    co = 5 * S // 4 + updiv(S + qu(S - t), t)
    for size, m, x, i, I, v, V in U:
        beta, gamma = (S - u(alpha, V), S - d(alpha, v))
        B = max(abs(beta - x), abs(gamma - m))
        p = max(qu(m), qu(x))
        Z += size * u(p, qu(B))
        if size > 1 or m == x == 0:
            for r in (i, I):
                D = qu(r) + 2 * u(r, m if r < 0 else x) + 3 * p
                E = qu(max(abs(r + x - beta), abs(r + m - gamma))) + 2 * max((u(a, a - b) for a in (m, x) for b in (beta, gamma)))
                R1 = max(R1, D + u(E, 3 * S // 2))
                R2 = max(R2, D + u(E, co))
        if size == 4:
            F = max((d(a - b, a - 2 * b) + 1 for a in (beta, gamma) for b in (m, x)))
            R1 = max(R1, 2 * p + u(F, 3 * S // 2))
            R2 = max(R2, 2 * p + u(F, co))
    return (t, Q, Z, R1, R2, co)
