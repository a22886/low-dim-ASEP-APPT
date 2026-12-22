"""Bounds for a block positive matrix after removing the top eigenvalue."""
from math import isqrt
S = 10 ** 8


def d(a, b):
    return a * b // S


def u(a, b):
    return (a * b + S - 1) // S


def rt(a):
    return isqrt(a * S)


def qu(a):
    return u(a, a)


def up(a):
    return rt(a) + 1


def div(a, b):
    return (a * S + b - 1) // b


def bnd(a, A, b, B, s, R, e):
    if s > S - b:
        return -1
    R = min(R, S - b)
    p = a * a * S // (S * S + a * a)
    P = div(u(A, A), S + u(A, A))
    C = S - b
    L = max(0, u(P, S - d(e, s)))
    c = C + div(L, e)
    ag = d(p, S - u(e, R))
    if c < 0:
        return -1
    tt = d(a * S ** 2 // (S * S + a * a), S - u(e, R))
    tau = C + max(u(d(a, a), R), u(u(A, A), R))
    j = min(div(up(u(S - ag, u(c, e))) - tt, e), div(tau, 2 * (a if tau > 0 else A)))
    z = u(A, B)
    T = tau + z
    h = j + (B + 1) // 2
    if h < 0 or T < 0:
        return -1
    J1 = T + 2 * u(A, h)
    J2 = div(c, S - P)
    J3 = div(u(c, S + u(A, A)) + J1, 2 * S + d(a, a))
    J = min(J1, J2, J3)
    # Maximum 2(h^2-U^2) at U<=b/2 if j>=0, else U>=-j.
    H = 2 * (u(j, j + B) if j >= 0 else u(j, j + b))
    # tau^2-z*(1+g²)s-g²(2+g²)s², z≤gb, z>=−tau0
    tau0 = max(0, tau)
    rem = u(T, T) - min(d(z, d(S + d(a, a), s)), d(z, d(S + u(A, A), s)))
    if s > 0:
        rem = max(rem, u(tau0, tau0))
    x = min(abs(s), abs(R)) if s * R >= 0 else 0
    w = d(a, a)
    rem -= d(d(w, 2 * S + w), d(x, x))
    if j < 0:
        H0 = -2 * d(j, j)
        # maxima in the arm trace-product U on [-j,b/2]
        corr = -d(d(w, 2 * S + w), d(x, x))
        rem0 = qu(max(0, tau - 2 * d(A, j))) + max(0, -d(-2 * d(A, j), d(S + u(A, A), s))) + corr
        Z = max(H + rem, H0 + rem0)
    else:
        Z = H + rem
    return u(B, B) + 2 * u(B, J) + Z


def run(g, G, e, k, depth=65):
    todo = [(g, G, 0, 2 * S, -S, S, 0)]
    nn = 0
    deep = 0
    while todo:
        *box, h = todo.pop()
        nn += 1
        deep = max(deep, h)
        z = bnd(*box, e)
        if z <= k:
            continue
        ix = max((0, 2, 4), key=lambda j: (box[j + 1] - box[j]) * (5, 0, 3, 0, 1)[j])
        m = (box[ix] + box[ix + 1]) // 2
        if h >= depth or nn >= 500000 or m == box[ix]:
            return ('fail', z, box, nn)
        for i in [ix, ix + 1]:
            todo.append(box[:i] + [m] + box[i + 1:] + [h + 1])
    return ('pass', nn, deep)
PROFILE = [[380, 210, 4450], [337, 240, 4540], [345, 285, 4200],
    [320, 340, 4200], [340, 300, 4130], [350, 315, 4080], [335, 330, 4140],
    [330, 350, 4100], [300, 360, 4220], [300, 320, 4400], [380, 260, 4330],
    [375, 275, 4280]]
PROF = [[300, 270, 4800], [290, 260, 4800], [270, 270, 4900],
    [265, 250, 4980], [285, 210, 5200], [260, 185, 5900], [248, 205, 5600],
    [250, 260, 5000], [258, 280, 4850], [250, 290, 4800], [260, 240, 5200]]
extra = [(500, 675, 250, 4100), (500, 650, 250, 4000), (475, 620, 250, 3990),
    (500, 600, 250, 3950), (500, 590, 250, 3850), (500, 720, 290, 4150),
    (500, 688, 290, 3950), (500, 665, 270, 3970), (500, 702, 310, 3940),
    (500, 695, 325, 3860)]


def verify_table():
    # Basic rows, the rows for the extra conditional estimates, and ten bounded intervals.
    rows = [(a, 715, e, k) for a, e, k in PROFILE + PROF] + extra
    for a, b, e, k in rows:
        result = run(a * S // 1000, b * S // 1000, e * S // 1000, k * S // 1000)
        if result[0] != 'pass':
            raise ArithmeticError((a, b, e, k, result))
        print(a, b, e, k, result[1], result[2])
    print('PASS', len(rows), 'conditional bounds')
if __name__ == '__main__':
    verify_table()
