"""Section 4. Conditional norm inequalities and Bernstein matrix arithmetic.
The same control conversion and positive-definiteness test are used by prefixes.py.
All coefficients are integers. No package outside the Python standard library is needed.
"""
from functools import lru_cache
from itertools import permutations, product
from math import comb, lcm
from multipliers import rows

N = 64
M = 10**7
L = 5400
NORM_NUMERATOR = 368
IX = range(3)
PAIRS = [(1, 2), (2, 0), (0, 1)]
RADII = [(i, j, 4-i-j) for i in range(5) for j in range(5-i)
         if max(i,j,4-i-j) < 4]


def check(cond, msg):
    if not cond:
        raise ArithmeticError(msg)


# Polynomials in (v,w) with integer coefficients, keyed by the exponent pair.
class Poly(dict):
    def __add__(a, b):
        if isinstance(b, int):
            b = {(0, 0): b}
        r = Poly(a)
        for k, c in b.items():
            val = r.get(k, 0) + c
            if val:
                r[k] = val
            else:
                r.pop(k, None)
        return r

    __radd__ = __add__

    def __neg__(a):
        return Poly((k, -b) for k, b in a.items())

    def __sub__(a, b):
        return a + (-b)

    def __rsub__(a, b):
        return (-a) + b

    def __mul__(a, b):
        if isinstance(b, int):
            return Poly((k, b*c) for k, c in a.items()) if b else Poly()
        r = Poly()
        for (i, j), x in a.items():
            for (k, m), y in b.items():
                t = (i+k, j+m)
                r[t] = r.get(t, 0) + x*y
        return Poly((k, c) for k, c in r.items() if c)

    __rmul__ = __mul__

    def __pow__(a, n):
        check(n == 2, 'power')
        return a*a


ZERO = Poly()
ONE = Poly({(0,0): 1})
S = (ONE, Poly({(1,0): 1}), Poly({(0,1): 1}))


def flip(i):
    return (i % 3)*3 + i//3


def column(i):
    # Columns span the orthogonal complement of (1,v,w) on the diagonal.
    return [(i,ONE)] + ([(0,-S[i//4])] if i % 4 == 0 else [])


def basis():
    # Real symmetric basis elements for H. The only zero-weight imaginary
    # direction needed is the skew pair between 22 and 33.
    groups = {}
    for i in range(1,9):
        for j in range(i,9):
            a,b = divmod(i,3)
            c,d = divmod(j,3)
            wt = tuple((t==a)-(t==b)-(t==c)+(t==d) for t in IX)
            key = max(wt, tuple(-z for z in wt))
            groups.setdefault((key,1), []).append((i,j))
    groups[((0,0,0),-1)] = [(4,8)]
    check(sorted(map(len,groups.values())) == [1,1,1,1,2,2,2,6,6,6,9],
          'unexpected torus multiplicities')
    return groups


def expand(indices, sign):
    # sign=-1 means that the displayed real entries represent i times them.
    C = [[ZERO for _ in range(9)] for _ in range(9)]
    for i,j in indices:
        for a,x in column(i):
            for b,y in column(j):
                C[a][b] = C[a][b] + x*y
                C[b][a] = C[b][a] + sign*x*y
    return C


def perm_sign(p):
    return (-1)**sum(p[i] > p[j] for i in IX for j in IX if i < j)


def determinant_terms():
    # Twice the phase average of (Sx)^* adj(<x|C^Gamma|x>) Sx.
    # A row (a,y) and a column (c,k) of C^Gamma use C[a k, c y].
    rows = []
    for p in permutations(IX):
        u,y,z = p
        for q in permutations(IX):
            v,k,h = q
            f = perm_sign(p)*perm_sign(q)
            for a,b in product(IX, repeat=2):
                idx = (a,b,v)
                for c,d,t in set(permutations(idx)):
                    if u == t:
                        rows.append((3*a+k,3*c+y,3*b+h,3*d+z,
                                     f*S[u]*S[v],idx))
    return rows


TERMS = determinant_terms()


def forms(C, sign):
    # Output 0 is the target, followed by the 69 known nonnegative forms.
    tr = sum(C[i][i] for i in range(9))
    hs = sum(x*x for row in C for x in row)
    out = [(L//100)*NORM_NUMERATOR*tr*tr - L*hs]
    coeffs = {}
    for i,j,k,h,f,idx in TERMS:
        if C[i][j] and C[k][h]:
            idx = tuple(sorted(idx))
            coeffs[idx] = coeffs.get(idx,ZERO) + sign*f*C[i][j]*C[k][h]
    for r in RADII:
        out.append(sum((L*r[i]*r[j]*r[k]*p for (i,j,k),p in coeffs.items()),ZERO))
    linear = []
    for k,(i,j) in enumerate(PAIRS):
        a,b = 3*i+j, 3*j+i
        r = 2*S[i]*S[j]
        d = [(4*i,S[j]),(4*j,-S[i])]
        G = sum(x*y*C[t][u] for t,x in d for u,y in d)
        X = sum(C[a][t]*x for t,x in d)
        Y = sum(C[b][t]*x for t,x in d)
        U,V = C[a][a], C[b][b]
        trK = r*(U+V)+G
        hsK = r*r*(U*U+V*V+2*C[a][b]**2)+G*G+2*r*(X*X+Y*Y)
        twice_lam = r*r*(U-V)**2+2*r*(X-sign*Y)**2
        out.append((187*(L//54))*trK*trK - L*hsK - (9*(L//8))*twice_lam)
        t,u = 3*i+k,3*j+k
        out.append(L*(C[t][t]*C[u][u]-C[t][u]**2))
        linear.extend([(U,V),(G+U+V,)*2,(G+S[i]*S[j]*(U+V),)*2])
    for i in range(9):
        for j in range(i,9):
            out.append(L*linear[i][0]*linear[j][0])
            if i%3 == 0 and j%3 == 0:
                out.append(L*linear[i][0]*linear[j][1])
    check(len(out)==70, 'wrong number of forms')
    return out


def values(indices, sign):
    C = expand(indices, sign)
    # Add the same quadratic evaluated at F C^T F.
    B = [[C[flip(j)][flip(i)] for j in range(9)] for i in range(9)]
    return [x+y for x,y in zip(forms(C,sign), forms(B,sign))]


def coefficients():
    # Polarization. Each list gives coefficients for one upper triangular entry.
    sizes, entries = [], []
    for (_,sign), indices in basis().items():
        n = len(indices)
        sizes.append(n)
        diag = [values([p],sign) for p in indices]
        for i in range(n):
            for j in range(i,n):
                if i == j:
                    polys = [2*x for x in diag[i]]
                else:
                    combi = values([indices[i],indices[j]],sign)
                    polys = [a-b-c for a,b,c in zip(combi,diag[i],diag[j])]
                data = {}
                for h,p in enumerate(polys):
                    for e,t in p.items():
                        check(sum(e)<=8, 'excess degree')
                        data.setdefault(e,[]).append((h,t))
                entries.append(tuple(data.items()))
    return sizes, entries


def load_certificate(rows, lo, hi):
    nc,nv = rows[0]
    cells = rows[1:nc+1]
    check(len(rows)==1+nc+nv, 'length')
    corners = {}
    for i,j,*z in rows[1+nc:]:
        check(len(z)==69 and min(z)>=0, 'negative or missing multiplier')
        corners[i,j] = [M] + [-x for x in z]
    covered = set()
    for a,c,h in cells:
        check(h>0 and 0<=a<=N-h and 0<=c<=N-h, 'bad square')
        covered.update(product(range(a,a+h),range(c,c+h)))
    for i,j in product(range(N),repeat=2):
        if i>=j and 100*((i+1)**2+(j+1)**2)>=lo*N*N and 100*(i*i+j*j)<=hi*N*N:
            check((i,j) in covered, 'uncovered square')
    return cells, corners


def blocks(sizes, entries):
    """Group upper triangles by a common bound on both coordinate degrees."""
    sections = {}
    i = 0
    for m in sizes:
        step = m*(m+1)//2
        data = entries[i:i+step]
        i += step
        n = tuple(max(e[k] for row in data for e,_ in row) for k in (0,1))
        dims,polys = sections.setdefault(n,([],[]))
        dims.append(m)
        polys.extend(data)
    if i != len(entries):
        raise ArithmeticError('invalid block layout')
    return sections


@lru_cache(None)
def axis(N,a,h,r,n):
    """Scaled degree n coefficients of ((a+h*t)/N)^d, times a vertex weight.
    The common omitted denominator is (n+1)*N^n*lcm(binomial(n,j)).
    """
    L = lcm(*(comb(n,j) for j in range(n+1)))
    return [[(k+1 if r else n+1-k)*N**(n-d)*sum(
                comb(d,j)*a**(d-j)*h**j*comb(k,j)*(L//comb(n,j))
                for j in range(min(d,k)+1))
             for k in range(n+1)] for d in range(n+1)]


def controls(N,cell,corners,entries,nx,ny):
    a,c,h = cell
    out = [[0]*len(entries) for _ in range((nx+2)*(ny+2))]
    for r,s in product(range(2),repeat=2):
        row = corners[a+r*h,c+s*h]
        X,Y = axis(N,a,h,r,nx),axis(N,c,h,s,ny)
        terms = {}
        for index, polys in enumerate(entries):
            for degree,coeffs in polys:
                val = sum(row[i]*z for i,z in coeffs)
                if val:
                    terms.setdefault(degree,[]).append((index,val))
        for (i,j), sparse in terms.items():
            for k,xx in enumerate(X[i]):
                for m,yy in enumerate(Y[j]):
                    f = xx*yy
                    if f:
                        dest = out[(ny+2)*(k+r)+m+s]
                        for index,val in sparse:
                            dest[index] += f*val
    return out


def verify_square(cell, nodes, sections):
    """Interpolate one square. Only the complete successful basis is counted."""
    count = 0
    for degree,(sizes,entries) in sections.items():
        for nx,ny in (degree,(8,8)):
            try:
                for row in controls(N,cell,nodes,entries,nx,ny):
                    verify_pd(row,sizes)
            except ArithmeticError:
                if nx == ny == 8:
                    raise
                continue
            count += (nx+2)*(ny+2) * len(sizes)
            break
    return count


def exact_pd(row,sizes):
    # Fraction-free symmetric elimination. The pivots are leading minors.
    off = 0
    for n in sizes:
        A = [[0]*n for _ in range(n)]
        for i in range(n):
            for j in range(i,n):
                A[i][j] = row[off]
                off += 1
        prev = 1
        for i in range(n):
            pivot = A[i][i]
            check(pivot>0, 'nonpositive leading principal minor')
            for j in range(i+1,n):
                for k in range(j,n):
                    q,t = divmod(pivot*A[j][k]-A[i][j]*A[i][k],prev)
                    check(t==0,'inexact division')
                    A[j][k] = q
            prev = pivot
    check(off==len(row), 'wrong coefficient length')


def verify_pd(row,sizes):
    """Integer lower bound for each Schur complement; exact fallback.

    Subtracting m times the identity after rounding each entry down in
    dimension m makes the result smaller in the Loewner order. The exact
    test is used if this sufficient test is inconclusive.
    """
    offset = 0
    for n in sizes:
        if n <= 2:
            if row[offset] <= 0 or (n == 2 and row[offset]*row[offset+2] <= row[offset+1]**2):
                raise ArithmeticError('small block not positive definite')
            offset += n*(n+1)//2
            continue
        end = offset+n*(n+1)//2
        shift = max(0, max(map(int.bit_length,row[offset:end])) - 56)
        A = []
        for i in range(n):
            line = [0]*i+[x >> shift for x in row[offset:offset+n-i]]
            line[i] -= n
            A.append(line)
            offset += n-i
        for i in range(n):
            ai = A[i]
            p = ai[i]
            if p <= 0:
                return exact_pd(row,sizes)
            for j in range(i+1,n):
                aj = A[j]
                q = -ai[j]
                for k in range(j,n):
                    aj[k] += (q*ai[k])//p
                aj[j] -= n-1-i
    check(offset==len(row), 'wrong coefficient length')


def verify(tag):
    global N, NORM_NUMERATOR
    # In hundredths, the two ranges for v^2+w^2 and the target constant.
    lo, hi, NORM_NUMERATOR = {'norm368':(71,200,368), 'norm402':(51,71,402)}[tag]
    N=64
    cells,corners=load_certificate(rows(tag),lo,hi)
    sections=blocks(*coefficients())
    count=sum(verify_square(cell,corners,sections) for cell in cells)
    print(tag,len(cells),'squares',count,'matrices',flush=True)
    return count


if __name__ == '__main__':
    import sys
    for tag in sys.argv[1:] or ('norm368','norm402'):
        verify(tag)
