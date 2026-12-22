"""Section 4. Simultaneous prefix certificates for every projection rank in a row.

Run from the proof folder with python -B checks/prefixes.py six
or supply one row name and one or more ranks. All arithmetic is integral.
"""
import bernstein as vr
from bernstein import ZERO, S, IX, flip, check, product
from multipliers import rows
from math import lcm, prod

# Grid denominator, ranks, p interval in thousandths, endpoint r,
# optional starting point r0 for block-positivity constraints, comparison type.
ALL = tuple(range(1,9))
REGIONS = {
    'six':     (64, tuple(range(1,7)), 333,820, (3,10), None, 'fixed'),
    'eight':   (64, ALL, 700,750, (1,5), None, 'pure'),
    'strip':   (64, ALL, 750,770, (1,5), None, 'pure'),
    'adaptive':(64, ALL, 333,700, (1,4), None, 'weighted'),
    'outer':   (64, ALL, 700,770, (1,4), (1,5), 'weighted'),
    'ext1':   (128, ALL, 770,856, (17,100), (115,1000), 'weighted'),
    'ext2':   (128, ALL, 770,878, (115,1000), (0,1), 'weighted'),
    'ext3':   (128, ALL, 770,803, (21,100), (17,100), 'weighted'),
}

def configure(tag):
    global N, RANKS, PL, PU, M, B, M0, B0, L, KIND, EXTENSION
    N,RANKS,PL,PU,(B,M),lower,KIND=REGIONS[tag]
    EXTENSION=lower is not None
    B0,M0=lower or (0,1)
    L=lcm(vr.L,81,9*M,8*M0**2)
    check(B*M0>=B0*M and B>0,'coefficient order')
    vr.N=N

def needed(i,j):
    return (i>=j and PU*((i+1)**2+(j+1)**2)>=(1000-PU)*N*N
            and PL*(i*i+j*j)<=(1000-PL)*N*N)

V = range(9)
NORM = sum(x*x for x in S)
# Q is the unnormalized partial transpose of the rank-one projector.
Q = [[S[i//3]*S[i%3] if j == flip(i) else ZERO for j in V] for i in V]


def groups():
    g = {}
    for kind in (0,1):
        for i in range(1-kind,9):
            for j in range(i,9):
                if kind and i==j==8:
                    continue
                a,b = divmod(i,3)
                c,d = divmod(j,3)
                wt = tuple((k==a)-(k==b)-(k==c)+(k==d) for k in IX)
                if (i,j)>tuple(sorted((flip(i),flip(j)))):
                    continue
                for neg in range(1+int(not any(wt) and i!=j)):
                    for par in (1,-1):
                        sg = 1-2*neg
                        if (i,j)==(flip(i),flip(j)) and par*sg<0:
                            continue
                        if (i,j)==(flip(j),flip(i)) and par<0:
                            continue
                        key = (max(wt,tuple(-u for u in wt)),sg,par)
                        g.setdefault(key,[]).append((kind,i,j))
    check(sum(len(data)*(1+int(any(key[0]))) for key,data in g.items())==144,
          'incorrect dimension')
    return g


def pt(A):
    return [[A[i-i%3+j%3][j-j%3+i%3] for j in V] for i in V]


def expand(data, sg, par):
    C = [[ZERO for _ in V] for _ in V]
    P = [[ZERO for _ in V] for _ in V]
    for kind,i,j in data:
        if not kind:
            for a,x in vr.column(i):
                for b,y in vr.column(j):
                    C[a][b] = C[a][b] + x*y
                    if i!=j:
                        C[b][a] = C[b][a] + sg*x*y
        else:
            P[i][j] = P[i][j]+1
            if i==j:
                P[8][8] = P[8][8]-1
            else:
                P[j][i] = P[j][i]+sg
    def parity(A):
        return [[A[i][j]+par*A[flip(j)][flip(i)] for j in V] for i in V]
    C = parity(C)
    P = pt(parity(P))
    t = sum(C[i][i] for i in V)
    Y = [[9*P[i][j]+(K*t if i==j else ZERO) for j in V] for i in V]
    return C,Y,t


def values(data,sg,par):
    C,Y,t=expand(data,sg,par)
    # First 18 nonnegative forms from the hyperplane certificate.
    F=vr.forms(C,sg)
    out=[(L//vr.L)*x for x in F[1:19]]
    def entry(i,j):
        return (L//81)*(sg*sum(Y[i][k]*Y[k][j] for k in V)-9*t*Y[i][j])
    for i in V:
        if i<=flip(i):
            out.append(entry(i,i))
    for k,i,j in [(0,0,1),(1,0,2),(2,1,2)]:
        out.append(entry(3*i+j,3*j+i))
    G=pt(C)
    target=ZERO
    for i,j in product(V,repeat=2):
        a=Y[i][j]
        b=M*Q[i][j]*t+B*NORM*G[i][j]
        target=target+a*b
    out.append(-(L//(9*M))*target)
    left=[]
    for i,j in vr.PAIRS:
        d=((4*i,S[j]),(4*j,-S[i]))
        g=sum(x*y*C[a][b] for a,x in d for b,y in d)
        u=C[3*i+j][3*i+j]
        v=C[3*j+i][3*j+i]
        left.extend([u,v,g+S[i]*S[j]*(u+v)])
    for i in V:
        for j in range(i,9):
            out.append(L*left[i]*left[j])
    if KIND in ('fixed','pure'):
        out.append(-(L//M)*(M+B)*NORM*t*t)
        check(len(out)==74,'pure projection forms')
        return out
    if EXTENSION:
        A=[[M0*t*Q[i][j]+B0*NORM*G[i][j] for j in V] for i in V]
        for i in range(3):
            for j in range(3):
                for k in range(j):
                    x,y=3*i+j,3*i+k
                    out.append((L//(M0*M0))*(A[x][x]*A[y][y]-A[x][y]**2))
        for i in range(3):
            for j in range(i+1,3):
                for k in range(i,3):
                    for l in range(k+1,3):
                        a,b,c,d=3*i+k,3*i+l,3*j+k,3*j+l
                        for h in (1,4,16,64):
                            out.append((L//(8*M0*M0))*((8+h)*A[a][a]*A[d][d]+(8+64//h)*A[b][b]*A[c][c]-8*(A[a][d]**2+A[b][c]**2)))
    for k0,(i,j) in enumerate(vr.PAIRS):
        x,y,h=left[3*k0:3*k0+3]
        out.append(-(L//M)*(M+B)*t*(NORM-S[i]*S[j])*(x+y))
        out.append(-(L//M)*(M+B)*t*h)
    check(len(out)==(116 if EXTENSION else 79), 'wrong number of forms')
    return out


def coefficients(k):
    global K
    K=k
    sizes, entries=[],[]
    for (_,sg,par),data in groups().items():
        n=len(data)
        sizes.append(n)
        diag=[values([x],sg,par) for x in data]
        for i in range(n):
            for j in range(i,n):
                if i==j:
                    polys=[2*x for x in diag[i]]
                else:
                    combi=values([data[i],data[j]],sg,par)
                    polys=[a-b-c for a,b,c in zip(combi,diag[i],diag[j])]
                tmp={}
                for h,p in enumerate(polys):
                    for e,val in p.items():
                        check(sum(e)<=8, 'excess degree')
                        tmp.setdefault(e,[]).append((h,val))
                entries.append(tuple(tmp.items()))
    return sizes,entries



def prefix(a,b,c,x,y,z):
    check(min(a,b,c)>0 and a*b>x*x and a*b*c+2*x*y*z>c*x*x+b*y*y+a*z*z,'invalid proxy covariance')
    d=a+b+c
    return d,[x,x+y,x+y+z,x+y+z-c,x+y-c,x-c,x-b-c,a-d]


def pure(a,b,c):
    check(a>=b>=c>=0 and a>0, 'invalid Schmidt triple')
    d=a*a+b*b+c*c
    x,y,z=a*b,a*c,b*c
    return d,[x,x+y,x+y+z,x+y+z-c*c,x+y-c*c,x+y-c*c-min(y,b*b),x-b*b-c*c,a*a-d]

def load_certificate(tag):
    records=rows(tag)
    nc,nv=records[0]
    cells=records[1:nc+1]
    check(len(records)==1+nc+nv,'wrong record count')
    corners={}
    width=110 if EXTENSION else 73
    for i,j,*raw in records[1+nc:]:
        if KIND=='fixed':
            ranks=raw[:1]
            dic=[pure(50,47,16)]
            z=raw[1:]
        elif KIND=='pure':
            ranks=RANKS
            dic=[pure(*raw[:3])]
            z=raw[3:]
        else:
            ranks=RANKS
            dic=[prefix(*raw[6*h:6*h+6]) for h in range(6)]
            z=raw[36:]
        D=prod(d for d,_ in dic)
        check(len(z)==width*len(ranks),'bad record')
        for index,k in enumerate(ranks):
            q=z[width*index:width*(index+1)]
            check(k in RANKS and min(q[:18]+q[27:])>=0 and q[27]>0,'bad multiplier')
            check((i,j,k) not in corners,'duplicate vertex')
            corners[i,j,k]=[-x*D for x in q]+[-f[k-1]*q[27]*(D//d) for d,f in dic]
        check(len({corners[i,j,k][27] for k in ranks})==1,'different normalizations')
    by_rank={rank:[] for rank in RANKS}
    for i,j,h,*ks in cells:
        check(h>0 and 0<=i<=N-h and 0<=j<=N-h,'bad square')
        check(len(ks)==int(KIND=='fixed'),'inconsistent rank coverage')
        for k in ks or RANKS:
            by_rank[k].append((i,j,h))
    required={(i,j) for i in range(N) for j in range(N) if needed(i,j)}
    for k,selected in by_rank.items():
        covered=set()
        for i,j,h in selected:
            covered.update(product(range(i,i+h),range(j,j+h)))
        check(required<=covered, 'uncovered square at rank '+str(k))
    return by_rank,corners

def verify(tag, ranks=()):
    configure(tag)
    by_rank,corners=load_certificate(tag)
    count=0
    for k in ranks or RANKS:
        check(k in RANKS,'rank not in this certificate')
        sections=vr.blocks(*coefficients(k))
        nodes={(i,j):p for (i,j,kk),p in corners.items() if kk==k}
        count+=sum(vr.verify_square(cell,nodes,sections) for cell in by_rank[k])
        print(tag,'rank',k,len(by_rank[k]),'squares',flush=True)
    print(tag,count,'matrices',flush=True)
    return count

if __name__=='__main__':
    import sys
    if len(sys.argv)>1:
        verify(sys.argv[1],tuple(map(int,sys.argv[2:])))
    else:
        for name in REGIONS:
            verify(name)
