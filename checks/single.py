"""Common reduction for a single active spectrum and at least one final gap."""
from functools import lru_cache
from itertools import combinations
from moments import S,N,d,u,sq,qu,rt,up,updiv,quartic,exclusion,topbound,bounds,dom,moments
from double import tilted
from marginal import remainder

def times(a,b,c,d):
    z=(a*c,a*d,b*c,b*d)
    return min(z),max(z)

def det(A,B,C,D):
    x,X=times(*A,*D)
    y,Y=times(*B,*C)
    return x-Y,X-y

def contract(i,col1,col2,rhs,clip):
    # Two Cramer numerators, valid even if det=0. Products here have scale S^2.
    x,y=col1
    p,q=col2
    a,b=rhs
    l,L=det(x,p,y,q)
    r,R=det(a,p,b,q)
    s,T=det(x,a,y,b)
    if L<0:
        l,L,r,R,s,T=-L,-l,-R,-r,-T,-s
    if l>0:
        g=max(0,r*S//L); G=min(2*S,updiv(R,l))
        h=max(0,s*S//L); H=min(2*S,updiv(T,l))
    else:
        if R<0<s or T<0<r:
            return None
        g=h=0; G=H=2*S
    g=max(g,clip[0]);G=min(G,clip[1])
    h=max(h,clip[2]);H=min(H,clip[3])
    if not i:
        G=min(G,0)
    for _ in range(4):
        G=min(G,2*S-h)
        H=min(H,2*S-g)
        for (a,A),(b,B),(t,U) in zip(col1,col2,rhs):
            if G<g or H<h:
                return None
            c=min(b*h,b*H); C=max(B*h,B*H)
            e=min(a*g,a*G); E=max(A*g,A*G)
            if c+e>S*U or C+E<S*t:
                return None
            if a>0:G=min(G,(U*S-c+a-1)//a)
            if A>0:g=max(g,(t*S-C)//A)
            if b>0:H=min(H,(U*S-e+b-1)//b)
            if B>0:h=max(h,(t*S-E)//B)
    if G<g or H<h or g+h>2*S:return None
    return g,G,h,H

@lru_cache(80000)
def domain(G,t,v,V,w,W,clip=(0,2*S,0,2*S)):
    # Intersect with the ordered Schmidt triangle.
    v=max(v,w); W=min(W,V)
    if v>V or W<w:return None
    if 6 in G:
        if t==6 and W<sq(v) or t==7 and w>qu(V):return None
        if t==7 and len(G)==3 and all(j in (1,6,7,8) for j in G):return None
    strict=G[-1]==8
    i,k=((0,)+G[:-1])[-2:]
    # Equation (40). The column for the dummy gap is (1,0). Its value is fixed to zero.
    def column(j):
        c=int(3<=j<=4); b=int(4<=j<=6)
        a=int(j==t==6); f=int(2<=j<13-t)
        X=S-2*a*V+c*w; X1=S-2*a*v+c*W
        if not strict:
            X+=c*d(v,w)-a*qu(V)-b*qu(W)
            X1+=c*u(V,W)-a*sq(v)-b*sq(w)
        return (X,X1),(S*f+c*v-2*b*W,S*f+c*V-2*b*w)
    first=(2*v,2*V) if strict else (sq(v)+sq(w)+2*v-S,qu(V)+qu(W)+2*V-S)
    box=contract(i,column(i),column(k),(first,(2*w,2*W)),clip)
    if not box:return None
    g,g1,h,h1=box
    def row(a,A):
        return [sum(x for j,x in ((i,a),(k,A)) if m<=j<=6) for m in range(1,7)]
    A=row(g,h); B=row(g1,h1)
    z=int(i in (3,4))*g+int(k in (3,4))*h
    Z=int(i in (3,4))*g1+int(k in (3,4))*h1
    a=S+(A[5] if t==6 else 0)
    b=S+(B[5] if t==6 else 0)
    low=max(0,d(a,sq(v))+d(S+A[3],sq(w))-u(Z,u(V,W)))
    high=min(S,u(b,qu(V))+u(S+B[3],qu(W))-d(z,d(v,w)))
    if strict:
        r=max(0,S-h1) if k==7 else S
        R=S-h if k==7 else S
        f0=int(2<=i<13-t)*g+int(2<=k<13-t)*h
        f1=int(2<=i<13-t)*g1+int(2<=k<13-t)*h1
        low=max(low,(d(g+h,v)+d(f0,w))//2)
        high=min(high,R,(u(g1+h1,V)+u(f1,W)+1)//2)
        if r>R or 4*high<=r:return None
        r=max(r,low);R=min(R,4*high)
    else:
        low=max(low,S+g+h-2*u(b,V)+d(z,w))
        high=min(high,S+g1+h1-2*d(a,v)+u(Z,W))
        r=low;R=high
    if low>high:return None
    A=[S+x for x in A]+[S,r,low]
    B=[S+x for x in B]+[S,R,high]
    # Both principal-minor bounds, with the nonpositive 23 term dropped.
    x2=sq(max(0,A[0]-R))
    if 4*high<x2+sq(max(0,A[1]-B[5]))*S//B[3]:return None
    if 4*high<x2*S//B[5]+sq(A[1]-S)*S//B[3]:return None
    lo,hi=bounds(v*N//S,updiv(V*N,S*S),w*N//S,updiv(W*N,S*S))
    if 1 in G and lo[0]>=S//2 or 3 in G and lo[2]>=95*S//100:return None
    mean=sum(A[:8])//8
    diffs=sum((B[j]-A[l])**2 for j in range(8) for l in range(j+1,8)
              if any(j<x<=l for x in G))
    dev=up((diffs+8*S-1)//(8*S))
    return A,B,lo,hi,(mean,dev,low),box

def zeta(G,lo,hi,A,B):
    # Prefixes at consecutive cuts fix the group sum. Split off zeros past 4.
    L=(0,*lo,-S); H=(0,*hi,-S)
    groups=[]
    j=0
    for k in (*G,9):
        n=k-j
        a=L[j]-H[k]; b=H[j]-L[k]
        x=L[j]-H[j+1]; y=H[k-1]-L[k]
        if j==0 and k>4:
            if k!=5 or b>0:return None
            groups.append((4,a//4,-(-b//4),x,y,A[j],B[j]))
            groups.append((1,0,0,0,y,A[j],B[j]))
        else:
            groups.append((n,a//n,-(-b//n),x,y,A[j],B[j]))
        j=k
    return remainder(groups)

def local(k, U, A, n, B, H, J, Y, M):
    """U,A enclose the top sum, B bounds the middle mean."""
    f = 12071068 - U
    if f < 0:  # Impossible by (8).
        return S+1
    ylow = 0
    for i in range(1, k):
        ylow = max(ylow, u(H, up((i * (k - i) * Y + k - 1) // k) - i * n // k))
    K = d(U, S - J)
    if K <= 0 or 61 * d(32 * S // 100, d(32 * S // 100, K) - ylow) <= 1000 * f:
        return 0
    z = updiv(10000 * f, 421 * K)
    shift = updiv(ylow, K)
    T = min(32 * S // 100, (up(qu(z - shift) + 4 * z) - z + shift + 1) // 2)
    R = u(T, u(A, J) + updiv(1000*f, 145*S)) + ylow
    q0 = 4 * (U - S - updiv(max(0, R), S - T))
    Z = min(M, B + up(((6 - k) * Y + 6 - k) // (7 - k)))
    r0 = 4 * (U - S - ylow)
    if r0 > M and q0 > u(S - T, M) + u(T, Z):
        return S + 1
    return max(0, min(r0, q0))



dominance=lru_cache(None)(dom)

def strict_test(G,t,res):
    A,B,lo,hi,stats,box=res
    M=S+hi[7]
    if tilted(lo,hi,stats):return True
    if M>=S:return False
    if moments(G,lo,hi,M):return True
    data=zeta(G,lo,hi,A,B)
    return data and moments(G,lo,hi,M,data)

def tied_test(G,t,res,l,h,w,W,j,J,aY,bY):
    A,B,lo,hi,stats,(g,G1,r,R)=res
    k=G[-2];i=G[0] if len(G)==3 else 0
    # Unknown split of the last two entries with a fixed sum
    a=S+lo[6];b=S+hi[6]; x=S+lo[7]; X=S+hi[7]
    y=d(j,d(S-h,x))//2
    Y=(u(J,u(S-l,X))+1)//2
    m=a//2+y
    M=min(X,(b+1)//2+Y)
    if m>M:return True
    bot=(*lo[:7],m-S);top=(*hi[:7],M-S)
    if tilted(bot,top,stats):return True
    gaps=(*G,8)
    if k>=5 and h-l<=S//16 and M<S and b-m<=S//2 and moments(gaps,bot,top,M):return True
    if M>=S:return False
    n=max(0,lo[k-1])
    N=hi[k-1]
    if N<n:return True
    a0=max(0,S+n-b)//(7-k);a1=(S+N-a+6-k)//(7-k)
    if a0>a1:return True
    n0=n//k;N0=(N+k-1)//k
    t0=sq(a)//2+2*sq(y)+k*sq(n0)+(7-k)*sq(a0)
    if t0>S:return True
    Q=2*quartic((b+1)//2)+12*u(qu((b+1)//2),qu(Y))+2*quartic(Y)+k*quartic(N0)+(7-k)*quartic(a1)
    yl=aY
    if k>4:yl=max(yl,sq(n)*(k-4)//(4*k))
    if i:yl=max(yl, sq(max(0,k*lo[i-1]-i*N))//(k*i*(k-i)))
    if i==5:yl=max(yl,sq(max(0,lo[4]))//20+6*sq(max(0,lo[4]-hi[5]+n//6))//5)
    if 1 in G and lo[0]>=395*S//1000:
        z=3*lo[0]-(22*qu(S-2*lo[0])+9)//10
        if k<6:yl=max(yl,(7-k)*sq(max(0,z-b-a1))//(6-k))
        elif z-S>N:return True
    yh=min(bY,S-t0)
    if k==1:yh=min(yh,30*qu(a1))
    if yl>yh:return True
    def coefficient(n,b):
        if n==1:return 0
        r=updiv((n-2)*S,rt(n*(n-1)*S))
        if r*r*n*(n-1)<((n-2)*S)**2:raise ArithmeticError('cubic coefficient')
        return 6*qu(b)+4*u(b,u(r,up(yh)))+u(qu(r)+updiv(1,n),yh)
    C=max(coefficient(k,N0),coefficient(7-k,a1))
    K,z=topbound(t0+yl,m,M)
    z=max(z,local(k,a,b,n,a1,G1+R,B[8],yh,M))
    if z>M:return True
    t1=t0+yl
    if t1<=S//2:return False
    T=min(S,qu(b)//2+1+2*qu(Y)+k*qu(N0)+(7-k)*qu(a1)+yh)
    q=Q+u(C,yl)
    if exclusion(t1,T,q,C,K,z,M,3):return True
    if k==5 and not i and l>S//2:
        ze=zeta(gaps,bot,top,A,B)
        if ze and exclusion(t1,T,q,C,K,z,M,8,zeta=ze,n5=n):return True
    if h-l>S//75 and w<W:return False
    depth=16 if h-l<=S//500 else 9 if h-l<=S//120 else 4
    return exclusion(t1,T,q,C,K,z,M,depth,spread=(k,N0,t0,yh))

def solve(G,t):
    strict=G[-1]==8
    # Always start with the closed unit square of ratios. The last two
    # variables are gaps when strict, a top-pair split and a variance otherwise.
    st=[([0,S,0,S,0,2*S,0,2*S] if strict else [0,S,0,S,0,S,0,S],0)]
    weight=(12,12,1,1) if strict else (17,18,1,4)
    n=depth=0
    while st:
        r,z=st.pop()
        n+=1;depth=max(depth,z)
        if strict:
            res=domain(G,t,*r[:4],tuple(r[4:]))
        else:
            res=domain(G,t,*r[:4])
        if not res or dominance(G)(res[3]):continue
        if strict:
            if strict_test(G,t,res):continue
            r[4:]=res[-1]
        elif tied_test(G,t,res,*r):continue
        j=max((0,2,4,6),key=lambda i:(r[i+1]-r[i])*weight[i//2])
        mid=(r[j+1]+r[j])//2
        if mid==r[j] or z>=85 or n>=400000:
            raise ArithmeticError((G,t,r,n,res))
        for a in (j,j+1):
            st.append((r[:a]+[mid]+r[a+1:],z+1))
    print('PASS',''.join(map(str,G)),t,n,depth,flush=True)
    return n

PROFILES=[(J+(e,),t) for e in (8,7) for n in (1,2) for J in combinations(range(1,e),n)
           if J!=(1,7) for t in ((7,6) if 6 in J else (7,))]
if __name__=='__main__':
    import sys
    cases=[(G,t) for G,t in PROFILES if len(sys.argv)==1 or ''.join(map(str,G)) in sys.argv[1:]]
    if not cases:raise ValueError('Unknown case')
    print('PASS',len(cases),'single tests',sum(solve(G,t) for G,t in cases),'boxes')

