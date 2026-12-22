"""Centred comparison on a closed three-dimensional box."""
from fractions import Fraction as Q
from math import isqrt
from conditional import run, S

# Entries are thousandths. The first row uses the square-root curve.
PROFILES = [(0,375,1202,None,2220,420), (90,210,1150,160,2400,420),
    (100,300,1160,180,2240,420), (150,375,1144,221,2150,380),
    (210,375,1300,190,2080,380)]

def down(x):
    return Q(isqrt(x.numerator*10**20//x.denominator),10**10)

def up(x):
    return down(x)+Q(1,10**10)

def test(l,r,y,Y,e,E,row):
    # w=x/sqrt(epsilon) in [l,r], z=b/T in [y,Y], epsilon in [e,E].
    B=1-y
    q=down(e); Q1=up(E)
    x0=q*l; x=Q1*r
    T0=e*(1-r*r); T=E*(1-l*l)
    g=Q(row[5],1000)
    if l:
        R=B*Q1*(1-l*l)/(2*l)
        for _ in range(3):g=min(g,R*(1+g*g)/(1-E))
    p=g*g/(1+g*g)
    a=1-p*(1+E)
    c=E*(1-y*(1-r*r))+p*(1+E)
    t=up(c)-x0
    if t<0:return True
    if l:t=min(t,R)
    h=x+Y*T/2
    if g*max(h,t)>=a:return False
    t1=min(t,h)
    U1=U2=B/2
    beta=T*B*B*(1+g*g)/(4*(1-E)**2)
    if r<1:
        m=r*r/(1-r*r)
        U2=min(U2,m);beta=min(beta,p*m)
    if T0:
        v=r/(q*(1-r*r))
        U1=min(U1,v*t)
    U3=U1+t1*Y/2
    if T0:U3=min(U3,t1*t1/T0)
    if l:U3=min(U3,B*B*(1-l*l)/(4*l*l))
    H=(1+g*g)*B+(1+E*(2+g*g))*beta/a+(2+g*g)*(t+x/4)*Y/a
    jH=(B+T*Y*Y/4+U3+2*U1+t1*Y)/(a*(1-p)*(1-g*h/a)**2)
    jD=(B+U2+2*U1+2*t*Y)/(a*(1-p)*(1-g*t/a)**2)
    j=max(jH,jD if t>=x0 else 0)
    if T0:
        j=min(j,c/T0/(1-p),(1+g*g)*(B+m)+2*g*(v+Y))
    A1=Q(row[2],1000)
    curve=down(Q(2,3)/E) if row[3] is None else A1+Q(row[3],1000)/E
    A0=max(Q(row[4],1000),curve)
    nom=Y*Y+2*Y*j+H*H-Q(1,8)
    if row[3] is None and E*max(0,nom)+Y*Q1+Q(1,2)<Q(2,3):
        return True
    if not q:return False
    for i in [0,5,10,20,30,40,50,60,80,100,2,3,7,8,12,15,1]:
        z=Q(i,100)
        L=z*r/(q*(1+down(1-z*(1-r*r))))
        if nom+2*L*(Y+L)<(A1+(A0-A1)*z)**2:return True
    return False

def verify(row):
    stack=[([Q(0),Q(1),Q(0),Q(1),Q(row[0],1000),Q(row[1],1000)],0)]
    count=depth=0
    while stack:
        box,d=stack.pop()
        count+=1;depth=max(depth,d)
        if test(*box,row):continue
        if d>=60:raise ArithmeticError((box,row))
        j=max((0,2,4),key=lambda i:(box[i+1]-box[i])*(2 if i==4 else 1))
        m=(box[j]+box[j+1])/2
        for i in (j,j+1):
            stack.append((box[:i]+[m]+box[i+1:],d+1))
    print('PASS',row,count,'boxes, depth',depth,flush=True)

if __name__=='__main__':
    ans=run(380*S//1000,715*S//1000,150*S//1000,4740*S//1000)
    if ans[0]!='pass':raise ArithmeticError(ans)
    print('PASS extra conditional bound',ans[1:])
    for row in PROFILES:verify(row)
