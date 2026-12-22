"""Small algebraic comparisons used in the proof. Only integers and Fractions."""
from fractions import Fraction as F


def require(test, name):
    if not test:
        raise ArithmeticError(name)


def elementary():

    def coeff(g):
        return [2 + (g * g + 1 / (g * g)) / 2, 1 + 4 * g + g * g, (1 + g * g) * (4 + g + 1 / g) / 2]
    for lo, hi, bound in (('.42', '.715', '4.93'),):
        require(max(coeff(F(lo)) + coeff(F(hi))) <= F(bound), 'conditional')
    require(max(coeff(F('.25'))[1:] + coeff(F('.715'))[1:]) < F('4.62'), 'L B bounds')
    for p, k in (('.83', '4.62'), ('.84', '4.855'), ('.858', '5.2'), ('.88', '6.3')):
        z = F(p) / (1 - F(p))
        require(2 + (z + 1 / z) / 2 < F(k), 'A bound')
    for a, b, k in (('1.177', '.756', '3.1'),):
        a, b, k = map(F, (a, b, k))
        d = 4 * b - b * b - F('1.17')
        require(d > 0 and a * a + (4 * a - 2 * a * b) ** 2 / (4 * d) < k, 'arm diagonal')
    t = F('.934')
    require(F(10, 9) * t * t - 2 * (1 - t) ** 2 - F('.57') ** 2 > F('.64') ** 2 + F('.36') ** 2, 'nu')
    require((F('.57') - F(1, 3)) ** 2 > F(5, 6) * F('.066'), 'nu entry')
    require(F('.8') * F('.77') - F('.2') * F('.23') * F(421, 579) > F('.57'), 'nu product')
    r = F(100, 169)
    for t in (F('.74'), F(1)):
        require(t * t / 9 - 2 * (1 - t) ** 2 + 2 * r * (t - r) > F('1.75') * t - F('1.195'), 'six gaps')
    # Section 2, both concavity estimates.
    for N,loss,l,A,B,m in [(395,730,614,755,218,924),(380,900,660,774,234,1006)]:
        n,h,l,A,B,m=[F(j,1000) for j in (N,loss,l,A,B,m)]
        x=(1-2*n)/n
        require(0<l<1 and 1-x-x*x/4 >= (1/l-1)**2, 'small root')
        require(A>=F(1,2)+F('.415')*l and B>=F('.354')*l, 'linear bound')
        require(m*m < 3*n*h, 'concavity test')
        for b,upper in [(0,F('.8')),(h*(1-2*n),m)]:
            c=upper-A-b
            g=A/x-b/2-B
            require(c>0 and g>0 and (c-B)**2<4*c*g,'quadratic')
    # Section 2. Fixed lower bounds for the row remainder.
    for t in (F(0),F('.32')):
        d=F('.707')*(1-F('.0842')*t)
        s=1-t
        require(s*d-4*F('1.2072')*F('.0421')*(1+s)*(s+d)>F('.0006'),'small row')
    require(F('.685')>F('.061')*4*F('1.2072')*F('1.68')*F('1.365'),'large row')
    require(F('.68')*F('1.75')>4*F('.145')*F('1.2072')*F('1.68'),'row complement')
    print('PASS elementary constants')

def first_six():
    """Arithmetic in the two hand reductions of Section 8."""
    r=F(100,169)
    def q(t):
        return t*t/9 - F(53,90)*(1-t)**2 + 2*r*(t-r)

    def rem(y,b,beta):
        return y*y+2*y*b+3*b*b+F(27,10)*((y+b-beta)**2+2*b*(b-beta))
    for y in (F('-.354'), F('.5')):
        for b in (F(3,14), F('.244')):
            require(rem(y,b,F('.4'))<F('.8'), 'two increases, remainder')
    def upper(v):
        s=v+F(1,2)
        b=(1+s)/7
        a4=F(1,16)-(s*s-F(1,4))**2/2
        a3=s*(F(3,8)-s*s/2)
        h=F('.04')-F('1.12')*a3+F('1.96')*a4+7*b*b*(F('.4')-b)**2
        return a4+7*b**4+F('2.7')*h-F('.8')*(F(1,4)+7*b*b)
    # Both sides have degree at most four. Five exact equalities suffice.
    for v in map(F,range(5)):
        require(-171500*upper(v)==49598+53103*v+168638*v**2+816230*v**3+537689*v**4,
                'polynomial identity')
    for top,s,z,goal in [(395,701,324,697),(430,685,362,732),(470,640,415,805),(500,500,467,906)]:
        top,s,z,goal=(F(v,1000) for v in (top,s,z,goal))
        b=(1+s)/7
        require((s-top)**2<=F(1,4)-top**2, 'sum bound')
        require(F(1,4)+7*b*b+F(21,4)*(z-b)**2>goal, 'norm floor')
        for t in (goal,F(1)):
            require(q(t)-F('.8')*t>upper(s-F('.5')), 'two increases, endpoint')
    require(F('.324')**2+F('.38')**2<F('.25'), 'second magnitude')
    for n,loss,bound in [(380,27,324),(395,22,362),(430,22,415),(470,22,467)]:
        n=F(n,1000)
        require(n-F(loss,30)*(1-2*n)**2>=F(bound,1000),'top three')
    for x,sign in [(F('.585'),-1),(F('.5851'),1)]:
        require(sign*(4*x**3+4*x**2-2*x-1)>0,'cubic root')
    for y in (F('-.5'), F('.15')):
        for b in (F('-.147'),F('-.146'),F(0)):
            for beta in (F('-.396'),F('-.394')):
                require(rem(y,b,beta)<F('1.6'),'five increases, lower group')
    for y in (F(0), F('.547')):
        for b in (F('.396'),F('.397')):
            for beta in (F('.485'),F('.486')):
                require(rem(y,b,beta)<F('1.6'),'five increases, upper group')
    for t in (F('.7135'),F(1)):
        require(q(t)>F('.130')+F('1.6')*(t-F('.7135')), 'five increases, endpoint')
    print('PASS Section 8 scalar checks')

if __name__ == '__main__':
    first_six()
    elementary()
