"""Two vertex lists for the quarter-range comparison."""
from fractions import Fraction as F
from itertools import combinations

def vertices(row):
    I = range(7)
    def pt(i, a, j=None, b=0):
        return [a if u==i else b if u==j else F(0) for u in I]
    h = F('1.0554')
    for i,x in enumerate(row):
        yield pt(i, 2*min(F(1),h/x))
    for i,j in combinations(I,2):
        a,b = row[i],row[j]
        if min(a,b)<h<max(a,b):
            u = 2*(h-b)/(a-b)
            yield pt(i,u,j,2-u)


def data(z):
    a = sum((i+1)*x for i,x in enumerate(z))/8
    return a,sum((sum(z[i:])-a)**2 for i in range(8))


def variance():
    fixed = list(map(F,['.88','1.46','1.7152','1.547','1.2918','.9046','.6492']))
    relaxed = list(map(F,['.88','1.46','1.46','1.46','1.2918','.9046','.6492']))
    a1=a2=0
    for y in vertices(fixed):
        z=y[:6]+[2*y[6]]
        a,V=data(z)
        x=4+a+z[6]-z[2]/2-F('.20711')*z[3]
        if (2+a)**2 < F('1.202')**2*V or x<0 or x*x < F('2.22')**2*V:
            raise ArithmeticError(('mean',y))
        a1+=1
    for y in vertices(relaxed):
        for t in [F(1),F(2)]:
            a,V=data(y[:6]+[t*y[6]])
            if 6*(1+(1-1/t)*a)<V:
                raise ArithmeticError(('variance',y,t))
        a2+=1
    if (a1,a2)!=(19,19):raise ArithmeticError('vertex count')
    print('PASS variance',a1,a2,'nonzero vertices')

if __name__=='__main__':
    variance()
