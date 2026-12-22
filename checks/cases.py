"""Compare the required contact types with every actual input, counting repeats."""
from collections import Counter
from itertools import product
import first_six, single, double

def check():
    needed=Counter()
    for mask in product((0,1),repeat=8):
        G=tuple(j+1 for j,v in enumerate(mask) if v)
        if not G or {1,7,8}<=set(G):continue
        if len(G)<=3:needed['S',G]+=1
        if 6 in G and len(G)<=5:needed['D',G]+=1
    found=Counter()
    for G in ((7,),(8,),(2,),(1,2),(5,)):found['S',G]+=1
    for both,G in first_six.PROFILES:found['D' if both else 'S',G]+=1
    for G in double.PROFILES:found['D',G]+=1
    extra=Counter()
    for G,t in single.PROFILES:
        if t==7:found['S',G]+=1
        elif t==6:extra[G]+=1
        else:raise ValueError((G,t))
    require6=Counter(G for kind,G in needed if kind=='S' and 6 in G and G[-1]>=7)
    if extra!=require6 or found!=needed:
        raise ArithmeticError((needed-found,found-needed,require6-extra,extra-require6))
    print('PASS',len(needed),'labels',Counter(t for t,G in found),len(extra),'additional test-6 calls')

if __name__=='__main__':
    check()
