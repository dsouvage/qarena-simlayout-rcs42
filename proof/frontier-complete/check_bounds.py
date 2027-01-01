from kernel_model import *
from route_probe import restrictions

def reflection():
    f=lambda q:7*(5-q//7)+q%7
    def mirror(x):return bits(f(q) for q in indices(x))
    transformed=[mirror(x) for x in Q]
    perm={}
    for x in set(Q):
        p=[i for i,y in enumerate(Q) if x==y]
        r=[i for i,y in enumerate(transformed) if x==y]
        need(len(p)==len(r),"reflection",x)
        perm.update(zip(p,r))
    need(len(perm)==G and len(set(perm.values()))==G,"permutation")
    for i,P in enumerate(PRE):
        need(bits(perm[g] for g in indices(P))==PRE[perm[i]],"order",i)
    pair=list(restrictions())
    need(tuple(map(mirror,pair[0]))==pair[1],"outer reflection")
    return pair[0]
