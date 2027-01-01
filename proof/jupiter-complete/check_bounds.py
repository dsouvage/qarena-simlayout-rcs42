"""Exact lower bounds on the JUPITER RCS kernel. No optimizer is imported.

The communication proof is in the original jupiter/proof.py. The extra
restriction here is justified by the face of equality in that proof.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from kernel_model import *
from route_probe import restrictions,progress,frontiers
from domains import all_domains
import proof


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


def communication():
    proof.verify_graph(OBJ)
    proof.verify_fees(OBJ)
    full=M.exchange(9,7,(0,1))
    mid=M.exchange(7,5,(0,1))
    admissible=[(h,d) for h in range(1,8) for d in [(),(0,),(1,),(0,1)]
                if h+len(d)>=7 and M.exchange(h+len(d),h,d)<=mid]
    need(admissible==[(5,(0,1))],"ties",admissible)
    need(2*full+mid==Fraction(3259791969,390625000),"optimum")
    print("communication",2*full+mid,"forced exchanges 9,7,9")


def width_dominance(rows):
    @lru_cache(40000)
    def split(A,k):
        labels=union(Q[i] for i in indices(A))
        if labels.bit_count()<=5:return True
        if k==1:return False
        for p in combinations(indices(labels),5):
            use=bits(p)
            rest=bits(i for i in indices(A) if Q[i]&~use)
            rest|=A&union(DN[i] for i in indices(rest))
            if rest!=A and split(rest,k-1):return True
        return False
    count=Counter()
    for A,w in rows:
        if w!=7:continue
        v=0
        k=1
        for i in sorted(indices(A)):
            if (v|Q[i]).bit_count()>5:
                k+=1
                v=0
            v|=Q[i]
        count[k]+=1
        if k>3:need(split(A,3),"cannot split",A)
    need(3*K[5]<K[7] and sum(count.values())==73952,count)
    print("width-seven connected kernels",sum(count.values()),"greedy chunk count",sorted(count.items()))
