from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))

"""Integer replay of per-stage monotone prices and projected order cuts."""
import time,zlib
from verify_project import Region
from small_units import *

class Prices:
    def __init__(self,discount=False):
        self.discount=discount
        self.basic=rows5()
        self.rows=list(blocks(5)) if discount else self.basic
        self.dom=(1<<len(self.rows))-1
        graph,by=make_graph(self.rows)
        self.graph=graph
        self.by=by
        self.cliques=set()
        self.regions={}
        pos={a:j for j,(a,w)in enumerate(self.basic)}
        self.split=[[pos[g]for g in normalized(a)]for a,w in self.rows]
        self.wmasks=[bits(j for j,(a,w) in enumerate(self.rows) if w==q)for q in range(6)]
    @lru_cache(4096)
    def allowed(self,v):
        return self.dom^union(self.by[g]for g in indices(ALL^v))

    def validate(self,record):
        y,order,tolls,prices=record
        need(len(y)==G and all(type(v)==int for v in y),'prices')
        lb=sum(y)
        z=[list(y)for _ in range(4)]
        for i,j,s,p in order:
            need(0<=i<G and 0<=j<G and 1<<j&PRE[i] and 0<=s<=2 and p>0 and type(p)==int,'precedence')
            for t in range(s+1):
                z[t][i]-=p
                z[t][j]+=p
        extras=[0]*len(self.rows)
        for cells,p in tolls:
            mask=bits(cells)
            need(cells and len(cells)==mask.bit_count() and mask<=self.dom and p>0 and type(p)==int,'clique')
            if mask not in self.cliques:
                need(all(mask&~self.graph[j]==0 for j in cells),'conflicts')
                self.cliques.add(mask)
            for j in cells:extras[j]-=p
            lb-=p
        shift=[0]*len(self.basic)
        for mode,T,a in prices:
            need(mode in [0,1],'mode')
            if (mode,T) not in self.regions:
                self.regions[mode,T]=Region(T,self.rows if mode else self.basic)
            h=self.regions[mode,T]
            lb+=h.minimum(a)
            target=extras if mode else shift
            for p,fam in zip(a,h.columns):
                if p:
                    for j in fam:target[j]+=p
        for j,parts in enumerate(self.split):extras[j]+=sum(shift[k]for k in parts)
        S=[]
        for t,values in enumerate(z):
            S.append([extra+sum(values[g]for g in indices(a))for extra,(a,w) in zip(extras,self.rows)])
        return lb,S

    def caps(self,S,V):
        h=[]
        for p,v in zip(S,V):
            ok=self.allowed(v)
            hi=[max([0]+[p[j]for j in indices(ok&self.wmasks[w])])for w in range(6)]
            h.append(hi)
        return h
    def bill(self,h):
        m,n=(7,6)if self.discount else (1,1)
        return max(max(2*m*c[2],m*c[3],m*c[4],n*c[5],n*(c[2]+c[3])) for c in h),n

    def score(self,record,V):
        lb,S=self.validate(record)
        h=self.caps(S,V)
        s,n=self.bill(h)
        need(s>0,'scale')
        return Fraction(n*lb,s)
