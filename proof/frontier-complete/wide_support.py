"""Verified integer vector operations for the half-stage price bounds."""
from pathlib import Path
import sys,math,time,zlib,contextlib,io
sys.path.insert(0,str(Path(__file__).resolve().parent))
from milestones import *
from local_prices import catalog
from clique_bound import make_graph
import numpy as np

D=10**6
UNIT=10**7
def matrix(samples):
    packed=b''.join(a.to_bytes((G+7)//8,'little') for a in samples)
    return np.unpackbits(np.frombuffer(packed,dtype=np.uint8),bitorder='little').reshape((len(samples),-1))[:,:G].astype(np.int64)


class PriceMap:
    def __init__(self,ep,side,collections,limit=0):
        self.side=side
        self.ep=ep
        self.cols=cols=[(a,w) for a,w in catalog() if not a&~ep.univ[1+side]]
        cliques=collections[0]['cliques']
        graph,_=make_graph(cols)
        need(len(cliques)<1000 and len(cols)<20000,'size')
        for c in cliques:
            need(c and all(type(i)==int and 0<=i<len(cols) for i in c),'clique indices')
            m=bits(c)
            need(len(c)==m.bit_count() and all(not m&~graph[j] for j in c),'clique check')
        del graph
        recs=[]
        for group in collections:
            need(group['cliques']==cliques,'different clique lists')
            recs+=group['records']
        if limit:recs=recs[:limit]
        for r in recs:
            need(len(r['prices'])==G and all(type(y)==int and abs(y)<=UNIT for y in r['prices']),'price vector')
            need(type(r['minimum'])==int and 0<=r['minimum']<=2*UNIT,'wide floor')
            need(all(type(j)==int and 0<=j<len(cliques) and type(v)==int and 0<v<=2*UNIT
                     for j,v in r['cliques']),'toll values')
            need(len(set(j for j,v in r['cliques']))==len(r['cliques']),'duplicate')
        self.y=y=np.array([r['prices'] for r in recs],dtype=np.int64)
        tolls=np.zeros((len(cliques),len(recs)),dtype=np.int64)
        for i,c in enumerate(recs):
            for j,k in c['cliques']:tolls[j,i]=k
        self.toll=tolls.sum(axis=0)
        self.beta=np.array([r['minimum'] for r in recs],dtype=np.int64)
        val=np.zeros((len(cols),len(recs)),dtype=np.int64)
        for k,(a,w) in enumerate(cols):
            for g in indices(a):val[k]+=y[:,g]
        for j,c in enumerate(cliques):
            if np.any(tolls[j]):val[c]-=tolls[j]
        high=np.zeros((7,len(y)),dtype=np.int64)
        widths=np.array([w for a,w in cols])
        for w in range(2,7):
            high[w]=np.maximum(0,np.max(val[widths==w],axis=0))
            for p in range(2,w-1):high[w]=np.maximum(high[w],high[p]+high[w-p])
        high[6]=np.maximum(high[6],self.beta)
        self.high=high
        self.small=np.max(high[2:6],axis=0)
        self.big=high[6]
        need(self.small.min()>UNIT//2 and self.small.max()<=2*UNIT and self.big.max()<=3*UNIT,'normalization')
        self.slack=high[widths]-val
        self.cliques=cliques
        self.tolls=tolls
        need(self.slack.min()>=0 and self.slack.max()<10**11,'component slack')
        print('certificates',side,len(recs),'columns',len(cols),flush=True)



class Endpoint:
    def __init__(self,data,counts):
        self.counts=counts
        self.groups=groups=defaultdict(list)
        for v,o in data:groups[options(v,1)].append(v)
        self.bounds=list(groups)
        self.univ=[union(v[j] for v,o in data) for j in range(4)]
        self.outer=[self.univ[0]&self.univ[2],self.univ[3]&self.univ[1]]
        self.whole=[self.univ[0],self.univ[3]]
        need(not self.univ[0]&self.univ[3],'unmodeled endpoint overlap')
        self.yes=[bits(j for j,(a,b) in enumerate(groups) if b>>i&1) for i in range(G)]
        self.no=[bits(j for j,(a,b) in enumerate(groups) if not a>>i&1) for i in range(G)]
        self.flex=bits(i for i in range(G) if self.yes[i] and self.no[i])
        self.all=(1<<len(self.bounds))-1
        print('flex',self.flex.bit_count(),'outer',list(map(int.bit_count,self.outer)))

    def profile(self,H):
        z=self.all
        for i in indices(self.flex):
            z&=(self.yes[i] if H>>i&1 else self.no[i])
        return z

    @lru_cache(None)
    def local(self,j,extra,side):
        h=(self.whole[side]&~self.outer[side])|extra
        t,s=3*side,side+1
        raw={(h&~v[s],h&v[t]) for v in self.groups[self.bounds[j]]}
        return bits(i for i,a in enumerate(self.counts[side])
                    if any(not (left&~a or a&~right) for left,right in raw))

    @lru_cache(None)
    def table(self,profile,extra,side):
        return union(self.local(j,extra,side) for j in indices(profile))

    def sets(self,H):
        z=self.profile(H)
        need(z,'no class')
        return (self.table(z,H&self.outer[0],0),self.table(z,(ALL^H)&self.outer[1],1))


def components(x):
    while x:
        c=x&-x
        while True:
            q=c|x&union(UP[i]|DN[i] for i in indices(c))
            if q==c:break
            c=q
        yield c
        x^=c


def split(T):
    p=q=0
    for z in sorted(components(T),key=count,reverse=True):
        if count(p)<=count(q):p|=z
        else:q|=z
    return p,q


def group_ideals(T,ep):
    rows=defaultdict(list)
    e=ep.outer[0]|ep.outer[1]
    for x in ideal_sets(T):
        p=ep.all
        for i in indices(T):p&=(ep.yes[i] if x>>i&1 else ep.no[i])
        rows[p,x&e].append(x)
    return rows


def product(ep,a,b):
    T=a^b
    p,q=split(T)
    e=ep.outer[0]|ep.outer[1]
    base=ep.all
    for i in indices(ep.flex&~T):base&=(ep.yes[i] if a>>i&1 else ep.no[i])
    L=group_ideals(p,ep)
    R=group_ideals(q,ep)
    return base,a&e,L,R


def ivec(groups,T):
    seq=[x for row in groups.values() for x in row]
    labels=np.repeat(np.arange(len(groups),dtype=np.int32),[len(row) for row in groups.values()])
    return seq,labels,T


def box_info(ep,box):
    a,b=box
    P,Q=split(a^b)
    base,ext,L,R=product(ep,a,b)
    dispatch=[np.zeros((len(L),len(R)),dtype=np.int32) for _ in (0,1)]
    ids=[{},{}]
    for i,(m,p) in enumerate(L):
        for j,(n,q) in enumerate(R):
            terms=base&m&n
            E=p|q|ext
            need(terms,'feasibility')
            xx=ep.table(terms,E&ep.outer[0],0)
            yy=ep.table(terms,(ALL^E)&ep.outer[1],1)
            for side,key in enumerate((xx,yy)):
                need(key,'empty endpoint set')
                dispatch[side][i,j]=ids[side].setdefault(key,len(ids[side]))
    return ivec(L,P),ivec(R,Q),dispatch,ids
