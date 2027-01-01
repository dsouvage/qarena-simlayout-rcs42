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
DEN=math.lcm(K[2].denominator,K[6].denominator)
C=int(DEN*K[2])
DIFF=int(DEN*(2*K[2]-K[6]))
need(0<10*DIFF<C,'unit threshold')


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


class Projected:
    def __init__(self,cols,T,reverse=False):
        self.T=T
        self.rev=reverse
        grouped=defaultdict(list)
        for j,(A,w) in enumerate(cols):
            s=A&T
            if s:grouped[s].append(j)
        self.order=np.array([j for group in grouped.values() for j in group],dtype=np.int32)
        self.begin=np.cumsum([0]+[len(v) for v in list(grouped.values())[:-1]])
        self.groups=list(grouped)
        items=sorted(ideal_sets(T),key=int.bit_count)
        if reverse:items=[T^x for x in reversed(items)]
        self.items=items
        self.index={v:j for j,v in enumerate(items)}
        incoming=defaultdict(list)
        for t,x in enumerate(items):
            if not x:continue
            for j,S in enumerate(self.groups):
                if S&~x:continue
                old=x^S
                if old in self.index:incoming[t].append((self.index[old],j))
            need(incoming[t],'isolated prefix')
        self.arcs=[]
        for d in range(1,T.bit_count()+1):
            targets=[j for j,x in enumerate(items) if x.bit_count()==d]
            arr=np.array([e for t in targets for e in incoming[t]],dtype=np.int32)
            if not len(arr):continue
            starts=np.cumsum([0]+[len(incoming[t]) for t in targets[:-1]])
            self.arcs.append((targets,arr[:,0],arr[:,1],starts))
        self.edges=sum(len(x[1]) for x in self.arcs)


    def evaluate(self,slack):
        z=np.minimum.reduceat(slack[self.order],self.begin,axis=0)
        ans=np.zeros((len(self.items),z.shape[1]),dtype=np.int64)
        for targets,old,groups,starts in self.arcs:
            ans[targets]=np.minimum.reduceat(ans[old]+z[groups],starts,axis=0)
        return ans


def compute_regions(model,box):
    a,b=box
    t=model.side
    T=(b^a)&~model.ep.univ[3*t]
    zones=list(components(T))
    cols=model.cols
    upper=(ALL^a) if t else b
    usable=np.array([not A&~upper for A,w in cols])
    slots=np.array([max(1,sum(bool(A&reg) for reg in zones)) for A,w in cols],dtype=np.int64)
    charge=model.slack//slots[:,None]
    charge[~usable]=10**12
    bonus=model.tolls[[all(not usable[j] for j in c) for c in model.cliques]].sum(axis=0)
    result=[]
    for area in zones:
        projection=Projected(cols,area,reverse=t)
        DP=projection.evaluate(charge)
        result.append((projection,DP))
    return result,bonus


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


def beta_codes(model):
    nominal=(model.beta*D+UNIT//2)//UNIT
    req=(model.big*D+model.small-1)//model.small
    price=np.maximum(nominal+5,req)
    need(price.max()<=19*D//10,'large slope')
    return price


def spread(model,box,info,lift):
    a,b=box
    ep=model.ep
    t=model.side
    L,R,dispatch,ids=info
    G0=ALL^a if t else a
    sign=-1 if t else 1
    base=model.y[:,list(indices(G0))].sum(axis=1)-model.toll
    Lraw=(matrix(L[0]).astype(np.int64)@model.y.T)*sign
    Rraw=(matrix(R[0]).astype(np.int64)@model.y.T)*sign
    if lift:
        projects,bonus=compute_regions(model,box)
        base+=bonus
        for p,z in projects:
            seq,raw=(L,Lraw) if p.T&L[2] else (R,Rraw)
            need(not p.T&~seq[2],'projection factor')
            keys=[p.index[(x^(ALL if t else 0))&p.T] for x in seq[0]]
            raw+=z[keys]
    beta=beta_codes(model)
    table=ep.counts[t]
    end=matrix(list(table)).astype(np.int64)@model.y.T
    raw_end=np.array(list(table.values()),dtype=np.int64)
    need(np.max(raw_end[:,0])*model.small.max()<=21*model.big.min(),'beyond table')
    adj=np.broadcast_to((21*model.big)[None,:],end.shape).copy()
    for g in range(raw_end.shape[1]):
        adj=np.minimum(adj,raw_end[:,g,None]*model.small+g*model.big)
    adj-=end
    shift=np.stack([np.minimum.reduce(adj[list(indices(key))],axis=0) for key in ids[t]])
    def convert(V):
        need(np.abs(V).max()<2**62//D,'price scaling overflow')
        out=V*D//model.small
        need(np.abs(out).max()<2**28,'price range')
        return out.astype(np.int32)
    x=convert(Lraw)
    y=convert(Rraw)
    extra=convert(base+shift)
    return x,y,extra,beta


def half_eval(model,box,info,lift=True,cut=240000):
    t=model.side
    L,R,dispatch,ids=info
    x,y,extra,beta=spread(model,box,info,lift)
    groups=[]
    for k in np.unique(beta):
        seq=np.where(beta==k)[0]
        groups.append((int(k),np.ascontiguousarray(x[:,seq]),np.ascontiguousarray(y[:,seq]),np.ascontiguousarray(extra[:,seq])))
    n,m=len(x),len(y)
    out=np.empty((n,m),dtype=np.int64)
    step=max(1,cut//m)
    for p in range(0,n,step):
        r=min(p+step,n)
        lookup=dispatch[t][np.ix_(L[1][p:r],R[1])]
        total=np.zeros(lookup.shape,dtype=np.int32)
        inequalities=[]
        for k,x,y,e in groups:
            best=np.zeros(lookup.shape,dtype=np.int32)
            for j in range(0,x.shape[1],48):
                sl=slice(j,j+48)
                value=x[p:r,None,sl]+y[None,:,sl]
                value+=e[lookup,sl]
                best=np.maximum(best,value.max(axis=2))
            inequalities.append((k,best))
            total=np.maximum(total,best)
        units=(total+D-1)//D
        wide=units//2
        for k,best in inequalities:
            wide=np.minimum(wide,(units*D-best)//(2*D-k))
        out[p:r]=units.astype(np.int64)*C-wide.astype(np.int64)*DIFF
    return out
