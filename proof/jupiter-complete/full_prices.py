"""Replay the integer pricing trees on all eligible full-exchange windows."""
from total_support import *
from kernel_model import bits,indices,union
import time,json



class Prices:
    def __init__(self):
        self.rows=rows5()
        self.dom=(1<<len(self.rows))-1
        graph,by=make_graph(self.rows)
        self.graph=graph
        self.by=by
        self.members=[tuple(indices(a)) for a,w in self.rows]
        self.uses=[tuple(indices(group)) for group in by]
        self.cliques=set()
        self.regions={}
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
        for mode,T,a in prices:
            need(mode==0,'normalized')
            if (mode,T) not in self.regions:
                self.regions[mode,T]=Region(T,self.rows)
            h=self.regions[mode,T]
            lb+=h.minimum(a)
            for p,fam in zip(a,h.columns):
                if p:
                    for j in fam:extras[j]+=p
        # Sum the common interaction prices once. A stage adjustment on an
        # interaction changes precisely the rows containing that interaction.
        base=[x+sum(map(y.__getitem__,row)) for x,row in zip(extras,self.members)]
        S=[base.copy() for _ in range(4)]
        for t,values in enumerate(z):
            for i,(old,new) in enumerate(zip(y,values)):
                if old==new:continue
                for j in self.uses[i]:S[t][j]+=new-old
        return lb,S

    def caps(self,S,V):
        h=[]
        for p,v in zip(S,V):
            ok=self.allowed(v)
            hi=[max([0]+[p[j]for j in indices(ok&self.wmasks[w])])for w in range(6)]
            h.append(hi)
        return h


class Windows:
    def __init__(self,data,proof):
        self.data=data
        self.full=(1<<len(data))-1
        self.proof=proof
        self.inc=[]
        import numpy as np
        k=(G+7)//8
        for t in range(4):
            raw=b''.join(v[t].to_bytes(k,'little') for v in data)
            rows=np.unpackbits(np.frombuffer(raw,dtype=np.uint8).reshape((-1,k)),axis=1,bitorder='little')
            cells=np.packbits(rows[:,:G].T,axis=1,bitorder='little')
            self.inc.append([int.from_bytes(x,'little')for x in cells])
    @lru_cache(10000)
    def valid(self,j,t):
        cols=self.inc[t]
        m=self.full
        for g in indices(self.proof.rows[j][0]):
            m&=cols[g]
            if not m:break
        return m


def add_bits(acc,step,mask):
    """Add step on each selected bit lane. Return the overflow lanes."""
    carry=0
    for i,x in enumerate(acc):
        y=mask if step>>i&1 else 0
        acc[i]=x^y^carry
        carry=(x&y)|(x&carry)|(y&carry)
    return carry

def split_windows(V,i,s):
    early=tuple(q if t<=s else q&~(UP[i]|(1<<i))for t,q in enumerate(V))
    late=tuple(q&~(DN[i]|(1<<i)) if t<=s else q for t,q in enumerate(V))
    return early,late

def trees(path):
    import lzma
    cliques=[]
    regions=[]
    def restore(k,payload):
        region,columns=regions[k]
        weights,corrections=payload
        if weights is None:return [0,region,corrections]
        terms=[0]*len(columns[0])
        for j,c in weights:
            need(type(j) is int and 0<=j<len(columns)and type(c)is int,'price direction')
            for i,x in enumerate(columns[j]):
                if x:terms[i]+=c*x
        terms=[(q+5*10**9)//10**10 for q in terms]
        for i,c in corrections:
            need(type(i)is int and 0<=i<len(terms) and type(c)is int,'price correction')
            terms[i]+=c
        return [0,region,terms]
    def expand(data):
        if data is None:return None
        if len(data)==4:
            i,s,L,R=data
            return [i,s,expand(L),expand(R)]
        V,y,order,tolls,charges=data
        need(len(V)==4 and all(type(v) is int and 0<=v<=ALL for v in V),'reference')
        need(all(type(k) is int and 0<=k<len(cliques)for k,p in tolls),'clique reference')
        need(all(type(k) is int and 0<=k<len(regions)for k,p in charges),'region reference')
        return [V,[y,order,[[cliques[k],p]for k,p in tolls],[restore(k,u)for k,u in charges]]]
    with lzma.open(path,'rb')as f:
        for line in f:
            kind,data=json.loads(line)
            if kind=='clique':cliques.append(data)
            elif kind=='region':
                T,columns=data
                need(type(T) is int and 0<T<=ALL and all(type(x)is int for col in columns for x in col),'region data')
                regions.append(data)
            else:
                need(kind=='tree','packet')
                yield expand(data)

def caps(h,S):
    # A pair of width-two pieces can share a unit, as can widths two and three.
    a=(h[2]+min(S-h[3],S//2))//2
    b=S-a
    need(0<=h[2]<=a and 2*a<=S and 0<=h[3]<=b and max(h[4],h[5])<=S,'unit caps')
    return (0,0,a,b,S,S)


def priced(w,scope,V,record,open_set):
    proof=w.proof
    lower,values=proof.validate(record)
    h=proof.caps(values,V)
    low=max(max(2*p[2],p[2]+p[3],p[4],p[5])for p in h)
    high=(lower-1)//65
    need(0<low<=high,'positive certificate margin')
    slack=lower-1-65*low
    strict=lift=open_set
    extra=defaultdict(list)
    for t,(p,ref)in enumerate(zip(values,V)):
        small=caps(h[t],low)
        large=caps(h[t],high)
        need(all(a<=b for a,b in zip(small,large)),'monotone caps')
        for j,(row,width)in enumerate(proof.rows):
            cost=p[j]
            if cost<=small[width] or row&~scope[t]:continue
            active=w.valid(j,t)&open_set
            if not active:continue
            if cost>large[width]:strict&=~active
            excess=cost-small[width]
            if excess>slack:
                lift&=~active
            else:
                outside=row&~ref
                need(outside,'excess label')
                extra[outside&-outside].append((excess,active))
    # On each label retain the largest excess in each window. Add positive
    # ceilings on five parallel bit planes. A carry beyond the fifth fails.
    acc=[0]*5
    lift&=~strict
    for candidates in extra.values():
        if not lift:break
        available=lift
        for excess,mask in sorted(candidates,key=lambda z:-z[0]):
            active=available&mask
            if not active:continue
            charge=(31*excess+slack-1)//slack
            need(1<=charge<=31,'charge')
            lift&=~add_bits(acc,charge,active)
            available&=~active
            if not available:break
    return strict|lift


def branch(w,node,open_set,counts,scope=(ALL,)*4):
    # Empty windows under a branch cannot support a schedule on that branch.
    alive=open_set
    for g in indices(ALL^reduce(and_,scope)):
        alive&=union(w.inc[t][g]for t in range(4)if scope[t]>>g&1)
    dead=open_set^alive
    if node is None:return dead
    if len(node)==2:
        counts[1]+=1
        V,record=node
        return dead|priced(w,scope,V,record,alive)
    counts[0]+=1
    i,s,L,R=node
    need(type(i) is int and type(s) is int and 0<=i<G and 0<=s<=2,'gate split')
    a,b=split_windows(scope,i,s)
    first=branch(w,L,alive,counts,a)
    return dead|branch(w,R,first,counts,b)


def verify_full(data,source,verbose=False):
    now=time.perf_counter()
    w=Windows(data,Prices())
    left=w.full
    counts=[0,0]
    i=0
    for i,tree in enumerate(trees(source),1):
        covered=branch(w,tree,left,counts)
        need(not covered&~left,'coverage')
        left^=covered
        if verbose and i%100==0:
            print('trees',i,'leaves',counts[1],'remaining',left.bit_count(),'elapsed',round(time.perf_counter()-now,2),flush=True)
    print('trees',i,'branches',counts[0],'integer prices',counts[1],'uncovered',left.bit_count(),
          'elapsed',round(time.perf_counter()-now,3),flush=True)
    need(not left,'uncovered three-exchange windows',left.bit_count())
    return left
