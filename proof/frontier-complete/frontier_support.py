"""Exact integer and rational checks for the QArena Frontier exchange objective."""
from kernel_model import *
from moves import maskQ,from_art,topology,EXTRA
from stage_proof import price_bound,candidates,exhaustive,topology_stage,make_graph
from local_prices import catalog
from route_probe import progress,compatibility,restrictions,picks,proof
from domains import touches
from boundaries import options,boundaries,ideal_sets
from milestones import decomposition,count
from check_bounds import reflection
from wide_support import PriceMap,Endpoint,box_info,D,UNIT
from bisect import bisect_left
import numpy as np
import time,itertools,zlib,math

FROOT=HERE
F_OBJ=OBJ
F_M=M
FK=K[:7]
F_COMM=Fraction(3289893879,390625000)
F_DEN=math.lcm(*(p.denominator for p in FK[2:]))
FC=[int(v*F_DEN) for v in FK]
CERT=FROOT/'stage-certs'
DIFF_SHORT=FC[5]-FC[2]
DIFF_SIX=2*FC[5]-FC[6]
F_OPT=Fraction(4578131763293,1496875000000)
MAXIMUM=GOAL=int(F_OPT*F_DEN)
PLAN='frontier-optimum.json'
DIGEST='667f859fe8f3d66e46188e17165eec4721b4f92e6fbae22826d82b33586bb733'
need(DIFF_SHORT>0 and DIFF_SIX>0 and FC[5]>15*DIFF_SHORT+DIFF_SIX,'unit increment')

@lru_cache(20)
def stage_model(active,create=False):
    need(not create,'verification only')
    rows=[(a,w) for a,w in catalog() if not a&~active]
    path=CERT/f'{active:x}.zlib'
    recs=json.loads(zlib.decompress(path.read_bytes()))
    graph,_=make_graph(rows)
    return rows,[price_bound(rows,graph,p,active) for p in recs]



def fcost(groups):
    return sum(FK[maskQ(a).bit_count()] for t,a in groups)


def freconstruct(off,groups):
    order=topology(groups)
    need(order is not None,'cyclic')
    pair=off[1]&off[2]
    need(pair in (3,3<<35),'stationary')
    ops=[]
    obj={'ops':ops}
    before=None
    for t,v in enumerate(off):
        dev=sorted(indices(v&~pair))[:3]
        net=sorted(indices(v&~bits(dev)))
        need(len(dev)==3 and len(net)==7,'slots')
        if before is None:
            obj.update(node=dev,net=net)
        else:
            d,n=before
            moves=list(zip(d,dev))+list(zip(sorted(set(n)-set(net)),sorted(set(net)-set(n))))
            ops.append(['X',[list(p) for p in sorted(moves)]])
        before=dev,net
        for s,A in order:
            if s==t:ops.append(['K',sorted(g for i in indices(A) for g in (ID[i],*EXTRA[i]))])
    ans=official.check(F_OBJ,obj)
    need(ans['status']=='accepted',ans)
    need(frac(ans['score']['comm_time'])==F_COMM,'cost')
    need(frac(ans['score']['kernel_time'])==fcost(groups),'kernel')
    return obj


def frontiers(zone,reverse):
    out=defaultdict(list)
    for v in picks(zone,10):out[progress(v,reverse)].append(v)
    return out


def families():
    pair,first,last=list(restrictions())[1]
    front=frontiers(first,False)
    back=frontiers(last,True)
    records=defaultdict(int)
    witness={}
    @lru_cache(None)
    def extend(v,blocked,b):
        return progress(blocked,b,v)
    @lru_cache(None)
    def outer(v,cut,b):
        return [o for o in (back if b else front)[v] if not o&cut]
    for l in front:
        for r in back:
            need(not l&r,'overlap')
            ok=compatibility(ALL^l^r)
            need(all(ok[i]==F for i in indices(pair)),'reach')
            B=C=F^pair
            while True:
                b=bits(i for i in indices(B) if sum(ok[c]>>i&1 for c in indices(C&~(1<<i)))>=8)
                c=bits(i for i in indices(C) if (ok[i]&b&~(1<<i)).bit_count()>=8)
                if (b,c)==(B,C):break
                B,C=b,c
            for a in picks(C,8):
                cc=a|pair
                D=outer(r,cc,True)
                if not D:continue
                opt=B&~a
                for i in indices(a):opt&=ok[i]
                if opt.bit_count()<8:continue
                S2=extend(r,cc,True)
                for b in picks(opt,8):
                    bb=b|pair
                    A=outer(l,bb,False)
                    if not A:continue
                    P1=extend(l,bb,False)
                    need(P1|S2==ALL,'coverage')
                    P2=extend(P1,cc,False)
                    S1=extend(S2,bb,True)
                    v=(l,P1&S1&~touches(bb),P2&S2&~touches(cc),r)
                    records[v]+=len(A)*len(D)
                    witness[v]=(A[0],bb,cc,D[0])
    print('routes',sum(records.values()),'patterns',len(records),'outer',len(front),len(back),flush=True)
    from domains import maximal
    classes=maximal(records)
    data=[(v,witness[v]) for v in classes]
    for v,o in data:need(windows(o)==v,'domain')
    need(len(records)==5130 and sum(records.values())==6567858,'route coverage')
    lookup=[]
    for t in range(4):
        pools=defaultdict(int)
        for j,v in enumerate(classes):pools[v[t]]|=1<<j
        new={u:union(code for mask,code in pools.items() if not u&~mask) for u in {v[t] for v in records}}
        lookup.append(new)
    for v in records:
        check=(1<<len(classes))-1
        for t,x in enumerate(v):check&=lookup[t][x]
        need(check,'route missed')
    return data


def compact(bounds):
    return [(v,max(h[2:5]),h[5],h[6]) for v,h,c in bounds]


def grouped(bounds,ceiling):
    labels=[]
    bd=compact(bounds)
    for u in range(1,1+ceiling//FC[2]):
        for b in range(u//2+1):
            a=u-2*b
            cap=a*FC[5]+b*FC[6]
            for m in range(a+1):
                low=cap-m*(FC[5]-FC[2])
                if low>ceiling:continue
                if all(m*i+(a-m)*j+b*k>=v for v,i,j,k in bd):
                    labels.append((low,m,a-m,b))
    return sorted(labels)


def detailed(bounds,ceiling):
    labels=[]
    for lower,m,k,b in grouped(bounds,ceiling):
        for i in range(m+1):
            for j in range(m-i+1):
                sizes=(0,0,i,j,m-i-j,k,b)
                cost=sum(n*c for n,c in zip(sizes,FC))
                if cost>ceiling:continue
                slack=[sum(x*y for x,y in zip(sizes,h))-v for v,h,c in bounds]
                if min(slack)>=0:labels.append((cost,sizes,slack))
    return sorted(labels)


def low(bounds,upper=24*FC[5]):
    labels=grouped(bounds,upper)
    return labels[0][0] if labels else upper+1


def endpoint_data(data,create=False):
    start=time.perf_counter()
    out=[]
    for t,raw in enumerate(boundaries(data)):
        val={}
        for j,m in enumerate(raw):
            rows,prices=stage_model(m,create)
            val[m]=low(prices)
            if j%40==39:print('endpoint',t,j+1,'elapsed',round(time.perf_counter()-start,3),flush=True)
        print('done',t,len(val),'prices',Counter(round(v/FC[5],3) for v in val.values()).most_common(8),
              'elapsed',round(time.perf_counter()-start,3),flush=True)
        out.append(val)
    return out


def optimize(active,limit=12000,cols=6000):
    rows,bounds=stage_model(active)
    upper=grouped(bounds,22*FC[5])[0][0]+FC[5]
    labels=detailed(bounds,upper)
    visited=0
    for i,(cost,sizes,slack) in enumerate(labels):
        nc=sum(1 for _ in itertools.islice(candidates(rows,bounds,sizes,slack),cols+1))
        if nc>cols:return cost,'columns',i,visited,None
        try:sol,n,c=exhaustive(rows,bounds,active,sizes,slack,limit)
        except RuntimeError:return cost,'nodes',i,visited,None
        visited+=n
        if sol:
            need(sum(FC[maskQ(a).bit_count()] for a in sol)==cost,'cost')
            return cost,'ok',i,visited,sol
        if i>=12:return cost,'hist',i+1,visited,None
    return upper+1,'past',len(labels),visited,None


def describe_boxes(ep,boxes):
    for j,(a,b) in enumerate(boxes):
        need(not a&~b and all(not (union(UP[i] for i in indices(x))&~x) for x in (a,b)),'ideal box')
        need(all(a&~d or c&~b for c,d in boxes[:j]),'overlap')
        need(any(not c&~a and not b&~d for c,d in ep.bounds),'outside union')
    for a,b in ep.bounds:
        size=sum(count((b&d)^(a|c)) for c,d in boxes if not (a&~d or c&~b))
        need(size==count(a^b),'interval gap')
    print('PASS disjoint box coverage',len(boxes),flush=True)


def vecsum(items,q):
    # The matrix contains little-endian gate bits by row. Precompute
    # byte charges for every byte that can occur on this set of masks.
    nbytes=(G+7)//8
    packed=np.frombuffer(b''.join(x.to_bytes(nbytes,'little') for x in items),dtype=np.uint8).reshape((len(items),nbytes))
    small=np.unpackbits(np.arange(256,dtype=np.uint8).reshape((-1,1)),axis=1,bitorder='little').astype(np.int32)
    total=np.zeros((len(items),q.shape[0]),dtype=np.int32)
    for j in range(nbytes):
        vals=packed[:,j]
        if not np.any(vals):continue
        part=q[:,j*8:j*8+8]
        total+=(small[:,:part.shape[1]]@part.T)[vals]
    return total


def bank(name):
    return json.loads(zlib.decompress((FROOT/(name+'.zlib')).read_bytes()))


class Bank:
    def __init__(self,ep,side,records):
        self.side=side
        self.ends=list(ep.counts[side])
        self.fees=np.array(list(ep.counts[side].values()),dtype=np.int64)
        src=PriceMap(ep,side,records)
        unit=np.maximum(src.small,(src.big+1)//2)
        need(unit.min()>UNIT//2 and unit.max()<3*UNIT,'normalization')
        y=src.y*D//unit[:,None]
        need(np.abs(y).max()<=2*D,'signal')
        self.y=y.astype(np.int32)
        fees=(src.toll*D+unit-1)//unit
        need(fees.max()<100*D,'tolls')
        self.charge=fees.astype(np.int32)
        self.alpha=(D-(src.high[2:5].max(axis=0)*D+unit-1)//unit).astype(np.int32)
        self.beta=(2*D-(src.big*D+unit-1)//unit).astype(np.int32)
        need(self.alpha.min()>=0 and self.beta.min()>=0,'width')
        self.end=vecsum(self.ends,self.y)+self.charge
        self.n=len(unit)

    def discounts(self):
        d=self.alpha//10000*10000
        return np.where(d<70000,0,d)

    def full(self,info,box):
        L,R=info[:2]
        x=vecsum(L[0],self.y)
        y=vecsum(R[0],self.y)
        base=box[0]
        if self.side:
            base^=ALL
            x=-x
            y=-y
        off=self.y[:,list(indices(base))].sum(axis=1).astype(np.int32)
        return x,y,off


def layout(bank,info,indices_use):
    L,R,dispatch,ids=info
    width=len(R[0])
    x=indices_use//width
    y=indices_use%width
    assignment=dispatch[bank.side][L[1][x],R[1][y]]
    keys=[list(indices(k)) for k in ids[bank.side]]
    sizes=np.array(list(map(len,keys)),dtype=np.int32)
    offsets=np.cumsum([0]+list(map(len,keys[:-1])))
    flat=np.array([j for k in keys for j in k],dtype=np.int32)
    seq=sizes[assignment]
    first=np.repeat(np.arange(len(x),dtype=np.int32),seq)
    begin=offsets[assignment]-(np.cumsum(seq)-seq)
    j=flat[begin[first]+np.arange(len(first))]
    return x,y,first,j


def price(score,discount):
    units=(np.maximum(0,score.max(axis=1))+D-1)//D
    narrow=units.copy()
    for j,d in enumerate(discount):
        if d:narrow=np.minimum(narrow,(units*D-score[:,j])//d)
    return units.astype(np.int64)*FC[5]-narrow.astype(np.int64)*DIFF_SHORT-(units//2).astype(np.int64)*DIFF_SIX


class Section:
    def __init__(self,bank,info,box,select):
        self.bank=bank
        self.x,self.y,self.i,self.j=layout(bank,info,select)
        self.signal=bank.full(info,box)
        self.key=bank.discounts()
        self.rates=np.unique(self.key)
        self.track=np.zeros((len(self.i),len(self.rates)),dtype=np.int32)
        self.score=np.zeros(len(self.x),dtype=np.int64)
        self.fees=np.zeros(len(self.i),dtype=np.int64)
    def evaluate(self,first,last):
        X,Y,O=self.signal
        use=np.arange(first,min(last,self.bank.n))
        for j,d in enumerate(self.rates):
            cols=use[self.key[use]==d]
            for k in range(0,len(cols),40):
                idx=cols[k:k+40]
                A=np.ascontiguousarray(X[:,idx])
                B=np.ascontiguousarray(Y[:,idx])
                E=np.ascontiguousarray(self.bank.end[:,idx]-O[idx])
                for p in range(0,len(self.i),40000):
                    sl=slice(p,p+40000)
                    ix=self.i[sl]
                    v=A[self.x[ix]]+B[self.y[ix]]-E[self.j[sl]]
                    self.track[sl,j]=np.maximum(self.track[sl,j],v.max(axis=1))
        self.score[:]=2*GOAL
        self.fees=self.bank.fees[self.j]+price(self.track,self.rates)
        np.minimum.at(self.score,self.i,self.fees)
    def discard(self,other,goal):
        keep=self.fees+other.score[self.i]<goal
        self.i=self.i[keep]
        self.j=self.j[keep]
        self.fees=self.fees[keep]
        self.track=self.track[keep]


def screen(banks,box,info,goal):
    L,R=info[:2]
    n=len(L[0])*len(R[0])
    need(n==count(box[0]^box[1]),'box')
    masks=[]
    indexes=[[],[]]
    rows=[[],[]]
    for start in range(0,n,10000):
        chunk=np.arange(start,min(start+10000,n),dtype=np.int32)
        a,b=stages=[Section(bank,info,box,chunk) for bank in banks]
        for left,right in ((0,40),(40,120),(120,max(k.n for k in banks))):
            for v in stages:v.evaluate(left,right)
            a.discard(b,goal)
            b.discard(a,goal)
            if not len(a.i):break
        keep=a.score+b.score<goal
        if not keep.any():continue
        index=np.cumsum(keep,dtype=np.int32)-1+len(masks)
        for t,v in enumerate(stages):
            need(np.all(keep[v.i]),'inconsistent')
            indexes[t].extend(index[v.i].tolist())
            rows[t].extend(zip(v.j.tolist(),v.fees.tolist()))
        masks.extend(box[0]|L[0][x]|R[0][y] for x,y in zip(a.x[keep],a.y[keep]))
    return masks,indexes,rows


def run(data,counts,records,goal=GOAL,verbose=True):
    start=time.perf_counter()
    ep=Endpoint(data,counts)
    boxes=decomposition(data)
    describe_boxes(ep,boxes)
    banks=[Bank(ep,s,[v[s] for v in records]) for s in (0,1)]
    allm=[]
    labels=[[],[]]
    total=0
    for j,box in enumerate(boxes):
        info=box_info(ep,box)
        total+=count(box[0]^box[1])
        m,i,rows=screen(banks,box,info,goal)
        for t in (0,1):
            labels[t].extend((len(allm)+k,u,v) for k,(u,v) in zip(i[t],rows[t]))
        allm.extend(m)
        if verbose and (j%5==0 or j+1==len(boxes)):
            print('box',j,'total',total,'H',len(allm),'pairs',list(map(len,labels)),
                  'elapsed',round(time.perf_counter()-start,3),flush=True)
    need(total==368873 and len(set(allm))==len(allm),'coverage')
    return allm,labels


class Pairing:
    @lru_cache(4000)
    def assigned(self,side,e,extra):
        U=(self.ep.whole[side]&~self.ep.outer[side])|extra
        E=self.ends[side][e]
        val=self.all
        for i in indices(E):val&=self.by[3*side][i]
        for i in indices(U&~E):val&=self.by[side+1][i]
        return val

    @lru_cache(2000)
    def expand(self,key):
        return union(self.classes[j] for j in indices(key))




class Routes(Pairing):
    def __init__(self,ep,masks,data):
        self.ep=ep
        self.masks=masks
        self.rows=rows=[v for v,o in data]
        self.off=[o for v,o in data]
        self.all=(1<<len(rows))-1
        self.ends=[list(table) for table in ep.counts]
        self.by=[]
        self.classes=[0]*len(ep.bounds)
        bid={v:k for k,v in enumerate(ep.bounds)}
        for j,v in enumerate(rows):self.classes[bid[options(v,1)]]|=1<<j
        for t in range(4):
            uniq=defaultdict(int)
            for j,v in enumerate(rows):uniq[v[t]]|=1<<j
            self.by.append([union(label for mask,label in uniq.items() if mask>>g&1) for g in range(G)])
    @lru_cache(200000)
    def profile(self,index):
        return self.expand(self.ep.profile(self.masks[index]))
    def flags(self,side,index,e):
        h=self.masks[index]
        p=self.profile(index)
        extra=(h^(ALL if side else 0))&self.ep.outer[side]
        return p&self.assigned(side,e,extra)
    def retain(self,stages,goal):
        maps=[]
        for x in stages:
            groups=defaultdict(list)
            for k,i in enumerate(x.i):groups[int(i)].append(k)
            maps.append(groups)
        keep=[[],[]]
        for i in sorted(set(maps[0])&set(maps[1])):
            flags=[[self.flags(t,i,int(stages[t].j[x])) for x in maps[t][i]] for t in (0,1)]
            for t in (0,1):
                sums=defaultdict(int)
                for index,mask in zip(maps[1-t][i],flags[1-t]):
                    sums[int(stages[1-t].f[index])]|=mask
                keys=sorted(sums)
                allm=[0]
                for k in keys:allm.append(allm[-1]|sums[k])
                for index,mask in zip(maps[t][i],flags[t]):
                    idx=bisect_left(keys,goal-int(stages[t].f[index]))
                    if mask&allm[idx]:keep[t].append(index)
        for x,take in zip(stages,keep):x.cut(np.array(take,dtype=np.int32))


class Step:
    def __init__(self,t,masks,table,labels,old):
        self.side=t
        self.masks=masks
        self.ends=list(table)
        self.fees=np.array(list(table.values()),dtype=np.int64)
        self.i,self.j,self.f=np.array(labels,dtype=np.int64).T
        self.f=self.f.copy()+self.fees[self.j]-np.array(list(old.values()),dtype=np.int64)[self.j]
        self.score=np.empty(len(masks),dtype=np.int64)
        self.rate()

    def rate(self):
        self.score[:]=2*GOAL
        np.minimum.at(self.score,self.i,self.f)

    def cut(self,idx):
        self.i=self.i[idx]
        self.j=self.j[idx]
        self.f=self.f[idx]
        self.rate()

    def unique(self):
        order={}
        X=ALL if self.side else 0
        inv=np.array([order.setdefault(self.masks[i]^X^self.ends[j],len(order))
                      for i,j in zip(self.i,self.j)],dtype=np.int32)
        return list(order),inv

    def labels(self):
        return list(zip(self.i.tolist(),self.j.tolist(),self.f.tolist()))

    def add(self,bank):
        unique,inv=self.unique()
        cost,signals=rates(unique,bank)
        self.f=np.maximum(self.f,cost[inv]+self.fees[self.j])
        self.rate()
        return unique,inv,signals


def tighten(stages,goal):
    L,R=stages
    L.cut(L.f+R.score[L.i]<goal)
    R.cut(R.f+L.score[R.i]<goal)
    return L.score+R.score


def better(raw,alpha,beta):
    # D*u - alpha*m - beta*b >= RAW. For a fixed u, narrow count m
    # dominates any six-wire saving under consideration.
    u=(np.maximum(0,raw.max(axis=1))+D-1)//D
    rem=u[:,None]*D-raw
    charge=alpha>0
    m=np.minimum(u,np.min(rem[:,charge]//alpha[charge],axis=1)) if charge.any() else u.copy()
    wide=beta>0
    b=(u-m)//2
    if wide.any():
        b=np.minimum(b,((rem[:,wide]-m[:,None]*alpha[wide])//beta[wide]).min(axis=1))
    need(m.min()>=0 and b.min()>=0 and u.max()<100,'budget')
    small=u.astype(np.int64)*FC[5]-m.astype(np.int64)*DIFF_SHORT-b.astype(np.int64)*DIFF_SIX
    # For larger unit counts fall back to a monotone envelope.
    take=alpha>=70000
    m2=(u+1).copy()
    if take.any():m2=np.minimum(m2,((rem[:,take]+D)//alpha[take]).min(axis=1))
    nextcost=(u+1).astype(np.int64)*FC[5]-m2.astype(np.int64)*DIFF_SHORT-((u+1)//2).astype(np.int64)*DIFF_SIX
    choose=nextcost<small
    return np.minimum(small,nextcost),np.stack([u,m,b,choose.astype(np.int32)],axis=1)


def rates(items,bank):
    result=[]
    hints=[]
    for k in range(0,len(items),5000):
        raw=vecsum(items[k:k+5000],bank.y)-bank.charge
        fee,signals=better(raw,bank.alpha,bank.beta)
        result.append(fee)
        hints.append(signals)
    if not result:return np.empty(0,dtype=np.int64),np.empty((0,4),dtype=np.int32)
    return np.concatenate(result),np.concatenate(hints)


def status(t0,stages,goal):
    scores=tighten(stages,goal)
    print('alive',int(sum(scores<goal)),[len(x.i)for x in stages],'min',float(scores.min()/F_DEN),
          'elapsed',round(time.perf_counter()-t0,3),flush=True)
    return scores


def enumerate_cases(ep,routes,masks,labels,target):
    groups=[]
    for side in (0,1):
        by=defaultdict(list)
        for i,j,q in labels[side]:
            m=masks[i]^(ALL if side else 0)
            outer=routes.ends[side][j]
            inner=m^outer
            need(not outer&~m,'endpoint fit')
            flag=routes.flags(side,i,j)
            if flag:by[i].append((q,outer,inner,flag))
        groups.append(by)
    cases={}
    fees={}
    for i in sorted(set(groups[0])&set(groups[1])):
        for l,r in itertools.product(groups[0][i],groups[1][i]):
            if l[0]+r[0]>=target:continue
            z=l[3]&r[3]
            if not z:continue
            parts=(l[1],l[2],r[2],r[1])
            cases[parts]=routes.off[z.bit_length()-1]
            for s,half in enumerate((l,r)):
                q,out,m,mask=half
                fee=ep.counts[s][out]
                fees[out]=max(fees.get(out,0),fee)
                fees[m]=max(fees.get(m,0),q-fee)
    return cases,fees


def summary(cases,fees):
    price=sorted((sum(fees[m] for m in k),k)for k in cases)
    print('cases',len(cases),'stages',[len({k[t] for k in cases})for t in range(4)],
          'best lower',price[0][0]/F_DEN if price else None,flush=True)
    print('breakdown',Counter(round(q/FC[5],3)for q,k in price).most_common(12),flush=True)
    return price


def stage_check(m,upper,limit=250000,cols=16000,create=False):
    rows,bounds=stage_model(m,create)
    tests=detailed(bounds,upper)
    nodes=0
    for i,(cost,sizes,slack) in enumerate(tests):
        count=sum(1 for _ in itertools.islice(candidates(rows,bounds,sizes,slack),cols+1))
        if count>cols:return cost,'columns',i,nodes,None
        try:answer,n,c=exhaustive(rows,bounds,m,sizes,slack,limit)
        except RuntimeError:return cost,'nodes',i,nodes,None
        nodes+=n
        if answer:
            need(union(answer)==m and sum(x.bit_count() for x in answer)==m.bit_count(),'partition')
            need(topology_stage(answer) and sum(FC[maskQ(x).bit_count()]for x in answer)==cost,'cost')
            return cost,'ok',i+1,nodes,answer
    return upper+1,'over',len(tests),nodes,None


def check_plan():
    need(hashlib.sha256((HERE/PLAN).read_bytes()).hexdigest()==DIGEST,'digest')
    art=read(HERE/PLAN)
    groups=from_art(art)
    need(fcost(groups)==F_OPT and F_OPT*F_DEN==MAXIMUM,'score')
    need(Counter(maskQ(g).bit_count() for t,g in groups)=={4:6,5:61},'width')
    need(freconstruct(deployments(art),groups)==art,'reconstruction')
    need(F_OBJ['width_cap']==6 and F_OBJ['ops_max']>=G+3 and F_OBJ['local_bits']==32,'limits')
    need(all(FC[w+1]>FC[w] for w in range(2,6)),'price order')
    need(2*FC[2]<=FC[6] and 50*DIFF_SIX<DIFF_SHORT,'unit trade')
    for name in ('sl-rcs42-F','sl-rcs42-F-total'):
        obj=official.load_instance_strict(name)
        for key in ('profile','n','net_bits','node_bits','local_bits','gates','precision','width_cap','ops_max'):
            need(obj[key]==F_OBJ[key],'different model',key)
        ans=official.check(obj,art)
        need(ans['status']=='accepted',ans)
        score=ans['score']
        need(frac(score['comm_time'])==F_COMM and frac(score['kernel_time'])==F_OPT,'cost')
        need(frac(score['time'])==(F_COMM+F_OPT if name.endswith('total') else F_COMM),'record')
        print('accepted',name,'communication',F_COMM,'kernel',F_OPT,'total',F_COMM+F_OPT,flush=True)


def full_routes():
    proof.verify_graph(F_OBJ)
    proof.verify_fees(F_OBJ)
    reflection()
    full=F_M.exchange(10,7,(0,1,2))
    mid=F_M.exchange(8,5,(0,1,2))
    options=[(h,d) for h in range(1,8) for d in range(8) if h+d.bit_count()>=8
             and F_M.exchange(h+d.bit_count(),h,tuple(indices(d)))<=mid]
    need(options==[(5,7)] and 2*full+mid==F_COMM,'unique cheapest middle')
    return families()


def narrowing(data,counts,records,start):
    masks,labels=run(data,counts,records,MAXIMUM)
    ep=Endpoint(data,counts)
    routes=Routes(ep,masks,data)
    st=[Step(t,masks,counts[t],labels[t],counts[t]) for t in (0,1)]
    routes.retain(st,MAXIMUM)
    status(start,st,MAXIMUM)
    for t in (0,1):
        b=Bank(ep,t,[z[t] for z in records])
        st[t].add(b)
        status(start,st,MAXIMUM)
    routes.retain(st,MAXIMUM)
    status(start,st,MAXIMUM)
    before=[t.labels() for t in st]
    new=[]
    for side,row in enumerate(counts):
        tab=row.copy()
        indexes=set(j for i,j,q in before[side])
        print('endpoint rechecks',side,len(indexes),flush=True)
        for i in sorted(indexes):
            m=routes.ends[side][i]
            fee=optimize(m)[0]
            tab[m]=max(fee,tab[m])
        new.append(tab)
    for t in (0,1):
        st[t]=Step(t,masks,new[t],before[t],counts[t])
    ep.counts=new
    routes.retain(st,MAXIMUM)
    status(start,st,MAXIMUM)
    return enumerate_cases(ep,routes,masks,[x.labels() for x in st],MAXIMUM)


def eliminate(cases,fees):
    attempts=read(FROOT/'stage-order.json')
    stats=Counter()
    pending=dict(cases)
    for entry in attempts:
        pending={parts:o for parts,o in pending.items() if sum(fees[m] for m in parts)<MAXIMUM}
        if not pending:break
        m,limit,cols=entry,200000,13000
        selected=[parts for parts in pending if m in parts]
        if not selected:continue
        bound=max(MAXIMUM-1-sum(fees[g] for g in parts if g!=m) for parts in selected)
        outcome=stage_check(m,bound,limit,cols)
        price,status,steps,nodes,sol=outcome
        stats['stages']+=1
        stats['histograms']+=steps
        stats['nodes']+=nodes
        fees[m]=max(fees[m],price)
        print('stage',m.bit_count(),len(selected),status,price,'nodes',nodes,flush=True)
    pending={parts:o for parts,o in pending.items() if sum(fees[m] for m in parts)<MAXIMUM}
    print('remaining',len(pending),stats,flush=True)
    need(not pending,'open endgame')
    need(stats==Counter(stages=13,histograms=8,nodes=96749),'endgame totals')
