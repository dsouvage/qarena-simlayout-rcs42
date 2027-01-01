"""Integer stage verification for the exact JUPITER exchange result."""
from wide_support import *
from local_prices import trial
from moves import total,maskQ
from stage_proof import price_bound,candidates,exhaustive,topology_stage
from bisect import bisect_left
import itertools

BMAX=36
LOW=67*C-2*DIFF
ORIGINAL=63*K[5]+2*K[6]
NAMES=('adaptive','robust','trained','separation')
MAXCOL=22000
NODES=2000000


@lru_cache(4)
def model(mask,create=False):
    need(not create,'verification only')
    rows=[(a,w) for a,w in catalog() if not a&~mask]
    fname=HERE/'tier-local'/f'{mask:x}.zlib'
    graph,_=make_graph(rows)
    proofs=json.loads(zlib.decompress(fname.read_bytes()))
    return rows,[price_bound(rows,graph,p,mask) for p in proofs]



class EndpointPrices:
    def __init__(self,t,table):
        self.table=table
        self.t=t
        self.dom=union(table)
        self.cols=[(a,w) for a,w in catalog() if not a&~self.dom]
        raw=json.loads(zlib.decompress((HERE/f'outer-{t}.zlib').read_bytes()))
        self.cl=raw['cliques']
        self.data=raw['proofs']
        graph,_=make_graph(self.cols)
        for c in self.cl:
            m=bits(c)
            need(len(c)==m.bit_count() and all(not m&~graph[j] for j in c),'clique')
        self.incidences=[list(indices(a)) for a,w in self.cols]

    def bounds(self,m):
        keep=[j for j,(a,w) in enumerate(self.cols) if not a&~m]
        rows=[self.cols[j] for j in keep]
        out=[]
        for p,toll in self.data[str(m)]:
            need(len(p)==self.dom.bit_count() and all(type(q)==int for q in p),'prices')
            y=[0]*G
            for g,v in zip(indices(self.dom),p):y[g]=v
            val=sum(y[i] for i in indices(m))
            charge=[0]*len(self.cols)
            for j,w in toll:
                need(type(w)==int and w>0,'toll')
                val-=w
                for i in self.cl[j]:charge[i]+=w
            comp=[sum(y[g] for g in self.incidences[j])-charge[j] for j in keep]
            high=[0]*7
            for q,(a,w) in zip(comp,rows):
                if q>high[w]:high[w]=q
            for w in range(2,7):
                for i in range(2,w-1):high[w]=max(high[w],high[i]+high[w-i])
            out.append((val,high,comp))
        need(self.table[m]==[max(0,max(-(-(v-b*h[6])//max(h[2:6])) for v,h,_ in out))
                             for b in range(21)],'endpoint check')
        return rows,out


def lower_pair(p):
    return min(((a+2*b)*C-b*DIFF,a,b) for b,a in enumerate(p))


def exact_endpoint(mask,price,table,records,limit,cap,solve):
    values=list(table[mask])
    rows,bd=price.bounds(mask)
    while True:
        score,a,b=lower_pair(values)
        key=f'{mask:x}-{a}-{b}'
        if not solve:
            if key not in records:break
        rep=records.get(key)
        if rep and (rep[0]=='found' or rep[0]=='open' and rep[1]>=limit and rep[2]>=cap):break
        if solve and rep and rep[0]=='empty':
            values[b]+=1
            continue
        sol,n,c=trial(rows,bd,mask,a,b,limit=limit,columns=cap)
        if not solve:
            need(sol is None and n>=0,'improper exclusion')
        if n<0:
            records[key]=['open',limit,cap]
            break
        if sol:
            need(union(sol)==mask and sum(g.bit_count() for g in sol)==mask.bit_count() and topology_stage(sol),
                 'stage witness')
            need(Counter(6 if maskQ(g).bit_count()==6 else 5 for g in sol)==Counter({5:a,6:b}), 'histogram')
            records[key]=['found',n,c,sol]
            break
        records[key]=['empty',n,c]
        values[b]+=1
    return values


def enhanced(table,side,verify=False,limit=30000,cap=10000):
    path=HERE/f'endpoint-recs-{side}.json'
    records={k:v for k,v in read(path).items() if v[0]=='empty'}
    price=EndpointPrices(3*side,table) if verify else None
    out={}
    for m,vals in table.items():
        new=list(vals)
        while True:
            c,a,b=lower_pair(new)
            if f'{m:x}-{a}-{b}' not in records:break
            new[b]+=1
        if new!=vals and verify:
            need(new==exact_endpoint(m,price,table,records,limit,cap,False),'recovery')
        out[m]=new
    return out


def describe_boxes(ep,boxes):
    for j,(a,b) in enumerate(boxes):
        need(not a&~b and all(not (union(UP[i] for i in indices(x))&~x) for x in (a,b)),'ideal box')
        need(all(a&~d or c&~b for c,d in boxes[:j]),'overlap')
        need(any(not c&~a and not b&~d for c,d in ep.bounds),'outside union')
    for a,b in ep.bounds:
        size=sum(count((b&d)^(a|c)) for c,d in boxes if not (a&~d or c&~b))
        need(size==count(a^b),'interval gap')
    print('PASS disjoint box coverage',len(boxes),flush=True)


def payload(name):
    return json.loads(zlib.decompress((HERE/(name+'.zlib')).read_bytes()))


def endpoint_effective(counts):
    # Replace each endpoint by its cheapest *scalar* price pair before
    # mixing with an interior dual. This is a lower cost for each schedule
    # even when the actual endpoint has a different six-wire count.
    out=[]
    for table in counts:
        changed={}
        for E,vals in table.items():
            c,a,b=lower_pair(vals)
            need(a+2*b<20,'endpoint cost')
            v=[20]*21
            v[b]=a
            changed[E]=v
        out.append(changed)
    return out


def model_for(ep,side,names):
    sets=[payload(name)[side] for name in names]
    for recs in sets:
        for c in recs['records']:c['minimum']=0
    model=PriceMap(ep,side,sets)
    # Coarsen the slope grid upward for fast evaluation.
    model.small=np.maximum(model.small,(model.big*10+18)//19)
    slopes=(model.big*D+model.small-1)//model.small
    ticks=[x*10000+5 for x in [130,135,140,145,150,155,160,162,165,170,175,180,182,185]]+[1900000]
    rounds=np.array(ticks,dtype=np.int64)[np.searchsorted(ticks,slopes)]
    model.beta=(rounds-5)*(UNIT//D)
    return model


def lower_cost(z,slopes):
    units=np.maximum(0,(z.max(axis=1)+D-1)//D)
    wide=np.minimum(units//2,((units[:,None]*D-z)//(2*D-slopes)).min(axis=1))
    return units.astype(np.int64)*C-wide.astype(np.int64)*DIFF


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


class PriceBank:
    def __init__(self,ep,side,model):
        self.side=side
        self.beta=beta_codes(model)
        self.slopes=np.unique(self.beta).astype(np.int32)
        self.y=(model.y*D//model.small[:,None]).astype(np.int32)
        need(np.max(np.abs(self.y))<=2*D,'bank range')
        self.toll=(model.toll*D+model.small-1)//model.small
        need(self.toll.max()<100*D,'toll range')
        self.toll=self.toll.astype(np.int32)
        self.ends=list(ep.counts[side])
        self.endprice=np.array([lower_pair(v)[0] for v in ep.counts[side].values()],dtype=np.int64)
        self.end=vecsum(self.ends,self.y)
        self.n=len(self.beta)


class Candidates:
    def __init__(self,bank,box,info,x,y,prior,select=None):
        self.bank=bank
        self.n=len(x)
        self.s=bank.side
        L,R,dispatch,ids=info
        if select is None:
            key=[list(indices(k)) for k in ids[self.s]]
            group=dispatch[self.s][L[1][x],R[1][y]]
            sizes=np.array(list(map(len,key)),dtype=np.int32)[group]
            self.i=np.repeat(np.arange(len(x),dtype=np.int32),sizes)
            base=np.cumsum([0]+list(map(len,key[:-1])))
            flat=np.array([e for seq in key for e in seq],dtype=np.int32)
            off=np.arange(len(self.i))-np.repeat(np.cumsum(sizes)-sizes,sizes)
            self.j=flat[base[group[self.i]]+off]
        else:
            self.i,self.j=select
        self.x=x
        self.y=y
        self.prior=prior
        self.score=prior.copy()
        self.left=vecsum(L[0],bank.y)
        self.right=vecsum(R[0],bank.y)
        anchor=box[0]
        if self.s:
            self.left=-self.left
            self.right=-self.right
            anchor=ALL^anchor
        self.base=bank.y[:,list(indices(anchor))].sum(axis=1)-bank.toll
        need(np.abs(self.base).max()<500*D,'base range')
        self.base=self.base.astype(np.int32)
        self.pair_cost=np.zeros(len(self.i),dtype=np.int64)
        self.track=None

    def evaluate(self,start,stop):
        use=np.arange(start,min(stop,self.bank.n))
        beta=self.bank.beta[use]
        rates=self.bank.slopes
        cols=np.unique(beta)
        pos=np.searchsorted(rates,cols)
        if self.track is None:
            track=np.zeros((len(self.i),len(rates)),dtype=np.int32)
        else:track=self.track
        for level,lane in zip(cols,pos):
            ids=use[beta==level]
            for first in range(0,len(ids),64):
                k=ids[first:first+64]
                A=np.ascontiguousarray(self.left[:,k])
                B=np.ascontiguousarray(self.right[:,k])
                E=np.ascontiguousarray(self.end_for(k))
                for p in range(0,len(self.i),50000):
                    row=slice(p,p+50000)
                    ix=self.i[row]
                    value=A[self.x[ix]]+B[self.y[ix]]
                    value-=E[self.j[row]]
                    track[row,lane]=np.maximum(track[row,lane],value.max(axis=1))
        self.track=track
        self.score[:]=1000*C
        for p in range(0,len(self.i),50000):
            row=slice(p,p+50000)
            pscore=self.bank.endprice[self.j[row]]+lower_cost(track[row],rates)
            self.pair_cost[row]=np.maximum(self.prior[self.i[row]],pscore)
        np.minimum.at(self.score,self.i,self.pair_cost)

    def end_for(self,k):
        return self.bank.end[:,k]-self.base[k]

    def prune(self,other,tgt):
        keep=self.pair_cost+other.score[self.i]<tgt
        self.i=self.i[keep]
        self.j=self.j[keep]
        self.pair_cost=self.pair_cost[keep]
        self.track=self.track[keep]


def costs(bank,box,info,x,y,prior,tgt,select=None):
    if select is None:
        from types import SimpleNamespace
        L,R,dispatch,ids=info
        size=np.zeros(len(x),dtype=np.int64)
        for s in (0,1):
            keys=np.array([k.bit_count() for k in ids[s]],dtype=np.int64)
            size+=keys[dispatch[s][L[1][x],R[1][y]]]
        if size.sum()>2000000:
            split=max(1,len(x)//2)
            left=costs(bank,box,info,x[:split],y[:split],tuple(p[:split] for p in prior),tgt)
            right=costs(bank,box,info,x[split:],y[split:],tuple(p[split:] for p in prior),tgt)
            return [SimpleNamespace(i=np.concatenate([l.i,r.i+split]),
                                    j=np.concatenate([l.j,r.j]),
                                    pair_cost=np.concatenate([l.pair_cost,r.pair_cost]),
                                    score=np.concatenate([l.score,r.score])) for l,r in zip(left,right)]
    active=[Candidates(b,box,info,x,y,prior[s],None if select is None else select[s]) for s,b in enumerate(bank)]
    first,second=active
    for lo,hi in ((0,150),(150,510),(510,1230),(1230,max(b.n for b in bank))):
        if lo>=max(b.n for b in bank):break
        for m in active:m.evaluate(lo,hi)
        first.prune(second,tgt)
        second.prune(first,tgt)
        if not len(first.i):break
    return active


class Branch:
    def __init__(self,ep,side,masks,index,record):
        self.ep=ep
        self.side=side
        ends=list(ep.counts[side])
        self.ends=ends
        self.fees=np.array([lower_pair(v)[0] for v in ep.counts[side].values()],dtype=np.int64)
        self.masks=masks
        self.score=np.full(len(masks),1000*C,dtype=np.int64)
        self.i=np.array(index,dtype=np.int32)
        self.j=np.array([k for k,c in record],dtype=np.int32)
        self.prior=np.array([c for k,c in record],dtype=np.int64)
        self.required=np.zeros((len(index),BMAX),dtype=np.int16)
        self.active=[(masks[i]^(ALL if side else 0)^ends[j]) for i,j in zip(self.i,self.j)]
        self.rate()

    def add(self,cuts):
        if not len(self.active):return
        need(min(cuts.small)>UNIT//2 and max(cuts.small)<=2*UNIT,'scale')
        q=(cuts.y*D//cuts.small[:,None]).astype(np.int32)
        toll=(cuts.toll*D+cuts.small-1)//cuts.small
        beta=(cuts.big*D+cuts.small-1)//cuts.small
        # For most records near-identical slopes differ by a handful of
        # integer units. Group upward for a smaller exact vector calculation.
        beta=10*((beta+9)//10)
        for p in range(0,len(self.active),12000):
            sl=slice(p,p+12000)
            labels=self.active[sl]
            y=vecsum(labels,q).astype(np.int64)-toll
            req=self.required[sl]
            for slope in np.unique(beta):
                price=np.max(y[:,beta==slope],axis=1)
                a=(price[:,None]-slope*np.arange(BMAX)+D-1)//D
                need(a.max()<30000,'overflow')
                req[:]=np.maximum(req,a).astype(np.int16)
        self.rate()

    def rate(self):
        self.score[:]=1000*C
        self.f=np.empty(len(self.i),dtype=np.int64)
        self.b=np.empty(len(self.i),dtype=np.int16)
        for p in range(0,len(self.i),20000):
            sl=slice(p,p+20000)
            costs=self.required[sl].astype(np.int64)*C+(2*C-DIFF)*np.arange(BMAX,dtype=np.int64)
            self.f[sl]=np.maximum(self.prior[sl],costs.min(axis=1)+self.fees[self.j[sl]])
            self.b[sl]=costs.argmin(axis=1)
        np.minimum.at(self.score,self.i,self.f)

    def prune(self,other,target):
        take=np.where(self.f+other.score[self.i]<target)[0]
        self.i=self.i[take]
        self.j=self.j[take]
        self.prior=self.prior[take]
        self.required=self.required[take]
        self.f=self.f[take]
        self.b=self.b[take]
        self.active=[self.active[k] for k in take]

    def weak(self):
        return [(m,int(self.required[k,b]),int(b)) for k,(m,b) in enumerate(zip(self.active,self.b))]

def reduce(stages,target,verbose=True):
    a,b=stages
    a.rate()
    b.rate()
    score=a.score+b.score
    a.prune(b,target)
    b.prune(a,target)
    if verbose:
        print('remaining',sum(score<target),'pairs',len(a.i),len(b.i),'min',round(float(min(score)/C),6),flush=True)
    return score


class Pairing:
    def __init__(self,ep,masks):
        self.ep=ep
        self.masks=masks
        data=read('domains-37.json')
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

    def flags(self,side,index,e):
        h=self.masks[index]
        p=self.expand(self.ep.profile(h))
        extra=(h^(ALL if side else 0))&self.ep.outer[side]
        return p&self.assigned(side,e,extra)

    def common(self,index,left,right):
        z=self.flags(0,index,left)&self.flags(1,index,right)
        if z:return self.off[z.bit_length()-1]
        return None

    def filter(self,stages,target):
        maps=[]
        for a in stages:
            by=defaultdict(list)
            for j,i in enumerate(a.i):by[i].append(j)
            maps.append(by)
        keep=[[],[]]
        for i in maps[0]:
            flags=[[self.flags(s,i,stages[s].j[j]) for j in maps[s][i]] for s in (0,1)]
            for s in (0,1):
                costs=defaultdict(int)
                for r,bit in zip(maps[1-s][i],flags[1-s]):
                    costs[int(stages[1-s].f[r])]|=bit
                keys=sorted(costs)
                agg=[0]
                for c in keys:agg.append(agg[-1]|costs[c])
                for j,f in zip(maps[s][i],flags[s]):
                    k=bisect_left(keys,target-int(stages[s].f[j]))
                    if f&agg[k]:keep[s].append(j)
        for m,k in zip(stages,keep):
            m.i=m.i[k]
            m.j=m.j[k]
            m.prior=m.prior[k]
            m.required=m.required[k]
            m.f=m.f[k]
            m.b=m.b[k]
            m.active=[m.active[j] for j in k]
        return reduce(stages,target)


def half_options(ep,masks,stage):
    result=defaultdict(list)
    t=stage.side
    for r,i in enumerate(stage.i):
        i=int(i)
        e=int(stage.j[r])
        outer=stage.ends[e]
        inner=stage.active[r]
        v=int(stage.f[r])
        for b in range(3):
            for d in range(3-b):
                bound=v-(2*C-DIFF)*(b+d)
                minimum=-(-bound//C)
                outer_min=ep.counts[t][outer][b]
                inner_min=int(stage.required[r,d])
                amount=max(minimum,outer_min+inner_min)
                for a in range(outer_min,amount-inner_min+1):
                    q=amount-a
                    price=amount*C+(2*C-DIFF)*(b+d)
                    result[i].append((price,e,(outer,a,b),(inner,q,d)))
    return result


def final_cases(ep,masks,stages,pair):
    need(Fraction(LOW,DEN)<=ORIGINAL,'threshold')
    range_all=[(a,b) for a in range(1+int(ORIGINAL/K[2])) for b in range(1+int(ORIGINAL/K[6]))
               if Fraction(LOW,DEN)<=a*K[2]+b*K[6]<=ORIGINAL]
    need(range_all==[(63,2)],'histogram')
    l,r=[half_options(ep,masks,s) for s in stages]
    combos={}
    cases=Counter()
    for index in sorted(set(l)&set(r)):
        for x,y in itertools.product(l[index],r[index]):
            if x[0]+y[0]>LOW:continue
            need(x[0]+y[0]==LOW,'cost lower step')
            off=pair.common(index,x[1],y[1])
            if not off:continue
            parts=(x[2],x[3],y[3],y[2])
            need(sum(p[1] for p in parts)==63 and sum(p[2] for p in parts)==2,'counts')
            combos[parts]=off
            cases[index]+=1
    print('shapes',len(combos),'prefixes',len(cases),'stage cases',
          [len({c[j] for c in combos}) for j in range(4)],flush=True)
    print('six allocation',Counter(tuple(b for m,a,b in k) for k in combos),flush=True)
    return combos


def validate_witness(mask,a,b,groups):
    need(groups and union(groups)==mask and sum(x.bit_count() for x in groups)==mask.bit_count(),'partition')
    need(topology_stage(groups) and all(2<=maskQ(g).bit_count()<=6 for g in groups),'topology')
    need(sum(maskQ(g).bit_count()==6 for g in groups)==b and len(groups)==a+b,'width shape')


def shapes(ab,bounds):
    a,b=ab
    hists=[]
    for n2 in range(a+1):
        for n3 in range(a-n2+1):
            for n4 in range(a-n2-n3+1):
                n5=a-n2-n3-n4
                sizes=(0,0,n2,n3,n4,n5,b)
                slack=[sum(x*y for x,y in zip(sizes,h))-v for v,h,_ in bounds]
                if min(slack)<0:continue
                cost=sum(x*y for x,y in zip(sizes,K))
                hists.append((cost,sizes,slack))
    return sorted(hists)


def cost(groups):
    return sum(K[maskQ(g).bit_count()] for g in groups)


def one_phase(key,create=False):
    mask,a,b=key
    rows,bounds=model(mask,create)
    sol,n,cc=trial(rows,bounds,mask,a,b,limit=NODES,columns=MAXCOL)
    total_nodes=max(0,n)
    if not sol and n>=0:return None,1,total_nodes,cc
    best=cost(sol) if sol else a*K[5]+b*K[6]+Fraction(1,10**16)
    used=0
    maxcols=cc
    for lower,sizes,slack in shapes((a,b),bounds):
        if lower>=best:break
        if sum(1 for row in itertools.islice(candidates(rows,bounds,sizes,slack),MAXCOL+1))>MAXCOL:
            raise RuntimeError(('column limit',mask,a,b,sizes))
        proof,count,cols=exhaustive(rows,bounds,mask,sizes,slack,NODES)
        used+=1
        total_nodes+=count
        maxcols=max(maxcols,cols)
        if proof:
            need(cost(proof)==lower,'shape')
            sol=proof
            break
    if sol:validate_witness(mask,a,b,sol)
    return sol,1+used,total_nodes,maxcols


def finish(cases,create=False,verbose=False):
    need(not create,"read-only check")
    t0=time.perf_counter()
    records={}
    unresolved=set()
    pending=dict(cases)
    excluded=set()
    it=0
    hist=nodes=0
    trace=[]
    verified=[]
    best=ORIGINAL
    while pending:
        freq=Counter()
        pos={}
        for parts in pending:
            for t,key in enumerate(parts):
                if key not in records and key not in unresolved:
                    freq[key]+=1
                    pos[key]=t
        if not freq:break
        key=max(freq,key=lambda k:(pos[k]==2,pos[k]==3,pos[k]==0,freq[k],k[0].bit_count(),k))
        t=pos[key]
        it+=1
        try:answer,z,n,c=one_phase(key,create)
        except RuntimeError as exc:
            if not create:raise
            print('budget',t,exc,flush=True)
            unresolved.add(key)
            continue
        records[key]=answer
        hist+=z
        nodes+=n
        trace.append(key)
        if verbose:print('phase',it,t,key[0].bit_count(),key[1:],'hist',z,'nodes',n,'columns',c,
              'result',str(cost(answer)) if answer else 'empty','remain',len(pending),'s',round(time.perf_counter()-t0,2),flush=True)
        remove=[]
        for parts,off in pending.items():
            if key not in parts:continue
            if answer is None:
                remove.append(parts)
                excluded.add(parts)
                continue
            if all(k in records for k in parts):
                groups=[(s,m) for s,k in enumerate(parts) for m in records[k]]
                bill=total(groups)
                verified.append((bill,parts))
                remove.append(parts)
                if bill<best:
                    best=bill
        for parts in remove:del pending[parts]
    print('checks',len(records),'histograms',hist,'total nodes',nodes,'excluded',len(excluded),
          'complete',len(verified),'remaining',len(pending),'best',best,float(best),'time',time.perf_counter()-t0,flush=True)
    need(not pending,'remaining phase cases')
    need(verified and best==min(bill for bill,k in verified),'optimal score')
    need((len(records),hist,nodes,len(excluded),len(verified))==(173,552,416947,201,100),'search totals')
    return best
