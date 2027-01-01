from stage_proof import *
import itertools

@lru_cache(1)
def catalog():
    return list(blocks(6))


def padded(rows,bounds,a,b):
    slack=[a*max(h[2:6])+b*h[6]-v for v,h,_ in bounds]
    if min(slack)<0:return
    for w in (5,6):
        if not (a if w==5 else b):continue
        sizes=tuple(1 if (j==w or w==5 and 2<=j<5) else 0 for j in range(7))
        for A,actual,initial in candidates(rows,bounds,sizes,slack):
            if w==5:
                final=tuple(q+max(h[2:6])-h[actual] for q,(v,h,_) in zip(initial,bounds))
                if any(r>t for r,t in zip(final,slack)):continue
            else:
                final=initial
            yield A,w,final


def trial(rows,bounds,active,a,b,limit=100000,columns=10000,prefer=None):
    from bisect import bisect_right
    slack=[a*max(h[2:6])+b*h[6]-v for v,h,_ in bounds]
    if min(slack)<0:return None,0,0
    cand=list(itertools.islice(padded(rows,bounds,a,b),columns+1))
    if len(cand)>columns:return None,-1,len(cand)
    if union(A for A,w,_ in cand)!=active:return None,0,len(cand)
    def score(row):
        A,w,d=row
        return (int(prefer is not None and A not in prefer),sum((10**9*x)//(1+r) for x,r in zip(d,slack)),
                -A.bit_count(),A)
    cand.sort(key=score,reverse=True)
    graph,by=make_graph([(A,w) for A,w,_ in cand])
    ids=[0,0]
    for j,(A,w,_) in enumerate(cand):ids[w-5]|=1<<j
    stats=[0]
    track=sorted(range(len(slack)),key=lambda i:slack[i])[:6]
    costs=[tuple(d[i] for i in track) for A,w,d in cand]
    init=tuple(slack[i] for i in track)
    cuts=[]
    for k in range(len(track)):
        costs_to_groups=defaultdict(int)
        for j,ds in enumerate(costs):costs_to_groups[ds[k]] |= 1<<j
        costs_to_groups[0]|=0
        keys=sorted(costs_to_groups)
        vals=[]
        mask=0
        for key in keys:
            mask|=costs_to_groups[key]
            vals.append(mask)
        cuts.append((keys,vals))
    def visit(left,allowed,a,b,remaining,chosen):
        stats[0]+=1
        if stats[0]>limit:raise TimeoutError()
        if not left:
            if a+b==0:return topology_stage(chosen)
            return None
        for rem,(keys,vals) in zip(remaining,cuts):
            if rem<0:return None
            allowed &= vals[bisect_right(keys,rem)-1]
        bound=len(cand)+1
        if not a:allowed&=~ids[0]
        if not b:allowed&=~ids[1]
        for n,row in ((a,ids[0]&allowed),(b,ids[1]&allowed)):
            if n:
                k=row.bit_count()
                if k<n:return None
                if k==n:
                    options=row&-row
                    bound=1
        if bound>1:
            for i in indices(left):
                row=by[i]&allowed
                size=row.bit_count()
                if not size:return None
                if size<bound:
                    bound=size
                    options=row
                    if size==1:break
        for j in indices(options):
            A,w,_=cand[j]
            r=visit(left^A,allowed&~graph[j],a-(w==5),b-(w==6),
                    tuple(u-v for u,v in zip(remaining,costs[j])),chosen+[A])
            if r:return r
        return None
    try:
        ans=visit(active,(1<<len(cand))-1,a,b,init,[])
        return ans,stats[0],len(cand)
    except TimeoutError:
        return None,-stats[0],len(cand)
