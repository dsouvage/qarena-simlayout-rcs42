from clique_bound import *
from moves import maskQ

def price_bound(rows,graph,proof,active):
    y=proof['prices']
    need(len(y)==G and all(type(v)==int for v in y),"prices")
    need(all(y[i]==0 for i in indices(ALL^active)),"price outside stage")
    value=[sum(y[g] for g in indices(a)) for a,w in rows]
    lb=sum(y)
    for group,price in proof['cliques']:
        C=bits(group)
        need(len(group)==C.bit_count() and type(price)==int and price>0,"clique")
        for j in group:
            need(not C&~graph[j],"nonconflict")
            value[j]-=price
        lb-=price
    hi=[0]*7
    for j,(a,w) in enumerate(rows):
        hi[w]=max(hi[w],value[j])
    for w in range(2,7):
        for p in range(2,w-1):
            hi[w]=max(hi[w],hi[p]+hi[w-p])
    return lb,hi,value


def parts(w,start=2):
    if w==0:
        yield ()
        return
    for i in range(start,w+1):
        for more in parts(w-i,i):yield (i,)+more


def candidates(rows,bounds,sizes,slack):
    # Component prices add across disconnected kernels. Each pair of
    # components must use disjoint wires and be incomparable.
    up=[union(UP[g] for g in indices(a)) for a,w in rows]
    down=[union(DN[g] for g in indices(a)) for a,w in rows]
    labels=[maskQ(a) for a,w in rows]
    by_width=[[] for _ in range(7)]
    debits=[]
    for j,(a,w) in enumerate(rows):
        d=tuple(h[w]-v[j] for _,h,v in bounds)
        debits.append(d)
        if all(x<=y for x,y in zip(d,slack)):by_width[w].append(j)
    def fill(pattern,w,A,exclude,used,price,previous=-1):
        if not pattern:
            yield A,w,price
            return
        r=pattern[0]
        for i in by_width[r]:
            if i<=previous:continue
            a=rows[i][0]
            if a&exclude or labels[i]&used:continue
            if not all(x+y<=v for x,y,v in zip(price,debits[i],slack)):continue
            nxt=tuple(x+y for x,y in zip(price,debits[i]))
            yield from fill(pattern[1:],w,A|a,exclude|up[i]|down[i],used|labels[i],nxt,
                            i if len(pattern)>1 and pattern[1]==r else -1)
    for w in range(2,7):
        if not sizes[w]:continue
        for pattern in parts(w):
            reserve=tuple(h[w]-sum(h[r] for r in pattern) for _,h,v in bounds)
            if all(x<=s for x,s in zip(reserve,slack)):
                yield from fill(pattern,w,0,0,0,reserve)


def exhaustive(rows,bounds,active,sizes,slack,limit):
    cand=list(candidates(rows,bounds,sizes,slack))
    if union(a for a,_,_ in cand)!=active:return None,0,len(cand)
    graph,by=make_graph([(a,w) for a,w,_ in cand])
    ids=[0]*7
    for j,(a,w,_) in enumerate(cand):ids[w]|=1<<j
    stats=[0]
    track=sorted(range(len(slack)),key=lambda i:slack[i])[:4]
    costs=[tuple(d[i] for i in track) for a,w,d in cand]
    init=tuple(slack[i] for i in track)
    from bisect import bisect_right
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
    def visit(left,allowed,counts,remaining,chosen):
        stats[0]+=1
        if stats[0]>limit:raise RuntimeError(("node budget",limit,sizes))
        if not left:
            if not sum(counts):
                valid=topology_stage(chosen)
                if valid:return valid
            return None
        for rem,(keys,vals) in zip(remaining,cuts):
            if rem<0:return None
            allowed &= vals[bisect_right(keys,rem)-1]
        bound=len(cand)+1
        for w in range(2,7):
            if not counts[w]:continue
            row=ids[w]&allowed
            k=row.bit_count()
            if k<counts[w]:return None
            if k==counts[w]:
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
            a,w,_=cand[j]
            next_counts=list(counts)
            next_counts[w]-=1
            ok=allowed&~graph[j]
            if not next_counts[w]:ok&=~ids[w]
            r=visit(left^a,ok,next_counts,tuple(u-v for u,v in zip(remaining,costs[j])),
                    chosen+[a])
            if r:return r
        return None
    return visit(active,(1<<len(cand))-1,sizes,init,[]),stats[0],len(cand)


def topology_stage(groups):
    left=union(groups)
    todo=groups.copy()
    order=[]
    while todo:
        for a in todo:
            if not ((left^a)&union(PRE[i] for i in indices(a))):
                left^=a
                todo.remove(a)
                order.append(a)
                break
        else:return None
    return order
