from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))

"""Independent cross-checks for the full-exchange extension."""
from full_prices import *
from full_routes import aggregate,direct_columns,enough

def check_lanes():
    for q in range(32):
        for mask in ((1<<32)-1,0x6ae8c271,0):
            planes=[bits(x for x in range(32)if x>>k&1)for k in range(5)]
            carry=add_bits(planes,q,mask)
            for x in range(32):
                expected=x+(q if mask>>x&1 else 0)
                got=sum((a>>x&1)<<k for k,a in enumerate(planes))+((carry>>x&1)<<5)
                need(got==expected,'carry',x,q,mask)
    print('PASS all five-bit additions',flush=True)
    for shift in range(42):
        masks=[bits(n for n in range(43) if (j+shift)%42<n)for j in range(42)]
        need(enough(masks)==bits(range(9,43)),'nine-wire threshold',shift)
    print('PASS all counts in the nine-wire threshold',flush=True)

def compare_routes():
    seen=0
    def actual(l,r):
        nonlocal seen
        values=direct_columns(l,r)
        seen+=values[1]
        return values
    data=aggregate(actual)
    print('PASS direct greedy on',seen,'middle blocker assignments',flush=True)
    return data

def scalar(w,reference,record,keys,scope=(ALL,)*4):
    price=w.proof
    L,p=price.validate(record)
    y,order,tolls,regions=record
    base=sum(y)
    common=[0]*len(price.rows)
    for rows,c in tolls:
        base-=c
        for j in rows:common[j]-=c
    for mode,T,terms in regions:
        base+=price.regions[mode,T].minimum(terms)
        keys_in_order=dict.fromkeys(A&T for A,width in price.rows if A&T)
        charges=dict(zip(keys_in_order,terms,strict=True))
        for j,(A,width) in enumerate(price.rows):common[j]+=charges.get(A&T,0)
    need(base==L,'constant price')
    for t in range(4):
        z=y.copy()
        for i,j,s,amount in order:
            if t<=s:
                z[j]+=amount
                z[i]-=amount
        raw=[common[r]+sum(z[g] for g in indices(A))for r,(A,width) in enumerate(price.rows)]
        need(p[t]==raw,'direct row sums',t)
    h=price.caps(p,reference)
    base=max(max(2*v[2],v[2]+v[3],v[4],v[5])for v in h)
    high=(L-1)//65
    slack=L-1-65*base
    strict=[caps(v,high)for v in h]
    basic=[caps(v,base)for v in h]
    for i in keys:
        V=[a&b for a,b in zip(w.data[i],scope)]
        ok=True
        extra=defaultdict(int)
        for t in range(4):
            for j,(row,width)in enumerate(price.rows):
                if row&~V[t]:continue
                ok&=p[t][j]<=strict[t][width]
                over=p[t][j]-basic[t][width]
                if over>0:
                    g=min(indices(row&~reference[t]))
                    extra[g]=max(extra[g],over)
        lift=not extra or (slack>0 and sum(-((-31*x)//slack)for x in extra.values())<=31)
        yield i,ok or lift

def scalar_tree(w,node,keys,scope=(ALL,)*4):
    # Recompute both children independently, with one ordinary integer
    # per window instead of branching over packed disjunctions.
    closed={i for i in keys if union(a&b for a,b in zip(w.data[i],scope))!=ALL}
    if node is None:return closed
    if len(node)==2:
        return closed|{i for i,ok in scalar(w,*node,keys-closed,scope)if ok}
    i,s,left,right=node
    early=list(scope)
    late=list(scope)
    for j in range(G):
        if i==j or DN[j]>>i&1:
            for t in range(s+1,4):early[t]&=~(1<<j)
        if i==j or UP[j]>>i&1:
            for t in range(s+1):late[t]&=~(1<<j)
    a=scalar_tree(w,left,keys-closed,early)
    b=scalar_tree(w,right,keys-closed,late)
    return closed|(a&b)

def check_prices(data):
    w=Windows(data,Prices())
    count=0
    def leaves(tree):
        if tree is None:return
        if len(tree)==2:
            yield tree
        else:
            yield from leaves(tree[2])
            yield from leaves(tree[3])
    compared=False
    for tree in trees(HERE/'full-prices.xz'):
        if not compared and len(tree)==4 and 2<=sum(1 for _ in leaves(tree))<=6:
            yes=branch(w,tree,w.full,[0,0])
            keys=set(range(0,len(data),len(data)//25))
            for mask in (yes,w.full^yes):
                if mask:keys.update([mask.bit_length()-1,(mask&-mask).bit_length()-1])
            need(scalar_tree(w,tree,keys)=={i for i in keys if yes>>i&1},'scalar tree')
            print('PASS independent branch comparison on',len(keys),'windows',flush=True)
            compared=True
        if count>=12 and compared:break
        if count>=12:continue
        for V,rec in leaves(tree):
            yes=priced(w,(ALL,)*4,V,rec,w.full)
            keys={0,1,11,99,1001,len(data)//2,len(data)-1}
            for mask in [yes,w.full^yes]:
                if mask:
                    keys.update([mask.bit_length()-1,(mask&-mask).bit_length()-1])
            for k,ok in scalar(w,V,rec,keys):
                need(ok==bool(yes>>k&1),'scalar price',count,k)
            count+=1
            if count>=12:break
    need(count==12 and compared,'insufficient price records')
    print('PASS scalar comparison for',count,'integer prices',flush=True)

def run():
    import verify
    start=time.perf_counter()
    verify.check_files()
    check_lanes()
    data=compare_routes()
    check_prices(data)
    print('PASS supplementary checks',round(time.perf_counter()-start,3),flush=True)

if __name__=='__main__':run()
