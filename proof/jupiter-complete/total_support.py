"""Integer bounds on communication challengers and the one-stationary route family."""
from exact_support import *
from route_probe import progress,picks,proof,obj
from total_one import run as window_rows,pre
from boundaries import options,boundaries
from stage_proof import price_bound,topology_stage
from local_prices import trial,catalog
from itertools import combinations_with_replacement
from functools import reduce
from operator import and_

P=HERE/'total-duals'
NCHUNK=1600
INC=Fraction(11140153930111,1046875000000)
FIRST=2*M.exchange(9,7,(0,1))+M.exchange(8,6,(0,1))
ZERO=3*M.exchange(9,7,(0,1))



def extend(graph,cl):
    options=(1<<len(graph))-1
    for i in indices(cl):
        options &= graph[i]
    options &= ~cl
    while options:
        if options.bit_count()>64:
            i=options.bit_length()-1
        else:
            i=max(indices(options),key=lambda j:(graph[j]&options).bit_count())
        cl |= 1<<i
        options &= graph[i]
        options ^= 1<<i
    return cl


def cliques(rows,graph,by):
    missing=[graph[j] & ~union(by[i] for i in indices(a)) for j,(a,w) in enumerate(rows)]
    cliques=[]
    for i in sorted(range(len(rows)),key=lambda j:-missing[j].bit_count()):
        while missing[i]:
            j=missing[i].bit_length()-1
            clique=extend(graph,(1<<i)|(1<<j))
            cliques.append(clique)
            inv=~clique
            for j in indices(clique):
                missing[j]&=inv
    return cliques


def model(inc,low):
    target=inc-low
    fees={(h,m):M.exchange(h+m.bit_count(),h,tuple(indices(m))) for h in range(8)
          for m in range(4) if h or m}
    net=[k for k in fees if k[0]]
    dev=min(c for (h,m),c in fees.items() if not h)
    need(7*min(fees[k] for k in net)>target,'seven')
    need(5*min(fees[k] for k in net)+min(fees[k] for k in net if k[0]>=2)>target,'six')
    need(2*min(fees[k] for k in net if k[0]>=5)+min(fees[k] for k in net if k[0]==7)+dev>target,
         'three + device')
    minima=[]
    for p in [4,5]:
        direct=extra=Fraction(100)
        best=None
        for pat in combinations_with_replacement(net,p):
            if sum(k[0] for k in pat)<14:continue
            cost=sum(fees[k] for k in pat)
            extra=min(extra,cost+dev)
            if any(sum(k[1]>>bit&1 for k in pat)<2 for bit in [0,1]):continue
            # With two one-position exchanges, merge across both. Each
            # of the resulting three stages retains at least 7 nonlocal
            # positions, even if both merged boundaries are adjacent.
            if p==4 and pat.count((1,0))>=2:continue
            if cost<direct:
                best=pat
                direct=cost
        print(p,'network-only lower',direct,float(direct),best,'plus device lower',float(extra))
        need(min(direct,extra)>target,'four or five')
        minima.append(min(direct,extra))
    full=fees[7,3]
    ret=[]
    for (h,m),cost in fees.items():
        if h+m.bit_count()<7:continue
        charge=2*full+cost
        if charge<=target:
            stat=9-h-m.bit_count()
            print('possible middle',h,m,'fixed',stat,'comm',float(charge),'kernel budget',float(inc-charge))
            ret.append((stat,charge))
    return ret


def dominate(rows):
    buckets=defaultdict(set)
    for a,b,c,d in rows:
        buckets[a,d].add(b|(c<<G))
    result=[]
    for (a,d),group in sorted(buckets.items()):
        marked=set()
        by=[0]*(2*G)
        for key in sorted(group,key=lambda q:(-q.bit_count(),q)):
            code=(1<<len(marked))-1
            for j in indices(key):
                code&=by[j]
                if not code:break
            if code:continue
            keep=1<<len(marked)
            for j in indices(key):by[j]|=keep
            marked.add(key)
            result.append((a,key&ALL,key>>G,d))
    return result


def batch_values(rows,cases,cliques,records):
    # All columns' caps remain valid. Components outside the current E
    # can only enlarge them and do not have to be detected.
    dom=union(a for a,w in rows)
    ids=list(indices(dom))
    incidence=[np.array([j for j,(A,w) in enumerate(rows) if A>>i&1],dtype=np.int32) for i in ids]
    weights=np.array([w for A,w in rows])
    graph,_=make_graph(rows)
    for c in cliques:
        m=bits(c)
        need(c and len(c)==m.bit_count() and all(not m & ~graph[j] for j in c),'clique')
    vals={}
    for k in range(0,len(cases),128):
        active=cases[k:k+128]
        price=[]
        toll=[]
        total=[]
        position=[]
        for m in active:
            position.append(len(price))
            for y,terms in records[str(m)]:
                need(len(y)==len(ids) and all(type(v)==int and abs(v)<=10**8 for v in y),'prices')
                need(len(terms)<=5000 and all(type(w)==int and 0<w<=2*10**8 and 0<=i<len(cliques)
                                              for i,w in terms),'tolls')
                price.append(y)
                toll.append(terms)
                total.append(sum(v for i,v in zip(ids,y) if m>>i&1)-sum(w for i,w in terms))
        position.append(len(price))
        y=np.array(price,dtype=np.int64)
        val=np.zeros((len(rows),len(y)),dtype=np.int64)
        for i,cols in enumerate(incidence):val[cols]+=y[:,i]
        debit=defaultdict(list)
        for i,terms in enumerate(toll):
            for j,w in terms:debit[j].append((i,w))
        for j,terms in debit.items():
            raw=np.zeros(len(y),dtype=np.int64)
            for i,w in terms:raw[i]+=w
            val[cliques[j]]-=raw
        hi=np.zeros((7,len(y)),dtype=np.int64)
        for w in range(2,7):
            hi[w]=np.maximum(0,val[weights==w].max(axis=0))
            for q in range(2,w-1):hi[w]=np.maximum(hi[w],hi[q]+hi[w-q])
        s=hi[2:6].max(axis=0)
        need(s.min()>0,'scale')
        lower=(np.array(total)[:,None]-hi[6][:,None]*np.arange(21)+s[:,None]-1)//s[:,None]
        for j,m in enumerate(active):
            take=lower[position[j]:position[j+1]].max(axis=0)
            vals[m]=np.maximum(take,0).tolist()
    return vals


def endpoints(data,tag):
    start=time.perf_counter()
    allgroups=list(blocks(6))
    tables=[]
    for t,cases in enumerate(boundaries(data)):
        full=union(cases)
        cols=[(a,w) for a,w in allgroups if not a&~full]
        store={}
        for j in range(0,len(cases),NCHUNK):
            path=P/f'{tag}-{t}-{j}.zlib'
            sel=cases[j:j+NCHUNK]
            raw=json.loads(zlib.decompress(path.read_bytes()))
            store.update(batch_values(cols,sel,raw['cliques'],raw['proofs']))
            print('endpoint',tag,t,len(store),len(cases),'elapsed',round(time.perf_counter()-start,3),flush=True)
        print('counts',t,Counter(min(a+2*b for b,a in enumerate(v)) for v in store.values()),flush=True)
        tables.append(store)
    return tables


def mids(data):
    union1=union(row[1] for row,o in data)
    union2=union(row[2] for row,o in data)
    return [(a,w) for a,w in blocks(6) if not a&~union1 or not a&~union2]


def check_mixed(rows,graph,counts,cert):
    y=cert['prices']
    lb,w,_=price_bound(rows,graph,cert,ALL)
    small=max(w[2:6])
    big=max(w[6],cert['minimum'])
    for table in counts:
        penalty=[]
        for active,values in table.items():
            lowest=min(small*a+big*b for b,a in enumerate(values))
            need(lowest<=(len(values)*big),"missing large b")
            penalty.append(lowest-sum(y[i] for i in indices(active)))
        lb+=min(penalty)
    w[6]=big
    return lb,w


def check_score(bounds,charge):
    values=[]
    for b in range(36):
        a=max([0]+[-(-(lb-b*h[6])//max(h[2:6])) for lb,h in bounds])
        score=Fraction((a+2*b)*C-b*DIFF,DEN)
        values.append((score,a,b))
    bad=[(a,b,a+2*b) for v,a,b in values if v+charge<INC]
    print('least',min(values),float(min(values)[0]),'target',float(INC-charge),'remaining',bad,flush=True)
    return bad


class Projections:
    def __init__(self,rows,counts,records):
        graph,_=make_graph(rows)
        self.table=counts
        self.ends=[list(c) for c in counts]
        base=[]
        caps=[]
        for d in records:
            lb,h,_=price_bound(rows,graph,d,ALL)
            base.append(lb)
            caps.append((max(h[2:6]),max(h[6],d.get('minimum',0))))
        self.base=np.array(base,dtype=np.int64)
        self.s,self.w=np.array(caps,dtype=np.int64).T
        self.agent=np.array([d['prices'] for d in records],dtype=np.int64)
        # Bound all count and cap products before batching the endpoint test.
        need(all(type(v) is int and 0<=v<=G for table in counts for row in table.values() for v in row),
             'endpoint counts')
        need(all(0<s<10**12 and 0<b<10**12 for s,b in caps),'batch caps')
        self.ncounts=[np.array(list(c.values()),dtype=np.int64) for c in counts]
        self.fee=[np.array([-self.agent[:,list(indices(m))].sum(axis=1) for m in z],dtype=np.int64) for z in self.ends]

    def live(self,a,b,e,f,verbose=True,exact=True):
        limits=a*self.s+(b-e-f)*self.w-self.base
        fees=[self.fee[t]+self.ncounts[t][:,j,None]*self.s for t,j in enumerate((e,f))]
        selected=[np.arange(len(v)) for v in fees]
        while True:
            last=tuple(map(len,selected))
            for t in (0,1):
                if not len(selected[t]):break
                floor=fees[t][selected[t]].min(axis=0)
                drop=selected[1-t]
                selected[1-t]=drop[np.all(fees[1-t][drop]+floor<=limits,axis=1)]
            if not all(map(len,selected)):return None
            if tuple(map(len,selected))==last:break
        X,Y=selected
        if verbose:print('possible',a,b,'at',e,f,len(X),len(Y),len(X)*len(Y),flush=True)
        if not exact:return selected
        first=[]
        second=[]
        for k in range(0,len(X),250):
            row=X[k:k+250]
            active=np.ones((len(row),len(Y)),dtype=np.bool_)
            for j,l in enumerate(limits):
                active&=fees[0][row,j,None]+fees[1][Y,j]<=l
            r,c=np.where(active)
            first.extend(row[r])
            second.extend(Y[c])
        if verbose:print('aggregate',len(first),len(set(first)),len(set(second)),flush=True)
        return np.array(first),np.array(second)


class PairScreen:
    def __init__(self,data,counts):
        self.data=data
        self.all=(1<<len(data))-1
        self.counts=counts
        self.ends=[list(v) for v in counts]
        self.dom=[union(v) for v in counts]
        need(not self.dom[0]&self.dom[1],'end overlap')
        self.lo=[]
        self.hi=[]
        for t in (0,1):
            rows=defaultdict(int)
            for j,(v,o) in enumerate(data):
                a,b=options(v,2*t)
                if t:a,b=ALL^b,ALL^a
                rows[a,b]|=1<<j
            self.lo.append({g:union(r for (a,b),r in rows.items() if not a>>g&1) for g in indices(self.dom[t])})
            self.hi.append({g:union(r for (a,b),r in rows.items() if b>>g&1) for g in indices(self.dom[t])})
    @lru_cache(6500)
    def ids(self,t,e):
        m=self.ends[t][e]
        flags=self.all
        for g in indices(m):flags&=self.hi[t][g]
        for g in indices(self.dom[t]^m):flags&=self.lo[t][g]
        return flags
    def rows(self,obj,bad,verbose=True):
        total=[]
        for a,b in bad:
            for e in range(b+1):
                for f in range(b-e+1):
                    pair=obj.live(a,b,e,f,verbose=False)
                    if pair is None:continue
                    x,y=pair
                    n=len(total)
                    L={int(j):self.ids(0,int(j)) for j in set(x)}
                    R={int(j):self.ids(1,int(j)) for j in set(y)}
                    for i,j in zip(x,y):
                        i,j=int(i),int(j)
                        if not L[i]&R[j]:continue
                        aset=self.ends[0][i]
                        dset=self.ends[1][j]
                        p=self.counts[0][aset][e]
                        q=self.counts[1][dset][f]
                        total.append((i,j,a-p-q,b-e-f,e,f))
                    if verbose:print('cases',a,b,'ends',e,f,'independent',len(x),'shared',len(total)-n,flush=True)
        return total


class Counts:
    def __init__(self,counts):
        self.counts=counts
        self.ends=[list(v) for v in counts]
        self.dom=[union(v) for v in counts]
        self.cols=[[(a,w) for a,w in catalog() if not a&~m] for m in self.dom]
        self.gates=[[list(indices(a)) for a,w in cols] for cols in self.cols]
    @lru_cache(20)
    def sample(self,t,j):
        return json.loads(zlib.decompress((P/f'one-{t}-{j}.zlib').read_bytes()))
    def restrict(self,t,i):
        m=self.ends[t][i]
        group=self.sample(t,i//NCHUNK*NCHUNK)
        keep=[j for j,(a,w) in enumerate(self.cols[t]) if not a&~m]
        rows=[self.cols[t][j] for j in keep]
        out=[]
        for price,toll in group['proofs'][str(m)]:
            y=[0]*G
            for g,w in zip(indices(self.dom[t]),price):y[g]=w
            value=sum(y[g] for g in indices(m))
            debit=[0]*len(self.cols[t])
            for c,p in toll:
                value-=p
                for j in group['cliques'][c]:debit[j]+=p
            values=[sum(y[g] for g in self.gates[t][j])-debit[j] for j in keep]
            high=[0]*7
            for v,(a,w) in zip(values,rows):high[w]=max(high[w],v)
            for w in range(2,7):
                for q in range(2,w-1):high[w]=max(high[w],high[q]+high[w-q])
            out.append((value,high,values))
        return rows,out
    def run(self,t,i,b):
        m=self.ends[t][i]
        a=self.counts[t][m][b]
        rows,bounds=self.restrict(t,i)
        sol,n,c=trial(rows,bounds,m,a,b,limit=50000,columns=7000)
        tag='yes' if sol else 'no' if n>=0 else 'limit'
        return tag,n,c


def filtered(cases,excluded):
    return [k for k in cases if (0,k[0],k[4]) not in excluded and (1,k[1],k[5]) not in excluded]


class Routes:
    def __init__(self,data,ps,rows):
        self.ps=ps
        self.rows=rows
        self.all=ps.all
        pos=[]
        for t in (1,2):
            group=defaultdict(int)
            for j,(v,o) in enumerate(data):group[v[t]]|=1<<j
            pos.append([union(f for m,f in group.items() if m>>g&1) for g in range(G)])
        def where(A):
            return union(reduce(and_,(v[i] for i in indices(A))) for v in pos)
        self.col=[where(A) for A,w in rows]
        self.small=bits(j for j,(A,w) in enumerate(rows) if w<6)
        self.full=(1<<len(rows))-1
    def support(self,labels):
        flags=0
        for i,j,*rest in labels:flags|=self.ps.ids(0,i)&self.ps.ids(1,j)
        masks=bits(j for j,m in enumerate(self.col) if m&flags)
        return masks if any(z[3] for z in labels) else masks&self.small


def check(tree,labels,rows,graph,fam,support,ends):
    y=tree['prices']
    need(len(y)==G and all(type(v)==int for v in y),'prices')
    value=[sum(y[i] for i in indices(a)) for a,w in rows]
    lb=sum(y)
    for ci,price in tree['cliques']:
        need(type(price)==int and price>0,'price')
        mask=fam[ci]
        for j in indices(mask):
            need(not mask&~graph[j],'clique')
            value[j]-=price
        lb-=price
    h=[0]*7
    for j in indices(support):
        w=rows[j][1]
        h[w]=max(h[w],value[j])
    for w in range(2,7):
        for q in range(2,w-1):h[w]=max(h[w],h[q]+h[w-q])
    S=max(h[2:6])
    X={i:sum(y[g] for g in indices(ends[0][i])) for i in {z[0] for z in labels}}
    Y={j:sum(y[g] for g in indices(ends[1][j])) for j in {z[1] for z in labels}}
    margins=[lb-X[i]-Y[j]-a*S-b*h[6] for i,j,a,b,e,f in labels]
    return margins


def sidekey(k,ends,counts,choice):
    i,j,a,b,e,f=k
    if choice==-1:return int(b>0)
    if choice==-2:return int(counts[0][ends[0][i]][e])
    if choice==-3:return int(counts[1][ends[1][j]][f])
    if choice==-4:return int(a)
    return (ends[0][i]|ends[1][j])>>choice&1


def route_data():
    # Both outer sets are disjoint from the fixed middle wire. The chain
    # test supplies even smaller safe supersets of the two outer choices.
    missing=proof.forbidden_chain_complement(obj)
    labels=set()
    for q in (35,36,41):
        a=sum(1<<i for i,row in enumerate(missing) if row[q].bit_count()>=9)
        d=sum(1<<i for i in range(42) if sum(row[q]>>i&1 for row in missing)>=9)
        for reverse,(zone,maximal) in enumerate(zip((a,d),pre(q))):
            pool=[bits(j for j,v in enumerate(maximal) if v>>g&1) for g in range(G)]
            for off in picks(zone,9):
                raw=progress(off,reverse)
                active=(1<<len(maximal))-1
                for g in indices(raw):active&=pool[g]
                need(active,'uncovered outer set')
        labels.update(window_rows(q))
    reps=dominate(labels)
    by=defaultdict(list)
    for a,b,c,d in reps:by[a,d].append(b|(c<<G))
    indexes={}
    for outer,S in by.items():
        common=reduce(and_,S)
        variable=union(S)^common
        index={g:bits(j for j,v in enumerate(S) if v>>g&1) for g in indices(variable)}
        indexes[outer]=(common,index,(1<<len(S))-1)
    for a,b,c,d in labels:
        base,index,active=indexes[a,d]
        for g in indices((b|(c<<G))&~base):active&=index[g]
        need(active,'uncovered route')
    need(len(reps)==48720,'window count')
    return [(v,None) for v in reps]


def coarse(data,rows,counts):
    global_cuts=read(P/'one-global.json')
    graph,_=make_graph(rows)
    bd=[]
    for p in global_cuts:
        need(all(type(y)==int and abs(y)<=10**9 for y in p['prices']),'domain')
        need(type(p['minimum'])==int and 0<p['minimum']<=10**9,'wide denominator')
        need(sum(v for c,v in p['cliques'])<10**12,'charge')
        lower,h=check_mixed(rows,graph,counts,p)
        need(0<max(h[2:6])<10**12 and 0<h[6]<10**12,'cap')
        bd.append((lower,h))
    bad=check_score(bd,FIRST)
    need(bad==[(65,0,65),(63,1,65),(58,4,66)],'critical sizes')
    for a,b,u in bad:
        need(Fraction((u+1)*C-b*DIFF,DEN)+FIRST>INC,'upper size')
        need(any(lb>(a-1)*max(h[2:6])+b*h[6] for lb,h in bd),'minimum occupancy')
    problem=Projections(rows,counts,global_cuts)
    ps=PairScreen(data,counts)
    cases=ps.rows(problem,[(a,b) for a,b,u in bad])
    need(len(cases)==37403,'critical pairs')
    return ps,cases


def exclusions(counts,cases):
    ctr=Counts(counts)
    path=P/'attempts.json'
    excluded=set()
    nodes=0
    for k,data in read(path):
        if data[0]!='no':continue
        t,i,b=k
        need(t in (0,1) and 0<=i<len(ctr.ends[t]) and 0<=b<=4,'attempt')
        tag,n,c=ctr.run(t,i,b)
        need(tag=='no' and n>=0,'omitted endpoint')
        nodes+=n
        excluded.add(tuple(k))
    labels=filtered(cases,excluded)
    need(len(excluded)==157 and len(labels)==17274,'residual count')
    print('endpoint exclusions',len(excluded),'nodes',nodes,'remaining',len(labels),flush=True)
    return labels


def resolve_tree(data,rows,counts,ps,cases):
    routes=Routes(data,ps,rows)
    ends=ps.ends
    graph,by=make_graph(rows)
    fam=cliques(rows,graph,by)
    tree={tuple(path):v for path,v in json.loads(zlib.decompress((P/'resolution.zlib').read_bytes()))}
    used=set()
    def recurse(labels,path=()):
        cert,code=tree[path]
        used.add(path)
        support=routes.support(labels)
        margins=check(cert,labels,rows,graph,fam,support,ends)
        left=[k for k,v in zip(labels,margins) if v<=0]
        if not left:return
        need(type(code)==int and -4<=code<G,'missing branch')
        groups=defaultdict(list)
        for k in left:groups[sidekey(k,ends,counts,code)].append(k)
        need(len(groups)>=2,'degenerate split')
        for key,sub in groups.items():recurse(sub,path+(key,))
    recurse(cases)
    need(len(used)==len(tree)==15,'residual tree')
    print('covered every one-stationary case using',len(tree),'integer price records',flush=True)


def verify_one():
    start=time.perf_counter()
    data=route_data()
    counts=endpoints(data,'one')
    need(list(map(len,counts))==[24182,4347],'endpoints')
    rows=mids(data)
    ps,cases=coarse(data,rows,counts)
    labels=exclusions(counts,cases)
    resolve_tree(data,rows,counts,ps,labels)
    print('PASS one stationary position at the middle exchange',round(time.perf_counter()-start,3),flush=True)


def split6(A):
    q=maskQ(A)
    for j in indices(q):
        rem=A&AT[j]
        rem|=A&union(DN[i] for i in indices(rem))
        if maskQ(rem)!=q:return A^rem,rem
    raise ValueError(A)


def split45(A):
    if A.bit_count()>4:return
    for j in indices(A):
        if UP[j]&A and DN[j]&A:continue
        if maskQ(A^(1<<j)).bit_count()<=3:return 1<<j,A^(1<<j)


def components(a):
    while a:
        q=a&-a
        while True:
            add=union(TOUCH[j] for j in indices(q))&a&~q
            if not add:break
            q|=add
        yield q
        a^=q


def normalized(g):
    w=maskQ(g).bit_count()
    if w<=3:
        yield from components(g)
        return
    if w==6:
        A,B=split6(g)
        yield from normalized(A)
        yield from normalized(B)
        return
    for A in components(g):
        if maskQ(A).bit_count()>=4 and (parts:=split45(A)):
            for sub in parts:yield from components(sub)
        else:yield A


def rows5():
    return [(A,w) for A,w in blocks(5) if w<=3 or not split45(A)]


def validate():
    rows=rows5()
    allowed={A for A,w in rows}
    for A,w in blocks(6):
        X=list(normalized(A))
        need(all(m in allowed for m in X),'normalized')
        sizes=[maskQ(m).bit_count() for m in X]
        n23=sum(u<4 for u in sizes)
        n45=len(sizes)-n23
        cap=2 if w==6 else 1
        need(n45+sizes.count(3)<=cap and 2*n45+n23<=2*cap,'cap')
        need(union(X)==A and sum(t.bit_count() for t in X)==A.bit_count() and topology_stage(X),'partition')
    print('normalized',len(rows),'columns',Counter(w for A,w in rows),flush=True)
    return rows


class Region:
    def __init__(self,area,rows):
        need(0<area<=ALL,'area')
        groups=defaultdict(list)
        for j,(A,w) in enumerate(rows):
            if A&area:groups[A&area].append(j)
        self.columns=list(groups.values())
        states=sorted(ideal_sets(area),key=int.bit_count)
        need(states[0]==0 and states[-1]==area and len(states)==len(set(states)),'order')
        ids={x:i for i,x in enumerate(states)}
        self.arcs=[]
        for x in states[1:]:
            nxt=[(ids[x^q],j) for j,q in enumerate(groups) if not q&~x and x^q in ids]
            need(nxt,'missing predecessor')
            self.arcs.append(nxt)
    def minimum(self,price):
        need(len(price)==len(self.columns) and all(type(v)==int for v in price),'region labels')
        d=[0]
        for arc in self.arcs:d.append(min(d[i]+price[j] for i,j in arc))
        return d[-1]


def projected_cost(rows,graph,payload,regions,support=None):
    if support is None:support=(1<<len(rows))-1
    y,tolls,groups=payload
    need(len(y)==G and all(type(v)==int for v in y),'prices')
    value=[sum(y[i] for i in indices(a)) for a,w in rows]
    lb=sum(y)
    for mask,amount in tolls:
        need(type(mask)==int and 0<mask<1<<len(rows) and type(amount)==int and amount>0,'toll')
        for j in indices(mask):
            need(not mask&~graph[j],'conflict')
            value[j]-=amount
        lb-=amount
    for area,terms,z in groups:
        if area not in regions:regions[area]=Region(area,rows)
        r=regions[area]
        need(type(z)==int and r.minimum(terms)==z,'region minimum')
        lb+=z
        for col,cost in zip(r.columns,terms):
            if cost:
                for j in col:value[j]+=cost
    h=[0]*6
    for j in indices(support):
        w=rows[j][1]
        h[w]=max(h[w],value[j])
    return lb,max(h[4],h[5],2*h[2],h[2]+h[3])


def verify_projection(rows):
    p=json.loads(zlib.decompress((HERE/'proof64-bound.zlib').read_bytes()))
    graph,by=make_graph(rows)
    mapping={}
    lower,S=projected_cost(rows,graph,p,mapping)
    print('projected inequalities',len(mapping),'price',lower,'unit cap',S,'bound',Fraction(lower,S),flush=True)
    need(lower>64*S,'unit floor')
    return 65
