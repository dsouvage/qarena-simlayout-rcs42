from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))

from frontier_support import *
from wide_support import matrix
from types import SimpleNamespace
from verify_project import validate,verify_projection
from layer_check import Prices
from total_windows import raw,dominant
from layer_cover import Windows,lifted
from pathlib import Path
import verify as exchange

F_TOTAL=F_OPT+F_COMM

def records(path):
    import lzma
    cliques=[]
    with lzma.open(path,'rb')as f:
        for raw in f:
            row=json.loads(raw)
            if row[0]=='clique':
                cliques.append(row[1])
            else:
                need(row[0]=='price','record type')
                _,V,y,order,tc,prices=row
                need(all(type(i)==int and 0<=i<len(cliques)for i,p in tc),'clique index')
                yield V,[y,order,[[cliques[i],p]for i,p in tc],prices]

def labels_global():
    verify_projection(validate())
    cols=catalog()
    graph,_=make_graph(cols)
    hist=json.loads(zlib.decompress((FROOT/'global-prices.zlib').read_bytes()))
    bd=[price_bound(cols,graph,p,ALL) for p in hist]
    need(FC[6]>=2*FC[2],'unit price')
    allrows=grouped(bd,int(F_OPT*F_DEN))
    return [(fee,m,k,b,m+k+2*b)for fee,m,k,b in allrows if m+k+2*b>=65]


def total_classes(labels):
    lower=Fraction(labels[0][0],F_DEN)
    budget=F_TOTAL-lower
    print('kernel floor',lower,'communication ceiling',budget,flush=True)
    fees={(h,m):F_M.exchange(h+m.bit_count(),h,tuple(indices(m)))for h in range(8)for m in range(8)if h or m}
    h0={h:min(fees[h,m]for m in range(8))for h in range(1,8)}
    low=min(h0.values())
    need(7*low>budget and 5*low+min(h0[h]for h in range(2,8))>budget,'six or more')
    network={}
    for p in [4,5]:
        network[p]=min(sum(h0[h] for h in seq) for seq in itertools.combinations_with_replacement(h0,p)if sum(seq)>=14)
    dev=fees[0,1]
    other=min(fees[0,i]for i in range(2,8))
    need(dev<other and network[5]>budget and network[4]+dev>budget,'network with device')
    rates={(h,d):min(fees[h,m]for m in range(8)if m.bit_count()==d)for h in range(1,8)for d in range(4)}
    four=min(sum(rates[k]for k in a)for a in itertools.combinations_with_replacement(rates,4)
             if sum(k[0]for k in a)>=14 and sum(sorted(map(sum,a))[:2])>3)
    need(four>budget,'four network-only')
    net3=2*min(h0[h]for h in range(5,8))+h0[7]
    need(net3+min(2*dev,other)>budget,'three with more device swaps')
    middle=min(v for (h,m),v in fees.items()if h+(m&6).bit_count()>=7)
    single=2*min(fees[7,j]for j in [6,7])+middle+dev
    need(single>budget,'three and one device swap')
    print('four minimum',four,'three plus one device',single,flush=True)
    remaining=[]
    for stat in (2,1,0):
        comm=2*fees[7,7]+min(v for (h,m),v in fees.items()if h+m.bit_count()==10-stat)
        if stat==2:
            need(comm==F_COMM,'two stationary')
            continue
        keep=[x for x in labels if x[0]<(F_TOTAL-comm)*F_DEN]
        if stat==1:
            need(all(u<=66 for fee,m,k,b,u in keep),'one stationary counts')
        else:
            need(all(7*u-m<=7*65 for fee,m,k,b,u in keep),'full changes counts')
        print('stationary',stat,'communication',comm,'histograms',len(keep),'units',Counter(x[-1]for x in keep),flush=True)
        remaining.append(comm)
    return remaining

def certified_endpoints(ep):
    out=[]
    for side in range(2):
        cert=bank(f'f1-price-{side}')
        masks=list(ep.counts[side])
        need(len(cert['records'])==2*len(masks),'endpoint price records')
        U=ep.univ[3*side]
        view=SimpleNamespace(univ=[0,U,U])
        result={}
        for b in range(0,len(masks),480):
            batch=masks[b:b+480]
            recs=cert['records'][2*b:2*(b+len(batch))]
            entry={'cliques':cert['cliques'],'records':recs}
            model=PriceMap(view,side,[entry])
            val=(model.y*matrix([m for m in batch for _ in range(2)])).sum(axis=1)-model.toll
            caps=np.maximum(model.small,(model.big+1)//2)
            gaps=caps-model.high[2:5].max(axis=0)
            for i,m in enumerate(batch):
                pair=[(int(val[k]),int(caps[k]),int(gaps[k]))for k in [2*i,2*i+1]]
                u=max(0,max(-(-v//s)for v,s,d in pair))
                short=min([u]+[(u*s-v)//d for v,s,d in pair if 100*d>=7*s])
                result[m]=u*FC[5]-short*DIFF_SHORT-(u//2)*DIFF_SIX
            del model
        out.append(result)
    return out


def final_suffix(counts,masks,labels,limit):
    left=[10**19]*len(masks)
    for i,j,fee in labels[0]:left[i]=min(left[i],fee)
    suffix=list(counts[1])
    required=defaultdict(int)
    for i,j,fee in labels[1]:
        m=suffix[j]
        required[m]=max(required[m],limit-left[i]-(fee-counts[1][m]))
    stats=Counter()
    print('suffix masks',len(required),'prefixes',len(masks),'pairs',list(map(len,labels)),flush=True)
    for m,budget in required.items():
        if budget<=counts[1][m]:continue
        rows,bounds=stage_model(m)
        for cost,sizes,slack in detailed(bounds,budget-1):
            sol,n,ncols=exhaustive(rows,bounds,m,sizes,slack,80000)
            need(sol is None,'suffix histogram',m,sizes)
            stats['histograms']+=1
            stats['nodes']+=n
        stats['stages']+=1
    print('suffixes',stats,flush=True)
    return required

def screen_one(banks,box,info,goal):
    L,R=info[:2]
    n=len(L[0])*len(R[0])
    need(n==count(box[0]^box[1]),'box')
    masks=[]
    indexes=[[],[]]
    rows=[[],[]]
    peak=max(k.bit_count()for obj in info[3]for k in obj)
    size=min(10000,1200000//peak)
    for start in range(0,n,size):
        chunk=np.arange(start,min(start+size,n),dtype=np.int32)
        a,b=stages=[Section(bank,info,box,chunk) for bank in banks]
        for left,right in ((0,20),(20,60),(60,max(k.n for k in banks))):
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
        if sum(map(len,rows))>2500000:raise RuntimeError('many survivors')
    return masks,indexes,rows


def full(data,counts,records,goal,verbose=True):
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
        m,i,rows=screen_one(banks,box,info,goal)
        for t in (0,1):
            labels[t].extend((len(allm)+k,u,v) for k,(u,v) in zip(i[t],rows[t]))
        allm.extend(m)
        if verbose and (j%5==0 or j+1==len(boxes)):
            print('box',j,'total',total,'H',len(allm),'pairs',list(map(len,labels)),
                  'elapsed',round(time.perf_counter()-start,3),flush=True)
        if sum(map(len,labels))>3200000:raise RuntimeError('too many pairs')
    need(total==477082 and len(set(allm))==len(allm),'coverage')
    return allm,labels

def first_side(charge):
    start=time.perf_counter()
    initial=raw((35,36,41))
    masks=dominant(initial)
    need(len(masks)==1264,'stationary coverage')
    for v in initial:
        need(any(all(a&~b==0 for a,b in zip(v,k)) for k in masks),'omitted route')
    data=[(v,None)for v in masks]
    ep=Endpoint(data,[{m:0 for m in row}for row in boundaries(data)])
    counts=certified_endpoints(ep)
    records=[bank('f1-model-180'),bank('f1-more-0')]
    t=math.ceil((F_TOTAL-charge)*F_DEN)
    prefixes,labels=full(data,counts,records,t)
    need(len(prefixes)==26 and list(map(len,labels))==[62,28],'prefix cases')
    required=final_suffix(counts,prefixes,labels,t)
    need(len(required)==6,'suffix count')
    print('PASS one stationary position. Elapsed',round(time.perf_counter()-start,3),flush=True)

def zero_side():
    start=time.perf_counter()
    data=list(raw((None,)))
    need(len(data)==129822,'raw window count')
    book=Windows(data,Prices(True))
    todo=book.full
    count=0
    for V,record in records(HERE/'route-prices.xz'):
        need(len(V)==4 and all(type(v)==int and 0<=v<=ALL for v in V),'domain')
        values=book.proof.validate(record)
        hits,score=book.reach(V,record,65,values)
        hits|=lifted(book,V,record,65,5,values)
        todo &= ~hits
        count+=1
        if count%100==0:
            print('covered',count,'remaining',todo.bit_count(),'elapsed',round(time.perf_counter()-start,3),flush=True)
    need(not todo,'uncertified windows',todo.bit_count())
    print('PASS all positions changed. Checked',count,'price records. Elapsed',round(time.perf_counter()-start,3),flush=True)

def verify_total(only=False):
    start=time.perf_counter()
    exchange.verify(only)
    proof.verify_graph(F_OBJ)
    reflection()
    one,zero=total_classes(labels_global())
    first_side(one)
    zero_side()
    from total_tie import check_tie
    need(check_tie()==F_OPT,'total-time kernel tie break')
    print('PASS Frontier total-time optimum',F_TOTAL,'elapsed',round(time.perf_counter()-start,3),flush=True)

if __name__=='__main__':
    need(set(sys.argv[1:])<={'--extension'},'usage python -I -B verify_total.py [--extension]')
    verify_total('--extension' in sys.argv)
