from boundaries import *
from clique_bound import *
from moves import from_art
import zlib

def read_caps(columns,active,graph,dom,cl,record):
    price,toll=record
    y=[0]*G
    need(len(price)==dom.bit_count() and all(type(p)==int for p in price),"integer prices")
    for i,q in zip(indices(dom),price):y[i]=q
    charge=[0]*len(columns)
    lb=sum(y[i] for i in indices(active))
    for j,p in toll:
        need(type(p)==int and p>0,"toll")
        lb-=p
        for k in cl[j]:charge[k]+=p
    hi=[0]*7
    for j,(a,w) in enumerate(columns):
        if a&~active:continue
        v=sum(y[i] for i in indices(a))-charge[j]
        if v>hi[w]:hi[w]=v
    for w in range(2,7):
        for p in range(2,w-1):hi[w]=max(hi[w],hi[p]+hi[w-p])
    return (lb,max(hi[2:6]),hi[6])


def read_all(cases,columns,data):
    graph,by=make_graph(columns)
    dom=union(a for a,w in columns)
    cl=data['cliques']
    for C in cl:
        q=bits(C)
        need(len(C)==q.bit_count() and all(not q&~graph[j] for j in C),"conflict")
    counts={}
    for active in cases:
        bd=[read_caps(columns,active,graph,dom,cl,r) for r in data['proofs'][str(active)]]
        counts[active]=[max(0,max(-(-(lb-b*big)//small) for lb,small,big in bd)) for b in range(21)]
    return counts


def compute(data):
    original=from_art(source()[0])
    allgroups=list(blocks(6))
    result=[]
    for t,cases in zip((0,3),boundaries(data)):
        full=union(cases)
        cols=[(a,w) for a,w in allgroups if not a&~full]
        path=HERE/f'outer-{t}.zlib'
        raw=json.loads(zlib.decompress(path.read_bytes()))
        counts=read_all(cases,cols,raw)
        print("bounds",t,"discrete",Counter(min(a+2*b for b,a in enumerate(vals))
                                               for vals in counts.values()),flush=True)
        witness=union(a for s,a in original if s==t)
        if witness in counts:print('witness',t,counts[witness],flush=True)
        result.append(counts)
    return result
