from small_units import *
from boundaries import ideal_sets
import zlib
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
