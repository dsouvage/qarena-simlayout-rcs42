"""Global total-time cuts after the exact JUPITER exchange proof."""
from pathlib import Path
import sys,time
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify as exchange
from total_support import *


def remaining():
    rows=list(blocks(6))
    graph,_=make_graph(rows)
    cuts=[price_bound(rows,graph,p,ALL) for p in read('all-cliques.json')]
    floor=[]
    for b in range(36):
        a=max(0,max(-(-(v-h[6]*b)//max(h[2:6])) for v,h,_ in cuts))
        floor.append((a*K[2]+b*K[6],a,b))
    need(36*K[6]>exchange.OPTIMUM,'large count')
    low=min(floor)[0]
    need(low==Fraction(573996142531,261718750000),'unrestricted bound')
    cases=model(INC,low)
    fees={s:min(c for t,c in cases if t==s) for s in (0,1,2)}
    need(fees=={0:ZERO,1:FIRST,2:exchange.COMM},'eligible exchange classes')
    need(exchange.COMM+exchange.OPTIMUM==INC,'witness')
    labels=[]
    for v,a,b in floor:
        while a*K[2]+b*K[6]+ZERO<INC:
            labels.append((a,b))
            a+=1
    need(all(a+2*b<=65 for a,b in labels),'small-width budget')
    return low,labels


def main():
    start=time.perf_counter()
    args=set(sys.argv[1:])
    need(args<={'--extension','--verbose','--full-exchanges'},'flags')
    if '--full-exchanges' in args:
        exchange.verify(False,True)
        print('Checking the three-full-exchange lemma only')
        validate()
        full('--verbose' in args)
        return
    exchange.verify('--verbose' in args,'--extension' in args)
    if '--extension' in args:
        print('Checking the total-time extension conditional on verify.py')
    low,labels=remaining()
    verify_one()
    rows=validate()
    floor=verify_projection(rows)
    labels=[(a,b) for a,b in labels if a+2*b>=floor]
    need(labels==[(65,0),(63,1),(61,2),(59,3),(57,4)],'remaining cases')
    print('Challenger requires three full exchanges and one of these small/six pairs',labels)
    full('--verbose' in args)
    from total_tie import check_tie
    need(check_tie()==exchange.OPTIMUM,'total-time kernel tie break')
    print('PASS JUPITER global total-time optimum',INC,'elapsed',round(time.perf_counter()-start,3),flush=True)


def full(verbose):
    import gc
    from full_routes import aggregate
    from full_prices import verify_full
    gc.collect()
    data=aggregate()
    verify_full(data,HERE/'full-prices.xz',verbose)
    print('PASS all three-full-exchange windows require at least 66 units',flush=True)

if __name__=='__main__':main()
