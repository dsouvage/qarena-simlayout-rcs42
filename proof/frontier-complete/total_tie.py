"""Exclude lower kernel time at equal total after the three-exchange reduction."""
from pathlib import Path
import sys
from fractions import Fraction
from itertools import combinations_with_replacement
from bisect import bisect_left
from math import gcd,lcm

def check_tie():
    from kernel_model import BUNDLE,OBJ,M,official,frac,read,need
    profile=OBJ['profile']
    need(profile in ('F','J'),'profile')
    board=read(BUNDLE/'boards.json')['boards']['simlayout']
    need(board['order']==[['time','min'],['kernel_time','min']],'objective order')
    name='sl-rcs42-'+profile+'-total'
    instance=official.load_instance_strict(name)
    need(instance['record']=='total','record')
    for field in ['profile','n','local_bits','precision','net_bits','node_bits','width_cap','gates']:
        need(instance[field]==OBJ[field],'model',field)
    need(all(set(q)==set(t) for _,q,t,_ in instance['gates']),'target-only circuit')
    plan='frontier-optimum.json' if profile=='F' else 'jupiter-optimum.json'
    result=official.check(instance,read(plan))
    need(result['status']=='accepted','witness')
    score=result['score']
    total=frac(score['time'])
    comm=frac(score['comm_time'])
    kernel=frac(score['kernel_time'])
    need(total==comm+kernel and score['exchanges']==3,'score')
    # Include every triple of fees. The positions need not form a realizable route.
    device=instance['node_bits']
    fees={M.exchange(h+mask.bit_count(),h,tuple(i for i in range(device) if mask>>i&1))
          for h in range(instance['net_bits']+1) for mask in range(1<<device) if h or mask}
    costs={sum(triple) for triple in combinations_with_replacement(fees,3)}
    remaining={total-c for c in costs if comm<c<=total}
    cap=instance['width_cap']
    K=[M.kernel(w,w) for w in range(cap+1)]
    need(remaining and min(fees)>0 and cap>=3 and K[0]>0 and all(a<b for a,b in zip(K,K[1:])),'prices')
    scale=lcm(*(q.denominator for q in [*K,*remaining]))
    def lift(x):
        val=x*scale
        need(val.denominator==1,'integrality')
        return val.numerator
    targets=sorted(map(lift,remaining))
    k=list(map(lift,K))
    step=gcd(*(v-k[0] for v in k[:-2]))
    need(step>0,'step')
    # For the two largest widths enumerate both counts. For the rest use the
    # interval implied by their count n and the common divisor of differences.
    count=hits=0
    for b in range(targets[-1]//k[-1]+1):
        for a in range((targets[-1]-b*k[-1])//k[-2]+1):
            big=b*k[-1]+a*k[-2]
            for n in range((targets[-1]-big)//k[0]+1):
                count+=1
                low=big+n*k[0]
                high=big+n*k[-3]
                j=bisect_left(targets,low)
                while j<len(targets) and targets[j]<=high:
                    hits+=1
                    print('interval hit',profile,'counts',n,a,b,'steps',Fraction(targets[j]-low,step))
                    need((targets[j]-low)%step,'possible tied price',n,a,b,Fraction(targets[j],scale))
                    j+=1
    expected={'F':(63,433,28699,1),'J':(23,35,7842,0)}
    need((len(fees),len(targets),count,hits)==expected[profile],'tie comparison counts')
    print('PASS three-exchange total-time tie break',profile,'kernel',kernel,'fees',len(fees),
          'residual prices',len(targets),'count triples',count,'divisibility exclusions',hits,flush=True)
    return kernel

if __name__=='__main__':
    if len(sys.argv)>2:raise SystemExit('python -I -B total_tie.py [extracted-package-directory]')
    folder=Path(sys.argv[1]).resolve()if len(sys.argv)==2 else Path(__file__).resolve().parent
    sys.path.insert(0,str(folder))
    check_tie()
