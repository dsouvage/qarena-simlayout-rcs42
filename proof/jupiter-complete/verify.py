"""Replay the JUPITER lexicographic optimum from the circuit and integer certificates."""
from pathlib import Path
import sys,time,contextlib,io,gc
sys.path.insert(0,str(Path(__file__).resolve().parent))
from exact_support import *
from check_bounds import width_dominance
from verified_domains import verify_routes
from outer_prices import compute
from moves import from_art,deployments,reconstruct
from hashlib import sha256

COMM=Fraction(3259791969,390625000)
OPTIMUM=Fraction(2403911453191,1046875000000)
ARTIFACT='jupiter-optimum.json'
DIGEST='e9e819e5fbcede1268354d2274c512a2711a5fd9700904c3b3f6c9270d16bcc1'


def check_files():
    for item in (HERE/'SHA256SUMS').read_text().splitlines():
        expected,name=item.split('  ',1)
        need(sha256((HERE/name).read_bytes()).hexdigest()==expected,'file digest',name)


def check_plan():
    need(sha256((HERE/ARTIFACT).read_bytes()).hexdigest()==DIGEST,'candidate digest')
    witness=read(ARTIFACT)
    for name in ('sl-rcs42-J','sl-rcs42-J-total'):
        instance=official.load_instance_strict(name)
        for key in ['gates','profile','n','node_bits','local_bits','width_cap','ops_max','precision','circuit_sha256']:
            need(instance[key]==OBJ[key],'different model',key)
        result=official.check(instance,witness)
        need(result['status']=='accepted',result)
        score=result['score']
        need(frac(score['comm_time'])==COMM and frac(score['kernel_time'])==OPTIMUM,'score components')
        need(frac(score['time'])==(COMM+OPTIMUM if name.endswith('-total') else COMM),'record')
        need(score['sweeps']==65 and score['exchanges']==3,'counts')
        print('accepted',name,'communication',COMM,'kernel',OPTIMUM,'total',COMM+OPTIMUM,flush=True)
    groups=from_art(witness)
    need(reconstruct(deployments(witness),groups)==witness,'reconstruction')
    need(total(groups)==OPTIMUM and Counter(maskQ(a).bit_count() for s,a in groups)=={4:4,5:59,6:2},'width profile')
    need(OBJ['ops_max']>=G+3 and OBJ['width_cap']==7 and len(GS)==1237,'limits')
    need(all(official.qubit_type('fsim',GS[g][1],q)=='G' for g in ID for q in GS[g][1]),'fSim order')
    need(all(K[k]<K[k+1] for k in range(1,7)) and K[1]>0,'kernel monotonicity')
    need(BMAX*K[6]>ORIGINAL>=OPTIMUM,'upper budget')
    valid=[(a,b) for a in range(int(ORIGINAL/K[2])+1) for b in range(BMAX)
           if Fraction(LOW,DEN)<=a*K[2]+b*K[6]<=ORIGINAL]
    need(valid==[(63,2)] and 63*K[2]+2*K[6]==Fraction(LOW,DEN),'discrete critical price')


def phase_pairs(ep,boxes,revised,start):
    # Accept every pair for which the integer small/six lower price
    # could be at most LOW. It is always an integer multiple of 1/DEN.
    target=LOW+1
    models=[model_for(ep,s,NAMES) for s in (0,1)]
    banks=[PriceBank(ep,s,models[s]) for s in (0,1)]
    for s in (0,1):
        need(banks[s].endprice.tolist()==[lower_pair(v)[0] for v in revised[s].values()],'scalar endpoint')
    selected=[]
    ni=[[],[]]
    nr=[[],[]]
    n1=n2=0
    for j,box in enumerate(boxes):
        info=box_info(ep,box)
        left=half_eval(models[0],box,info)
        right=half_eval(models[1],box,info)
        need(left.size==count(box[0]^box[1]),'ideal count')
        n1+=left.size
        x,y=np.where(left+right<target)
        n2+=len(x)
        if len(x):
            l,r=costs(banks,box,info,x,y,(left[x,y],right[x,y]),target)
            keep=l.score+r.score<target
            idx=np.cumsum(keep,dtype=np.int32)-1+len(selected)
            for s,phase in enumerate((l,r)):
                need(np.all(keep[phase.i]),'unpaired record')
                ni[s].extend(idx[phase.i].tolist())
                nr[s].extend(zip(phase.j.tolist(),phase.pair_cost.tolist()))
            selected.extend(box[0]|info[0][0][p]|info[1][0][q] for p,q in zip(x[keep],y[keep]))
            del l,r
        if j%20==0 or j==len(boxes)-1:
            print('prefixes',n1,'separate endpoint checks',n2,'surviving',len(selected),
                  'elapsed',round(time.perf_counter()-start,3),flush=True)
    need(n1==13883754 and len(selected)==len(set(selected)),'coverage')
    ep.counts=revised
    stages=[Branch(ep,t,selected,ni[t],nr[t]) for t in (0,1)]
    return selected,stages


def verify(verbose=False,witness_only=False):
    start=time.perf_counter()
    def note(*args):
        print('PASS',*args,'elapsed',round(time.perf_counter()-start,3),flush=True)
    def call(fn,*args):
        if verbose:return fn(*args)
        with contextlib.redirect_stdout(io.StringIO()) as stream:
            try:return fn(*args)
            except BaseException:
                print(stream.getvalue(),file=sys.stderr)
                raise
    need(__debug__,'enable assertion checks')
    check_files()
    check_plan()
    note('manifest and official checks')
    if witness_only:return
    data=call(verify_routes,True)
    need(len(data)==28920,'maximal routes')
    note('minimum communication',COMM,'and all allowed placements')
    rows=list(blocks())
    need(len(rows)==len(set(a for a,w in rows))==102641,'connected groups')
    width_dominance(rows)
    del rows
    raw=call(compute,data)
    need([len(q) for q in raw]==[539,405],'endpoint count')
    revised=[enhanced(table,s,verify=True) for s,table in enumerate(raw)]
    need(all(lower_pair(v)[0]<21*(2*C-DIFF) for table in revised for v in table.values()),'omitted counts')
    note('integer endpoint bounds')
    ep=Endpoint(data,endpoint_effective(revised))
    boxes=decomposition(data)
    describe_boxes(ep,boxes)
    masks,stages=phase_pairs(ep,boxes,revised,start)
    gc.collect()
    need(len(masks)==963,'screened prefix count')
    note('all first-pass and separate endpoint tests')
    pair=Pairing(ep,masks)
    pair.filter(stages,LOW+1)
    for family in (*NAMES,'tier-2'):
        records=payload(family)
        for s in (0,1):
            bank=PriceMap(ep,s,[records[s]])
            stages[s].add(bank)
            del bank
        reduce(stages,LOW+1)
    score=pair.filter(stages,LOW+1)
    need(len(score) and int(min(score))==LOW,'critical price not proved')
    note('critical count pair is 63 small kernels and two width-six kernels')
    choices=final_cases(ep,masks,stages,pair)
    need(len(choices)==301,'expected final cases')
    optimum=finish(choices,False,verbose)
    need(optimum==OPTIMUM,'critical tie break')
    note('JUPITER minimum communication and globally minimal kernel at that communication',COMM,OPTIMUM)
    print('The total-time witness was verified. Run verify_total.py for the global total-time proof.')


if __name__=='__main__':
    need(set(sys.argv[1:])<={'--verbose','--witness'},'use --verbose or --witness')
    verify('--verbose' in sys.argv,'--witness' in sys.argv)
