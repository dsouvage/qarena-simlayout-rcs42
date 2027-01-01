from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from frontier_support import *

def verify(witness_only=False):
    start=time.perf_counter()
    need(__debug__,'enable assertions')
    for line in (HERE/'SHA256SUMS').read_text().splitlines():
        digest,name=line.split('  ',1)
        need(hashlib.sha256((HERE/name).read_bytes()).hexdigest()==digest,'manifest',name)
    check_plan()
    if witness_only:
        print('PASS official checks and manifest')
        return
    data=full_routes()
    need(len(data)==2084,'eligible routes')
    counts=endpoint_data(data)
    need(list(map(len,counts))==[407,225],'endpoint counts')
    recs=[bank(name) for name in ('initial-240','more-0','more-1','more-2')]
    cases,fees=narrowing(data,counts,recs,start)
    need(len(cases)==11 and all(len(set(v))==4 for v in cases),'remaining cases')
    summary(cases,fees)
    eliminate(cases,fees)
    print('PASS Frontier minimum communication and least kernel at that price',F_COMM,F_OPT,
          'elapsed',round(time.perf_counter()-start,3),flush=True)
    print('The accepted total-time witness is an upper bound for the separate total-time optimum.')

if __name__=='__main__':
    need(set(sys.argv[1:])<={'--witness'},'use --witness for the official checks only')
    verify('--witness' in sys.argv)
