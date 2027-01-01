"""Check every reduced window family without enumerating nearly two billion routes."""
from pathlib import Path
import sys,time
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_bounds import *
from route_probe import restrictions
from milestones import decomposition,count


def covered(records,rows):
    pools=[defaultdict(int) for _ in range(4)]
    occur=set()
    for i,(v,off) in enumerate(rows):
        key=tuple(v)
        need(key in records and key not in occur,'unknown domain')
        need(tuple(off)==records[key][1],'unrecognized representative')
        occur.add(key)
        for t,x in enumerate(v):pools[t][x]|=1<<i
    @lru_cache(None)
    def cover(t,x):
        return union(z for y,z in pools[t].items() if not x&~y)
    for raw in records:
        a,b,c,d=raw
        check=cover(0,a)&cover(1,b)&cover(2,c)&cover(3,d)
        need(check,'uncovered family')
        if raw in occur:need(check.bit_count()==1,'dominated representative')
    print('coverage',len(records),'families by',len(rows),'maximal representatives',flush=True)


def verify_routes(full=False):
    need(__debug__,'enable assertion checks')
    communication()
    reflection()
    p=list(restrictions())[1]
    need(p[0]==3<<35,'orientation')
    records=all_domains(*p)
    need(len(records)==220590 and sum(r[0] for r in records.values())==937268640,'route count')
    data=read(HERE/'domains-37.json')
    need(len(data)==28920,'count')
    covered(records,data)
    if full:
        for v,off in data:
            need(windows(off)==tuple(v),'window error')
        print('verified all stage windows')
    del records
    boxes=decomposition(data)
    need(sum(count(a^b) for a,b in boxes)==13883754,'middle choices')
    return data
