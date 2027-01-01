"""Restore the single-wire gates inside each chosen kernel."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from kernel_model import *
from itertools import product
from time import monotonic
from random import Random

EXTRA=[[] for _ in ID]
pending=[[] for _ in range(42)]
last=[None]*42
idx={g:i for i,g in enumerate(ID)}
for i,(tag,qs,_,_) in enumerate(GS):
    if tag=='fsim':
        for q in qs:
            k=idx[i]
            last[q]=k
            EXTRA[k].extend(pending[q])
            pending[q]=[]
    else:
        pending[qs[0]].append(i)
for q,row in enumerate(pending):
    EXTRA[last[q]].extend(row)


@lru_cache(120000)
def maskQ(group):
    return union(Q[i] for i in indices(group))


def weight(group):
    return K[maskQ(group).bit_count()] if group else Fraction()


def total(groups):
    return sum(weight(a) for t,a in groups)


def from_art(art):
    result=[]
    t=0
    for tag,args in art['ops']:
        if tag=='X':
            t+=1
        else:
            result.append((t,bits(idx[g] for g in args if g in idx)))
    return result


def topology(groups):
    pending=sorted((t,a,union(PRE[i] for i in indices(a))&~a) for t,a in groups if a)
    answer=[]
    done=0
    while pending:
        t=pending[0][0]
        for j,(s,a,req) in enumerate(pending):
            if s!=t:return
            if not (req&~done):
                answer.append((t,a))
                pending.pop(j)
                done|=a
                break
        else:
            return
    need(done==ALL and sum(x.bit_count() for t,x in answer)==G,'partition')
    return answer
