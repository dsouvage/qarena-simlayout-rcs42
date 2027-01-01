"""Normalize connected components and validate all width-six splits."""
from kernel_model import *
from clique_bound import make_graph
from moves import maskQ
from stage_proof import topology_stage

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
