from kernel_model import *

def make_graph(rows):
    by=[0]*G
    for j,(A,w) in enumerate(rows):
        b=1<<j
        for g in indices(A):by[g]|=b
    prev=[union(by[i] for i in indices(p)) for p in UP]
    foll=[union(by[i] for i in indices(p)) for p in DN]
    graph=[]
    for j,(a,w) in enumerate(rows):
        connected=union(by[i] for i in indices(a))
        earlier=union(prev[i] for i in indices(a))
        later=union(foll[i] for i in indices(a))
        graph.append(connected|(earlier&later))
    return graph,by
