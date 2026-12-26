"""Finite adversarial tests for local_repair.md, using only the Python standard library."""
from itertools import combinations
from collections import deque
from random import Random


def neighbors(x,d):
    for i in range(d):
        yield x^(1<<i)


def paths(G,x,d):
    parent={x:None}
    q=deque([x])
    dist={x:0}
    while q:
        u=q.popleft()
        for v in neighbors(u,d):
            if v in G and v not in parent:
                parent[v]=u
                dist[v]=dist[u]+1
                q.append(v)
    return parent,dist


def close_up(V):
    res=set(V)
    for v in V:
        while v:
            v &= v-1
            res.add(v)
    return res


def connect(G,V,d):
    # Multi-source BFS grow by a closest terminal (Prim in the path metric).
    covered={min(V)}
    tree=set(covered)
    length=0
    while covered!=V:
        parent={x:None for x in covered}
        q=deque(covered)
        while True:
            x=q.popleft()
            if x in V-covered:
                break
            for y in neighbors(x,d):
                if y in G and y not in parent:
                    parent[y]=x
                    q.append(y)
        covered.add(x)
        while parent[x] is not None:
            tree.add(x)
            x=parent[x]
            length+=1
    return tree,length


def solve(d,deleted,changed):
    allv=set(range(1<<d))
    full=allv-deleted
    R=set(full)
    G=set()
    while R:
        U=set(paths(full,min(R),d)[0])
        R-=U
        if len(U)>len(G):
            G=U
    if len(G)*2<=len(allv):
        return None
    F=allv-G
    assert len(F)<=(d+1)*len(deleted)
    anchors=F|changed|{min(G)}|{u for v in F for u in neighbors(v,d)}
    S0=close_up(anchors)
    links,length=connect(G,S0&G,d)
    assert length<=60*(len(S0&G)+len(deleted))*d*d
    S=close_up(links|S0)
    core=S&G
    assert S0<=S and F<=S
    parent=paths(core,min(core),d)[0]
    assert set(parent)==core
    for v in allv-S:
        assert v and v in G
        parent[v]=v&(v-1)
        assert parent[v] in G
    children={v:[] for v in G}
    for v,w in parent.items():
        if w is not None:
            assert (v^w).bit_count()==1
            children[w].append(v)
    roots=[v for v in G if parent[v] is None]
    assert len(roots)==1
    order=roots[:]
    for v in order:
        assert len(children[v])<=d
        order.extend(children[v])
    assert len(order)==len(G) and set(order)==G
    # Use true block capacities. Returned leftovers are computed from original
    # subtrees, and can only be discarded inside the modified core.
    old={v:(2*d+6+(v%3))-(v%3) for v in allv}
    now={v:old[v] for v in G}
    for v in changed&G:
        now[v]=2*d+4+v%3
    old_return={}
    for v in sorted(allv,reverse=True):
        kids=[u for u in neighbors(v,d) if u and (u&(u-1))==v]
        used=sum((-old_return[u])%3 for u in kids)
        assert used<=old[v]
        old_return[v]=(old[v]-used)%3
    new_return={}
    for v in reversed(order):
        used=sum((-new_return[u])%3 for u in children[v])
        assert used<=now[v]
        new_return[v]=(now[v]-used)%3
        if v not in S:
            assert old_return[v]==new_return[v]
    assert new_return[roots[0]]==sum(now.values())%3
    return len(F),len(S),len(S-S0),length


def main():
    rng=Random(703)
    count=0
    spill=0
    new=0
    preserved=0
    for d in (2,3,4,5,6,7,8):
        n=1<<d
        if d<=3:
            sets=({v for v in range(n) if (i>>v)&1} for i in range(1<<n))
        elif d==4:
            sets=(set(S) for k in range(4) for S in combinations(range(n),k))
        else:
            sets=[set(neighbors(0,d)),{0},set(neighbors(n-1,d)),set()]
            sets.extend(set(rng.sample(range(n),rng.randint(1,n//10))) for _ in range(16))
        for S in sets:
            r=solve(d,S,{n-1})
            if r:
                count+=1
                spill+=int(r[0]>len(S))
                new+=int(r[2]>0)
                preserved+=int(r[1]<n)
    assert spill and preserved and new
    print("repairs, extra discarded components, new connector vertices, untouched subtrees:",count,spill,new,preserved)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Remove -O.")
    main()
