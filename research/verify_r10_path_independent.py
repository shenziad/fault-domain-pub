"""Independent exact replay of the two cut traces in R10, Appendix V."""
from collections import defaultdict
from functools import reduce
from itertools import combinations
from math import gcd
from pathlib import Path
import json

DATA = Path(__file__).resolve().parents[1] / 'results'
P = 0


def unit(n, i):
    return tuple(int(j == i) for j in range(n))


def mix(*terms):
    return tuple(sum(coeff * row[j] for coeff, row in terms)
                 for j in range(len(terms[0][1])))


def normalize(v):
    if P:
        v = tuple(x % P for x in v)
    k = next((i for i, x in enumerate(v) if x), None)
    if k is None:
        return None, v
    if P:
        inv = pow(v[k], -1, P)
        return k, tuple(x * inv % P for x in v)
    d = reduce(gcd, v) * (1 if v[k] > 0 else -1)
    return k, tuple(x // d for x in v)


def kill(v, w, k):
    if not v[k]:
        return v
    return normalize(tuple(w[k]*x-v[k]*y for x, y in zip(v, w)))[1]


def basis(rows):
    piv = {}
    for v in rows:
        for k in sorted(piv):
            v = kill(v, piv[k], k)
        j, v = normalize(v)
        if j is None:
            continue
        for k in piv:
            piv[k] = kill(piv[k], v, j)
        piv[j] = v
    return tuple(piv[k] for k in sorted(piv))


def trace(rows, interface):
    # Kernel of (old rows, interface) -> ambient, carrying interface coefficients.
    n = len(interface[0])
    m = len(interface)
    graph = [r + (0,)*m for r in rows]
    graph.extend(v + unit(m,i) for i,v in enumerate(interface))
    return tuple(v[n:] for v in basis(graph) if not any(v[:n]))


def subsets(n, limit):
    for d in range(limit+1):
        yield from combinations(range(n), d)


def core():
    data = json.loads((DATA/'path_four_edge.json').read_text())
    x,y,r,u,s,v,*_ = [unit(9,i) for i in range(9)]
    w = mix((1,x),(2,y),(1,r),(1,s),(-1,v))
    m = mix((1,x),(1,y))
    data[2] = [[1,0,0,0]+[0]*9, [0,0,17,52]+[3*a for a in w], [0,0,0,8]+list(u)]
    masks = (u,r,w,m)
    full = tuple((0,)*4+a for a in masks) + tuple(unit(13,i) for i in range(4))
    states = set()
    count = 0
    for S in subsets(15,4):
        count += 1
        rows = [tuple(v) for a in S for v in data[a]]
        proj = [v[4:] for v in rows]
        domain = any({i,i+1,c} <= set(S) for i in range(0,15,3)
                     for c in (i+2,i+5) if c < 15)
        assert min(4,len(basis(rows))-len(basis(proj))) == len(S)-domain
        if len(S)<4:
            R = tuple(v+(0,)*4 for v in trace(rows,full))
            states.add((R,trace(proj,masks),len(S),domain,2 in S))
    return count,states


def block(first,terminal):
    u,r,w,m,t,p = (unit(6,i) for i in range(6))
    un = mix((1,t),(4,m))
    rn = mix((-4,m),(-4,r),(1,w))
    wn = mix((9,m),(1,r))
    v = mix((6,t),(15,m),(1,r),(6,u))
    ev = lambda lam: mix((1,p),(lam,v))
    masks = [ev(2),ev(3),ev(4) if terminal else un,
             mix((1,v),(-6,un)) if terminal else wn,
             mix((1,t),(2,m)),mix((3,m),(2,u),(1,r)),
             mix((1,t),(3,m)),mix((-3,m),(4,u),(1,r)),un,rn]
    tables = json.loads((DATA/'path_repeated_lifts_20261202.json').read_text())
    lifts = tables['first' if first else 'repeated']
    groups = defaultdict(list)
    for i,primary in enumerate([(0,1,2),(0,1,3),(0,0,1),(1,2,0),(1,3,0),(0,1,0)]):
        d,g,h = primary
        coords = [0]*12
        coords[0],coords[4],coords[5] = d,g,h
        if i==2 and not terminal: coords[4],coords[5] = 1,0
        groups[i].append((0,)*6+tuple(coords))
    for s,z,cs in zip((0,1,2,2,3,3,4,4,5,5),masks,lifts):
        lift = sum(cs,[])
        if terminal: lift[8:] = [0]*4
        groups[s].append(tuple(108*a for a in z)+tuple(lift))
    F = (un,rn,wn,mix((2,p),(5,v)))
    J = tuple(a+(0,)*12 for a in F)+tuple(unit(18,i) for i in range(10,18))
    return groups,F,J


def advance(states,first=False,terminal=False):
    groups,F,J = block(first,terminal)
    out = set()
    count = 0
    for R,M,n,dom,anchor in states:
        oldrows = tuple(v[:4]+(0,0)+v[4:]+(0,)*4 for v in R)
        oldmasks = tuple(v+(0,0) for v in M)
        for S in subsets(6,4-n):
            count += 1
            new = tuple(v for s in S for v in groups[s])
            allrows = basis(oldrows+new)
            allmasks = basis(oldmasks+tuple(v[:6] for v in new))
            domain = dom or (0 in S and 1 in S and (2 in S or 5 in S)) or (3 in S and 4 in S and (5 in S or anchor))
            got = n-dom + len(allrows)-len(R)-len(allmasks)+len(M)
            assert min(4,got) == n+len(S)-domain,(S,n,got,domain)
            if not terminal and n+len(S)<4:
                out.add((trace(allrows,J),trace(allmasks,F),n+len(S),domain,2 in S))
    return count,out


if __name__ == '__main__':
    import sys
    P = 2**252+27742317777372353535851937790883648493 if '--ristretto' in sys.argv else 0
    count, states = core()
    assert (count,len(states)) == (1941,385)
    print(count,len(states),flush=True)
    steps = [(True, False, (4450,119,87)), (False, False, (1373,131,98)),
             (False, False, (1472,131,98)), (False, True, (1472,0,0))]
    for first,terminal,expected in steps:
        count,nextstates = advance(states,first,terminal)
        result = count,len(nextstates),len({s[:2] for s in nextstates})
        assert result == expected
        print(*result,flush=True)
        if len(states)==131 and not terminal: assert nextstates==states
        states = nextstates
