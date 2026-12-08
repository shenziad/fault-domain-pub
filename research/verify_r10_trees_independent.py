"""Independent R10 tree checks. Run with python3 verify_r10_trees_independent.py.

parent[i] is the head of the outgoing arc (None at the root). Each site has
three signers in pair, pair, anchor order. sel lists the selected leaf sites.
Rank tests use formal primary coordinates, unprojected, over GF(101), with
ordinary child offset labels i+1 and two disjoint complete exterior sites.
"""
import itertools
from collections import Counter
PRIME = 101

def rank(rows):
    piv = {}
    for row in rows:
        a = list(row)
        for k in range(len(a)):
            v = a[k]
            if not v:
                continue
            if k not in piv:
                inv = pow(v, -1, PRIME)
                piv[k] = [inv * x % PRIME for x in a]
                break
            a = [(x - v * y) % PRIME for x, y in zip(a, piv[k])]
    return len(piv)

def run(parent, sel):
    """Compute pure rank as total row rank minus mask row rank."""
    r = len(parent)
    aux = 2 + 3 * r
    D = 4 * r + 6

    def row(*terms):
        a = [0] * (aux + D)
        for i, v in terms:
            a[i] = (a[i] + v) % PRIME
        return a
    z, t = (0, 1)

    def R(i):
        return 2 + 3 * i

    def S(i):
        return R(i) + 1

    def U(i):
        return R(i) + 2

    def d(i):
        return aux + i

    def f(i):
        return aux + r + i

    def g(i):
        return aux + 2 * r + i

    def h(i):
        return aux + 3 * r + i
    W = []
    domains = []
    for i, j in enumerate(parent):
        k = d(j) if i else aux + 4 * r
        domains.append({3 * i, 3 * i + 1, 3 * i + 2})
        if i:
            domains.append({3 * i, 3 * i + 1, 3 * j + 2})
        for v, u in enumerate((2, 3, 1)):
            primary = row((d(i), 1)) if v == 2 else row((d(i), 1), (k, u))
            w = [primary]
            if i in sel:
                w.append(row((z, 1), (R(j), 1), (S(j), 1), (h(i), 1), (U(i), u)))
                if v == 2:
                    w.append(row((z, 1), (R(j), 2), (S(j), 1), (f(j), 1)))
            elif v == 2:
                w += [row((R(i), 1)), row((S(i), 1))]
            elif i == 0:
                w.append(row((z, 1), (R(i), 1), (S(i), 1), (f(i), 1), (t, u)))
            else:
                s = next((s for s in sel if parent[s] == j), None)
                offset = [(g(i), 1)] if s is None else [(f(j), 1), (d(s), i + 1)]
                w += [row((z, 1), (R(i), 1), (S(i), 1), (f(i), 1), (R(j), u)), row((z, 1), (R(j), 1), (S(j), 1), (R(i), u), *offset)]
            W.append(w)
    for x in range(2):
        k = len(W)
        domains.append(set(range(k, k + 3)))
        for u in (0, 1, 2):
            W.append([row((aux + 4 * r + 1 + 2 * x, 1), (aux + 4 * r + 2 + 2 * x, u))])
    tally = Counter()
    for size in (3, 4):
        for A in itertools.combinations(range(len(W)), size):
            rows = sum((W[i] for i in A), [])
            dim = rank(rows) - rank([a[:aux] for a in rows])
            dc = any((B <= set(A) for B in domains))
            assert (size, dc, dim) in [(3, True, 2), (3, False, 3), (4, True, 2), (4, True, 3)] or (size == 4 and (not dc) and (dim >= 4)), (parent, sel, A, dim, dc)
            tally[size, dc] += 1
    return tally


def build_trees(t):
    plus = []
    for block in range(t):
        base = len(plus)
        for star in range(9):
            if star == 0:
                head = base - 45 if block else None
            else:
                receiving_star = (star - 1) // 4
                receiving_source = 1 + (star - 1) % 4
                head = base + 5 * receiving_star + receiving_source
            hub = len(plus)
            plus.extend([head] + [hub] * 4)
    head = 11  # A leaf source at star two in the first block.
    for _ in range(11*t):
        plus.append(head)
        head = len(plus)-1
    degrees = Counter(i for i in plus if i is not None)
    hubs = [0] + [i for i in range(1,len(plus)) if degrees[i]>=4]
    minus = [None] + list(range(len(hubs)-1))
    for i,old in enumerate(hubs):
        minus.append(i)
        for _ in range(degrees[old] - 1 - int(i+1<len(hubs))):
            middle = len(minus)
            minus.extend([i,middle])
    return plus,minus

def quartet_statistics(parent):
    n = 3*len(parent)+6
    domains = [tuple(range(i,i+3)) for i in range(0,n,3)]
    domains.extend((3*i,3*i+1,3*j+2) for i,j in enumerate(parent) if j is not None)
    forbidden = {tuple(sorted((*domain,v))) for domain in domains for v in range(n) if v not in domain}
    from math import comb
    spans = Counter()
    signer = [0]*n
    meeting = [0]*(n//3)
    for quartet in forbidden:
        sites = {v//3 for v in quartet}
        spans[len(sites)] += 1
        for v in quartet:
            signer[v]+=1
        for site in sites:
            meeting[site]+=1
    survives = [comb(n-3,4)-len(forbidden)+count for count in meeting]
    indegree = Counter(parent)
    directed = Counter((indegree[i],int(j is not None)) for i,j in enumerate(parent))
    return directed,spans,Counter(signer),Counter(survives)

def canonical(parent, selected, site=0):
    children = sorted(canonical(parent,selected,i) for i,j in enumerate(parent) if j==site)
    return (site in selected,tuple(children))

def main():
    from argparse import ArgumentParser
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--max-sites',type=int,choices=(2,3,4,5),default=4,
                        help='exhaustive nonisomorphic marked rooted trees through this size (default 4)')
    limit=parser.parse_args().max_sites
    tally=Counter()
    for sites in range(2,limit+1):
        seen=set()
        for heads in itertools.product(*(range(i) for i in range(1,sites))):
            parent=[None,*heads]
            leaves=[i for i in range(1,sites) if i not in heads]
            for size in range(len(leaves)+1):
                for sel in itertools.combinations(leaves,size):
                    if len({parent[i] for i in sel})!=size:
                        continue
                    key=canonical(parent,sel)
                    if key in seen:
                        continue
                    seen.add(key)
                    tally.update(run(parent,sel))
        print('sites',sites,'marked rooted classes',len(seen),flush=True)
    for parent,sel in [([None,0,0,1,1],(2,3)),([None,0,0,0,1,2],(3,4,5))]:
        tally.update(run(parent,sel))
    print('combined ranks including both additional inputs:', sorted(tally.items()), flush=True)
    for t in (1,2,3):
        plus,minus=build_trees(t)
        assert len(plus)==len(minus)==56*t
        a,b=map(quartet_statistics,(plus,minus))
        assert a==b
        print('t',t,'degrees',sorted(a[0].items()),'quartet spans',sorted(a[1].items()),
              'signer frequency',sorted(a[2].items()),'deletion frequency',sorted(a[3].items()),flush=True)

if __name__=='__main__':
    main()
