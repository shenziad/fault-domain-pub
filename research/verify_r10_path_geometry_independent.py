"""Dual certificate audit. Sum raw rank symbols before substituting geometry."""
import json
from collections import Counter
from fractions import Fraction
from itertools import product
from functools import lru_cache
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "results"


def load(name):
    return json.loads((DATA / (name + ".json")).read_text())


def profiles():
    result = []
    for W in product(product(range(3),range(2)), repeat=4):
        p,x = zip(*W)
        if sum(p+x)!=7: continue
        if any(not(x[i] or max(p[i:i+2])==2) for i in range(3)): continue
        if any(not(x[i] or x[i+1] or p[i]==2) for i in range(2)): continue
        if any(sum(p[j-1:j+1])<2 or not(x[j] or min(p[j-1:j+1])==2)
               or not(min(p[j-1:j+1]) or (x[j-1] and x[j+1])) for j in (1,2)): continue
        if p[2]+p[3]==0 or not(x[3] or W[2]==(2,1)): continue
        result.append(W)
    assert len(result)==14
    assert [result[i] for i in (0,2,7,8)] == [
        ((0,1),(2,1),(0,1),(1,1)), ((0,1),(2,1),(2,1),(0,0)),
        ((1,1),(1,1),(1,1),(0,1)), ((1,1),(1,1),(2,1),(0,0))]
    return result


def widths(W):
    return [v for p,x in W for v in (1+int(p>=1),1+int(p==2),1+x)]


def domain_masks(n):
    return [7<<(3*i) for i in range(n)]+[35<<(3*i) for i in range(n-1)]


def f(s,ds):
    return min(4,s.bit_count()-int(any(s&d==d for d in ds)))


def sums(rows, join=lambda a,b:a|b, decode=lambda a:a):
    ranks,other=Counter(),Counter()
    for row,w in rows:
        op,*args=row
        w=Fraction(w)
        assert w>0
        if op not in ('M','monotonicity','S','submodularity','I','ingleton'):
            other[(op,*args)]+=w
            continue
        args=list(map(decode,args))
        def emit(k,c): ranks[k]+=w*c
        def cmi(a,b,c,sign):
            ac,bc=join(a,c),join(b,c)
            for k,z in [(ac,1),(bc,1),(join(ac,bc),-1),(c,-1)]: emit(k,z*sign)
        if op in ('M','monotonicity'):
            a,b=args
            assert join(a,b)==b
            emit(a,-1);emit(b,1)
        elif op=='submodularity':
            c,a,b=args
            cmi(a,b,c,1)
        elif op=='S':
            c,a,b=args
            assert join(a,c)==a and join(b,c)==b
            cmi(a,b,c,1)
        else:
            a,b,c,d,g=args
            cmi(a,b,join(c,g),1);cmi(a,b,join(d,g),1);cmi(c,d,g,1);cmi(a,b,g,-1)
    return {k:v for k,v in ranks.items() if v},other


def line(rows,W,common=None,uncapped=False):
    caps=widths(W); n=len(caps); B=1<<n; ds=domain_masks(len(W))
    hubs=[1] if common is None else list(common)
    anchors=sum(4<<(3*i) for i in hubs)
    different={1<<j for i in hubs for s in (i-1,i) if s>=0 for j in (3*s,3*s+1) if caps[j]==1}
    for i in hubs:
        if caps[3*i+2]==1:
            different.update(4<<(3*j) for j in (i-1,i+1) if 0<=j<len(W))
    planes=[]
    for i in range(len(W)):
        if i not in hubs and i+1 not in hubs: continue
        planes.append(7<<(3*i))
        if i+1<len(W): planes.append(35<<(3*i))
    def increment(s):
        if s&anchors or f(s,ds)==4 or any((s&d).bit_count()>=2 for d in planes):return 0
        if s==0 or s in different:return 1
        return None
    terms,extra=sums(rows)
    q,t=Counter(),Counter()
    value=Fraction()
    for k,a in terms.items():
        flags,s=divmod(k,B)
        assert flags<(4 if common is None else 8)
        q[s]+=a
        vbit,lbit=(1,2) if common is None else (2,1)
        if flags&vbit or (flags&4 and f(s,ds)>=3):
            value+=4*a
            continue
        value+=a*f(s,ds)
        if flags&4:
            if flags&lbit and not any(f(s|(4<<(3*i)),ds)<4 for i in hubs):
                t['both',s]+=a
                continue
            value+=a
        if flags&lbit: t[s]+=a
    for row,a in extra.items():
        if row[0]=='dimension':
            _,j,sign=row
            assert sign==-1
            if not uncapped: value+=a*caps[j];q[1<<j]-=a
        elif row[0]=='increment':
            _,s,sign=row
            assert abs(sign)==1
            t[s]+=sign*a;value+=int(sign<0)*a
        else:
            _,kind,s,bound=row
            assert row[0]=='upper' and kind=='q' and bound==sum(caps[i] for i in range(n) if s>>i&1)
            if not uncapped: q[s]-=a;value+=a*bound
    for s,a in t.items():
        if not a:continue
        assert isinstance(s,int)
        inc=increment(s)
        assert inc is not None,(s,a)
        value+=a*inc
    q.pop(0,None)
    if common is not None or not uncapped:
        for i,cap in enumerate(caps):value+=q.pop(1<<i,0)*cap
    q={s:a for s,a in q.items() if a}
    if not uncapped: assert not q and value==-1,(q,value)
    return q,value


def verify_lines():
    ps=profiles(); table=load('path_seven_extra_bounds')
    assert set(table)==set(map(str,[1,3,4,5,6,9,10,11,12,13]))
    for k,rows in table.items():
        start=int(k=='1')
        print('seven',k,line(rows,ps[int(k)][start:start+3]))
    geom=load('path_geometry_bounds')
    for j,common in [(7,[0,1,2,3]),(8,[0,1,2])]:
        print('common',j,line(geom['common'][str(j)],ps[j],common))
    for k,W in [('11',[(2,0),(2,0),(1,1)]),('9',[(2,0),(1,1),(1,1)])]:
        result=line(table[k],W,uncapped=True)
        expected=({4:1,32:2},-4) if k=='11' else ({2:1,4:4,16:2},-9)
        assert result==expected
        print('constant',k,result)
    W=[(1,1)]*4
    result=line(geom['eight_extra']['9'],W,[0,1,2,3],uncapped=True)
    assert result==({208:2},-9)
    print('constant common',result)
    print('constant common capped',line(geom['eight_extra']['9'],W,[0,1,2,3]))

    print('two-edge',line(load('path_two_edge')['lower_certificate'],[(1,0),(2,1),(0,0)],[1]))


def plane(rows, W, shape, outer=None, xy=None, local=None):
    from verify_r10_path_independent import basis
    vec=[(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]
    if local is None:
        vec += [(0,0,1,1),(1,0,1,0)]
        if xy is None:vec.append((0,1,0,1))
        else:vec.extend([None,(1,0,*xy)])
        caps=widths(W)
        ds=domain_masks(4)
        planes=[5,3,{'equal':3,'three':6,'four':10}[shape]]
        e=16 if shape=='four' else 8
        fixed={5:1,8:2}
        if outer:
            fixed[2]=32 if outer[0] else 1
            fixed[11]=64 if outer[1] else 2
        if xy is not None:planes.append(128|fixed[11])
        groups=[(7<<(3*j),35<<(3*j)) if j<3 else (7<<9,) for j in range(len(planes))]
        distinguishes=[(3<<(3*j),v) for j,v in enumerate((5,3,10) if outer else (1,3,2))]
        distinguishes=[(hs & sum(1<<i for i,c in enumerate(caps) if c==1),v) for hs,v in distinguishes]
    else:
        kind,left,right=local
        caps=[2,1,1,2,2,2,2] if kind=='all' else [2,2,1,2,2,1,2]
        ds=[7,14,49,112]; e=8;planes=[3,5];groups=[(7,14),(49,112)]
        fixed={0:1,3:2 if left else 1,6:4 if right else 1}
        distinguishes=[(6 if kind=='all' else 4,1),(0 if kind=='all' else 32,1)]
    @lru_cache(None)
    def dim(c):
        return len(basis(v for i,v in enumerate(vec) if c>>i&1 and v is not None))
    @lru_cache(None)
    def close(c):
        return sum(1<<i for i,v in enumerate(vec) if v is not None and dim(c|(1<<i))==dim(c))
    def decode(raw):
        s,x=divmod(raw,128)[::-1] if local else raw
        assert x==close(x)
        return s,x
    def join(a,b):return a[0]|b[0],close(a[1]|b[1])
    terms,extra=sums(rows,join,decode)
    q=Counter(); value=Fraction()
    for (s,x),weight in terms.items():
        q[s]+=weight
        # H is a proved subspace of W_s intersect V. Each known domain
        # pair spans its plane. A light member excludes its hub line.
        H=0
        for i,v in fixed.items():
            if s>>i&1:H|=v
        own=[]
        for p,branch in zip(planes,groups):
            if any((s&d).bit_count()>=2 for d in branch): H|=p
            if s.bit_count()==1 and any(s&d for d in branch):own.append(p)
        if local:
            for j,i in enumerate([3,6]):
                if fixed[i]!=1 and s&1 and s&(1<<i):H|=planes[j]
        if outer and not outer[1] and (s&3584).bit_count()>=2:H|=2
        known=close(H|x)
        for p,(holders,excludes) in zip(planes,distinguishes):
            if s&holders and known&excludes:known=close(known|p)
        d=f(s,ds)
        lo=max(d,dim(known));hi=min(4,d+dim(H|x)-dim(H))
        if own and any(dim(p|x)==dim(x) for p in own):hi=dim(x)
        if x==close(e):lo=hi=min(4,d+1)
        if d==3 and close(x)&e:lo=hi=4
        assert lo<=hi,(s,x,lo,hi)
        value+=weight*(hi if weight>0 else lo)
    for (k,kind,s,v),a in extra.items():
        assert (k,kind)==('high','q') and v==sum(caps[i] for i in range(len(caps)) if s>>i&1)
        value+=a*v;q[s]-=a
    for i,cap in enumerate(caps):value+=q.pop(1<<i,0)*cap
    q.pop(0,None)
    assert not any(q.values()) and value==-1,(shape,outer,xy,local,value)
    return value


def verify_planes():
    d=load('path_geometry_bounds');ps=profiles()
    for k,rows in d['local'].items():
        name,bits=k.split('-')
        geom=('all' if name=='one_all_light_pair' else 'both', *map(int,bits))
        print('local',k,plane(rows,None,None,local=geom))
    for k,rows in d['middle'].items():
        j,shape=k.split('-')
        print('middle',k,plane(rows,ps[int(j)],shape))
    for k,rows in d['outer'].items():
        print('outer',k,plane(rows,ps[0],'four',tuple(map(int,k))))
    for chart in (0,1):
        pts=[tuple(map(int,k.split(':')[1:])) for k in d['terminal'] if int(k[0])==chart]
        def signature(x,y):
            return (x==0,y==0,x==y) + ((x==1,x-y==1) if chart else ())
        signatures={signature(x,y) for x,y in pts}
        assert len(signatures)==len(pts)==(10 if chart else 5)
        assert signatures=={signature(x,y) for x,y in product(range(-3,4),repeat=2)}
    for k,rows in d['terminal'].items():
        left,x,y=map(int,k.split(':'))
        print('terminal',k,plane(rows,ps[0],'four',(left,0),(x,y)))


if __name__=='__main__':
    verify_lines()
    verify_planes()
