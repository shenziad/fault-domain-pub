"""Verify the multivariate primary-plane sums by integer linear algebra."""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path

from verify_r5_foundations import ROOT, integer_rank, primary_basis
from verify_r5_line_cases import (
    PATH_DOMAINS, STAR_DOMAINS, add_weighted, contradiction, mask, primary_dimension,
    projected_widths, triples, verify_line_families,
)


FOUR_SITES = triples(4, ((0,1),(1,2),(2,3)))
TERMINAL_REPRESENTATIVES = (
    ((0,0),(-1,0),(0,-1),(-1,-1),(-1,1)),
    ((0,0),(-1,0),(0,-1),(0,1),(1,0),(-1,-1),(-1,1),(1,-1),(1,1),(-1,-2)),
)


def linear_terms(description, join):
    """Expand a rank gap on virtual sums of primary and observed subspaces."""
    kind, *args = description
    if kind == "M":
        small, large = args
        if join(small, large) != large:
            raise ValueError("monotonicity lacks containment")
        return ((large,1),(small,-1))
    if kind == "S":
        overlap, left, right = args
        if join(left, overlap) != left or join(right, overlap) != right:
            raise ValueError("the nominated intersection is not contained on both sides")
        return ((left,1),(right,1),(join(left,right),-1),(overlap,-1))
    if kind != "I":
        raise ValueError(f"unknown rank gap {kind}")
    a,b,c,d,e = args

    def conditioned(x,y,z):
        sx, sy = join(x,z), join(y,z)
        return ((sx,1),(sy,1),(join(sx,sy),-1),(z,-1))

    ab = tuple((key,-factor) for key,factor in conditioned(a,b,e))
    return (*conditioned(a,b,join(c,e)), *conditioned(a,b,join(d,e)),
            *conditioned(c,d,e), *ab)


def lift_terms(rows, rank, join):
    coeffs = Counter()
    value = sum(add_weighted(coeffs, rank(group), factor)
                for group, factor in linear_terms(rows, join))
    return tuple(coeffs.items()), value


def q_expression(group, widths, saturated=0):
    if group.bit_count() < 2 or group & ~saturated == 0:
        return (), sum(w for i,w in enumerate(widths) if group >> i & 1)
    return ((("q",group),1),), 0


def upper_q(row, widths):
    _, key, group, value = row
    if key != "q" or not 0 <= group < 1 << len(widths):
        raise ValueError("invalid projected-rank bound")
    if value != sum(w for i,w in enumerate(widths) if group >> i & 1):
        raise ValueError("projected-rank bound omitted an actual width")
    terms, constant = q_expression(group, widths)
    return tuple((tag,-factor) for tag,factor in terms), value-constant


def group_geometry(sites, plane_masks):
    """Pairs lying together in a complete domain determine its primary plane."""
    entries = []
    for i,plane in enumerate(plane_masks):
        pair = (3*i,3*i+1)
        following = (3*i+2,3*i+5) if i+1 < sites else (3*i+2,)
        domains = tuple((*pair,c) for c in following)
        equalities = set(mask(p) for g in domains for p in combinations(g,2))
        # Last-site original domains are accounted for just like the others.
        members = mask((*pair,*following))
        entries.append((plane, members, equalities))
    return entries


def check_plane_sum(rows, *, widths, domains, atoms, secret, anchors,
                    planes, distinctions, encoding, saturated=0, extra_known=None):
    count = 1 << len(widths)
    all_bits = sum(atoms)

    @lru_cache(maxsize=None)
    def dimension(code):
        return integer_rank(v for flag,v in atoms.items() if code & flag)

    @lru_cache(maxsize=None)
    def closure(code):
        r = dimension(code)
        return sum(flag for flag in atoms if dimension(code | flag) == r)

    def decode(group):
        if encoding == "packed":
            s,x = group % count, group//count
        else:
            s,x = group
        if not 0 <= s < count or x & ~all_bits or closure(x) != x:
            raise ValueError(f"invalid primary closure {s,x}")
        return s,x

    def join(a,b):
        return a[0]|b[0], closure(a[1]|b[1])

    @lru_cache(maxsize=None)
    def bounds(s,x):
        f = primary_dimension(s,domains)
        if f == 4 or dimension(x) == 4:
            return 4,4
        e = closure(secret)
        if x == e:
            return f+1,f+1
        if f == 3 and x & e:
            return 4,4
        possible = [line for holder,line in anchors.items() if s & holder]
        possible.extend(plane for plane,_,pairs in planes if any(s & p == p for p in pairs))
        if extra_known is not None:
            possible.extend(extra_known(s))
        known = 0
        for code in possible:
            known |= code
        known = closure(known)
        if dimension(known | x) == dimension(known):
            return f,f

        if s.bit_count() == 1:
            own = anchors.get(s)
            if own is None:
                own = 0
                for plane,members,_ in planes:
                    if s & members:
                        own |= plane
            if own and dimension(own | x) == dimension(x):
                return dimension(x),dimension(x)

        guaranteed = closure(known | x)
        for holder,plane,other_lines in distinctions:
            if holder & s and guaranteed & other_lines:
                guaranteed = closure(guaranteed | plane)
        lower = max(f,dimension(guaranteed))
        upper = min(4,f+dimension(known | x)-dimension(known))
        if lower > upper:
            raise ValueError(f"inconsistent primary bounds at {s,x}: {lower,upper}")
        return lower,upper

    def rank(group):
        s,x = group
        terms, v = q_expression(s,widths,saturated)
        lower,upper = bounds(s,x)
        if lower == upper:
            return terms,v+lower
        return (*terms,(("f",s,x),1)),v

    def evaluate(row):
        if row[0] in ("low","high"):
            kind,key,*args,value = row
            sign = 1 if kind == "low" else -1
            if key == "q":
                group, = args
                if not 0 <= group < count:
                    raise ValueError("invalid projected-rank argument")
                terms, constant = q_expression(group,widths,saturated)
                low,high = 0,sum(w for i,w in enumerate(widths) if group >> i & 1)
            else:
                if key != "f":
                    raise ValueError("unknown rank bound")
                s,x = decode(args if encoding != "packed" else args[0])
                low,high = bounds(s,x)
                terms,constant = ((("f",s,x),1),),0
            if value != (low if sign > 0 else high):
                raise ValueError(f"unsupported bound {row}: {low,high}")
            return tuple((tag,sign*a) for tag,a in terms), sign*(constant-value)
        return lift_terms((row[0],*map(decode,row[1:])),rank,join)

    return contradiction(rows,evaluate)


def star_primary(rows, one_light_pair, outer_lines):
    widths = (2,1,1,2,2,2,2) if one_light_pair else (2,2,1,2,2,1,2)
    atoms = dict(zip((1,2,4,8),primary_basis(4),strict=True))
    anchors = {1:1,8:2 if outer_lines[0] else 1,64:4 if outer_lines[1] else 1}
    planes = []
    for plane,members,without_pair in ((3,(0,1,2,3),(0,3)),(5,(0,4,5,6),(0,6))):
        pairs = set(map(mask,combinations(members,2)))
        if anchors[1 << without_pair[1]] == 1:
            pairs.remove(mask(without_pair))
        planes.append((plane,mask(members),pairs))
    distinctions = ((6,3,1),) if one_light_pair else ((4,3,1),(32,5,1))
    return check_plane_sum(rows,widths=widths,domains=STAR_DOMAINS,atoms=atoms,secret=8,
                           anchors=anchors,planes=planes,distinctions=distinctions,encoding="packed")


def path_primary(rows, profile, order, *, anchors_at_ends=None, terminal_xy=None,
                 left_equal=False, light_final=False, saturated=False):
    widths = projected_widths(profile)
    atoms = dict(zip((1,2,4,8),primary_basis(4),strict=True))
    atoms.update({16:(0,0,1,1),32:(1,0,1,0)})
    if not saturated and (terminal_xy is None or anchors_at_ends[1]):
        atoms[64] = (0,1,0,1)
    anchors = {32:1,256:2}
    plane_masks = [3 if left_equal else 5,3,{"equal":3,"three":6,"four":10}[order]]
    restrictions = (1,3,2)
    if anchors_at_ends is not None:
        left,right = anchors_at_ends
        anchors.update({4:32 if left else 1,2048:64 if right else 2})
        restrictions = (5,3,10)
    if terminal_xy is not None:
        x,y = terminal_xy
        atoms[128] = (1,0,x,y)
        plane_masks.append(128|anchors[2048])
        if light_final:
            restrictions = (*restrictions,anchors[2048])

    if saturated:
        anchors = {4:32,32:1,256:2}
        restrictions = (33,)
    planes = group_geometry(len(profile),plane_masks)
    distinctions = []
    for i,restriction in enumerate(restrictions):
        holders = mask(j for j in (3*i,3*i+1) if widths[j]==1)
        if holders:
            distinctions.append((holders,plane_masks[i],restriction))

    def extra_known(s):
        if not saturated and anchors_at_ends is not None and anchors_at_ends[1] == 0:
            if (s & 3584).bit_count() >= 2:
                yield 2

    return check_plane_sum(rows,widths=widths,domains=PATH_DOMAINS if saturated else FOUR_SITES,
                           atoms=atoms,secret=16 if order=="four" else 8,anchors=anchors,
                           planes=planes,distinctions=distinctions,encoding="pair",
                           saturated=7 if saturated else 0,extra_known=extra_known)


def check_common_sum(rows, profile, equal_anchors):
    widths = projected_widths(profile)
    known_holders = mask(3*i+2 for i in equal_anchors)
    guaranteed_pairs = set()
    for i in range(4):
        candidates = (3*i+2,) if i==3 else (3*i+2,3*i+5)
        if not any(known_holders >> anchor & 1 for anchor in candidates):
            continue
        for anchor in candidates:
            guaranteed_pairs.update(mask(pair) for pair in combinations((3*i,3*i+1,anchor),2))
    different = set()
    for hub in (1,2):
        if hub not in equal_anchors:
            continue
        for site in (hub-1,hub):
            different.update(1 << signer for signer in (3*site,3*site+1) if widths[signer] == 1)
        if widths[3*hub+2] == 1:
            different.update((1 << (3*hub-1),1 << (3*hub+5)))

    @lru_cache(maxsize=None)
    def rank(tag):
        if not 0 <= tag < 32768:
            raise ValueError("rank reference outside the common-line model")
        s,flags = tag & 4095, tag >> 12
        terms,v = q_expression(s,widths)
        f = primary_dimension(s,FOUR_SITES)
        if flags & 2 or (flags & 4 and f>=3):
            return terms,v+4
        if not flags & 1:
            return terms,v+f+(1 if flags & 4 else 0)
        if f == 4 or s & known_holders or any(s & p==p for p in guaranteed_pairs):
            inc,bits = 0,()
        elif not s or s in different:
            inc,bits = 1,()
        else:
            inc,bits = 0,((("line",s),1),)
        if not flags & 4:
            return (*terms,*bits),v+f+inc
        if any(primary_dimension(s | (1 << (3*i+2)),FOUR_SITES)<4 for i in equal_anchors):
            return (*terms,*bits),v+f+inc+1
        return (*terms,(("line_and_target",s),1)),v+f+1

    def evaluate(row):
        if row[0] == "upper":
            return upper_q(row,widths)
        return lift_terms(row,rank,int.__or__)

    return contradiction(rows,evaluate)


def two_edge_sum(rows):
    widths = (2,1,1,2,2,2,1,1,1)

    def rank(group):
        if not 0 <= group < 2048:
            raise ValueError("rank is outside the two-edge model")
        s,v = group % 512, group//512
        q,c = q_expression(s,widths)
        if v & 2:
            return q,c+4
        f = primary_dimension(s,PATH_DOMAINS)
        if not v & 1:
            return q,c+f
        if s in (0,2):
            return q,c+f+1
        if f==4 or s&32 or (s&7).bit_count()>=2 or (s&280).bit_count()>=2:
            return q,c+f
        return (*q,(("line",s),1)),c+f

    def evaluate(row):
        return upper_q(row,widths) if row[0]=="upper" else lift_terms(row,rank,int.__or__)

    return contradiction(rows,evaluate)


def two_edge_width_conditions(profile):
    (p,x), (q,y), (r,z) = profile
    return (
        (x or p==2 or q==2)
        and (y or q==2 or r==2)
        and (x or y or p==2)
        and p+q>=2
        and (y or p+q==4)
        and (min(p,q)>0 or x*z)
        and q+r>0
        and (z or (q,y)==(2,1))
    )


def small_width_cases(eight, three_edge_survivors):
    sizes = tuple(product(range(3),range(2)))
    two = [profile for profile in product(sizes,repeat=3)
           if sum(map(sum,profile))<=4 and two_edge_width_conditions(profile)]
    if two != [((1,0),(2,1),(0,0))]:
        raise ValueError("the low-cost two-edge case differs")
    possible = []
    remaining = []
    for profile in product(sizes,repeat=5):
        if sum(map(sum,profile)) != 9:
            continue
        short = (profile[i:i+3] for i in range(3))
        if any(sum(map(sum,w))<5 or not two_edge_width_conditions(w) for w in short):
            continue
        length_four = (profile[:4],profile[1:])
        costs = tuple(sum(map(sum,w)) for w in length_four)
        if any(c<8 or (c==8 and w not in eight) for w,c in zip(length_four,costs,strict=True)):
            continue
        possible.append(profile)
        if all(c>8 or w in three_edge_survivors for w,c in zip(length_four,costs,strict=True)):
            remaining.append(profile)
    if len(possible)!=8 or remaining!=[((0,1),(2,1),(0,1),(2,1),(0,1))]:
        raise ValueError("the four-edge classification differs")
    return {"two_edge_before_final_sum": two, "four_edge_before_rank_sums": possible,
            "four_edge_remaining_at_minimum": remaining}


def audit(root):
    data = root/"results"
    line_report = verify_line_families(data)
    seven = line_report["seven_extra_profiles"]
    eight = line_report["eight_extra_profiles"]
    geometry = json.loads((data/"path_geometry_bounds.json").read_text())
    covered = line_report["eight_extra_exclusions_by_restriction"]
    independent = {}

    def record(key, verify, rows, *args, **kwargs):
        try:
            independent[key] = verify(rows,*args,**kwargs)
        except ValueError as error:
            raise ValueError(f"{key}: {error}") from error

    for name,one_light,outer in (
        ("two_light_pairs-01",False,(0,1)),("one_all_light_pair-00",True,(0,0)),
        ("one_all_light_pair-10",True,(1,0)),
    ):
        record(f"local/{name}",star_primary,geometry["local"][name],one_light,outer)
    for key,ec in ((7,(0,1,2,3)),(8,(0,1,2))):
        record(f"common/{key}",check_common_sum,geometry["common"][str(key)],seven[key],ec)
    for index,kind in ((0,"three"),(2,"equal"),(2,"three"),(2,"four")):
        key = f"{index}-{kind}"
        record(f"middle/{key}",path_primary,geometry["middle"][key],seven[index],kind)
    for left,right in ((0,1),(1,1)):
        key = f"{left}{right}"
        record(f"outer/{key}",path_primary,geometry["outer"][key],seven[0],"four",
               anchors_at_ends=(left,right))
    for left,placements in enumerate(TERMINAL_REPRESENTATIVES):
        for x,y in placements:
            key = f"{left}:{x}:{y}"
            record(f"terminal/{key}",path_primary,geometry["terminal"][key],seven[0],"four",
                   anchors_at_ends=(left,0),terminal_xy=(x,y))
    common = {3:(2,),9:(0,1,2,3),10:(0,1,2),11:(0,1,2),14:(1,),
              15:(2,),25:(1,),26:(2,),29:(1,),31:(1,),32:(1,)}
    for index,eq in common.items():
        record(f"eight_extra/{index}",check_common_sum,geometry["eight_extra"][str(index)],eight[index],eq)
    terminal = geometry["eight_extra_terminal"]
    for index,side,cases in ((1,"right",tuple(product((0,1),repeat=2))),
                              (12,"left",((0,0),(1,0))),(23,"left",((1,0),))):
        def append(key, *args, **kw):
            record(f"eight_extra_terminal/{index}/{key}",path_primary,*args,**kw)

        rows = terminal[str(index)]
        append("equal",rows["equal"],eight[index],"three" if side=="left" else "equal",
               left_equal=side=="left")
        append("three",rows["three"],eight[index],"three")
        for left,right in product((0,1),repeat=2):
            if (left,right) not in cases:
                key = f"{left}:{right}"
                append(f"outer/{key}",rows["outer"][key],eight[index],"four",
                       anchors_at_ends=(left,right))
                continue
            for x,y in TERMINAL_REPRESENTATIVES[left]:
                key = f"{left}:{right}:{x}:{y}"
                append(f"terminal/{key}",rows["terminal"][key],eight[index],"four",
                       anchors_at_ends=(left,right),terminal_xy=(x,y),light_final=True)
    special = json.loads((data/"four_edge_interface.json").read_text())
    record("saturated_initial_anchor",path_primary,special["initial_anchor_certificate"],
           ((0,1),(2,1),(0,1)),"four",saturated=True)
    record("two_edge_lower_bound",two_edge_sum,
           json.loads((data/"path_two_edge.json").read_text())["lower_certificate"])

    survivors = [profile for i,profile in enumerate(eight)
                 if i not in covered and i not in common and i not in (1,12,23)]
    l,h = (0,1),(2,1)
    if set(survivors) != {(l,h,l,h),(l,h,h,l),(h,l,h,l)}:
        raise ValueError("the independent eight-extra profile classification differs")

    return {**line_report, "plane_certificate_cases": independent,
            "remaining_eight_extra_profiles": survivors,
            **small_width_cases(eight,survivors)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path)
    options = parser.parse_args()
    report = json.dumps(audit(options.root), indent=2) + "\n"
    if options.output:
        options.output.write_text(report)
    else:
        print(report,end="")
