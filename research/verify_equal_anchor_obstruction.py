"""Prove the coincident-anchor obstruction for the fixed 39-row layout."""

import argparse
from itertools import combinations
import json
from pathlib import Path

from sympy import Poly, QQ, Symbol, factor_list

from verify_fixed_path_extension import RowSpace
from verify_path_anchor_incidence import check as verify_incidence
from verify_r5_foundations import ROOT, expected_primary_dimension, integer_rank, path_domains


T = (0,0,0,0,0,0,0,1,0)
R = (0,0,4,0,4,0,5,0,0)
S = (0,0,0,0,1,0,0,0,0)
U = (0,0,0,0,0,1,0,0,0)
J = (T,R,S,U)
OLD_PAIR = (9,10)
ZERO_VIEWS = ((8,12,13),(9,12,13))


def view(rows, holders, field, pivots, chart=None):
    primary_dimension = 4 if chart is None else 3
    space = RowSpace(9+primary_dimension,field,pivots)
    for holder in holders:
        for form in rows[holder]:
            primary = tuple(map(field,form[:4])) if chart is None else tuple(
                field(form[j])-field(form[0])*chart[j-1] for j in range(1,4)
            )
            space.add((*map(field,form[4:]),*primary))
    masks = RowSpace(9,field,pivots)
    primary = RowSpace(primary_dimension,field,pivots)
    for pivot,row in space.rows.items():
        if pivot<9:
            masks.add(row[:9])
        else:
            primary.add(row[9:])
    return space,masks,primary


def primary_lift(space, mask):
    reduced = [*mask,*(space.field.zero,)*(space.width-9)]
    for pivot in sorted(space.rows):
        if pivot>=9:
            break
        factor = reduced[pivot]
        if factor:
            reduced = [a-factor*b for a,b in zip(reduced,space.rows[pivot],strict=True)]
    if any(reduced[:9]):
        raise ValueError("requested mask is not visible in the old view")
    return tuple(-value for value in reduced[9:])


def same_space(left,right):
    return len(left.rows)==len(right.rows) and left.contains(right.rows.values())


def verify_geometry(rows,incidence):
    field = QQ
    data = {}
    for group in (OLD_PAIR,(9,10,11),(9,10,14),(9,10,11,14),(8,9),(8,10)):
        data[group] = view(rows,group,field,set())
    pair,pair_masks,pair_primary = data[OLD_PAIR]
    old_d,old_c,joined = (data[g] for g in ((9,10,11),(9,10,14),(9,10,11,14)))
    if len(pair_primary.rows)!=2 or not pair_primary.contains((tuple(map(field,rows[14][0][:4])),)):
        raise ValueError("the terminal primary line is not in the preceding pair plane")
    if len(pair_masks.rows)!=4 or not pair_masks.contains(J) or integer_rank(J)!=4:
        raise ValueError("the declared pair mask basis is incorrect")
    if (not same_space(old_d[1],old_c[1]) or not same_space(old_d[1],joined[1])
            or len(joined[1].rows)!=5 or len(joined[2].rows)!=3
            or not same_space(old_d[2],pair_primary) or not same_space(old_c[2],pair_primary)):
        raise ValueError("the two domain views do not differ by a primary direction")

    families = incidence["equal_line_plane_families"]
    generators = (*families["four_space_complement"],T)
    p,q = families["distinguished_two_plane"]
    if tuple(families["common_mask_vector"])!=T or not joined[1].contains(generators):
        raise ValueError("the candidate anchor mask space escapes the old paired-domain view")
    if pair_masks.contains((p,)) or not pair_masks.contains((q,T)):
        raise ValueError("the candidate second family has an unexpected intersection")

    normals = tuple(pair_primary.annihilator())
    # Coordinates induced by this rational annihilator can be rescaled.
    # Verify the discrepancy maps in the integer dual basis used in the proof.
    dual = ((10,0,7,0),(3,0,0,7))
    if len(normals)!=2 or integer_rank(dual)!=2:
        raise ValueError("the primary quotient does not have two coordinates")
    if any(sum(a*b for a,b in zip(r,w,strict=True))
           for r in dual for w in pair_primary.rows.values()):
        raise ValueError("incorrect quotient coordinates")

    differences = []
    for group,coefficients in (((8,9),(4,-4,QQ(-17,2),3)),((8,10),(2,-4,QQ(-17,2),3))):
        space,masks,primary = data[group]
        if not same_space(masks,pair_masks) or not same_space(primary,pair_primary):
            raise ValueError("the earlier anchor and heavy member have unexpected ranks")
        difference = []
        for mask,coefficient in zip(J,coefficients,strict=True):
            earlier = primary_lift(space,mask)
            reference = primary_lift(pair,mask)
            actual = tuple(sum((a-b)*f for a,b,f in zip(earlier,reference,normal,strict=True))
                           for normal in dual)
            expected = (coefficient*7,-coefficient*14)
            if actual != expected:
                raise ValueError("the projected discrepancy in the cA or cB view differs")
            difference.append(tuple(map(str,actual)))
        differences.append(difference)
    return {"pair_mask_dimension":4,"paired_domain_mask_dimension":5,
            "paired_domain_primary_ranks":[2,2,3], "mask_basis_order":["t","R","s","u"],
            "previous_anchor_member_discrepancies":differences, "primary_quotient_dual":dual}


def verify_lift(rows,field,w,zero_views,pivots):
    D = tuple(map(field,rows[14][0][:4]))
    chart = tuple(x/D[0] for x in D[1:])
    plane = tuple(map(field,T)),tuple(map(field.convert,w))
    domains = (*path_domains(5),frozenset((12,13,15)))
    equations = RowSpace(7,field,pivots)
    constant = (field.one,*(field.zero,)*6)
    trace = []

    for holders,match_w in [(OLD_PAIR,True),*((x,False) for x in zero_views)]:
        space,masks,primary = view(rows,holders,field,pivots,chart)
        required = expected_primary_dimension(frozenset((*holders,15)),domains)
        increment = required-len(primary.rows)-1
        if increment != int(match_w):
            raise ValueError(f"unexpected primary increment in {holders}")
        coefficients = RowSpace(2,field,pivots)
        for normal in masks.annihilator():
            coefficients.add(tuple(sum(a*b for a,b in zip(form,normal,strict=True)) for form in plane))
        if match_w and not masks.contains((plane[1],)):
            raise ValueError("w must belong to the old pair mask space")
        dependencies = ((field.zero,field.one),) if match_w else coefficients.annihilator()
        for a,b in dependencies:
            mask = tuple(a*x+b*y for x,y in zip(*plane,strict=True))
            existing = primary_lift(space,mask)
            for normal in primary.annihilator():
                rhs = sum(x*y for x,y in zip(existing,normal,strict=True))
                equations.add((-rhs,*(a*x for x in normal),*(b*x for x in normal)))
        trace.append({"old_holders":holders,"known_w_match":match_w,"equation_rank":len(equations.rows)})
    if not equations.contains((constant,)):
        raise ValueError("the lifted rows may still satisfy this branch")
    return trace


def report(root):
    rows = json.loads((root/"results/path_four_edge.json").read_text())
    incidence = verify_incidence(root)
    geometry = verify_geometry(rows,incidence)
    first = tuple(3*r+4*u for r,u in zip(R,U,strict=True))
    second = tuple(6*s+17*u for s,u in zip(S,U,strict=True))
    field = QQ.frac_field("z")
    z, = field.gens
    pivots = set()
    generic = verify_lift(rows,field,tuple(field(a)+z*field(b) for a,b in zip(first,second,strict=True)),
                          ZERO_VIEWS,pivots)

    symbol = Symbol("z")
    roots = set()
    for element in pivots:
        for factor,_ in factor_list(element.as_expr(),symbol)[1]:
            poly = Poly(factor,symbol,domain=QQ)
            if poly.degree()!=1:
                raise ValueError("the new pivot is not a linear function")
            a,b = poly.all_coeffs()
            roots.add(QQ.from_sympy(-b/a))
    if roots != {QQ(-2,19),QQ(-1,2),QQ(556,535)}:
        raise ValueError("the exceptional parameter list changed")
    exceptional = {}
    for root_value in sorted(roots):
        w = tuple(QQ(a)+root_value*QQ(b) for a,b in zip(first,second,strict=True))
        cases = ((8,12,13),(10,12,13)) if root_value==QQ(-1,2) else ZERO_VIEWS
        exceptional[str(root_value)] = verify_lift(rows,QQ,w,cases,set())
    exceptional["infinity"] = verify_lift(rows,QQ,second,((3,4,5),),set())

    return {"old_layout_geometry":geometry, "candidate_w_generators":(first,second),
            "generic_inconsistent_lift":generic, "special_inconsistent_lifts":exceptional}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=ROOT)
    parser.add_argument("--output",type=Path)
    options = parser.parse_args()
    text = json.dumps(report(options.root),indent=2)+"\n"
    if options.output:
        options.output.write_text(text)
    else:
        print(text,end="")
