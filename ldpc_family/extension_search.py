"""Target-calibrated screening and protected finite-length search strata."""
import math
from .search_evaluation import crossing


def calibrated_screen_grid(points):
    roots=[crossing(points,target=t,min_fe=3) for t in [1e-4,3e-5]]
    if any(x is None for x in roots):raise ValueError('Baseline pilot must bracket both screening BER levels')
    grid=sorted({round(round(x['ebn0_db']*20)/20,2) for x in roots})
    if len(grid)!=2:raise ValueError('Screen levels collapse to one point; improve the pilot grid')
    return grid


def protected_population(ranked,baseline,limit):
    result=[baseline]
    groups=[([x for x in ranked if x.distance_upper>=baseline.distance_upper],8),
            ([x for x in ranked if x.edges==baseline.edges],8),
            ([x for x in ranked if x.edges<baseline.edges],5),
            ([x for x in ranked if x.edges>baseline.edges],5)]
    for group,n in groups:
        result.extend(group[:n])
    result=list({x.sha256:x for x in result}.values())
    result.extend(x for x in ranked if x.sha256 not in {v.sha256 for v in result})
    return result[:limit]


def precision_elites(refined,baseline):
    groups=[refined[:3],
        [x for x in refined if x['item'].edges==baseline.edges][:2],
        [x for x in refined if x['item'].distance_upper>=baseline.distance_upper][:2],
        [x for x in refined if x['item'].edges==baseline.edges and x['item'].distance_upper>=baseline.distance_upper][:2]]
    return list({x['item'].sha256:x['item'] for group in groups for x in group}.values())


def nested_cover(qc,old_z,new_z,rng):
    if new_z%old_z:raise ValueError('Nested circulant cover requires an integer lift ratio')
    return [[s+old_z*rng.randrange(new_z//old_z) if s>=0 else -1 for s in row] for row in qc]


def expanded_components(qc,z):
    mb=len(qc);n=(mb+len(qc[0]))*z;parents=list(range(n))
    def find(v):
        while parents[v]!=v:parents[v]=parents[parents[v]];v=parents[v]
        return v
    for r,row in enumerate(qc):
        for c,s in enumerate(row):
            if s>=0:
                for b in range(z):
                    a,d=find(r*z+b),find(mb*z+c*z+(b+s)%z)
                    if a!=d:parents[a]=d
    return len({find(v) for v in range(n)})
