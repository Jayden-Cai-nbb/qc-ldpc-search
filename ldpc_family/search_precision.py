"""Spend refinement samples near the target instead of rewarding zero counts."""
from __future__ import annotations
import math
from .search_evaluation import aggregate,crossing


def target_rank(points,min_fe=20,z=1.28):
    nominal=crossing(points,min_fe=min_fe)
    upper=[dict(p,ber=p['ber']+z*p.get('ber_standard_error_frame',0.0)) for p in points]
    conservative=crossing(upper,min_fe=min_fe)
    return dict(score=conservative['ebn0_db'] if conservative else 100.,
                score_kind='target_EbN0_plus_frame_uncertainty',ranking_status='usable' if conservative else 'insufficient_training_statistics',
                exploratory_crossing=nominal,upper_crossing=conservative,minimum_FE=min_fe,training_upper_z=z,
                warning='Exploratory precision-aware ranking, not a confidence-certified coding gain')


def refine_target(evaluator,item,coarse_points,progress=None,max_families=16,frames_per_family=50000,initial_families=8):
    if min(frames_per_family,initial_families)<1 or max_families<initial_families:raise ValueError('Invalid refinement sampling allocation')
    estimate=crossing(coarse_points,min_fe=3)
    if estimate:center=round(estimate['ebn0_db']*20)/20
    elif all(p['ber']<1e-5 for p in coarse_points):center=min(p['ebn0_db'] for p in coarse_points)-.2
    else:
        center=min(coarse_points,key=lambda p:abs(math.log10((p['bit_errors']+.5)/p['information_bits'])+5))['ebn0_db']
    snrs=sorted({round(center+d,2) for d in [-.1,0,.1,.2]})
    families=initial_families
    for attempt in range(5):
        records=evaluator.measure([item],snrs,'target_refine',frames_per_family,families=range(families),progress=progress)[item.sha256]
        points=aggregate(records);rank=target_rank(points)
        if rank['ranking_status']=='usable':return dict(rank,points=points,records=records)
        above=[p for p in points if p['ber']>1e-5];below=[p for p in points if p['ber']<=1e-5]
        if not above:snrs.append(round(min(snrs)-.2,2))
        elif not below:snrs.append(round(max(snrs)+.2,2))
        else:
            lo=max(p['ebn0_db'] for p in above);hi=min(p['ebn0_db'] for p in below)
            midpoint=round((lo+hi)/.1)*.05
            if lo<midpoint<hi and round(midpoint,2) not in snrs:snrs.append(round(midpoint,2))
            elif families<max_families:families=min(max_families,families*2)
            else:break
        snrs=sorted(set(snrs))
    return dict(rank,points=points,records=records)
