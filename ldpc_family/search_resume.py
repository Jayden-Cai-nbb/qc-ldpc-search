"""Reuse compatible training statistics and retain target-scored parents."""
from __future__ import annotations
import json,math
from pathlib import Path
from .extension_search import precision_elites,protected_population
from .search_precision import target_rank


def load_refined_rows(root,baseline_sha,executable_sha,contract,measurement_sources,k):
    root=Path(root);manifest=json.loads((root/'run_manifest.json').read_text(encoding='utf-8'))
    if manifest['baseline']['sha256']!=baseline_sha or manifest['executable_sha256']!=executable_sha or manifest['contract']!=contract:
        raise ValueError('Training archive baseline, decoder or contract differs')
    if any(manifest.get('source_sha256',{}).get(name)!=value for name,value in measurement_sources.items()):
        raise ValueError('Training archive measurement implementation differs')
    path=root/'refine_archive.json'
    if not path.exists():path=root/'refine_ranking.json'
    if not path.exists():return []
    result=[]
    for row in json.loads(path.read_text(encoding='utf-8')):
        if row.get('ranking_status')!='usable':continue
        points=row['points']
        for p in points:
            nf,be,fe=p['frames'],p['bit_errors'],p['frame_errors']
            if nf<=1 or p['information_bits']!=k*nf or not 0<=fe<=be<=k*fe or fe>nf:
                raise ValueError('Training archive has inconsistent frame/bit counts')
            if not math.isclose(p['ber'],be/(nf*k),rel_tol=1e-12,abs_tol=1e-15):
                raise ValueError('Training archive BER does not match counters')
            variance=max(0,(p['error_square_sum']-be*be/nf)/(nf-1))
            expected=math.sqrt(variance/nf)/k
            if not math.isclose(p.get('ber_standard_error_frame',-1),expected,rel_tol=1e-10,abs_tol=1e-15):
                raise ValueError('Training archive frame uncertainty differs')
        rank=target_rank(points)
        if rank['ranking_status']!='usable' or not math.isclose(row['score'],rank['score'],rel_tol=1e-12,abs_tol=1e-12):
            raise ValueError('Training archive score is incompatible with current target ranking')
        result.append(dict(row,training_reused_from=str(path.resolve())))
    return result


def retain_precision_parents(ranked,refined,baseline,limit):
    ordered=sorted(refined.values(),key=lambda row:(row['score'],row['item'].sha256))
    elites=precision_elites(ordered,baseline)
    coarse=protected_population(ranked,baseline,limit)
    return list({item.sha256:item for item in [baseline]+elites+coarse}.values())[:limit]
