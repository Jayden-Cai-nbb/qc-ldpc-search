"""Exact six-cycle/ACE diagnostics of frozen matrices; never a selection score."""
import argparse,json,sys
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import family_pipeline as fp
from ldpc_family import delivery
from ldpc_family.matrix_search import information_witness,four_cycles
from ldpc_family.search_evaluation import atomic_json


def inspect(path,mode):
    spec=delivery.entries()[mode];z=spec['z'];k=spec['k'];qc=delivery.read_matrix(path,z,spec['rows'])
    checks=[set(c*z+(t+s)%z for c,s in enumerate(row) if s>=0) for row in qc for t in range(z)]
    neighbors=defaultdict(set)
    for r,vs in enumerate(checks):
        for v in vs:neighbors[v].add(r)
    pairs={};adj=defaultdict(set)
    for v,rs in neighbors.items():
        for a,b in combinations(sorted(rs),2):
            if (a,b) in pairs:raise ValueError('This diagnostic expects no 4-cycles')
            pairs[a,b]=v;adj[a].add(b);adj[b].add(a)
    ace=Counter();emd=Counter();cycles=0
    for a in range(len(checks)):
        for b in (r for r in adj[a] if r>a):
            for c in (r for r in adj[a]&adj[b] if r>b):
                vs={pairs[a,b],pairs[a,c],pairs[b,c]}
                if len(vs)!=3:continue
                cycles+=1;ace[sum(len(neighbors[v])-2 for v in vs)]+=1
                counts=Counter(r for v in vs for r in neighbors[v]);emd[sum(n==1 for n in counts.values())]+=1
    assert ace==emd,'Without4-cycles, any extra shared check on a6-cycle would create a4-cycle'
    base=[[int(s>=0) for s in row] for row in qc];shifts={(r,c):s for r,row in enumerate(qc) for c,s in enumerate(row) if s>=0}
    legacy=fp.count_lift_six_cycles(base,shifts,z,cap=100000000)
    assert cycles==z*legacy,'Independent expanded/base-voltage cycle counts differ'
    witness=information_witness(qc,z);positions=set(witness['witness_positions'])
    assert all(len(vs&positions)%2==0 for vs in checks)
    ic=32-len(qc);h1=sum(s>=0 for row in qc for s in row[:ic]);h2=sum(s>=0 for row in qc for s in row[ic:])
    return dict(sha256=delivery.digest(path),base_edges=h1+h2,h1_edges=h1,h2_edges=h2,
                expanded_edges=sum(map(len,checks)),edge_updates_27rounds=27*sum(map(len,checks)),
                max_row=max(map(len,checks)),row_weight_histogram=dict(Counter(map(len,checks))),
                information_degree_histogram=dict(Counter(len(neighbors[v]) for v in range(k))),
                parity_degree_histogram=dict(Counter(len(neighbors[v]) for v in range(k,spec['n']))),
                four_cycles=four_cycles(qc,z),six_cycles_expanded=cycles,six_cycle_ACE_histogram=dict(sorted(ace.items())),
                six_cycle_EMD_histogram=dict(sorted(emd.items())),restricted_information_weight_1_2=witness,
                warning='Restricted codeword minimum is an upper bound on true d_min; these diagnostics do not establish performance causality')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--validation-run',type=Path,required=True);a=p.parse_args()
    m=json.loads((a.validation_run/'run_manifest.json').read_text(encoding='utf-8'));mode=m['mode'];_,baseline=delivery.baseline(mode)
    matrices=[('baseline',baseline)]+[(r['candidate'],a.validation_run/'matrices'/(r['candidate']+'.txt')) for r in m['frozen_finalists']]
    results={name:inspect(path,mode) for name,path in matrices}
    atomic_json(a.validation_run/'structure_analysis.json',dict(mode=mode,results=results,source_sha256=delivery.digest(Path(__file__))))
    for name,r in results.items():print(name,'H1/H2',r['h1_edges'],r['h2_edges'],'6-cycles',r['six_cycles_expanded'],'ACE',r['six_cycle_ACE_histogram'])


if __name__=='__main__':main()
