"""Register structurally admissible QC lifting outputs as concrete-search seeds."""
from pathlib import Path
import argparse
import hashlib
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from ldpc_family import delivery
from ldpc_family.matrix_search import candidate,save


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode',type=int,choices=range(11),required=True)
    parser.add_argument('--run',type=Path,required=True,help='Output root from family_pipeline.py search.')
    parser.add_argument('--out',type=Path,required=True,help='New seed directory for search_matrix_gain.py --seed-dir.')
    parser.add_argument('--edge-band',required=True,help='The same inclusive low,high limits used by concrete search.')
    args=parser.parse_args()
    if args.out.exists():
        parser.error('Use a new seed directory.')
    band=tuple(map(int,args.edge_band.split(',')))
    if len(band)!=2 or band[0]>band[1]:
        parser.error('Expected ordered low,high edge limits.')
    spec,_=delivery.baseline(args.mode)
    seen=set()
    for path in sorted(args.run.rglob(f'*mode{args.mode}_*.qc')):
        qc=delivery.read_matrix(path,spec['z'],spec['rows'])
        item=candidate(qc,args.mode,'qc_lifting_seed',hashlib.sha256(path.read_bytes()).hexdigest(),band)
        if item and item.canonical_sha256 not in seen:
            save(item,args.out)
            seen.add(item.canonical_sha256)
    if not seen:
        raise SystemExit('No admissible QC outputs matched this mode and concrete-search constraint band.')
    print(f'Registered {len(seen)} unique QC seed matrices in {args.out}')


if __name__=='__main__':
    main()
