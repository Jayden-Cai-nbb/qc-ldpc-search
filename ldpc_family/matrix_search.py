"""Search concrete QC matrices: immutable identities, voltage DE and coupled moves.

Structural quantities guide proposals and explain failures. Candidate selection
is performed by the delivery fixed-point decoder, not by a weighted graph score.
"""
from __future__ import annotations
import hashlib,json,math,random
from dataclasses import dataclass
from collections import deque
from pathlib import Path
from . import delivery


def matrix_text(qc):
    return ''.join(' '.join(map(str,row))+'\n' for row in qc)


def voltage_coordinates(qc,z):
    """Deterministic spanning forest; never permute base rows or information sets."""
    mb=len(qc);nb=len(qc[0]);ic=nb-mb;parent=list(range(mb+nb))
    def find(v):
        while parent[v]!=v:
            parent[v]=parent[parent[v]];v=parent[v]
        return v
    edges=[(r,c) for r,row in enumerate(qc) for c,s in enumerate(row) if s>=0]
    order=sorted(edges,key=lambda x:(not (x[1]==ic+x[0]),x))
    tree=[];chords=[];adj=[[] for _ in parent]
    for r,c in order:
        a,b=r,mb+c
        if find(a)!=find(b):
            parent[find(a)]=find(b);tree.append((r,c))
            adj[a].append((b,qc[r][c]));adj[b].append((a,-qc[r][c]))
        else:chords.append((r,c))
    potential=[None]*len(parent)
    for root in range(len(parent)):
        if potential[root] is not None:continue
        potential[root]=0;queue=deque([root])
        while queue:
            a=queue.popleft()
            for b,delta in adj[a]:
                if potential[b] is None:potential[b]=(potential[a]+delta)%z;queue.append(b)
    normalized=[[((s+potential[r]-potential[mb+c])%z if s>=0 else -1)
                 for c,s in enumerate(row)] for r,row in enumerate(qc)]
    return normalized,chords,potential[:mb],potential[mb:]


def rotate(v,s,z):
    s%=z
    return ((v<<s)|(v>>(z-s)))&((1<<z)-1)


def information_witness(qc,z):
    """Exact restricted minimum for information weights 1 and 2, using QC orbits."""
    ic=32-len(qc);basis=[];rotations=[]
    for c0 in range(ic):
        blocks=[int(c==c0) for c in range(ic)]
        for r,row in enumerate(qc):
            rhs=0
            for c,v in enumerate(blocks):
                if row[c]>=0:rhs^=rotate(v,-row[c],z)
            blocks.append(rotate(rhs,row[ic+r],z))
        word=sum(v<<(c*z) for c,v in enumerate(blocks));basis.append(word)
        rotations.append([sum(rotate(v,t,z)<<(c*z) for c,v in enumerate(blocks)) for t in range(z)])
    weights=[v.bit_count() for v in basis];best=min(weights);word=basis[weights.index(best)];multiplicity=0
    for c,a in enumerate(basis):
        for d in range(c,ic):
            for t in (range(1,z//2+1) if c==d else range(z)):
                trial=a^rotations[d][t];w=trial.bit_count()
                if w<best:best,word,multiplicity=w,trial,1
                elif w==best:multiplicity+=1
    return dict(distance_upper=best,impulse_weights=weights,restricted_min_multiplicity=multiplicity,
                witness_positions=[i for i in range(32*z) if (word>>i)&1])


def four_cycles(qc,z):
    count=0
    for r,row in enumerate(qc):
        for t in range(r):
            seen={}
            for c,s in enumerate(row):
                if s>=0 and qc[t][c]>=0:
                    difference=(s-qc[t][c])%z
                    count+=seen.get(difference,0);seen[difference]=seen.get(difference,0)+1
    return count


def valid(qc,mode,edge_band,max_row=8):
    spec=delivery.entries()[mode];mb=spec['rows'];ic=32-mb;z=spec['z']
    if len(qc)!=mb or any(len(r)!=32 for r in qc):return False
    if any(s < -1 or s>=z for row in qc for s in row):return False
    if any(qc[r][ic+r]<0 or any(s>=0 for s in qc[r][ic+r+1:]) for r in range(mb)):return False
    rows=[sum(s>=0 for s in r) for r in qc]
    if min(rows)<3 or max(rows)>max_row or not edge_band[0]<=sum(rows)<=edge_band[1]:return False
    minimum=2 if spec['n']==2*spec['k'] else 3
    if any(sum(qc[r][c]>=0 for r in range(mb))<minimum for c in range(ic)):return False
    return four_cycles(qc,z)==0


@dataclass(frozen=True)
class Candidate:
    mode:int
    qc:tuple
    sha256:str
    canonical_sha256:str
    support_key:str
    edges:int
    max_row:int
    distance_upper:int
    impulse_weights:tuple
    witness_positions:tuple
    branch:str
    parent:str

    @property
    def name(self):return 'c_'+self.sha256[:16]

    def record(self):
        return dict(candidate=self.name,mode=self.mode,sha256=self.sha256,canonical_sha256=self.canonical_sha256,
                    support_key=self.support_key,edges=self.edges,max_row=self.max_row,
                    distance_upper=self.distance_upper,impulse_weights=list(self.impulse_weights),
                    witness_positions=list(self.witness_positions),branch=self.branch,parent=self.parent)


def candidate(qc,mode,branch,parent,edge_band):
    if not valid(qc,mode,edge_band):return None
    qc=tuple(tuple(r) for r in qc);z=delivery.entries()[mode]['z']
    normal,*_=voltage_coordinates(qc,z)
    witness=information_witness(qc,z)
    sha=hashlib.sha256(matrix_text(qc).encode('ascii')).hexdigest()
    canon=hashlib.sha256(matrix_text(normal).encode('ascii')).hexdigest()
    support_key=hashlib.sha256(bytes(s>=0 for row in qc for s in row)).hexdigest()
    degrees=[sum(s>=0 for s in row) for row in qc]
    return Candidate(mode,qc,sha,canon,support_key,sum(degrees),max(degrees),witness['distance_upper'],
                     tuple(witness['impulse_weights']),tuple(witness['witness_positions']),branch,parent)


def put_shift(qc,r,c,z,rng,exclude=None):
    """Choose a shift that cannot close a four-cycle through this changed cell."""
    qc[r][c]=-1;forbidden=set()
    for t,row in enumerate(qc):
        if t==r or row[c]<0:continue
        for d,s in enumerate(qc[r]):
            if d!=c and s>=0 and row[d]>=0:forbidden.add((s+row[c]-row[d])%z)
    allowed=[s for s in range(z) if s not in forbidden and s!=exclude]
    if not allowed:return False
    qc[r][c]=rng.choice(allowed);return True


def de_shift(target,donors,rng,edge_band,F=.72,CR=.82):
    same=[x for x in donors if x.support_key==target.support_key and x.sha256!=target.sha256]
    if len(same)<3:return None
    z=delivery.entries()[target.mode]['z'];normal,chords,a,b=voltage_coordinates(target.qc,z)
    if not chords:return None
    d=[voltage_coordinates(x.qc,z)[0] for x in rng.sample(same,3)]
    forced=rng.randrange(len(chords));changed=False
    for index,(r,c) in enumerate(chords):
        if index==forced or rng.random()<CR:
            delta=(d[1][r][c]-d[2][r][c]+z//2)%z-z//2
            v=(d[0][r][c]+round(F*delta))%z
            changed|=normal[r][c]!=v;normal[r][c]=v
    if not changed:return None
    qc=[[(s-a[r]+b[c])%z if s>=0 else -1 for c,s in enumerate(row)] for r,row in enumerate(normal)]
    return candidate(qc,target.mode,'voltage_DE',target.sha256,edge_band)


def mutate(parent,rng,edge_band,kind):
    qc=[list(row) for row in parent.qc];spec=delivery.entries()[parent.mode]
    z=spec['z'];mb=len(qc);ic=32-mb
    minimum=2 if spec['n']==2*spec['k'] else 3
    edges=[(r,c) for r,row in enumerate(qc) for c,s in enumerate(row) if s>=0]
    rws=[sum(s>=0 for s in row) for row in qc]
    cws=[sum(row[c]>=0 for row in qc) for c in range(32)]
    weak=rng.choices(range(ic),weights=[1/(w-min(parent.impulse_weights)+2) for w in parent.impulse_weights])[0]
    changed=[]
    if kind=='shift':
        _,chords,*_=voltage_coordinates(qc,z)
        preferred=[e for e in chords if e[1]==weak or any(p//z==e[1] for p in parent.witness_positions)]
        r,c=rng.choice(preferred if preferred and rng.random()<.7 else chords)
        if not put_shift(qc,r,c,z,rng,exclude=qc[r][c]):return None
    elif kind in ('h1_move','h2_move'):
        movable=[(r,c) for r,c in edges if rws[r]>3 and ((c<ic) if kind=='h1_move' else (c>=ic and r>c-ic))]
        if not movable:return None
        preferred=[e for e in movable if e[1]==weak]
        r,c=rng.choice(preferred if preferred and rng.random()<.7 else movable)
        options=[t for t in range(mb) if qc[t][c]<0 and rws[t]<8 and (c<ic or t>c-ic)]
        if not options:return None
        qc[r][c]=-1;changed=[(rng.choice(options),c)]
    elif kind=='h1_swap':
        options=[e for e in edges if e[1]<ic]
        for _ in range(20):
            (r,c),(t,d)=rng.sample(options,2)
            if r!=t and c!=d and qc[r][d]<0 and qc[t][c]<0:
                qc[r][c]=qc[t][d]=-1;changed=[(r,d),(t,c)];break
        if not changed:return None
    elif kind=='coupled':
        remove_h2=rng.random()<.65
        removable=[(r,c) for r,c in edges if rws[r]>3 and
                   ((c>=ic and r>c-ic) if remove_h2 else (c<ic and cws[c]>minimum))]
        if not removable:return None
        r,c=rng.choice(removable);qc[r][c]=-1
        options=[(t,d) for t in range(mb) for d in range(32) if qc[t][d]<0 and
                 rws[t]-(t==r)<8 and ((d<ic) if remove_h2 else (d>=ic and t>d-ic))]
        if not options:return None
        preferred=[e for e in options if e[1]==weak]
        changed=[rng.choice(preferred if preferred and rng.random()<.7 else options)]
    elif kind=='add':
        if parent.edges>=edge_band[1]:return None
        options=[(r,c) for r in range(mb) for c in range(32) if qc[r][c]<0 and rws[r]<8 and (c<ic or r>c-ic)]
        preferred=[e for e in options if e[1]==weak]
        if not options:return None
        changed=[rng.choice(preferred if preferred and rng.random()<.7 else options)]
    elif kind=='delete':
        if parent.edges<=edge_band[0]:return None
        removable=[(r,c) for r,c in edges if rws[r]>3 and ((c<ic and cws[c]>minimum) or (c>=ic and r>c-ic))]
        if not removable:return None
        r,c=rng.choice(removable);qc[r][c]=-1
    else:raise ValueError(kind)
    for r,c in changed:
        if not put_shift(qc,r,c,z,rng):return None
    return candidate(qc,parent.mode,kind,parent.sha256,edge_band)


def save(item,folder):
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=True)
    path=folder/(item.name+'.txt')
    if path.exists():
        if delivery.digest(path)!=item.sha256:raise ValueError('Candidate identity/file mismatch')
    else:path.write_text(matrix_text(item.qc),encoding='ascii',newline='\n')
    metadata=folder/(item.name+'.json')
    if not metadata.exists():metadata.write_text(json.dumps(item.record(),indent=2)+'\n',encoding='utf-8')
    return path
