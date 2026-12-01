"""Targeted repairs of observed legal error-codeword motifs, in voltage gauge."""
import json,random
from pathlib import Path
from . import delivery
from .matrix_search import candidate,matrix_text,rotate,voltage_coordinates


def syndrome_weight(qc,positions,z):
    blocks=[0]*32
    for p in positions:blocks[p//z]^=1<<(p%z)
    weight=0
    for row in qc:
        value=0
        for c,s in enumerate(row):
            if s>=0:value^=rotate(blocks[c],-s,z)
        weight+=value.bit_count()
    return weight


def to_gauge(positions,z,column_potentials):
    blocks=[0]*32
    for p in positions:blocks[p//z]|=1<<(p%z)
    word=sum(rotate(blocks[c],-column_potentials[c],z)<<(c*z) for c in range(32))
    return [i for i in range(32*z) if word>>i&1]


class OrbitRepair:
    def __init__(self,path,mode):
        self.path=Path(path);self.catalog=json.loads(self.path.read_text(encoding='utf-8'));self.mode=mode
        spec=delivery.entries()[mode];self.z=spec['z']
        if self.catalog['mode']!=mode or self.catalog['Z']!=self.z:raise ValueError('Error orbit mode/Z mismatch')
        qc=self.catalog['source_qc'];item=candidate(qc,mode,'diagnostic','replay',(self.catalog['edges'],self.catalog['edges']))
        if item is None or item.sha256!=self.catalog['source_matrix_sha256']:raise ValueError('Error orbit source matrix identity differs')
        normal,*_=voltage_coordinates(qc,self.z);self.orbits=self.catalog['normalized_orbits']
        if not self.orbits or any(not p or len(set(p))!=len(p) or min(p)<0 or max(p)>=spec['n'] or syndrome_weight(normal,p,self.z) for p in self.orbits):
            raise ValueError('Error orbit is not a verified codeword in the source gauge')
        self.floor=self.catalog.get('restricted_weight_floor',0)

    def surviving(self,item):
        normal,*_=voltage_coordinates(item.qc,self.z)
        return [p for p in self.orbits if syndrome_weight(normal,p,self.z)==0]

    def propose(self,parent,rng,band):
        if parent.mode!=self.mode:raise ValueError('Wrong mode for error repair')
        normal,chords,a,b=voltage_coordinates(parent.qc,self.z);active=[p for p in self.orbits if syndrome_weight(normal,p,self.z)==0]
        if not active:return None
        # Only independent voltage coordinates touching the observed motif can repair it.
        target=min(active,key=lambda p:(len(p),p));touched={p//self.z for p in target}
        options=[(r,c,s) for r,c in chords if c in touched for s in range(self.z) if s!=normal[r][c]];rng.shuffle(options)
        for r,c,s in options[:32]:
            trial=[row[:] for row in normal];trial[r][c]=s
            if sum(syndrome_weight(trial,p,self.z)==0 for p in self.orbits)>=len(active):continue
            raw=[[((v-a[i]+b[j])%self.z if v>=0 else -1) for j,v in enumerate(row)] for i,row in enumerate(trial)]
            item=candidate(raw,self.mode,'error_orbit_repair',parent.sha256,band)
            if item is not None and item.distance_upper>=self.floor:return item
        return None
