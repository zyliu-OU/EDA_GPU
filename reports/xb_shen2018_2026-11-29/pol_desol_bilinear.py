import json, sys
from pathlib import Path
import numpy as np
from pyscf import gto, dft, lib
sys.path.insert(0, 'src')
from eda_gpu.engine import Settings
from eda_gpu.solvent import attach, surface_nuclear_potential
lib.num_threads(8); H=627.509474
RUN=Path('runs/xb_shen2018_water_m062x_accd')
cmp={x['name']:x for x in json.load(open('reports/xb_shen2018_2026-11-29/comparison.json'))['water']['cases']}
out={}
for d in sorted(RUN.glob('xb_*')):
    if d.name not in cmp or not (d/'eda/result.json').exists(): continue
    r=json.loads((d/'eda/result.json').read_text())
    s=Settings(**{**{k:v for k,v in r['settings'].items() if k in Settings.__dataclass_fields__},'backend':'cpu'})
    L=(d/'optimization/optimized.xyz').read_text().split('\n'); n=int(L[0])
    atoms=[(t.split()[0],tuple(map(float,t.split()[1:4]))) for t in L[2:2+n]]
    frs=r['reference_states']['fragments']
    mol=gto.M(atom=atoms,unit='Angstrom',charge=0,spin=0,basis=s.basis,cart=s.cart,verbose=0)
    mf=attach(dft.RKS(mol,xc=s.xc),s); pcm=mf.with_solvent
    vall=np.array(pcm.v_grids_n)
    vf=[]
    for f in frs:
        q=np.zeros(mol.natm); q[f['atoms']]=mol.atom_charges()[f['atoms']]; vf.append(surface_nuclear_potential(mol,pcm.surface,q))
    z=np.load(d/'eda/reference_densities.npz')
    st={'S':(z['complex_density'],vall),'N':(z['asn_density'],vall),'A':(z['fragment_0_density'],vf[0]),'B':(z['fragment_1_density'],vf[1])}
    def Q(x):
        pcm.v_grids_n=x[1]; return float(pcm._get_vind(x[0])[0])
    def B(x,y): return (Q((x[0]+y[0],x[1]+y[1]))-Q(x)-Q(y))/2
    o={k:Q(v)*H for k,v in st.items()}
    for a,b in [('S','N'),('A','B'),('S','A'),('S','B'),('N','A'),('N','B')]: o[a+b]=B(st[a],st[b])*H
    o['gap']=cmp[d.name]['ref']['pol']-cmp[d.name]['ours']['pol']
    out[d.name]=o; print(d.name,{k:round(v,3) for k,v in o.items()},flush=True)
json.dump(out,open(sys.argv[1],'w'),indent=1)
