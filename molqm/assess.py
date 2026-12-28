from pathlib import Path
import json
import numpy as np
from .domain import validate,nearest,covariates,scale
from .uncertainty import group

def physical(r,limit):
    if 'gap_ev' in r:
        r['negative_gap']=r['gap_ev']<0
    if 'dipole_debye' in r:
        r['negative_dipole']=r['dipole_debye']<0
    if {'max_mulliken','min_mulliken'} <= r.keys():
        r['reversed_charge_extrema']=r['min_mulliken']>r['max_mulliken']
    if {'homo_ev','lumo_ev'} <= r.keys():
        gap=r['lumo_ev']-r['homo_ev']
        r.update(orbital_gap_ev=gap,orbital_inversion=gap<0)
        if 'gap_ev' in r:
            delta=abs(gap-r['gap_ev'])
            r.update(gap_discrepancy_ev=delta,unusual_gap_discrepancy=delta>limit)

def enrich(r,X,diagnostics,adaptive,interval):
    path=Path(__file__).parent
    spec=json.loads((path/'adaptive.json').read_text())
    with np.load(path/'fit_bounds.npz') as b:
        o=((X<b['lo'])|(X>b['hi'])).sum(1)
    pairs=[validate(s,i) for i,s in enumerate(r['smiles'])]
    groups=[group(s) for s in r['smiles']]
    if diagnostics:
        physical(r,spec['gap_limit'])
        limits=json.loads((path/'similarity.json').read_text())
        hits=[nearest(m) for m,_ in pairs]
        r.update(outside_fit_range_count=o,input_warnings=[' | '.join(w) for _,w in pairs],
                 nearest_fit_cid=[h[1] for h in hits],nearest_tanimoto=[h[0] for h in hits],
                 low_similarity=[h[0]<limits[g] for h,g in zip(hits,groups)])
    if adaptive:
        z=np.array([covariates(m,n) for (m,_),n in zip(pairs,o)])-spec['center']
        l=str(int(interval))
        for t,a in spec['targets'].items():
            if t not in r: continue
            w=scale(z,a['coef'])*[a['widths'][g][l] for g in groups]
            r[f'{t}_lo{l}']=r[t]-w
            r[f'{t}_hi{l}']=r[t]+w
        r['interval_method']='adaptive'
