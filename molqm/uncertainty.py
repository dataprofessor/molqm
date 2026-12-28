"""Group-specific absolute residual intervals for the 1M research candidate."""
from pathlib import Path
from functools import lru_cache
import hashlib,json
import numpy as np
from rdkit import Chem

def group(s):
    m=Chem.MolFromSmiles(s)
    if any(a.GetAtomicNum()==15 for a in m.GetAtoms()):
        return 'P'
    return 'large' if m.GetNumHeavyAtoms()>=53 else 'standard'

@lru_cache(maxsize=2)
def verified(root):
    spec=json.loads(Path(__file__).with_name('intervals.json').read_text())
    from ._assets import ROOT
    for name,digest in spec['sha'].items():
        if root==ROOT and name.endswith('.ubj'):
            continue  # verified by unpack before loading each booster
        with (root/name).open('rb') as f:
            if hashlib.file_digest(f,'sha256').hexdigest()!=digest:
                raise ValueError('Calibration requires the original 1M model files')
    return spec['widths']

def add_intervals(result,root,level):
    if level not in (80,90,95):
        raise ValueError('Use interval=80, 90 or 95')
    q=verified(root)
    groups=[group(s) for s in result['smiles']]
    result['interval_group']=groups
    for t in q['standard'][str(int(level))]:
        if t not in result: continue
        radius=np.array([q[g][str(int(level))][t] for g in groups])
        result[f'{t}_lo{int(level)}']=result[t]-radius
        result[f'{t}_hi{int(level)}']=result[t]+radius
