"""Local PubChemQC 1M model inference."""
import os,json,warnings
from .domain import validate
from .assess import enrich
from functools import lru_cache
from pathlib import Path
from ._assets import ROOT,unpack,targets,prefetch,cache_dir
import numpy as np
import pandas as pd
from rdkit import Chem
import molfp
import xgboost as xgb

def features(smiles):
    fn,n,_=molfp.FINGERPRINTS['graph_standard_enriched']
    rows=[]
    for i,s in enumerate(smiles):
        validate(s,i)
        v=np.asarray(fn(s),np.float32).ravel()
        if len(v)!=n or not np.isfinite(v).all() or np.abs(v).max()>=65000:
            raise ValueError(f'Unsupported descriptors at row {i}')
        rows.append(v)
    return np.stack(rows).astype(np.float16).astype(np.float32)

@lru_cache(maxsize=7)
def _load(root,t):
    meta=json.loads((root/f'{t}.json').read_text())
    b=xgb.Booster()
    b.load_model(unpack(f'{t}.ubj') if root==ROOT else root/f'{t}.ubj')
    b.set_param({'device':'cpu','nthread':4})
    if b.num_features()!=len(meta['columns']) or b.num_boosted_rounds()!=meta['trees'] or meta['target']!=t:
        raise ValueError(f'Model mismatch for {t}')
    return b,meta

def predict(smiles, *, properties=None, model_dir=None, diagnostics=False, interval=None, adaptive=False, strict=False):
    """Return one row per SMILES in input order. Set interval to 80, 90 or 95 for marginal prediction intervals."""
    root=Path(model_dir or os.getenv('MOLQM_MODEL_DIR') or ROOT).resolve()
    selected=targets(properties)
    items=[smiles] if isinstance(smiles,str) else list(smiles)
    if not items: raise ValueError('Supply at least one SMILES')
    if adaptive and interval is None:
        raise ValueError("adaptive=True requires interval=80, 90 or 95")
    if interval is not None and interval not in (80,90,95):
        raise ValueError("Use interval=80, 90 or 95")
    flagged=[]
    for i,s in enumerate(items):
        _,issues=validate(s,i)
        if issues:
            flagged.append(f"row {i} " + ", ".join(issues))
    if flagged and strict:
        raise ValueError(flagged[0])
    if flagged and not diagnostics:
        warnings.warn(f"{len(flagged)} flagged inputs, first " + flagged[0],stacklevel=2)
    X=features(items)
    result={'smiles':items}
    cols=json.loads((root/'preprocessing.json').read_text())['keep']
    A=np.ascontiguousarray(X[:,cols])
    for t in selected:
        b,m=_load(root,t)
        if m['columns']!=cols: raise ValueError('Descriptor order mismatch')
        result[t]=b.inplace_predict(A)*m['sd']+m['mu']
    if interval is not None:
        from .uncertainty import add_intervals
        add_intervals(result,root,interval)
    if diagnostics or adaptive:
        enrich(result,X,diagnostics,adaptive,interval)
    return pd.DataFrame(result)

def assess(smiles, **kwargs):
    """Return point estimates and molecular, physical and similarity diagnostics."""
    return predict(smiles,diagnostics=True,**kwargs)
from .explanation import explain

from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from importlib.metadata import version, PackageNotFoundError
try:
    __version__ = version("molqm")
except PackageNotFoundError:
    __version__ = "uninstalled"

def validate_smiles(smiles):
    """Check one SMILES and return structural diagnostics and domain warnings."""
    mol, issues = validate(smiles, 0)
    return dict(canonical_smiles=Chem.MolToSmiles(mol),
                formula=CalcMolFormula(mol),
                heavy_atoms=mol.GetNumHeavyAtoms(),
                formal_charge=Chem.GetFormalCharge(mol),
                warnings=issues)
