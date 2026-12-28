"""TreeSHAP contributions in the original property units."""
from pathlib import Path
from ._assets import ROOT,unpack
import os,json
import numpy as np
import pandas as pd
import xgboost as xgb
from molfp import graph as g
from . import features,_load

def names():
    atom=[x.replace('_',' ').replace('num hs','attached hydrogens') for x in g.atom_feature_names()]
    atom += [f'Morgan radius {r}, bit {i}' for r in range(3) for i in range(128)]
    atom += [k.replace('_',' ')+' membership' for k in sorted(g._get_fg_patterns())]
    atom += [x+' neighbors' for x in ('carbon','nitrogen','oxygen','halogen','aromatic','ring')]+['double bonds','single bonds']
    labels=[f'{x} · {stat}' for stat in ('atom mean','atom max','atom sum','atom SD','C mean','N mean','O mean','other element mean','ring mean','nonring mean','aromatic mean','nonaromatic mean') for x in atom]
    labels += [f"{x.replace('_',' ')} · {stat}" for stat in ('bond mean','bond max','ring bond mean','nonring bond mean') for x in g.edge_feature_names()]
    labels += ['atom count','directed edge count','edges per atom','graph density','aromatic fraction','ring fraction','sp³ fraction','noncarbon fraction','ring atoms','ring bonds']
    if len(set(labels))!=5242: raise ValueError('Unexpected graph descriptor schema')
    return np.array(labels)

def explain(smiles, property='homo_ev', *, model_dir=None):
    """One row per retained descriptor per molecule. Row numbers start at zero."""
    root=Path(model_dir or os.getenv('MOLQM_MODEL_DIR') or ROOT).resolve()
    if property not in json.loads((root/'manifest.json').read_text())['models']:
        raise ValueError('Unknown molecular property')
    items=[smiles] if isinstance(smiles,str) else list(smiles)
    if not items: raise ValueError('Supply at least one molecule')
    b,m=_load(root,property)
    cols=m['columns']
    if cols!=json.loads((root/'preprocessing.json').read_text())['keep']:
        raise ValueError('Unexpected descriptor order')
    X=np.ascontiguousarray(features(items)[:,cols])
    raw=b.predict(xgb.DMatrix(X,nthread=4),pred_contribs=True,approx_contribs=False).astype(float)
    phi=raw[:,:-1]*m['sd']
    base=raw[:,-1]*m['sd']+m['mu']
    pred=b.inplace_predict(X)*m['sd']+m['mu']
    err=pred-base-phi.sum(axis=1)
    if not np.allclose(pred,base+phi.sum(axis=1),atol=1e-4,rtol=1e-5):
        raise ArithmeticError('SHAP sum differs from prediction')
    labels=names()[cols]
    return pd.concat([pd.DataFrame(dict(row=i,smiles=s,target=property,feature_id=cols,descriptor=labels,
        value=X[i],shap=phi[i],baseline=base[i],prediction=pred[i],rounding_error=err[i]))
        for i,s in enumerate(items)],ignore_index=True)
