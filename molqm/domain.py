from functools import lru_cache
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
import numpy as np
import os

generator=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=1024)
def fp(m):
    return np.packbits(generator.GetFingerprintAsNumPy(m)).view(np.uint64)

@lru_cache(maxsize=1)
def index():
    from ._assets import unpack
    from io import BytesIO
    path=os.getenv('MOLQM_INDEX') or BytesIO(unpack('fit_index.npz'))
    with np.load(path) as f:
        x=f['x']
        return x,f['cid'],np.bitwise_count(x).sum(1,dtype=np.uint16)

def nearest(m):
    x,cid,pop=index()
    q=fp(m)
    n=int(np.bitwise_count(q).sum())
    best=-1.
    for i in range(0,len(x),32768):
        overlap=np.bitwise_count(x[i:i+32768]&q).sum(1,dtype=np.uint16)
        scores=overlap/np.maximum(1,pop[i:i+32768]+n-overlap)
        j=int(scores.argmax())
        if scores[j]>best:
            best=float(scores[j])
            hit=int(cid[i+j])
    return best,hit

SUPPORTED=set('C H N O Cl S F Br P Si B Se K Li Na'.split())
def validate(s,i):
    if not isinstance(s,str) or not s or any(c.isspace() for c in s):
        raise ValueError(f'Expected one SMILES at row {i}')
    m=Chem.MolFromSmiles(s)
    if m is None or not m.GetNumHeavyAtoms():
        raise ValueError(f'Invalid or empty structure at row {i}')
    unsupported={a.GetSymbol() for a in m.GetAtoms()}-SUPPORTED
    if unsupported:
        raise ValueError(f'Unsupported elements at row {i}: {sorted(unsupported)}')
    issues=[]
    if len(Chem.GetMolFrags(m))>1: issues.append('disconnected fragments or salt')
    if Chem.GetFormalCharge(m): issues.append('net charge')
    if any(a.GetNumRadicalElectrons() for a in m.GetAtoms()): issues.append('radical')
    if any(a.GetAtomicNum()==15 for a in m.GetAtoms()): issues.append('phosphorus absent from fitting')
    if m.GetNumHeavyAtoms()>=53: issues.append('large molecule')
    return m,issues

def covariates(m,outside):
    atoms=list(m.GetAtoms())
    n=m.GetNumHeavyAtoms()
    return [np.log1p(n),np.log1p(outside),len(Chem.GetMolFrags(m))>1,
            sum(abs(a.GetFormalCharge()) for a in atoms),
            sum(a.GetIsAromatic() for a in atoms)/max(n,1),
            sum(a.GetAtomicNum() not in (1,6) for a in atoms)/max(n,1),
            sum(a.GetAtomicNum()>10 for a in atoms)/max(n,1),
            any(a.GetAtomicNum()==15 for a in atoms),n>=53]

def scale(z,coef):
    return np.exp(np.clip(np.asarray(z)@np.asarray(coef),-1,1))
