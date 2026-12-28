"""Input diagnostics for molqm."""
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from importlib.metadata import version

__version__ = version("molqm")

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


def validate_smiles(smiles):
    """Check one SMILES and return structural diagnostics and domain warnings."""
    mol, issues = validate(smiles, 0)
    return dict(canonical_smiles=Chem.MolToSmiles(mol),
                formula=CalcMolFormula(mol),
                heavy_atoms=mol.GetNumHeavyAtoms(),
                formal_charge=Chem.GetFormalCharge(mol),
                warnings=issues)
