# molqm · input validation preview

This development release checks SMILES strings before molecular quantum property prediction. It includes no trained weights and does not provide predictions, intervals or SHAP explanations.

Install with `python -m pip install molqm==0.1.0.dev1`.

```python
from molqm import validate_smiles

print(validate_smiles("CCO"))
print(validate_smiles("OP(=O)(O)O")["warnings"])
```

The returned dictionary contains canonical SMILES, molecular formula, heavy atom count, formal charge and warnings. Invalid SMILES and unsupported elements raise ValueError. Warnings flag disconnected fragments, net charge, radicals, phosphorus and large molecules. A successful check does not establish prediction accuracy.
