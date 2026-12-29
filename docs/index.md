# Predict molecular properties from SMILES

molqm estimates seven quantum chemical properties using models trained on PubChemQC calculations. Start with ethanol. Its SMILES string, `CCO`, describes two carbons bonded to an oxygen. You can predict its orbital energy gap without supplying 3D coordinates.

## Make one prediction

Use a clean Python 3.12 or 3.13 environment. The first request downloads the selected model. For the gap model, allow about 98 MB. Your SMILES stay on your computer.

```bash
python -m pip install molqm
```

```python
from molqm import predict

print(predict("CCO", properties=["gap_ev"]))
```

```text
  smiles    gap_ev
0    CCO  9.691477
```

The model estimates an energy difference of **9.69 electron volts** between the highest occupied and lowest unoccupied orbitals. This is a screening estimate. Use a dedicated calculation for a precise value.

## Compare two molecules

Ethanol and dimethyl ether have the same formula. Does moving the oxygen change the prediction?

```python
from molqm import predict

pairs = predict(["CCO", "COC"], properties=["gap_ev"], interval=90)
print(pairs[["smiles", "gap_ev", "gap_ev_lo90", "gap_ev_hi90"]].round(2))
```

| Molecule | Predicted gap | 90% interval |
| --- | ---: | ---: |
| Ethanol | 9.69 eV | 9.25–10.14 eV |
| Dimethyl ether | 9.99 eV | 9.54–10.44 eV |

Read each estimate alongside its lower and upper bounds. A small predicted difference alone gives little evidence for a ranking. The intervals describe single properties and do not test differences.

- [See how the two structures differ](science.md)
- [Run six guided notebooks](tutorials.md)
- [Check model errors by chemical split](benchmarks.md)
- [Understand intervals and model explanations](reliability.md)
