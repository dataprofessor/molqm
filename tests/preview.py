import molqm
assert molqm.__version__ == "0.1.0.dev1"
r = molqm.validate_smiles("CCO")
assert r["formula"] == "C2H6O" and r["heavy_atoms"] == 3 and not r["warnings"]
assert molqm.validate_smiles("OP(=O)(O)O")["warnings"]
for s in ["", "bad input", "[Fe]"]:
    try:
        molqm.validate_smiles(s)
    except ValueError:
        continue
    raise AssertionError(s)
print("Preview checks passed")
