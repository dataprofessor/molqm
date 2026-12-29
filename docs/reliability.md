# How much confidence should I place in a prediction?

## Look for unfamiliar chemistry

```python
from molqm import assess

report = assess(["CCO", "CCOP(=O)(O)O"], properties=["gap_ev"], interval=90)
print(report[["smiles", "interval_group", "nearest_tanimoto",
              "outside_fit_range_count", "input_warnings"]])
```

The second structure contains phosphorus, which was absent from fitting. Check it carefully even if the model returns a plausible value. The first assessment downloads a fingerprint index of about 36 MB.

The largest Tanimoto similarity compares radius-2, 1,024-bit Morgan fingerprints against 950,000 fitting molecules. A closer neighbor shares more fingerprint bits. A high score cannot rule out a large error. The descriptor count reports how many measurements fall outside observed fitting ranges. Treat both as warning signs when screening.

## Read an interval

For each target, molqm calibrates an absolute error radius with 1,200 examples per group. Phosphorus takes precedence, then molecules with at least 53 heavy atoms, then the standard group. For nominal coverage p, the default method uses the sorted absolute residual at one-based rank ceil(1201 × p), with p expressed as a fraction. The estimate plus or minus this radius gives the bounds.

With `adaptive=True`, the model adjusts the radius using molecular characteristics. The point prediction stays the same. Compare both methods in the [coverage audit](benchmarks.md#interval-coverage).

A 90% interval aims to cover about 90 of 100 comparable cases for one property. It gives no guarantee for an individual molecule or all seven targets together. Distribution shifts can reduce coverage.

## Explain an estimate

`explain()` shows the descriptor values used by a model and their TreeSHAP contributions. Here’s how to find the five largest contributions to ethanol’s predicted HOMO energy.

```python
from molqm import explain

effects = explain("CCO", property="homo_ev")
top = effects["shap"].abs().nlargest(5).index
print(effects.loc[top, ["descriptor", "value", "shap"]])
```

The `value` column contains the descriptor measurement. The `shap` column shows how much that feature raises or lowers the estimate relative to the model baseline, in eV for this example.
