# Python API

Import functions from `molqm`. Prediction functions accept one SMILES string or a nonempty sequence of strings and preserve input order.

## validate_smiles(smiles)

Checks one string. Returns a dictionary with canonical SMILES, formula, heavy atom count, formal charge and warnings. Invalid strings, unsupported elements and structures without heavy atoms raise `ValueError`. Salts, net charges, radicals, phosphorus and large molecules generate warnings.

```python
from molqm import validate_smiles

assert validate_smiles("CCO")["formula"] == "C2H6O"
```

## predict

```text
predict(smiles, *, properties=None, model_dir=None, diagnostics=False,
        interval=None, adaptive=False, strict=False)
```

Returns a pandas DataFrame with one row per input, a smiles column and requested [property columns](science.md#which-properties-does-molqm-predict). Invalid input fails the batch.

| Argument | Behavior |
| --- | --- |
| properties | One key or a list of keys. Omit for all seven. |
| model_dir | Optional local model directory override for compatible assets. Leave unset for managed downloads. |
| diagnostics | Include assessment fields and load the similarity index. |
| interval | 80, 90 or 95 adds interval_group and paired columns such as gap_ev_lo90 and gap_ev_hi90. |
| adaptive | Adjust interval widths. Requires an interval level. |
| strict | Raise ValueError on flagged inputs. |

## assess(smiles, **kwargs)

Calls predict with diagnostics enabled. Pass other prediction options by keyword. Adds input_warnings, nearest_fit_cid, nearest_tanimoto, low_similarity and outside_fit_range_count. Include homo_ev, lumo_ev and gap_ev together for gap_discrepancy_ev.

## explain(smiles, property="homo_ev", *, model_dir=None)

Returns a DataFrame with 4,279 rows per molecule for one target. Group by row for batches. The baseline plus the sum of shap values reconstructs the prediction up to rounding. See the [worked example](reliability.md#explain-an-estimate).

## prefetch(properties=None, *, include_index=False)

Downloads missing files and returns their local paths. Omit properties for all models. Set include_index for offline assessment.

## cache_dir()

Returns the configured cache directory as a pathlib.Path. See [offline setup](offline.md).
