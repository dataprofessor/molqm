"""Regenerate docs/benchmarks.md from the archived aggregate evaluation tables."""
import csv
import json
from pathlib import Path
from statistics import mean

root = Path(__file__).resolve().parents[1]
docs = root / "docs"
models = json.loads((root / "molqm/assets/manifest.json").read_text())["models"]
splits = ["random", "scaffold", "cluster", "size", "temporal", "element"]

def read(name):
    with (docs / "data" / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))

metrics = read("metrics")
coverage = read("coverage")
scale = read("scale")
assert len(metrics) == len(scale) == 42 and len(coverage) == 252
scores = {(r["test_split"], r["target"]): r for r in metrics}
sizes = {(r["test_split"], r["target"]): r for r in scale}
for key, r in scores.items():
    model = models[r["target"]]
    assert int(r["selected_trees"]) == model["trees"]
    assert int(r["selected_leaves"]) == model["leaves"]
    assert int(r["n_train"]) == 950000
    assert abs(float(r["q2_255"]) - float(sizes[key]["q2_1m"])) < 1e-6
    for metric in ["mae", "rmse", "q2"]:
        assert float(r[metric+"_selected"]) == float(r[metric+"_"+r["selected_leaves"]])
assert len(scores) == len(sizes) == 42
assert {(r["test_split"],r["target"]) for r in scale if float(r["gain"]) <= 0} == {("element","gap_ev"),("element","homo_ev")}
text = ["""# Model benchmarks

**Which estimates travel well to unfamiliar molecules?** On the random split, the gap model has a mean absolute error of 0.193 eV. On the element split it rises to 0.441 eV. Use the split closest to your intended application.

[Prediction metrics](data/metrics.csv) · [Coverage audit](data/coverage.csv) · [Training size comparison](data/scale.csv)

## Study design

The [v0.1.0 assets](https://github.com/dataprofessor/molqm/releases/tag/v0.1.0) use 950,000 molecules for fitting and 50,000 for validation. Each property has its own XGBoost model. The lower recorded standardized validation RMSE selected a maximum of 63 leaves for relative energy and 255 for the six other targets. Tree counts vary by property.

These are retrospective comparisons against PubChemQC calculations. Test results were visible before final selection. Stopping policies and resume histories differed. Treat the comparisons as descriptive. Independent external validation remains open.

## Predictive performance

Q² uses 1 minus the sum of squared prediction errors divided by the sum of squared deviations from each test set mean. This is the test-set R² convention. Higher is better. MAE measures typical absolute error and RMSE gives larger errors more weight. Both use the target unit.

| Property | Trees | Random | Scaffold | Cluster | Size | Temporal | Element |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"""]
for t,m in models.items():
    text.append(f"| {t} | {m['trees']:,} | " + " | ".join(f"{float(scores[s,t]['q2_selected']):.3f}" for s in splits)+" |")
text.append("""
## Errors by split

Energy errors are in eV, dipole errors in Debye and Mulliken charge errors in elementary charges. Compare errors within the same property. The six panels are separate evaluations and should not be pooled.
""")
for s in splits:
    n = {int(scores[s,t]["molecules"]) for t in models}
    assert len(n) == 1
    text.append(f"### {s.title()} · {n.pop():,} molecules\n\n| Property | MAE | RMSE |\n| --- | ---: | ---: |")
    for t in models:
        r = scores[s,t]
        text.append(f"| {t} | {float(r['mae_selected']):.4f} | {float(r['rmse_selected']):.4f} |")
    text.append("")
text.append("""## Training size

Comparing the 200K and 1M experiments at a fixed 255-leaf limit, Q² rose in 40 of 42 comparisons. Both declines occurred on the element split. Gap Q² fell from 0.715 to 0.707 and HOMO from 0.674 to 0.634. The larger experiment also used different tree counts. This comparison includes the 255-leaf relative-energy baseline. The shipped model uses 63 leaves.

## Interval coverage

Calibration used 1,200 examples per group. The audit sampled 512 molecules from each split and computed coverage separately for seven properties. Each cell below is their unweighted average. It does not measure simultaneous coverage of all outputs.

| Split | Group 80% | Group 90% | Group 95% | Adaptive 90% |
| --- | ---: | ---: | ---: | ---: |""")
for s in splits:
    cells = []
    for method, level in [("group",80),("group",90),("group",95),("adaptive",90)]:
        rows = [r for r in coverage if r["split"]=="test_"+s and r["method"]==method and int(r["level"])==level]
        assert len(rows)==7 and {r["target"] for r in rows}==set(models) and all(int(r["n"])==512 for r in rows)
        cells.append(f"{mean(float(r['coverage']) for r in rows):.1%}")
    text.append(f"| {s.title()} | "+" | ".join(cells)+" |")
text.append("""
Temporal relative-energy coverage reached **82.4%** for nominal 90% group intervals and **84.8%** with adaptive intervals. Use particular care under distribution shift. See [how to interpret intervals](reliability.md).

## Local inference cost

On one arm64 Mac running Python 3.13 with OMP_NUM_THREADS set to 2, the first all-property prediction took 4.65 seconds with cached assets. Median warm times over five runs were 33 ms for ethanol and 263 ms for eight small molecules. Peak process memory was about 2.78 GiB. Imports and downloads are excluded from timing. Hardware, structure size and process state affect these figures.

Run [the timing script](https://github.com/dataprofessor/molqm/blob/main/benchmarks/inference.py) after prefetching. The [report script](https://github.com/dataprofessor/molqm/blob/main/benchmarks/report.py) rebuilds the tables from archived aggregate scores. It does not retrain or rescore the models.
""")
(docs/"benchmarks.md").write_text("\n".join(text))
