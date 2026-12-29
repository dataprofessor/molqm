# Model benchmarks

**Which estimates travel well to unfamiliar molecules?** On the random split, the gap model has a mean absolute error of 0.193 eV. On the element split it rises to 0.441 eV. Use the split closest to your intended application.

[Prediction metrics](data/metrics.csv) · [Coverage audit](data/coverage.csv) · [Training size comparison](data/scale.csv)

## Study design

The [v0.1.0 assets](https://github.com/dataprofessor/molqm/releases/tag/v0.1.0) use 950,000 molecules for fitting and 50,000 for validation. Each property has its own XGBoost model. The lower recorded standardized validation RMSE selected a maximum of 63 leaves for relative energy and 255 for the six other targets. Tree counts vary by property.

These are retrospective comparisons against PubChemQC calculations. Test results were visible before final selection. Stopping policies and resume histories differed. Treat the comparisons as descriptive. Independent external validation remains open.

## Predictive performance

Q² uses 1 minus the sum of squared prediction errors divided by the sum of squared deviations from each test set mean. This is the test-set R² convention. Higher is better. MAE measures typical absolute error and RMSE gives larger errors more weight. Both use the target unit.

| Property | Trees | Random | Scaffold | Cluster | Size | Temporal | Element |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| dipole_debye | 11,785 | 0.498 | 0.426 | 0.363 | 0.406 | 0.360 | 0.419 |
| gap_ev | 15,004 | 0.914 | 0.859 | 0.858 | 0.817 | 0.879 | 0.707 |
| homo_ev | 14,677 | 0.860 | 0.808 | 0.851 | 0.776 | 0.821 | 0.634 |
| lumo_ev | 14,998 | 0.949 | 0.916 | 0.910 | 0.820 | 0.921 | 0.768 |
| max_mulliken | 14,767 | 0.984 | 0.984 | 0.982 | 0.920 | 0.986 | 0.322 |
| min_mulliken | 10,562 | 0.966 | 0.958 | 0.968 | 0.901 | 0.959 | 0.700 |
| rel_energy_ev | 12,172 | 0.931 | 0.909 | 0.927 | 0.854 | 0.916 | 0.323 |

## Errors by split

Energy errors are in eV, dipole errors in Debye and Mulliken charge errors in elementary charges. Compare errors within the same property. The six panels are separate evaluations and should not be pooled.

### Random · 49,983 molecules

| Property | MAE | RMSE |
| --- | ---: | ---: |
| dipole_debye | 1.1366 | 1.5066 |
| gap_ev | 0.1931 | 0.2680 |
| homo_ev | 0.1376 | 0.1871 |
| lumo_ev | 0.1422 | 0.1954 |
| max_mulliken | 0.0162 | 0.0323 |
| min_mulliken | 0.0114 | 0.0171 |
| rel_energy_ev | 0.1877 | 0.3574 |

### Scaffold · 50,120 molecules

| Property | MAE | RMSE |
| --- | ---: | ---: |
| dipole_debye | 1.2615 | 1.6417 |
| gap_ev | 0.2136 | 0.2857 |
| homo_ev | 0.1459 | 0.1933 |
| lumo_ev | 0.1567 | 0.2078 |
| max_mulliken | 0.0177 | 0.0326 |
| min_mulliken | 0.0125 | 0.0180 |
| rel_energy_ev | 0.2169 | 0.4154 |

### Cluster · 50,610 molecules

| Property | MAE | RMSE |
| --- | ---: | ---: |
| dipole_debye | 1.2747 | 1.6478 |
| gap_ev | 0.2089 | 0.2779 |
| homo_ev | 0.1484 | 0.1960 |
| lumo_ev | 0.1528 | 0.2038 |
| max_mulliken | 0.0177 | 0.0324 |
| min_mulliken | 0.0113 | 0.0165 |
| rel_energy_ev | 0.1912 | 0.3282 |

### Size · 50,000 molecules

| Property | MAE | RMSE |
| --- | ---: | ---: |
| dipole_debye | 1.8906 | 2.5132 |
| gap_ev | 0.2840 | 0.3840 |
| homo_ev | 0.1789 | 0.2414 |
| lumo_ev | 0.2221 | 0.2983 |
| max_mulliken | 0.0365 | 0.0756 |
| min_mulliken | 0.0190 | 0.0278 |
| rel_energy_ev | 0.6796 | 1.1718 |

### Temporal · 50,000 molecules

| Property | MAE | RMSE |
| --- | ---: | ---: |
| dipole_debye | 1.2655 | 1.6374 |
| gap_ev | 0.2239 | 0.2971 |
| homo_ev | 0.1554 | 0.2025 |
| lumo_ev | 0.1643 | 0.2180 |
| max_mulliken | 0.0181 | 0.0315 |
| min_mulliken | 0.0126 | 0.0185 |
| rel_energy_ev | 0.2190 | 0.3742 |

### Element · 50,000 molecules

| Property | MAE | RMSE |
| --- | ---: | ---: |
| dipole_debye | 1.4974 | 1.9768 |
| gap_ev | 0.4406 | 0.6044 |
| homo_ev | 0.3008 | 0.4045 |
| lumo_ev | 0.3155 | 0.4172 |
| max_mulliken | 0.2262 | 0.2580 |
| min_mulliken | 0.0382 | 0.0525 |
| rel_energy_ev | 1.5311 | 2.0326 |

## Training size

Comparing the 200K and 1M experiments at a fixed 255-leaf limit, Q² rose in 40 of 42 comparisons. Both declines occurred on the element split. Gap Q² fell from 0.715 to 0.707 and HOMO from 0.674 to 0.634. The larger experiment also used different tree counts. This comparison includes the 255-leaf relative-energy baseline. The shipped model uses 63 leaves.

## Interval coverage

Calibration used 1,200 examples per group. The audit sampled 512 molecules from each split and computed coverage separately for seven properties. Each cell below is their unweighted average. It does not measure simultaneous coverage of all outputs.

| Split | Group 80% | Group 90% | Group 95% | Adaptive 90% |
| --- | ---: | ---: | ---: | ---: |
| Random | 80.7% | 90.1% | 94.9% | 90.2% |
| Scaffold | 77.4% | 88.4% | 94.1% | 88.1% |
| Cluster | 78.6% | 88.4% | 93.9% | 88.0% |
| Size | 80.1% | 90.0% | 94.8% | 89.3% |
| Temporal | 74.8% | 86.9% | 93.7% | 88.1% |
| Element | 77.7% | 89.5% | 94.8% | 89.0% |

Temporal relative-energy coverage reached **82.4%** for nominal 90% group intervals and **84.8%** with adaptive intervals. Use particular care under distribution shift. See [how to interpret intervals](reliability.md).

## Local inference cost

On one arm64 Mac running Python 3.13 with OMP_NUM_THREADS set to 2, the first all-property prediction took 4.65 seconds with cached assets. Median warm times over five runs were 33 ms for ethanol and 263 ms for eight small molecules. Peak process memory was about 2.78 GiB. Imports and downloads are excluded from timing. Hardware, structure size and process state affect these figures.

Run [the timing script](https://github.com/dataprofessor/molqm/blob/main/benchmarks/inference.py) after prefetching. The [report script](https://github.com/dataprofessor/molqm/blob/main/benchmarks/report.py) rebuilds the tables from archived aggregate scores. It does not retrain or rescore the models.
