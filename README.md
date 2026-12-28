# molqm

Predict seven quantum chemical properties from SMILES. The main Python package handles model downloads automatically.

```bash
python -m pip install molqm
```

```python
from molqm import validate_smiles, predict, assess, explain

print(validate_smiles("CCO"))
print(predict("CCO", properties=["homo_ev"]))
print(predict(["CCO", "CC(=O)O"]))
print(assess("CCO", interval=90))
print(explain("CCO", property="homo_ev"))
```

## Learn molqm in Google Colab

This six-part Data Professor series takes you from your first prediction to offline use. Start with the first two code cells in Part 1 to predict ethanol’s energy gap, or jump straight to any topic. Each notebook includes its own setup, annotated examples and saved outputs.

| Part | Notebook | What you’ll do |
| --- | --- | --- |
| 1 | [Getting started with molqm](notebooks/01_Getting_Started_with_molqm.ipynb) | Predict properties for one molecule or a batch and export a CSV. |
| 2 | [Validate SMILES](notebooks/02_Validate_SMILES.ipynb) | Catch malformed inputs and flag salts for review. |
| 3 | [Prediction intervals](notebooks/03_Prediction_Intervals.ipynb) | Compare group and adaptive intervals at different coverage levels. |
| 4 | [Assess reliability](notebooks/04_Assess_Reliability.ipynb) | Use fingerprint similarity and descriptor ranges to spot unfamiliar chemistry. |
| 5 | [Explain predictions with TreeSHAP](notebooks/05_Explain_with_SHAP.ipynb) | Plot descriptor contributions and reconstruct a HOMO energy prediction. |
| 6 | [Cache models](notebooks/06_Cache_Models.ipynb) | Download selected models and run predictions offline. |

To run a notebook, download its `.ipynb` file and open it in [Google Colab](https://colab.research.google.com/) using **File → Upload notebook**. A CPU runtime is sufficient.

## First use

An internet connection is required the first time a model is used. The package retrieves versioned files from [GitHub Releases](https://github.com/dataprofessor/molqm-models/releases/tag/v0.1.0) and verifies SHA-256 before caching. SMILES stay local. One model requires approximately 19–98 MB, all seven about 551 MB. Similarity diagnostics add 36 MB. No model account or token is needed.

Select any combination of homo_ev, lumo_ev, gap_ev, rel_energy_ev, dipole_debye, min_mulliken and max_mulliken. Cross-property checks run only when their inputs are selected. Energies use eV, dipoles use Debye and charges use elementary charge units.

For disconnected use, call `molqm.prefetch(include_index=True)` while online. View the directory with `molqm.cache_dir()`. Set MOLQM_CACHE_DIR for custom storage or MOLQM_OFFLINE=1 to prevent downloads. Damaged cache entries are replaced on the next online load.

## Interpretation

These estimates use independently trained XGBoost models. Relative energy subtracts atomic references. Accuracy is moderate for dipole moment. Large molecules and phosphorus-containing structures can show substantial errors. Intervals describe individual properties across similar molecules. Adaptive widths are optional. TreeSHAP describes model contributions and cannot establish causality.

Derived from Maho Nakata and Toshiyuki Maeda, [PubChemQC B3LYP/6-31G*//PM6](https://doi.org/10.1021/acs.jcim.3c00899) (2023), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes include filtering, feature calculation, energy referencing, model fitting and fingerprint indexing. No endorsement is implied.
