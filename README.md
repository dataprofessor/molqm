# molqm

[![PyPI](https://img.shields.io/pypi/v/molqm.svg)](https://pypi.org/project/molqm/)
[![Tests](https://github.com/dataprofessor/molqm/actions/workflows/publish.yml/badge.svg?branch=main)](https://github.com/dataprofessor/molqm/actions/workflows/publish.yml)

[Documentation](https://dataprofessor.github.io/molqm/) · [Tutorials](https://dataprofessor.github.io/molqm/tutorials/) · [Benchmarks](https://dataprofessor.github.io/molqm/benchmarks/) · [API reference](https://dataprofessor.github.io/molqm/api/)

## What is molqm?

**molqm** is a Python library that estimates seven quantum chemical properties from a molecular structure. Give it a SMILES string such as `CCO` for ethanol, or a list of strings, and it returns a pandas DataFrame with one row per molecule.

You can use molqm to compare related molecules, prioritize candidates for a more detailed calculation, or explore which structural features influence a prediction. It uses XGBoost models trained on [PubChemQC](https://doi.org/10.1021/acs.jcim.3c00899) calculations. You can work directly from SMILES without supplying 3D coordinates or running a new density functional theory (DFT) calculation.

## Quickstart

Start with Python 3.12 or 3.13 in a clean environment. The first example downloads about 98 MB once.

```bash
python -m pip install molqm
```

```python
from molqm import predict

print(predict("CCO", properties=["gap_ev"]))
```

The model estimates an energy gap of about **9.69 eV** for ethanol. The first call downloads the requested model and caches it for reuse.

## How accurate are the models?

The 1M dataset supplied 950,000 fitting and 50,000 validation molecules. On the random split of 49,983 molecules, the mean absolute error for the HOMO–LUMO gap was **0.193 eV**. On the element split it rose to **0.441 eV**. These retrospective scores compare predictions with PubChemQC calculations.

See [all seven properties across six test splits](https://dataprofessor.github.io/molqm/benchmarks/) for errors, interval coverage, timing and limitations.

## What are molecular features?

A **molecular feature**, also called a descriptor, is a number that describes part of a molecule's structure. Some descriptors answer simple questions. How many atoms are in a ring? How many carbon atoms are bonded to an oxygen atom?

Consider **ethanol** and **dimethyl ether**. Both have the molecular formula C₂H₆O. The difference is where the oxygen sits. In ethanol it bonds to one carbon and one hydrogen. In dimethyl ether it connects two carbons.

| Feature calculated by molqm | Ethanol (`CCO`) | Dimethyl ether (`COC`) |
| --- | ---: | ---: |
| Carbon neighbors per oxygen | 1 | 2 |
| Hydrogens attached per oxygen | 1 | 0 |
| Fraction of oxygen atoms in a hydroxyl group | 1 | 0 |
| Fraction of oxygen atoms in an ether group | 0 | 1 |

These values let a model distinguish structures that share a molecular formula. They are **inputs** to the models. The energies, dipole moment and charges below are the **outputs**.

### How molqm turns a structure into numbers

molqm uses [molfp](https://pypi.org/project/molfp/) to represent a molecule as a graph. Atoms form the nodes and bonds connect them. The `graph_standard_enriched` representation describes each atom and bond, then summarizes those values across the molecule.

| Feature family | What it captures |
| --- | --- |
| Atom properties | Element, number of connections, formal charge, attached hydrogens, hybridization, aromaticity and ring membership |
| Local environments | Morgan fingerprint bits describing an atom and its surroundings up to one or two bonds away. Different environments can map to the same bit. |
| Functional groups | Whether an atom belongs to one of 20 recognized patterns, including hydroxyl, carbonyl, amide and ether groups |
| Neighbor counts | Nearby atom types, aromatic and ring neighbors, and counts of single and double bonds |
| Bond properties | Bond type, conjugation, ring membership and stereochemistry |
| Graph topology | Whole-molecule characteristics such as atom count, graph density and the fraction of atoms in rings |

Molecules vary in size, so molqm converts these measurements into a fixed-length row. For example, it averages the number of carbon neighbors across all oxygen atoms to produce the first row of the comparison above. If a molecule has no oxygen atoms, the oxygen-specific averages are recorded as zero.

The representation combines 12 summaries of 432 atom features, four summaries of 12 bond features and 10 graph descriptors. That gives **5,242 raw descriptors** per molecule. The models use the **4,279 columns** retained after removing features that were constant in the training pool.

### Inspect the features behind a prediction

`explain()` shows the descriptor values used by a model and their TreeSHAP contributions. Here’s how to find the five largest contributions to ethanol’s predicted HOMO energy.

```python
from molqm import explain

effects = explain("CCO", property="homo_ev")
top = effects["shap"].abs().nlargest(5).index
print(effects.loc[top, ["descriptor", "value", "shap"]])
```

The `value` column contains the descriptor measurement. The `shap` column shows how much that feature raises or lowers the estimate relative to the model baseline, in eV for this example.

## Which properties does molqm predict?

Electrons occupy molecular orbitals. Two orbitals of particular interest are the highest-energy occupied orbital (HOMO) and the lowest-energy unoccupied orbital (LUMO). Their energy difference is called the HOMO–LUMO gap. The remaining predictions describe relative energy and how electric charge is distributed across the molecule.

| Property key | Meaning | Unit |
| --- | --- | --- |
| `homo_ev` | Energy of the highest occupied molecular orbital | eV |
| `lumo_ev` | Energy of the lowest unoccupied molecular orbital | eV |
| `gap_ev` | Independently predicted HOMO–LUMO energy gap | eV |
| `rel_energy_ev` | Total electronic energy after subtracting element-specific atomic reference energies | eV |
| `dipole_debye` | Magnitude of the molecular dipole moment, a measure of charge separation | Debye |
| `min_mulliken` | Lowest estimated Mulliken partial charge among the atoms | Elementary charge (e) |
| `max_mulliken` | Highest estimated Mulliken partial charge among the atoms | Elementary charge (e) |

Pass any combination of these keys to `properties`, or omit it to predict all seven. Each property has its own model, so `gap_ev` may differ from `lumo_ev - homo_ev`. Request all three with `assess()` to see the difference in `gap_discrepancy_ev`.

## Learn molqm in Google Colab

This six-part Data Professor series takes you from your first prediction to offline use. Start with the first two code cells in Part 1 to predict ethanol’s energy gap, or jump straight to any topic. Each notebook includes its own setup, annotated examples and saved outputs.

| Part | Notebook | What you’ll do |
| --- | --- | --- |
| 1 | [Getting started with molqm](https://colab.research.google.com/github/dataprofessor/molqm/blob/main/notebooks/01_Getting_Started_with_molqm.ipynb) | Predict properties for one molecule or a batch and export a CSV. |
| 2 | [Validate SMILES](https://colab.research.google.com/github/dataprofessor/molqm/blob/main/notebooks/02_Validate_SMILES.ipynb) | Catch malformed inputs and flag salts for review. |
| 3 | [Prediction intervals](https://colab.research.google.com/github/dataprofessor/molqm/blob/main/notebooks/03_Prediction_Intervals.ipynb) | Compare group and adaptive intervals at different coverage levels. |
| 4 | [Assess reliability](https://colab.research.google.com/github/dataprofessor/molqm/blob/main/notebooks/04_Assess_Reliability.ipynb) | Use fingerprint similarity and descriptor ranges to spot unfamiliar chemistry. |
| 5 | [Explain predictions with TreeSHAP](https://colab.research.google.com/github/dataprofessor/molqm/blob/main/notebooks/05_Explain_with_SHAP.ipynb) | Plot descriptor contributions and reconstruct a HOMO energy prediction. |
| 6 | [Cache models](https://colab.research.google.com/github/dataprofessor/molqm/blob/main/notebooks/06_Cache_Models.ipynb) | Download selected models and run predictions offline. |

Each link opens directly in Google Colab. You can also [browse the notebook files](https://github.com/dataprofessor/molqm/tree/main/notebooks). A CPU runtime is sufficient.

## First use

An internet connection is required the first time a model is used. The package retrieves versioned files from [GitHub Releases](https://github.com/dataprofessor/molqm/releases/tag/v0.1.0) and verifies SHA-256 before caching. The [checksum list](https://github.com/dataprofessor/molqm/releases/download/v0.1.0/molqm-SHA256SUMS) covers seven XGBoost models and a fingerprint index for 950,000 fitting molecules. Package version 0.1.0 continues to use the [original mirror](https://github.com/dataprofessor/molqm-models/releases/tag/v0.1.0) for the same files. SMILES stay local. One model requires approximately 19–98 MB, all seven about 551 MB. Similarity diagnostics add 36 MB. No model account or token is needed.

For disconnected use, call `molqm.prefetch(include_index=True)` while online. View the directory with `molqm.cache_dir()`. Set MOLQM_CACHE_DIR for custom storage or MOLQM_OFFLINE=1 to prevent downloads. Damaged cache entries are replaced on the next online load.

## Interpretation

Accuracy is moderate for dipole moment. Large molecules and phosphorus-containing structures can show substantial errors. Intervals describe individual properties across similar molecules. Adaptive widths are optional. TreeSHAP describes model contributions and cannot establish causality.

Derived from Maho Nakata and Toshiyuki Maeda, [PubChemQC B3LYP/6-31G*//PM6](https://doi.org/10.1021/acs.jcim.3c00899) (2023), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes include filtering, feature calculation, energy referencing, model fitting and fingerprint indexing. No endorsement is implied.
