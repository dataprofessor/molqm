# molqm

Predict seven molecular properties from SMILES using locally bundled XGBoost models trained on PubChemQC data. This research preview includes the compressed models, calibration data and a 950,000-molecule fingerprint index. The wheel is about 587 MB. Inference works offline after installation.

## Local installation

Use Python 3.13 and run `python -m pip install .` in this directory.

```python
from molqm import predict, assess, explain

print(predict("CCO"))
print(assess(["CCO", "CC(=O)O"], interval=90))
print(explain("CCO", property="homo_ev"))
```

Energies are in eV, dipole moments in Debye and minimum and maximum Mulliken charges in elementary charge units. Relative energy subtracts atomic references. The energy gap is independently predicted. Dipole accuracy is moderate. Treat predictions for unfamiliar structures, especially phosphorus-containing molecules, with caution. Prediction intervals describe individual properties across comparable molecules. SHAP contributions describe model behavior.

To start the demo, install Streamlit 1.69.0, change into demo and run `python -m streamlit run app.py`.

## Release process

Pushes to main, pull requests and manual runs build and test the wheel. Only a published GitHub Release with a tag matching the package version and a leading v can publish. Configure PyPI Trusted Publishing with dataprofessor, molqm, publish.yml and environment pypi. After confirming redistribution rights and a sufficient PyPI file limit, set the repository Actions variable PYPI_PUBLISH_ENABLED to true before creating a release. Never commit credentials.

All releases stay in the 0.1.x series. Set PYPI_RELEASE_TAG to the exact authorized tag before enabling publication. The v0.1.0.dev1 prerelease builds only the input validator in preview/. Its tests run on main as well. The full package retains its own version. Disable publication and clear the tag after each release.
