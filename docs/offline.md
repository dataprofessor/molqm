# Offline use and troubleshooting

## Prepare while connected

```python
import molqm

print(molqm.cache_dir())
molqm.prefetch(properties=["gap_ev"], include_index=True)
```

This caches the gap model and the similarity index. For all seven models and the index, call `molqm.prefetch(include_index=True)`. Allow about 587 MB for the compressed assets. Loading models requires additional memory.

## Check disconnected use

```bash
MOLQM_OFFLINE=1 python -c 'import molqm; print(molqm.predict("CCO", properties=["gap_ev"]))'
```

The command uses a POSIX shell. Set MOLQM_CACHE_DIR to the same writable directory during prefetch and inference if you need a custom location.

| Symptom | What to check |
| --- | --- |
| Missing or damaged asset | Unset MOLQM_OFFLINE and prefetch the affected model again. Keep checksum verification enabled. |
| Prediction works, assessment fails offline | Include the fingerprint index when prefetching. |
| Unknown property | Use the exact [property key](science.md#which-properties-does-molqm-predict). |
| Invalid molecule | Check individual strings with validate_smiles before batching. Remove whitespace and review unsupported elements. |
| Installation fails on a newer interpreter | Try a clean Python 3.13 environment and check binary dependencies. |
| High memory use | Request fewer properties and run large collections in batches. |

[Model files and checksums](https://github.com/dataprofessor/molqm/releases/tag/v0.1.0) · [Report an issue](https://github.com/dataprofessor/molqm/issues)
