"""Run after molqm.prefetch(), in an isolated process on macOS or Linux."""
import json
import resource
import statistics
import sys
import time
import molqm

sample = ["CCO", "COC", "CC(=O)O", "c1ccccc1", "CCN", "CCCO", "CC(=O)C", "CC(C)O"]
results = {}
for stage, rows, repeats in [("first", sample[:1], 1), ("single", sample[:1], 5), ("batch8", sample, 5)]:
    times = []
    for _ in range(repeats):
        start = time.perf_counter()
        output = molqm.predict(rows)
        times.append(time.perf_counter() - start)
        assert output.shape == (len(rows), 8)
    results[stage] = statistics.median(times)
results["peak_mib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1048576 if sys.platform == "darwin" else 1024)
print(json.dumps(results, indent=2))
