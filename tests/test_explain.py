from molqm import predict,explain
import numpy as np
items=['CCO','CC(=O)Oc1ccccc1C(=O)O','Cn1c(=O)c2c(ncn2C)n(C)c1=O']
p=predict(items)
for t in p.columns[1:]:
 a=explain(items,t)
 assert len(a)==4279*3
 np.testing.assert_allclose(a.groupby('row').prediction.first(),p[t],atol=1e-6)
 print(t,a.rounding_error.abs().max(),a.iloc[a.shap.abs().argmax()].descriptor,flush=True)
