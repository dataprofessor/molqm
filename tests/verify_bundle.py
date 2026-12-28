"""Run with the installed wheel from an empty working directory."""
import sys,os
def offline(event,args):
    if event in ('socket.connect','socket.getaddrinfo'):
        raise RuntimeError('Network access during inference')
    if event=='open' and '/dft-predict/' in str(args[0]) and '/.venv-colab/' not in str(args[0]):
        raise RuntimeError('Project file accessed: '+str(args[0]))
sys.addaudithook(offline)
import molqm,numpy as np
from molqm._assets import ROOT
print(molqm.__file__,flush=True)
assert len(list(ROOT.glob('*.ubj.zst')))==7
p=molqm.predict('CCO')
np.testing.assert_allclose(p.iloc[0,1:].to_numpy(float),[2.013041,9.691477,-7.068805,2.069018,.387919,-.613577,.377931],atol=1e-5)
for adaptive in [False,True]:
 a=molqm.assess(['CCO','CC(=O)O'],interval=90,adaptive=adaptive)
 assert a.nearest_fit_cid[0]==57443785
 for t in p.columns[1:]:
  np.testing.assert_allclose(p[t][0],a[t][0],atol=1e-5)
  assert (a[t+'_lo90']<a[t]).all() and (a[t+'_hi90']>a[t]).all()
for t in p.columns[1:]:
 e=molqm.explain('CCO',property=t)
 assert len(e)==4279 and abs(e.baseline.iloc[0]+e.shap.sum()-p[t][0])<1e-4
print('Offline tests passed')
