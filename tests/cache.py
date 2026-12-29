"""Simulate HTTPS with the exact release bytes and test the installed wheel."""
import os,io,tempfile
from pathlib import Path
from unittest.mock import patch
import molqm
from molqm import _assets as assets

cache=tempfile.TemporaryDirectory()
os.environ['MOLQM_CACHE_DIR']=cache.name
src=Path(__file__).resolve().parents[1]/'molqm/assets'
assert not list(assets.ROOT.glob('*.zst'))
assert molqm.validate_smiles('CCO')['formula']=='C2H6O'
calls=[]
def serve(url,timeout):
    name=url.split('/')[-1]
    assert url == f"https://github.com/dataprofessor/molqm/releases/download/v0.1.0/{name}"
    calls.append(name)
    stream=(src/name).open('rb')
    stream.geturl=lambda:url
    return stream
with patch.object(assets,'urlopen',serve):
    try: molqm.predict('CCO',properties=['unknown'])
    except ValueError: pass
    else: raise AssertionError()
    assert not calls
    a=molqm.predict('CCO',properties=['homo_ev'],interval=90,adaptive=True)
    assert 'lumo_ev' not in a and a.homo_ev_lo90[0]<a.homo_ev[0]
    assert calls==['homo_ev.ubj.zst']
    molqm.explain('CCO',property='homo_ev')
    b=molqm.assess('CCO',properties='homo_ev')
    assert b.nearest_fit_cid[0]==57443785 and len(calls)==2
    molqm.prefetch(include_index=True)
    assert len(calls)==8
    dest=assets.asset('rel_energy_ev.ubj.zst')
    dest.write_bytes(b'corrupt')
    os.environ['MOLQM_OFFLINE']='1'
    try: assets.asset(dest.name)
    except FileNotFoundError: pass
    else: raise AssertionError()
    del os.environ['MOLQM_OFFLINE']
    wrong=io.BytesIO(b'bad')
    wrong.geturl=lambda:assets.BASE
    with patch.object(assets,'urlopen',return_value=wrong):
        try: assets.asset(dest.name)
        except ValueError: pass
        else: raise AssertionError()
    assert dest.read_bytes()==b'corrupt'
    assets.asset(dest.name)
    assert len(calls)==9
print('Selective transfer, cache reuse, corruption detection and repair passed')
