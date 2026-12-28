"""Versioned, checksum-verified downloads. Molecule inputs stay local."""
from pathlib import Path
from functools import lru_cache
import hashlib
import json
import os
import tempfile
import time
from urllib.request import urlopen
from platformdirs import user_cache_path
import zstandard

ROOT = Path(__file__).resolve().with_name('assets')
BASE = 'https://github.com/dataprofessor/molqm-models/releases/download/v0.1.0'

@lru_cache(maxsize=1)
def checks():
    return json.loads((ROOT/'checks.json').read_text())

def cache_dir():
    return Path(os.environ.get('MOLQM_CACHE_DIR') or user_cache_path('molqm',appauthor=False)).expanduser()

def _valid(path,digest):
    if not path.is_file():
        return False
    with path.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()==digest

def asset(filename):
    digest=checks()[filename]
    path=cache_dir()/digest/filename
    if _valid(path,digest):
        return path
    if os.environ.get('MOLQM_OFFLINE')=='1':
        raise FileNotFoundError(f'Missing or damaged {filename}. Disable MOLQM_OFFLINE and run molqm.prefetch().')
    path.parent.mkdir(parents=True,exist_ok=True)
    for attempt in range(3):
        tmp=None
        try:
            with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as out:
                tmp=Path(out.name)
                h=hashlib.sha256()
                with urlopen(f'{BASE}/{filename}',timeout=90) as response:
                    if not response.geturl().startswith('https://'):
                        raise ValueError('Expected an HTTPS model download')
                    while chunk:=response.read(1024*1024):
                        h.update(chunk)
                        out.write(chunk)
            if h.hexdigest()!=digest:
                raise ValueError(f'Checksum mismatch for {filename}')
            os.replace(tmp,path)
            return path
        except OSError as exc:
            if attempt==2:
                raise RuntimeError(f'Could not cache {filename} from {BASE}. Check internet access and write access to {path.parent}.') from exc
            time.sleep(2**attempt)
        finally:
            if tmp is not None:
                tmp.unlink(missing_ok=True)

def targets(properties=None):
    available=json.loads((ROOT/'manifest.json').read_text())['models']
    if properties is None:
        return list(available)
    names=[properties] if isinstance(properties,str) else list(properties)
    if not names or any(n not in available for n in names):
        raise ValueError('Choose one or more of '+', '.join(available))
    return list(dict.fromkeys(names))

def prefetch(properties=None, *, include_index=False):
    """Cache the selected models. Include the similarity index for offline assessment."""
    files=[t+'.ubj.zst' for t in targets(properties)]
    if include_index:
        files.append('fit_index.npz.zst')
    return [asset(name) for name in files]

def unpack(name):
    path=asset(name+'.zst')
    buffer=bytearray()
    with path.open('rb') as stream, zstandard.ZstdDecompressor().stream_reader(stream) as reader:
        while chunk:=reader.read(2**20):
            buffer.extend(chunk)
    if name.endswith('.ubj'):
        expected=json.loads(ROOT.with_name('intervals.json').read_text())['sha'][name]
        if hashlib.sha256(buffer).hexdigest()!=expected:
            raise ValueError(f'Unexpected model: {name}')
    return buffer
