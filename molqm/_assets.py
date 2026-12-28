"""Read the installed data without extracting permanent files."""
from pathlib import Path
from functools import lru_cache
import json,hashlib
import zstandard

ROOT=Path(__file__).resolve().with_name('assets')

@lru_cache(maxsize=1)
def checks():
    return json.loads((ROOT/'checks.json').read_text())

def unpack(name):
    path=ROOT/(name+'.zst')
    buffer=bytearray()
    with path.open('rb') as stream:
        if hashlib.file_digest(stream,'sha256').hexdigest()!=checks()[path.name]:
            raise ValueError(f'Corrupt bundled file: {name}')
        stream.seek(0)
        with zstandard.ZstdDecompressor().stream_reader(stream) as reader:
            while chunk:=reader.read(2**20):
                buffer.extend(chunk)
    if name.endswith('.ubj'):
        expected=json.loads(ROOT.with_name('intervals.json').read_text())['sha'][name]
        if hashlib.sha256(buffer).hexdigest()!=expected:
            raise ValueError(f'Unexpected model: {name}')
    return buffer
