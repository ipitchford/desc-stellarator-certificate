"""Exact text export of the archived DESC HDF5 file, and the reader used by every script.

Provenance of the source file (not redistributed here):
  https://github.com/landreman/analytic_3d_equilibria/blob/c97fbcdd879206e0cfee6ad6e885ae0b13e215e8/sheared_iota/20260912-02_analytic_3D_equilibrium_with_sheared_iota_desc.h5
  repository revision c97fbcdd879206e0cfee6ad6e885ae0b13e215e8, copyright (c) 2026 Matt Landreman, MIT licence (data/LICENSE)
  SHA-256 cc8eb0bd57b168e4f4de2a166ac4106e161b511e98eddc9005d5b5310841f67f

data/desc-h5-dump.json holds every 64-bit float and 64-bit integer dataset of that file,
dumped with `h5dump -b LE`. Floats are stored as float.hex() strings, so each value is
recovered bit for bit; integers are stored as JSON integers. String and enumeration
datasets (solver metadata) are omitted; no script reads them.

  Regenerate:  python code/desc_data.py export UPSTREAM.h5 data/desc-h5-dump.json
  Check:       python code/desc_data.py verify UPSTREAM.h5 data/desc-h5-dump.json
Both need h5dump (HDF5 command-line tools). Reading the export needs only the standard library.
"""
import hashlib, json, struct, subprocess, sys, tempfile
from pathlib import Path

SOURCE_SHA256 = 'cc8eb0bd57b168e4f4de2a166ac4106e161b511e98eddc9005d5b5310841f67f'
SOURCE_URL = ('https://github.com/landreman/analytic_3d_equilibria/blob/'
              'c97fbcdd879206e0cfee6ad6e885ae0b13e215e8/sheared_iota/'
              '20260912-02_analytic_3D_equilibrium_with_sheared_iota_desc.h5')
EXPORT = Path(__file__).resolve().parent.parent / 'data' / 'desc-h5-dump.json'
EXPORT_SHA256 = 'c285895a0812b0746e2b1cd2466101ed4c9af45421114decf370f173372d68bb'  # SHA-256 of data/desc-h5-dump.json, fixed after export
KINDS = {'H5T_IEEE_F64LE': 'd', 'H5T_STD_I64LE': 'q'}


def _dump(h5, name):
    head = subprocess.check_output(['h5dump', '-H', '-d', name, str(h5)], text=True)
    kind = next((k for k in KINDS if k in head), None)
    if kind is None:
        return None
    space = head.split('DATASPACE', 1)[1].split('\n', 1)[0]
    dims = [] if 'SCALAR' in space else [int(t) for t in space.split('(', 1)[1].split(')', 1)[0].replace(' ', '').split(',')]
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / 'raw'
        status = subprocess.check_output(['h5dump', '-d', name, '-b', 'LE', '-o', str(out), str(h5)], text=True)
        assert kind in status
        buf = out.read_bytes()
    vals = struct.unpack('<' + str(len(buf) // 8) + KINDS[kind], buf)
    n = 1
    for d in dims:
        n *= d
    assert len(vals) == n and len(buf) == 8 * n
    return kind, dims, vals


def _names(h5):
    lines = subprocess.check_output(['h5dump', '-n', str(h5)], text=True).splitlines()
    return [l.split()[1] for l in lines if l.split()[:1] == ['dataset']]


def export(h5, target):
    h5 = Path(h5)
    assert hashlib.sha256(h5.read_bytes()).hexdigest() == SOURCE_SHA256
    data = {}
    for name in _names(h5):
        got = _dump(h5, name)
        if got is None:
            continue
        kind, dims, vals = got
        data[name.lstrip('/')] = {'type': kind, 'dims': dims,
                                  'values': [float.hex(v) for v in vals] if KINDS[kind] == 'd' else list(vals)}
    doc = {'format': 'desc-h5-dump 1',
           'source': {'url': SOURCE_URL, 'sha256': SOURCE_SHA256, 'licence': 'MIT, copyright (c) 2026 Matt Landreman; see data/LICENSE'},
           'h5dump_version': subprocess.check_output(['h5dump', '-V'], text=True).strip(),
           'datasets': data}
    Path(target).write_text(json.dumps(doc, indent=0, sort_keys=True) + '\n')


def verify(h5, target):
    doc = json.loads(Path(target).read_text())
    count = 0
    for name in _names(Path(h5)):
        got = _dump(Path(h5), name)
        if got is None:
            assert name.lstrip('/') not in doc['datasets']
            continue
        kind, dims, vals = got
        rec = doc['datasets'][name.lstrip('/')]
        assert rec['type'] == kind and rec['dims'] == dims
        mine = tuple(float.fromhex(v) for v in rec['values']) if KINDS[kind] == 'd' else tuple(rec['values'])
        fmt = '<' + str(len(vals)) + KINDS[kind]
        assert struct.pack(fmt, *mine) == struct.pack(fmt, *vals), name
        count += len(vals)
    assert count == sum(len(r['values']) for r in doc['datasets'].values())
    print('verified', len(doc['datasets']), 'datasets,', count, 'values bit for bit')


_DOC = None


def load(path=EXPORT):
    global _DOC
    if _DOC is None:
        raw = Path(path).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == EXPORT_SHA256, 'export file does not match the pinned digest'
        _DOC = json.loads(raw)
        assert _DOC['source']['sha256'] == SOURCE_SHA256
    return _DOC


def use(path):
    """Diagnostics only (ax_columns.py, figures.py): read another export made with `export`.
    The proof scripts always read the pinned export above."""
    global _DOC
    if Path(path).resolve() == EXPORT.resolve():
        load()
    else:
        _DOC = json.loads(Path(path).read_bytes())


def get(name, integer=False):
    """Flat tuple of one dataset, in the row-major order of `h5dump -b LE`."""
    rec = load()['datasets'][name.lstrip('/')]
    assert rec['type'] == ('H5T_STD_I64LE' if integer else 'H5T_IEEE_F64LE')
    if integer:
        return tuple(int(v) for v in rec['values'])
    return tuple(float.fromhex(v) for v in rec['values'])


def has(name):
    return name.lstrip('/') in load()['datasets']


if __name__ == '__main__':
    {'export': export, 'verify': verify}[sys.argv[1]](sys.argv[2], sys.argv[3])
