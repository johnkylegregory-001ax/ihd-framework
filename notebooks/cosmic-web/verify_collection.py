"""Verify the archived WEB-001–030 files and original notebook structure.

Run: python analysis/web/verify_collection.py
This checks archival integrity; it does not execute scientific calculations.
"""
from pathlib import Path
import hashlib
import json
import zipfile

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / 'IHD_WEB_001-030_Complete.zip'


def verify():
    manifest = json.loads((HERE / 'manifest.json').read_text())
    for row in manifest['files']:
        path = HERE / row['path']
        data = path.read_bytes()
        assert len(data) == row['bytes'], row['path']
        assert hashlib.sha256(data).hexdigest() == row['sha256'], row['path']
    catalogue = json.loads((HERE / 'catalogue.json').read_text())
    studies = catalogue['studies']
    assert [s['study'] for s in studies] == [f'IHD-WEB-{n:03}' for n in range(1, 31)]
    assert len({s['report'] for s in studies}) == 30
    notebooks = [n for s in studies for n in s['notebooks']]
    assert len(notebooks) == 28
    assert [s['study'] for s in studies if not s['notebooks']] == ['IHD-WEB-016', 'IHD-WEB-021']
    for row in notebooks:
        obj = json.loads((HERE / row['path']).read_text())
        assert obj['nbformat'] == 4 and isinstance(obj['cells'], list)
        code = [c for c in obj['cells'] if c['cell_type'] == 'code']
        assert len(code) == row['code_cells']
        assert sum(c.get('execution_count') is not None for c in code) == row['cells_with_execution_count']
        assert sum(o.get('output_type') == 'error' for c in code for o in c.get('outputs', [])) == row['stored_error_outputs']
    archive_checked = False
    if ARCHIVE.exists():
        expected = {r['path'] for r in manifest['files']} | {'manifest.json'}
        with zipfile.ZipFile(ARCHIVE) as z:
            assert z.testzip() is None
            prefix = 'IHD_WEB_001-030/'
            assert len(z.namelist()) == len(set(z.namelist()))
            assert set(z.namelist()) == {prefix + p for p in expected}
            for path in expected:
                assert z.read(prefix + path) == (HERE / path).read_bytes(), path
        archive_checked = True
    return {
        'files_with_verified_sha256': len(manifest['files']),
        'main_reports': 30, 'notebooks': 28,
        'archive_crc_membership_and_bytes_verified': archive_checked,
        'stored_notebook_error_outputs': sum(n['stored_error_outputs'] for n in notebooks),
        'scientific_computations_rerun': False,
    }


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
