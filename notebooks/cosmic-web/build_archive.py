"""Rebuild the complete, byte-preserving WEB-001–030 archival ZIP.

Run: python analysis/web/build_archive.py
The manifest selects the exact files; no scientific code is executed.
"""
from pathlib import Path
import hashlib
import json
import zipfile

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / 'IHD_WEB_001-030_Complete.zip'

manifest = json.loads((HERE / 'manifest.json').read_text())
paths = sorted([row['path'] for row in manifest['files']] + ['manifest.json'])
for row in manifest['files']:
    data = (HERE / row['path']).read_bytes()
    assert len(data) == row['bytes'] and hashlib.sha256(data).hexdigest() == row['sha256'], row['path']
with zipfile.ZipFile(ARCHIVE, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for name in paths:
        info = zipfile.ZipInfo('IHD_WEB_001-030/' + name, date_time=(2026, 12, 13, 0, 0, 0))
        info.compress_type = zipfile.ZIP_DEFLATED
        info.external_attr = 0o100644 << 16
        z.writestr(info, (HERE / name).read_bytes(), compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
print(json.dumps({'archive': str(ARCHIVE), 'bytes': ARCHIVE.stat().st_size, 'sha256': hashlib.sha256(ARCHIVE.read_bytes()).hexdigest()}, indent=2))
