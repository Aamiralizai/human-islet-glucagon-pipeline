"""Read-only protection checks for the new methylation measurement pilot."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import os
import sys

sys.dont_write_bytecode = True
BASE = Path(__file__).resolve().parents[1]
ROOT = BASE.parent
TMP = BASE / 'data' / 'tmp'
TMP.mkdir(parents=True, exist_ok=True)
for key in ('TMP', 'TEMP', 'TMPDIR', 'MPLCONFIGDIR', 'PIP_CACHE_DIR', 'XDG_CACHE_HOME'):
    os.environ[key] = str(TMP / key.lower())
    Path(os.environ[key]).mkdir(parents=True, exist_ok=True)
os.environ['PYTHONDONTWRITEBYTECODE'] = '1'

def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def verify_manifest(folder, manifest_path):
    manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
    count = 0
    for row in manifest['files']:
        p = folder / row['path']
        if 'bytes' in row and p.stat().st_size != row['bytes']:
            raise RuntimeError('Protected file size changed: ' + str(p))
        if sha256(p) != row['sha256']:
            raise RuntimeError('Protected file content changed: ' + str(p))
        count += 1
    return {'files_unchanged': count, 'manifest_sha256': sha256(manifest_path)}

def verify_protected():
    pilot = ROOT / 'SLC7A2_splicing_pilot_2026-12-15'
    calibration = ROOT / 'SLC7A2_calibration_2026-12-16'
    return {
        'checked_utc': datetime.now(timezone.utc).isoformat(),
        'r4': verify_manifest(ROOT, pilot / 'qa/protected_r4_baseline.json'),
        'prior_splicing_pilot': verify_manifest(pilot, pilot / 'OUTPUT_MANIFEST.json'),
        'prior_calibration': verify_manifest(calibration, calibration / 'OUTPUT_MANIFEST.json'),
    }

if __name__ == '__main__':
    result = verify_protected()
    out = BASE / 'qa/root'
    out.mkdir(parents=True, exist_ok=True)
    filename = sys.argv[1] if len(sys.argv) > 1 else 'protection_check.json'
    if Path(filename).name != filename:
        raise ValueError('Provide a filename only')
    target = out / filename
    target.write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(result, indent=2))
