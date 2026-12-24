"""Restore the study CSVs from tables.zip without installing or running analysis code.

No network, no raw data, no executable files. Existing files must match exactly.
The manifest refers to the expanded analytical distribution.
"""
from pathlib import Path, PurePosixPath
import csv
import hashlib
import zipfile

ROOT = Path(__file__).resolve().parent


def main():
    with (ROOT/'manifest.csv').open(encoding='utf-8-sig', newline='') as f:
        rows = list(csv.DictReader(f))
    expected = {r['relative_path']: r for r in rows}
    if len(rows) != len(expected):
        raise ValueError('Repeated path in manifest')
    folders = ('figures/data/', 'support/', 'reference/')
    visible = {'support/inputs.csv'}
    wanted = {n for n in expected if n.endswith('.csv') and n.startswith(folders) and n not in visible}
    create = []
    with zipfile.ZipFile(ROOT/'tables.zip') as z:
        paths = z.namelist()
        if len(paths) != len(wanted) or set(paths) != wanted:
            raise ValueError('Archive and manifest disagree')
        if sum(i.file_size for i in z.infolist()) > 20_000_000:
            raise ValueError('Unexpected uncompressed size')
        for key in paths:
            rel = PurePosixPath(key)
            if rel.is_absolute() or '..' in rel.parts or ':' in key or '\\' in key or str(rel) != key:
                raise ValueError('Invalid entry')
            f = ROOT/rel
            if f.resolve() != f or not f.resolve().is_relative_to(ROOT):
                raise ValueError('Unexpected output directory')
            r = expected[key]
            data = z.read(key)
            if len(data) != int(r['file_bytes']) or hashlib.sha256(data).hexdigest() != r['observed_SHA256']:
                raise ValueError('Unexpected content in ' + key)
            if f.exists():
                if f.read_bytes() != data:
                    raise FileExistsError('File differs. Left untouched: ' + key)
            else:
                create.append((f, data))
    for f, data in create:
        f.parent.mkdir(parents=True, exist_ok=True)
        with f.open('xb') as w:
            w.write(data)
    print(f'{len(paths)} verified tables, {len(create)} restored. Next: python -B verify.py --package')


if __name__ == '__main__':
    main()
