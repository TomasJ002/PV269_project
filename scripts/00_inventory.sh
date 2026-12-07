#!/usr/bin/env bash
set -euo pipefail
PROJECT="${PROJECT:-$HOME/PV269_project}"
cd "$PROJECT"
source .venv/bin/activate
mkdir -p metadata

python - <<'PY00'
from pathlib import Path
from hashlib import sha1
import csv, re

p = Path.cwd()
if not (p/'chm13v2.0.fa').is_file():
    raise SystemExit('Missing chm13v2.0.fa')

suffixes = ('.fa', '.fasta', '.fna',
            '.fa.gz', '.fasta.gz', '.fna.gz')

files = sorted(
    x.resolve()
    for x in (p/'assemblies').rglob('*')
    if x.is_file() and x.name.lower().endswith(suffixes)
)

if not files:
    raise SystemExit('No assemblies found')

out = p/'metadata/hprc_assemblies.tsv'

with out.open('w', newline='') as f:
    w = csv.writer(f, delimiter='\t', lineterminator='\n')
    w.writerow(['index', 'sample_id', 'assembly_path'])

    for idx, file in enumerate(files, 1):
        name = re.sub(
            r'\.(fa|fna|fasta)(\.gz)?$',
            '', file.name, flags=re.I
        )
        name = re.sub(r'[^A-Za-z0-9_.-]', '_', name)[:70]
        digest = sha1(
            str(file.relative_to(p/'assemblies')).encode()
        ).hexdigest()[:8]

        w.writerow([idx, f'{name}_{digest}', str(file)])

print(f'Assemblies: {len(files)}')
print(f'Manifest: {out}')
PY00

head -n 6 metadata/hprc_assemblies.tsv
