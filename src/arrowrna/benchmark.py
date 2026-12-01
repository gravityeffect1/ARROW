"""Evaluate existing structure predictions against reference structures."""
import csv
import hashlib
import json
from dataclasses import asdict
from pathlib import Path
from statistics import mean
from .metrics import score
from . import __version__


def benchmark(input_path: Path, output_dir: Path):
    raw = input_path.read_bytes()
    with input_path.open(newline='', encoding='utf-8-sig') as f:
        reader = csv.DictReader(f, delimiter='\t')
        required = {'id', 'family', 'reference', 'prediction'}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f'Required fields: {sorted(required)}')
        rows, seen = [], set()
        for row in reader:
            key = row['id'].strip()
            if not key or key in seen or not row['family'].strip():
                raise ValueError('Missing/duplicate identifier or missing family')
            seen.add(key)
            rows.append({'id': key, 'family': row['family'].strip(),
                         **asdict(score(row['reference'].strip(), row['prediction'].strip()))})
    if not rows:
        raise ValueError('Empty benchmark')
    def summarize(items):
        values = [r['f1'] for r in items if r['f1'] is not None]
        tp, fp, fn = (sum(r[k] for r in items) for k in ('tp','fp','fn'))
        return {'n':len(items), 'n_defined_f1':len(values), 'macro_f1':mean(values) if values else None,
                'micro_f1':2*tp/(2*tp+fp+fn) if 2*tp+fp+fn else None}
    result = {'software_version':__version__, 'input_sha256':hashlib.sha256(raw).hexdigest(),
              'overall':summarize(rows), 'families':{f:summarize([r for r in rows if r['family']==f])
              for f in sorted({r['family'] for r in rows})}}
    output_dir.mkdir(parents=True, exist_ok=True)
    with (output_dir/'per_record.tsv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t'); writer.writeheader(); writer.writerows(rows)
    (output_dir/'summary.json').write_text(json.dumps(result,indent=2)+'\n', encoding='utf-8')
    return result
