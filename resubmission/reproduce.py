"""Rebuild and verify the supplementary workbook, derived tables and artwork."""
from pathlib import Path
from hashlib import sha256
import argparse, os, subprocess, sys

os.chdir(Path(__file__).resolve().parent)

def manifest(name):
    return {p:h for h,p in (line.split('  ',1) for line in Path(name).read_text().splitlines())}

def mismatches(records):
    return [p for p,h in records.items() if sha256(Path(p).read_bytes()).hexdigest()!=h]

def verify(records):
    failed=mismatches(records)
    if failed:
        raise SystemExit('SHA-256 mismatch: '+', '.join(failed))

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--fallback-font', action='store_true', help='Render all figures in DejaVu Sans.')
args = parser.parse_args()
inputs=manifest('SHA256SUMS')
verify(inputs)
print('Archive SHA-256 verified:',len(inputs),'files',flush=True)
subprocess.run([sys.executable,'derive.py'],check=True)
verify(inputs)
expected=manifest('expected_outputs.sha256')
book='Supplementary File S2.xlsx'
verify({book:expected.pop(book)})
print('Verified workbook and all derived TSV files.',flush=True)
render = [sys.executable, 'figures.py']
if args.fallback_font:
    render.append('--fallback-font')
subprocess.run(render, check=True)
fallback=manifest('fallback_figures.sha256')
for font,profile in [('Arial',expected),('DejaVu Sans',fallback)]:
    if not mismatches(profile):
        print('Verified',len(profile),'figure files with',font)
        break
else:
    raise SystemExit('Rendering differs from both reference profiles. Check font versions and pixi.lock. Workbook and TSV verification passed.')
