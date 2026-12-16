"""Run the published analyses locally from the included derived data."""
from pathlib import Path
import subprocess, sys, os, hashlib
import pandas as pd
base = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled.")
if (base/'SHA256SUMS.txt').exists():
    for line in (base/'SHA256SUMS.txt').read_text().splitlines():
        digest, name = line.split('  ',1)
        if name.startswith(('data/','reference/')) and hashlib.sha256((base/name).read_bytes()).hexdigest()!=digest:
            raise ValueError('Unexpected input checksum for '+name)
env = dict(os.environ, PYTHONUTF8='1', MPLBACKEND='Agg', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
out = base/'results'
out.mkdir(exist_ok=True)
for mod in ['selection','paired','endpoints','supplement','target_audit','figures','target_figure','graphical_abstract']:
    print('Running',mod,flush=True)
    proc = subprocess.run([sys.executable,'-B',str(base/'src'/(mod+'.py'))], env=env, capture_output=True,text=True,encoding='utf8')
    if proc.returncode:
        sys.exit(proc.stdout+proc.stderr)
for f in sorted((base/'reference').glob('*.csv')):
    a,b = pd.read_csv(f),pd.read_csv(out/f.name)
    keys = [k for k in ['cohort','organ','pair','feature','outcome','state','plan','arm','zone','mm','metric'] if k in a and k in b]
    if not keys or a.duplicated(keys).any() or b.duplicated(keys).any():
        raise ValueError('Ambiguous join in '+f.name)
    a,b = [v.sort_values(keys).reset_index(drop=True) for v in (a,b)]
    pd.testing.assert_frame_equal(a,b[a.columns],check_dtype=False,rtol=1e-9,atol=1e-9)
    print(f.name, len(a), 'rows verified')
s=pd.read_csv(out/'paired_statistics.csv').query("cohort=='PRIMARY37'").set_index(['organ','metric'])
for organ,j,change,lo,hi in [('Stomach',2.58611119058,1.88893322093,1.41744740904,2.41503602290),('Bowel',2.33001223295,1.16349374907,.67627066856,1.62870281787)]:
    assert abs(s.loc[(organ,'D0p5cc_J'),'mean']-j)<1e-8
    assert max(abs(s.loc[(organ,'C-PRV_S2_S1'),['mean','lo','hi']]-[change,lo,hi]))<1e-8
assert round(37*s.loc[('joint','both_lower_S1'),'mean'])==29
print('PASS. See results/ and results/figures/.')
