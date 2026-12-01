#!/usr/bin/env python3
"""Run inexpensive identities, stored-output checks and all eight figure builds."""
from pathlib import Path
import argparse, os, sys, json, time, subprocess, tempfile, hashlib
ROOT=Path(__file__).resolve().parent
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',
                  MPLCONFIGDIR=str(ROOT/'.cache/matplotlib'),PYTHONDONTWRITEBYTECODE='1')
sys.path.insert(0,str(ROOT/'checks'))
from check_claims import check

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--skip-figures',action='store_true',
                        help='Run all checks without TeX figure builds (CI mode).')
    args=parser.parse_args()
    started=time.perf_counter()
    for line in (ROOT/'data/SHA256SUMS').read_text().splitlines():
        digest,name=line.split('  ',1)
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    results=check()
    print('Mathematical identities and stored numerical claims: PASS',flush=True)
    if args.skip_figures:
        finish(results,started,0)
        return
    commands=[
      'sections/section02/F2_flat_world.py',
      'sections/section04/F6_spheroid_map.py',
      'sections/section07/kite/F4_spectra.py',
      'sections/section07/F11_gmres.py',
      'sections/section07/F7_prediction_measurement.py',
      'sections/section07/F12_discrete_spectra.py']
    for name in commands:
        result=subprocess.run([sys.executable,str(ROOT/name)],cwd=ROOT,capture_output=True,text=True)
        if result.returncode:raise RuntimeError(name+'\n'+result.stdout+result.stderr)
        print(name+': PASS',flush=True)
    # Figures 1 and 3 are TikZ schematics, compiled without numerical scripts.
    for name,source in [('F1_qbx_geometry','sections/section02/geometry.tex'),('F3_curvature_mechanism','sections/section04/curvature_mechanism.tex')]:
      with tempfile.TemporaryDirectory(prefix='qbx-figure-') as td:
        build=Path(td);s=(ROOT/source).read_text()
        if name.startswith('F3_'):
            s='\\documentclass[tikz,border=0pt]{standalone}\n\\usepackage{amsmath,amssymb}\n\\begin{document}\n'+s+'\n\\end{document}\n'
        (build/'figure.tex').write_text(s)
        p=subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','figure.tex'],cwd=build,capture_output=True,text=True)
        if p.returncode:raise RuntimeError(p.stdout[-4000:])
        (ROOT/'figures/out'/f'{name}.pdf').write_bytes((build/'figure.pdf').read_bytes())
      print(name+': PASS',flush=True)
    finish(results,started,8)

def finish(results,started,figures):
    results['status']='PASS';results['runtime_seconds']=time.perf_counter()-started
    results['heavy_runs_executed']=0
    results['figures_built']=figures
    (ROOT/'LIGHT_REPORT.json').write_text(json.dumps(results,indent=2)+'\n')
    print('PASS; %.2f seconds; %d figures; no heavy runs'%(results['runtime_seconds'],figures))
if __name__=='__main__':main()
