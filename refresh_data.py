"""Prepare plot inputs from completed heavy runs in a separate output directory."""
from pathlib import Path
import argparse,json,shutil,hashlib,csv
import numpy as np
ROOT=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_text())
def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--output',type=Path,required=True,help='New directory for regenerated plot data')
    for name in ['kite','rows','blocks','discrete']:
        a.add_argument('--'+name,type=Path,help='Completed computation outputs directory')
    x=a.parse_args()
    if x.output.exists():a.error('Output directory must be new')
    if not any([x.kite,x.rows,x.blocks,x.discrete]):a.error('Select at least one completed run')
    shutil.copytree(ROOT/'data',x.output)
    def put(n,d):(x.output/(n+'.json')).write_text(json.dumps(d,separators=(',',':'))+'\n')
    g=read(x.output/'F11_gmres.json');f7=read(x.output/'F7_prediction_measurement.json')
    if x.kite:
        spectra=read(x.kite/'F4_spectra.json');put('F4_spectra',spectra)
        g['kite']={**read(x.kite/'kite_gmres.json'),'metadata':spectra['metadata'],'source':[1.08,0]}
    if x.rows:
        plotted={}
        for path in x.rows.glob('*_c2_*.json'):
            d=read(path)
            if not isinstance(d,dict):continue
            for v in d.get('rows',[]):
                if v['p']==8 and v['r']==.02 and 0<v['mu']<=24:
                    plotted[v['family'],v['n']]={k:v[k] for k in ['family','n','p','r','mu','plus_scaled_deviation','minus_scaled_deviation']}
        assert plotted,'No plotted rows found'
        f7['rows']=list(plotted.values())
        put('row_metrics',read(x.rows/'metrics.json'))
        put('direction_constants',read(x.rows/'direction_constants.json'))
    if x.blocks:
        for name in ['norms','fits']:
            with (x.blocks/(name+'.csv')).open() as stream:f7[name]=list(csv.DictReader(stream))
    if x.discrete:
        d=read(x.discrete/'c2_n64_nu3.json')
        matrices=np.load(x.discrete/'c2_n64_nu3.npz')
        for case in d['cases']:
            for mode in case['modes']:
                for typ in ['one','two']:
                    mode[typ+'_singular_values']=np.linalg.svd(matrices[f'p{case["p"]}_m{mode["m"]}_{typ}'],compute_uv=False).tolist()
        put('F12_discrete_spectra',d)
        g['spheroid']=d['cases'][0]
        configs=[read(p) for p in x.discrete.glob('c*_n*_nu*.json')]
        val={'max_sphere_symbol_error':max(v for d in configs for v in (d['validation']['sphere_symbol_errors'] or {}).values())}
        put('discrete_validation',val)
    put('F11_gmres',g);put('F7_prediction_measurement',f7)
    (x.output/'SHA256SUMS').unlink(missing_ok=True)
    print('Prepared plot inputs in',x.output)
    print('Set QBX_DATA_DIR to this directory when invoking individual figure scripts.')
if __name__=='__main__':main()
