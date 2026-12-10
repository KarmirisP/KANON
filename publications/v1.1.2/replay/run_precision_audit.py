#!/usr/bin/env python3
"""Independent numerical refinement of the same archived prescription. No new physics."""
from pathlib import Path
import json, hashlib, importlib.util, math, sys, time, concurrent.futures as cf
from run_scale_band import SRC, ROOT, OUT, COEFS, GAMMA, MCHI
s=SRC.read_text()
# Change only numerical settings; preserve the physical initial/final surfaces and 9-point k fit.
changes={'q_grid = np.linspace(-0.8, 6.5, 1461)':'q_grid = np.linspace(-0.8, 6.5, 5841)', 'rtol=1e-11, atol=[1e-14, 1e-14, 1e-14]':'rtol=2e-13, atol=[2e-16, 2e-16, 2e-16]', 'rtol=1e-12, atol=1e-14':'rtol=3e-14, atol=3e-16','rtol=1e-11, atol=1e-14':'rtol=2e-13, atol=2e-16','t_post, 4000)':'t_post, 16000)'}
counts={}
for a,b in changes.items():
    counts[a]=s.count(a)
    if counts[a]<1: raise RuntimeError(a)
    s=s.replace(a,b)
REF=OUT/'stage6_refined_numerics.py'; REF.write_text(s)
def run(x):
    spec=importlib.util.spec_from_file_location('s6a_refined',REF);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    out=m.run_exact_ms_and_reheating(label='precision_'+str(x),delta_1=COEFS['corrected']*math.log(4)*x,include_scalaron_1L=True,n_real_minimal_scalars=4,g_star_rh=110.25,m_chi_GeV=MCHI,extra_sterile_gamma_GeV=GAMMA)
    original=json.loads((OUT/(('central_+0' if x==0 else f'corrected_{x:+g}')+'.json')).read_text())
    fields=['A_s','n_s','r','N_star']; sp=out['exact_Mukhanov_Sasaki_spectra']; old=original['exact_Mukhanov_Sasaki_spectra']
    err={k:abs(sp[k]/old[k]-1) for k in fields}
    print(x,sp['A_s'],sp['n_s'],sp['r'],err,flush=True)
    return {'log2_muJ_over_Mstar':x,'refined':out,'relative_errors':err}
if __name__=='__main__':
    with cf.ProcessPoolExecutor(max_workers=3) as ex: results=list(ex.map(run,[-1,0,1]))
    a,b,c=[r['refined']['exact_Mukhanov_Sasaki_spectra']['A_s'] for r in results]
    band=max(abs(a/b-1),abs(c/b-1)); orig=json.loads((OUT/'PAPER2_NONLINEAR_SCALE_BAND_REPLAY.json').read_text())['corrected_grid_max_fractional_As_variation']
    err=abs(band-orig)
    verdict='PASS' if err<1e-6 and max(v for r in results for v in r['relative_errors'].values())<1e-5 else 'FAIL'
    data={'status':verdict,'scope':'precision refinement of original solver; not new action or likelihood','original_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),'refined_sha256':hashlib.sha256(REF.read_bytes()).hexdigest(),'replacements':counts,'results':results,'refined_endpoint_band':band,'original_band':orig,'absolute_fractional_band_difference':err}
    (OUT/'PAPER2_NONLINEAR_PRECISION_AUDIT.json').write_text(json.dumps(data,indent=2)+'\n')
    print('BAND',band,'DIFFERENCE',err,'STATUS',verdict,flush=True)
    sys.exit(0 if verdict=='PASS' else 1)
