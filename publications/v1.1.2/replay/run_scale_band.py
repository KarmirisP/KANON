#!/usr/bin/env python3
"""Exact recovered Stage6 numerical solver; corrected Jordan-matter scale scan. No retuning."""
from pathlib import Path
from fractions import Fraction
import concurrent.futures as cf
import importlib.util, hashlib, json, math, sys, time, os, csv
ROOT=Path(__file__).resolve().parent
SRC=ROOT/'authority/src/stage6_rc8_id1_primordial_and_cosmology_regression.py'
OUT=ROOT/'results'; OUT.mkdir(exist_ok=True)
MSTAR=6.5e16/1.35; MPL=2.43536e18; MPL_S4=2.435e18
GAMMA=0.04106419593019433; MCHI=16.5888401054068e6
COEFS={'legacy_s4':float(Fraction(-29883,40))*MSTAR**2/(16*math.pi**2*MPL_S4**2), 'legacy_u4':float(Fraction(-29883,40))*MSTAR**2/(16*math.pi**2*MPL**2), 'corrected':float(Fraction(-6739,8))*MSTAR**2/(16*math.pi**2*MPL**2)}
BASE={'A_s':2.097039846275392e-9,'n_s':0.9698307362864581,'r':0.0048829597766135,'N_star':51.551232670751546}
BASE_REH={'Gamma_total_GeV':48.104578939470166,'Omega_DM_h2_total':0.11898530010312405,'T_max_GeV':354239392907.98456,'T_rh_conventional_GeV':5804084586.575895}
HIST={'legacy_s4_-1':{'A_s':2.1088901139219028e-9,'n_s':0.9698753570063773,'r':0.004880933858776989},'legacy_s4_+1':{'A_s':2.0852831723541564e-9,'n_s':0.9697868209566113,'r':0.004884990811196044}}
def run(task):
    family,x=task; tag=f'{family}_{x:+g}'; delta=COEFS[family]*math.log(4)*x if family!='central' else 0.
    t0=time.monotonic()
    spec=importlib.util.spec_from_file_location('s6a',SRC); m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    out=m.run_exact_ms_and_reheating(label='PAPER2_REV6_'+tag,delta_1=delta,include_scalaron_1L=True,n_real_minimal_scalars=4,g_star_rh=110.25,m_chi_GeV=MCHI,extra_sterile_gamma_GeV=GAMMA)
    out.update(tag=tag,family=family,log2_muJ_over_Mstar=x,muJ_over_Mstar=2**x,delta1=delta,elapsed_s=time.monotonic()-t0)
    tmp=OUT/(tag+'.tmp'); tmp.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n'); tmp.replace(OUT/(tag+'.json'))
    print(tag,'As=',out['exact_Mukhanov_Sasaki_spectra']['A_s'],'ns=',out['exact_Mukhanov_Sasaki_spectra']['n_s'],'r=',out['exact_Mukhanov_Sasaki_spectra']['r'],'elapsed=',round(out['elapsed_s'],2),flush=True)
    return out

def main():
    tasks=[('central',0),('legacy_s4',-1),('legacy_s4',1),('legacy_u4',-1),('legacy_u4',1)]+[('corrected',i/4) for i in range(-4,5) if i]
    print('Recovered source SHA256:',hashlib.sha256(SRC.read_bytes()).hexdigest(),flush=True)
    print('Coefficients:',COEFS,flush=True)
    with cf.ProcessPoolExecutor(max_workers=min(4,os.cpu_count() or 1)) as ex: outputs=list(ex.map(run,tasks))
    d={x['tag']:x for x in outputs}; center=d['central_+0']; sp=center['exact_Mukhanov_Sasaki_spectra']; rh=center['reheating']
    rel=lambda a,b:abs(a-b)/max(abs(b),1e-300)
    central_errors={**{k:rel(sp[k],v) for k,v in BASE.items()},**{k:rel(rh[k],v) for k,v in BASE_REH.items()}}
    old_errors={tag:{k:rel(d[tag]['exact_Mukhanov_Sasaki_spectra'][k],v) for k,v in vals.items()} for tag,vals in HIST.items()}
    corrected=sorted([x for x in outputs if x['family'] in ('central','corrected')],key=lambda x:x['log2_muJ_over_Mstar'])
    def band(arr):return max(rel(x['exact_Mukhanov_Sasaki_spectra']['A_s'],sp['A_s']) for x in arr)
    old_u4=band([x for x in outputs if x['family']=='legacy_u4']); old_s4=band([x for x in outputs if x['family']=='legacy_s4']); new=band(corrected)
    expected_u4=.005649272980378182; expected_s4=.005650950156029962
    checks={'central_parity':max(central_errors.values())<1e-7,'legacy_s4_endpoint_parity':max(v for z in old_errors.values() for v in z.values())<1e-7,'legacy_s4_band_parity':abs(old_s4-expected_s4)<1e-7,'legacy_u4_band_parity':abs(old_u4-expected_u4)<1e-7,'finite_positive_As':all(x['exact_Mukhanov_Sasaki_spectra']['A_s']>0 for x in outputs),'corrected_grid_monotonic_As':all(a['exact_Mukhanov_Sasaki_spectra']['A_s']>b['exact_Mukhanov_Sasaki_spectra']['A_s'] for a,b in zip(corrected,corrected[1:]))}
    ledger={'status':'PASS' if all(checks.values()) else 'FAIL','source':str(SRC.relative_to(ROOT)),'source_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),'archive_id':'19TVamLEebmdPj6dARlpcaELIfmjl0tvy','solver_scope':'original archived numerical prescription, not new full likelihood; C0 recorded but not varied in archived off-central solver','Mstar_GeV':MSTAR,'Mpl_curvature_coefficient_GeV':MPL,'Mpl_solver_GeV':2.435e18,'C0_matter_exact':'9531367/200','C1_matter_exact':'-6739/8','curvature_coefficients':COEFS,'central_parity_relative_errors':central_errors,'legacy_s4_endpoint_relative_errors':old_errors,'legacy_s4_band':old_s4,'legacy_u4_band':old_u4,'corrected_grid_max_fractional_As_variation':new,'corrected_grid_min_max_As_fractional_shift':[min(x['exact_Mukhanov_Sasaki_spectra']['A_s']/sp['A_s']-1 for x in corrected),max(x['exact_Mukhanov_Sasaki_spectra']['A_s']/sp['A_s']-1 for x in corrected)],'legacy_0p6_percent_gate_pass':new<.006,'checks':checks,'outputs':outputs}
    (OUT/'PAPER2_NONLINEAR_SCALE_BAND_REPLAY.json').write_text(json.dumps(ledger,indent=2,allow_nan=False)+'\n')
    with (OUT/'PAPER2_NONLINEAR_SCALE_BAND_REPLAY.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['family','muJ_over_Mstar','delta1','N_star','A_s','n_s','r','A_s_fractional_shift','Omega_DM_h2_total'])
        for a in outputs:
            ss=a['exact_Mukhanov_Sasaki_spectra'];w.writerow([a['family'],a['muJ_over_Mstar'],a['delta1'],ss['N_star'],ss['A_s'],ss['n_s'],ss['r'],ss['A_s']/sp['A_s']-1,a['reheating']['Omega_DM_h2_total']])
    print('CHECKS',checks,'OLD',old_s4,old_u4,'NEW',new,'STATUS',ledger['status'],flush=True)
    if ledger['status']!='PASS':sys.exit(1)
if __name__=='__main__':main()
