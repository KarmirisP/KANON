import json,sys,hashlib,math,csv
from pathlib import Path
import numpy as np,yaml
from scipy.linalg import eigvalsh
from scipy.stats import rankdata,norm
root=Path(__file__).parent/'DAWN_P3_EVIDENCE/paper3'
sys.path.insert(0,str(root/'source'))
from convergence_diagnostics import compute_cobaya_rminus1,compute_rank_rhat_and_ess,weighted_quantiles
summary=json.loads((root/'diagnostics/CHAIN_CONVERGENCE.json').read_text()); best=json.loads((root/'bestfits/BEST_FIT_PARAMETERS.json').read_text()); prec=json.loads((root/'diagnostics/NUMERICAL_PRECISION_AUDIT.json').read_text()); ref=json.loads((root.parent/'reference/STRONGEST_LCDM_RECONCILIATION_AND_D01_AUDIT.json').read_text())
out={}; issues=[]
for conf in sorted((root/'configs').glob('P3-A0*.yaml')):
 rid=conf.stem; cfg=yaml.safe_load(conf.read_text()); opt=cfg['mcmc_options']; slow=opt['cosmo_params']; cos=[k for k in slow if k!='A_planck']; nuis=opt['nuis_params']; names=slow+nuis; n=int(opt['n_adapt_per_chain']); arrays=[]; weights=[]; sums=[]; stored=json.loads((root/'chains'/rid/(rid+'.convergence.json')).read_text())
 for i in range(1,5):
  f=root/'chains'/rid/(rid+f'.{i}.txt'); cols=f.open().readline().lstrip('#').split(); a=np.loadtxt(f,ndmin=2); ix={k:j for j,k in enumerate(cols)}; assert np.isfinite(a).all() and (a[:,0]==1).all(); assert a.shape[0]>n; a=a[n:]; arrays.append(a); sums.append(len(a)); weights.append(a[:,0]);
  if 'chain_files_sha256' in stored: print('stored chain hash format',rid,str(stored['chain_files_sha256'])[:160]) if i==1 else None
 X=lambda keys:[(a[:,0],a[:,[ix[k] for k in keys]]) for a in arrays]
 def independent_r(keys):
  A=[v for w,v in X(keys)]; W=np.mean([np.cov(v,rowvar=False,ddof=1) for v in A],axis=0); B=np.cov([v.mean(0) for v in A],rowvar=False,ddof=1); return float(eigvalsh(B,W)[-1])
 r={k:compute_cobaya_rminus1(X(v)) for k,v in [('all',names),('cosmo',cos),('slow',slow)]}; rind={k:independent_r(v) for k,v in [('all',names),('cosmo',cos),('slow',slow)]}; assert max(abs(r[k]-rind[k]) for k in r)<1e-10
 stats={}; pooled=np.vstack(arrays); c=pooled[:,ix['chi2']]; p=pooled[:,ix['minuslogpost']]; cp=[k for k in cols if k.startswith('chi2__') and k not in ('chi2__BAO','chi2__CMB','chi2__SN')]; assert len(cp)==7
 err=float(np.max(np.abs(c-pooled[:,[ix[k] for k in cp]].sum(1)))); posterr=float(np.max(np.abs(p-.5*c-pooled[:,ix['minuslogprior']]))); assert err<1e-4 and posterr<1e-4
 for k in names+['Omega_m','sigma8','S8','rs_drag']:
  v=pooled[:,ix[k]]; diag=compute_rank_rhat_and_ess([a[:,ix[k]] for a in arrays]); stats[k]={'mean':float(v.mean()),'sd':float(v.std()),**diag}
 maxrh=max(stats[k]['rhat_max'] for k in names); eb=min(stats[k]['ess_bulk'] for k in names); et=min(stats[k]['ess_tail'] for k in names)
 compare={k:abs(stats[k]['mean']-summary[rid]['parameters'][k]['mean']) for k in stats}; assert max(compare.values())<1e-10
 bf=best[rid]; ml=bf['best_fit_likelihood']; mp=bf['best_fit_posterior'];
 for b in (ml,mp): assert abs(sum(b['chi2_by_dataset'].values())-b['chi2_data_total'])<1e-8; assert abs(.5*b['chi2_data_total']+b['minuslogprior_total']-b['minuslogpost_total'])<1e-8
 pc={k:b['chi2_data_total'] for k,b in prec[rid]['evaluations'].items()}; pm=max(abs(v-pc['prod_hmcode_k5_l2508']) for v in pc.values())
 d={'n_adapt':n,'production_rows_per_chain':sums,'cosmo_names':cos,'slow_names':slow,'sampled_names':names,'Rminus1_all_sampled':r['all'],'Rminus1_cosmo':r['cosmo'],'Rminus1_slow_block':r['slow'],'independent_eigenvalue_check':rind,'max_rhat':maxrh,'min_bulk_ess':eb,'min_tail_ess':et,'strict_pass':max(r.values())<.01 and maxrh<1.008 and eb>=1200 and et>=500,'stats':stats,'chain_best_chi2':float(c.min()),'chain_best_posterior_data_chi2':float(c[p.argmin()]),'chain_best_minuslogpost':float(p.min()),'max_chain_component_sum_error':err,'max_chain_posterior_identity_error':posterr,'max_posterior_mean_replay_difference':max(compare.values()),'bestfit_likelihood':ml['chi2_data_total'],'bestfit_MAP_data_chi2':mp['chi2_data_total'],'bestfit_MAP_minuslogpost':mp['minuslogpost_total'],'DIC_half_variance':float(c.mean()+.5*c.var(ddof=1)),'precision_max_shift':pm,'precision':pc,'stored_convergence':{k:v for k,v in stored.items() if isinstance(v,(float,int,bool))}}
 out[rid]=d; print(rid, {k:v for k,v in d.items() if k in ['Rminus1_all_sampled','Rminus1_cosmo','Rminus1_slow_block','max_rhat','min_bulk_ess','min_tail_ess','strict_pass','chain_best_chi2','bestfit_likelihood','bestfit_MAP_data_chi2','precision_max_shift']},flush=True)
for rid,d in out.items():
 k=len(d['sampled_names']); d['conditional_AIC_contrast_A01_local']=d['bestfit_likelihood']-out[next(iter(out))]['bestfit_likelihood']+2*(k-14); d['conditional_AIC_contrast_3nu_reference']=d['bestfit_likelihood']-ref['strongest_data_only_MLE_results']['LCDM_6p_3genNO']['chi2_data']+2*(k-14)
Path(__file__).with_name('CHAIN_AND_FIT_REPLAY.json').write_text(json.dumps(out,indent=2)+'\n')
