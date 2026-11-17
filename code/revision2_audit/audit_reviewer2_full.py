"""Independent read-only-input audit. No generation, RNG, estimator or permutation calls."""
from pathlib import Path
import csv,hashlib,json,math,itertools,tarfile
import numpy as np
import pandas as pd
from statistics import NormalDist
class norm:
 ppf=staticmethod(NormalDist().inv_cdf)
def gammaln(x):return math.lgamma(x)
def multigammaln(x,p):return p*(p-1)/4*math.log(math.pi)+sum(math.lgamma(x+(1-j)/2) for j in range(1,p+1))
class chi2:
 @staticmethod
 def sf(T,df):
  assert df in (1,2)
  return np.array([math.erfc(math.sqrt(t/2)) if df==1 else math.exp(-t/2) for t in T])

r=Path(__file__).resolve().parents[1]
inp=r/'reproducibility/inputs/reviewer2';ref=r/'reproducibility/reference_r2'
out=r/'reproducibility/derived_reviewer2';out.mkdir(exist_ok=True)
a=r/'validation';checks=[]
def check(name,value,details=''):
 checks.append(dict(check=name,passed=bool(value),details=str(details)))
 if not value:raise AssertionError(name+': '+str(details))
def md5(p):return hashlib.md5(p.read_bytes()).hexdigest()
def wilson(x,n):
 z=norm.ppf(.975);q=x/n;den=1+z*z/n
 rad=z*math.sqrt(q*(1-q)/n+z*z/(4*n*n))
 return ((q+z*z/(2*n)-rad)/den,(q+z*z/(2*n)+rad)/den)
def compositions(n,k):
 if k==1:yield (n,)
 else:
  for x in range(n+1):
   for c in compositions(n-x,k-1):yield (x,)+c
def logmoment(nu,p,e):return e*p*math.log(2)+multigammaln(nu/2+e,p)-multigammaln(nu/2,p)
def independent_phi(ns,p):
 ns=np.array(ns);k=len(ns);N=sum(ns);nu=ns-1;el=[]
 for j in range(k):
  ids=[x for x in range(k) if x!=j];m=[]
  for order in range(1,5):
   terms=[math.exp(gammaln(order+1)-sum(gammaln(x+1) for x in c)+sum(logmoment(nu[i],p,e/p) for i,e in zip(ids,c))) for c in compositions(order,k-1)]
   m.append(math.exp(logmoment(nu[j],p,-order/p))*sum(terms))
  mu,m2,m3,m4=m;var=m2-mu*mu;c3=m3-3*m2*mu+2*mu**3;c4=m4-4*m3*mu+6*m2*mu**2-3*mu**4
  el.append(math.log1p(mu)-var/(2*(1+mu)**2)+c3/(3*(1+mu)**3)-c4/(4*(1+mu)**4))
 expected=-N*p*math.log(N)+p*sum(ns*np.log(ns))+p*sum(ns*np.array(el))
 return (k-1)/expected,expected

m=pd.read_csv(ref/'manifest/scenarios.csv');cov=pd.read_csv(ref/'manifest/covariance_matrices.csv');rot=pd.read_csv(ref/'manifest/rotation_matrices.csv')
check('18 unique generating scenarios, A6 B4 C8',len(m)==18 and m.scenario_id.is_unique and m.family.value_counts().to_dict()==dict(C=8,A=6,B=4))
files=sorted((inp/'results/full').glob('r2_*.csv'));check('Exactly 18 full raw scenario CSVs',len(files)==18)
provided=pd.read_csv(inp/'summaries/full/summary_all.csv');check('54 unique supplied method-scenario summaries',len(provided)==54 and not provided.duplicated(['scenario_id','method']).any())
hashfiles=dict(methods='R/gv_methods.R',generator='R/generate_reviewer2.R',engine='R/monitor_mcd.R',worker='R/run_worker.R',common='R/common.R',rowschema='R/validate_rows.R',scenarios='manifest/scenarios.csv',covariances='manifest/covariance_matrices.csv')
allrows=[];summ=[];design=[];mat_audit=[];phirows=[];hashrows=[]
for p in (2,5):
 q=rot[rot.p==p].pivot(index='row',columns='col',values='value').to_numpy()
 check(f'Q{p} proper orthogonal matrix',np.max(np.abs(q.T@q-np.eye(p)))<1e-12 and abs(np.linalg.det(q)-1)<1e-12)
for _,s in m.iterrows():
 sid=s.scenario_id;d=pd.read_csv(inp/'results/full'/f'{sid.lower()}.csv',keep_default_na=False);ns=list(map(int,s.n_vector.split('|')));p=int(s.p);k=int(s.k)
 check(sid+' exact unique 1:2000 replications',len(d)==2000 and d.replication.is_unique and sorted(d.replication)==list(range(1,2001)))
 for field in ['scenario_id','task_id','family','study','k','p','n_vector','covariance_ids','epsilon','magnitude','direction','gamma_MCD','alpha_test','rejection_rule','n_contaminated']:
  check(sid+' manifest '+field,(d[field]==s[field]).all())
 for field,value in [('R_run',2000),('R_planned',2000),('B_run',1999),('B_planned',1999),('mode','full'),('coverage_min',.75),('coverage_max',.75),('observed_size_checks',2),('permutation_size_checks',1999),('mcd_successful',1999),('mcd_failed',0),('permutations_attempted',1999),('observed_fit_failure_count',0),('permutation_fit_failure_count',0),('nonfinite_permutation_statistic_count',0),('group_fit_calls',(1999+2)*k),('observed_failure',False)]:
  check(sid+' record invariant '+field,(d[field]==value).all())
 check(sid+' coverage gamma=.75 R=2000 B=1999 strict p<.05',s.gamma_MCD==.75 and s.R==2000 and s.B==1999 and s.rejection_rule=='p < 0.05')
 check(sid+' seed formula',(d.seed==int(s.base_seed)+100000*int(s.seed_code)+d.replication).all())
 check(sid+' finite nonnegative duration',np.isfinite(d.duration_seconds).all() and (d.duration_seconds>=0).all())
 check(sid+' data signatures present',d.data_md5.str.fullmatch('[0-9a-f]{32}').all() and d.data_md5.is_unique)
 for key,name in hashfiles.items():
  actual=md5(ref/name);check(sid+' source fingerprint '+key,(d[key+'_md5']==actual).all());hashrows.append(dict(scenario_id=sid,source=name,MD5=actual))
 for field,value in [('R_version','4.5.2'),('rrcov_version','1.7.7'),('robustbase_version','0.99.7'),('rng_kind','Mersenne-Twister/Inversion/Rejection'),('platform','x86_64-pc-linux-gnu')]:check(sid+' runtime '+field,(d[field]==value).all())
 for field in ['lrt_error','bmlrt_error','mcd_error','warning','failure_log']:check(sid+' empty '+field,(d[field]=='').all())
 mats=[]
 for g,ident in enumerate(s.covariance_ids.split('|'),1):
  c=cov[cov.covariance_id==ident];S=c.pivot(index='row',columns='col',values='value').to_numpy();ev=np.linalg.eigvalsh(S);det=np.linalg.det(S)
  check(ident+' positive definite determinant-one symmetric',S.shape==(p,p) and np.max(abs(S-S.T))<1e-12 and min(ev)>0 and abs(det-1)<1e-10)
  mats.append(S);mat_audit.append(dict(scenario_id=sid,group=g,p=p,determinant=det,min_eigenvalue=min(ev),max_eigenvalue=max(ev),condition_number=max(ev)/min(ev),matrix=json.dumps(S.tolist())))
 phi,E=independent_phi(ns,p);actual=float(d.bmlrt_phi.iloc[0]);diff=abs(actual-phi)
 check(sid+' multiplier independent relative numerical check',np.allclose(d.bmlrt_phi,phi,rtol=1e-9,atol=0))
 check(sid+' multiplier matches retained manifest to numerical tolerance',np.allclose(d.bmlrt_phi,s.expected_bmlrt_phi,rtol=1e-9,atol=0))
 check(sid+' independent statistic=phi times raw LRT',np.allclose(d.bmlrt_statistic,d.bmlrt_phi*d.lrt_statistic,rtol=1e-11,atol=1e-12))
 phirows.append(dict(scenario_id=sid,n_vector=s.n_vector,p=p,expected_T_independent=E,phi_independent=phi,phi_stored=actual,absolute_difference=diff))
 for method in ['lrt','bmlrt','mcd']:
  T=d[method+'_statistic'].to_numpy(float);pv=d[method+'_p_value'].to_numpy(float);valid=d[method+'_valid']
  check(sid+' finite valid '+method,np.isfinite(T).all() and np.isfinite(pv).all() and (T>=0).all() and ((pv>=0)&(pv<=1)).all() and valid.all())
  check(sid+' strict decisions '+method,(d[method+'_reject']==(pv<.05)).all())
  if method!='mcd':check(sid+' chi-square pvalues '+method,np.allclose(pv,chi2.sf(T,k-1),rtol=1e-9,atol=1e-13))
  else:check(sid+' plus-one-compatible pvalue lattice',np.max(abs(pv*2000-np.rint(pv*2000)))<1e-9 and min(pv)>=1/2000)
  cnt=int(sum(pv<.05));lo,hi=wilson(cnt,2000);eq=int(sum(pv==.05))
  q=dict(scenario_id=sid,family=s.family,method=method,k=k,p=p,n_vector=s.n_vector,covariance_labels=s.covariance_labels,epsilon=s.epsilon,magnitude=s.magnitude,direction=s.direction,R=2000,B=1999,gamma_MCD=.75,alpha=.05,valid_replications=2000,invalid_replications=0,rejection_count=cnt,rejection_rate=cnt/2000,ci_lower=lo,ci_upper=hi,p_equal_alpha_count=eq,mean_p=float(pv.mean()),median_p=float(np.median(pv)),observed_fit_failures=0,failed_permutations=0,successful_permutations=3998000 if method=='mcd' else '',interpretation=s.interpretation)
  old=provided[(provided.scenario_id==sid)&(provided.method==method)];check(sid+' supplied summary row '+method,len(old)==1);old=old.iloc[0]
  for field in ['valid_replications','invalid_replications','rejection_count','rejection_rate','ci_lower','ci_upper','p_equal_alpha_count','mean_p','median_p']:
   check(sid+' supplied '+method+' '+field,math.isclose(q[field],old[field],rel_tol=1e-11,abs_tol=1e-13))
  if method=='mcd':
   for field in ['successful_permutations','failed_permutations','observed_fit_failure_count','observed_failure_count']:check(sid+' supplied MCD '+field,old[field]==(3998000 if field=='successful_permutations' else 0))
  summ.append(q)
 count=int(s.n_contaminated)
 for _,rec in d.iterrows():
  rows=[] if rec.contaminated_rows=='' else [int(x) for x in str(rec.contaminated_rows).split('|')]
  if len(rows)!=count or len(set(rows))!=count or any(x<1 or x>ns[0] for x in rows):raise AssertionError(sid+' row contamination indices')
 check(sid+' every selected-row list exact and unique',True)
 if s.direction=='symmetric_bidirectional':check(sid+' exactly balanced positive-negative row signs',(d.positive_contaminated_rows==count//2).all() and (d.negative_contaminated_rows==count//2).all())
 else:check(sid+' positive row signs including coordinate-mixed shifts',(d.positive_contaminated_rows==count).all() and (d.negative_contaminated_rows==0).all())
 direction=list(map(float,s.direction_vector.split('|')));epsilon=count/ns[0]
 row=dict(scenario_id=sid,family=s.family,k=k,p=p,n_vector=s.n_vector,covariance_labels=s.covariance_labels,distribution='Gaussian',mean_vector=s.population_means,clean_covariances=json.dumps([x.tolist() for x in mats]),clean_determinants=json.dumps([float(np.linalg.det(x)) for x in mats]),delta=1,epsilon_nominal=s.epsilon,epsilon_actual=epsilon,n_contaminated=count,contaminated_group=1 if count else 0,magnitude_per_coordinate_SD=s.magnitude,direction=s.direction,direction_vector=s.direction_vector,standardized_shift_norm=s.magnitude*math.sqrt(p),R=2000,B=1999,gamma_MCD=.75,seed_formula=s.seed_formula,seed_first=int(s.seed_first),seed_last=int(s.seed_last),dataset_pairing='Independent scenario-specific seeds; no cross-scenario pairing',parameter_source='Runtime fields fingerprint-match retained manifest/source; exact data vectors not archived')
 if count:
  coef=epsilon if s.direction=='symmetric_bidirectional' else epsilon*(1-epsilon)
  row['marginal_contaminated_covariance_determinant']=1+coef*s.magnitude**2*sum(v*v for v in direction)
 else:row['marginal_contaminated_covariance_determinant']=1
 design.append(row);allrows.append(d)
raw=pd.concat(allrows,ignore_index=True);summary=pd.DataFrame(summ)
check('36,000 unique scenario-replication records',len(raw)==36000 and not raw.duplicated(['scenario_id','replication']).any())
check('Independent scenario seed labels do not overlap',raw.seed.is_unique)
check('No reused data signatures across scenarios',raw.data_md5.is_unique)
check('71,964,000 successful complete permutation outcomes',raw.mcd_successful.sum()==71964000)
check('Zero failed complete permutation outcomes',raw.mcd_failed.sum()==0)
for family in 'ABC':
 old=pd.read_csv(inp/f'summaries/full/family_{family}.csv');check('Family '+family+' supplied table equals full summary',old.fillna('').astype(str).replace(r'(?<=\d)\.0$', '', regex=True).equals(provided[provided.family==family].reset_index(drop=True).fillna('').astype(str).replace(r'(?<=\d)\.0$', '', regex=True)))
summary.to_csv(out/'reviewer2_verified_results.csv',index=False,float_format='%.15g');pd.DataFrame(design).to_csv(out/'reviewer2_design.csv',index=False,float_format='%.15g')
pd.DataFrame(mat_audit).to_csv(out/'covariance_audit.csv',index=False,float_format='%.15g');pd.DataFrame(phirows).to_csv(out/'bmlrt_formula_audit.csv',index=False,float_format='%.15g');pd.DataFrame(hashrows).drop_duplicates().to_csv(out/'source_fingerprint_audit.csv',index=False)
family=summary.groupby(['family','method']).rejection_rate.agg(['mean','min','max']).reset_index();family.to_csv(out/'family_descriptive_summary.csv',index=False,float_format='%.15g')
# Independent groups: Newcombe's unpaired Wilson-component difference interval.
contrasts=[]
for first,second,label in [('R2_A02','R2_A01','orientation p2'),('R2_A05','R2_A04','orientation p5'),('R2_B01','R2_A05','unbalanced30/60 vs60/60'),('R2_B02','R2_A05','unbalanced30/100 vs60/60'),('R2_B03','R2_A05','unbalanced60/100 vs60/60'),('R2_C02','R2_C01','positive M10 vsM5'),('R2_C03','R2_C02','positive M15 vsM10'),('R2_C04','R2_C02','mixed vspositive epsilon.10'),('R2_C05','R2_C02','bidirectional vspositive epsilon.10'),('R2_C06','R2_C02','epsilon.20 vs.10 positive'),('R2_C07','R2_C04','epsilon.20 vs.10 mixed'),('R2_C08','R2_C05','epsilon.20 vs.10 bidirectional')]:
 x=summary[(summary.scenario_id==first)&(summary.method=='mcd')].iloc[0];y=summary[(summary.scenario_id==second)&(summary.method=='mcd')].iloc[0];diff=x.rejection_rate-y.rejection_rate
 lo=diff-math.sqrt((x.rejection_rate-x.ci_lower)**2+(y.ci_upper-y.rejection_rate)**2);hi=diff+math.sqrt((x.ci_upper-x.rejection_rate)**2+(y.rejection_rate-y.ci_lower)**2)
 contrasts.append(dict(contrast=label,scenario_first=first,scenario_second=second,method='mcd',difference=diff,ci_lower=lo,ci_upper=hi,interval='Pointwise 95% Newcombe unpaired Wilson-component interval; no multiplicity adjustment',pairing='Independent scenarios; not paired'))
pd.DataFrame(contrasts).to_csv(out/'independent_scenario_contrasts.csv',index=False,float_format='%.15g')
failure=dict(completed_replications=len(raw),all_methods_valid=36000,observed_failures=int(raw.observed_failure.sum()),observed_fit_failures=int(raw.observed_fit_failure_count.sum()),successful_permutation_outcomes=int(raw.mcd_successful.sum()),failed_permutation_outcomes=int(raw.mcd_failed.sum()),attempted_permutations=int(raw.permutations_attempted.sum()),group_MCD_fit_calls=int(raw.group_fit_calls.sum()),strict_equality_excluded=int(sum(summary[summary.method=='mcd'].p_equal_alpha_count)),runtime_seconds=float(raw.duration_seconds.sum()),runtime_median_seconds=float(raw.duration_seconds.median()),R_version=raw.R_version.unique().tolist(),rrcov_version=raw.rrcov_version.unique().tolist(),robustbase_version=raw.robustbase_version.unique().tolist())
(out/'failure_and_execution_audit.json').write_text(json.dumps(failure,indent=2))
pd.DataFrame(checks).to_csv(a/'reviewer2_numerical_checks.csv',index=False)
(a/'reviewer2_numerical_validation.json').write_text(json.dumps(dict(checks=len(checks),passed=sum(x['passed'] for x in checks),failed=[x for x in checks if not x['passed']],**failure),indent=2))
# This completed scientific assessment must precede any manuscript modification.
report=['# Independent scientific assessment before manuscript integration','The actual 18 full CSV files were audited record by record. Successful scheduler completion was not treated as evidence of calibration. All supplied numerical summaries agree with independent strict p<0.05 counts, Wilson intervals and stored-value checks.',f"Validated: {len(raw):,} replications; 71,964,000 successful complete permutation statistics; no invalid method results, recorded observed-fit failures, failed permutations or warning messages. All runtime source fingerprints match retained sources. Group-level MCD fit calls total "+f"{int(raw.group_fit_calls.sum()):,}; those are different from complete permutation outcomes.",'## Family A: shape and orientation','Six independent Gaussian clean nulls have determinant-one positive-definite covariances at p=2/5, n=(60,60). D4 has condition number 16, D16 condition number 256. Rotation matrices are proper orthogonal; all stored covariance entries were verified. MCD rejection rates are 0.0370, 0.0450, 0.0510, 0.0525, 0.0490 and 0.0485 (mean 0.047167). A01 gives 74/2000=0.0370, Wilson [0.0296,0.0462], below nominal. The other five intervals include 0.05. This is limited empirical evidence across specified shapes, including a conservative configuration, not proof of exact/asymptotic or distribution-free calibration. Orientation contrasts have independent seeds and intervals including zero; no universal orientation invariance is inferred. Strong-shape scenarios change both shapes and orientation: a complete factorial attribution is not supported.','## Family B: unequal sample sizes','p=5; ordered n=(30,60),(30,100),(60,100),(30,60,100). Shapes are I,Q D4 Q^T, with group 3 Q^T D9 Q when k=3. The monitor checks original group-size vectors during both observed fitting batches and every permutation; stored counts are 2 and 1999 throughout. MCD rates: 0.0455,0.0370,0.0485,0.0455 (mean 0.044125). B02 has 74/2000=0.0370, Wilson [0.0296,0.0462]. LRT rates 0.0835,0.1170,0.0600,0.1045 are elevated; BMLRT rates 0.0385,0.0445,0.0440,0.0385 show conservativeness in some cells. The corrected BMLRT formula was verified; its finite-sample empirical behavior is reported without tuning. A05 is the appropriate balanced covariance comparator for the k=2 cells, but samples differ in both total size and allocation. These comparisons do not isolate imbalance as a causal mechanism and do not establish arbitrary unequal-sample validity.','## Family C: magnitudes and directions','All eight scenarios have Gaussian clean-target nulls, p=5,n=(60,60),Sigma1=I and Sigma2=Q D4 Q^T; only group 1 is shifted. Exactly 6 (.10) or 12 (.20) distinct rows are selected. M=5,10,15 is per-coordinate marginal-SD magnitude, hence standardized row-shift length M sqrt(5). Positive v=(1,1,1,1,1); coordinate-mixed v=(1,-1,1,-1,1); symmetric shifts have exactly 3/3 or 6/6 plus/minus row signs, not independent Rademacher assignment. Runtime row indices/counts and signs agree with the manifest.','At epsilon=.10, positive M=5/10/15 rates are .0520/.0580/.0555: no monotone magnitude trend is established. At M=10, positive/mixed/symmetric rates are .0580/.0490/.0560 for .10 and .0820/.0770/.0780 for .20. All three .20 Wilson intervals lie above .05: [.0708,.0948], [.0661,.0895], [.0670,.0906]. These unfavorable findings require explicit acknowledgment of residual contamination sensitivity. Corresponding .20−.10 differences are .0240/.0280/.0220, with independent-scenario uncertainty in the contrast CSV; no paired-sample claim is justified. LRT/BMLRT rates approach one (.9865–1.0000) because shifts can change observed covariance determinants. This is clean-target inference stability, not ordinary Type-I error for the observed contaminated law. Symmetric shifts can preserve zero location shift while increasing covariance, so bidirectionality does not remove that distinction.','The fixed-count design creates dependent contamination labels across rows. For a randomly selected row, the marginal covariance determinant is 1+epsilon(1−epsilon) M^2 ||v||^2 for one-direction shifts and 1+epsilon M^2 ||v||^2 for exactly balanced bidirectional shifts (Sigma1=I). At M=10 this gives 46/51 for epsilon=.10 and 81/101 for .20. These are analytical marginal-law calculations from the design, not fitted sample determinants or an iid-mixture characterization of the entire fixed-count sample. They are explanatory only; no estimator result is replaced.','## Monte Carlo uncertainty and failures','All 54 scenario-method counts use exactly 2000 valid outcomes; intervals are pointwise 95% Wilson. No homogeneous-binomial interval is assigned to scenario means. Pointwise intervals are not a multiplicity-adjusted simultaneous statement; inclusion of .05 is not proof of correct calibration. Zero failures in this archive does not prove failure-free computation or remove theoretical selection bias if future failed fits are excluded. Saved MCD p-values satisfy the plus-one lattice with denominator 2000, but individual permutation statistics are not retained, so tail-exceedance counts cannot be independently reconstructed from raw permuted statistics. Reference source explicitly computes the plus-one numerator/denominator; no new fitting or permutation replay is performed.','## Consequences for the manuscript','Retain all main50 and coverage45 results unchanged. Add a separate Section 3.6, explicit 18-scenario design, complete 54-row counts/intervals/failures in Supplementary Tables S7/S8, a supplementary diagnostic figure and an independent-contrast table. Broaden evaluated scope to selected rotated determinant-one shapes, the four specified unequal-size vectors and three specified row-shift directions; continue excluding arbitrary shapes/imbalance, cellwise contamination, general non-Gaussian models and high-dimensional estimation. Abstract and Conclusions must state conservative clean-null configurations and elevated .20 clean-target rejection. Do not claim the study validates exchangeability or exactness. The main power disadvantage and severe gamma=.90 coverage findings remain prominent.','## Provenance and limits','The 18 full files record R4.5.2/rrcov1.7.7/robustbase0.99.7 and per-record coverage .75, scenario/replication seeds, data signatures, source fingerprints, size-check counters and failure diagnostics. The archived generator source is hash-matched to every result row; direct Gaussian samples, the full permutation vectors, per-fit MCD subsets and empirical post-contamination sample covariances were not retained. These limits prevent bitwise resampling verification or mechanistic subset-diagnostic conclusions. The new study contains no clean-alternative power scenarios and does not assess non-Gaussian validity.','## Complete verified scenario-method results','| Scenario | LRT | BMLRT | MCD | MCD Wilson 95% |','|---|---:|---:|---:|---|']
for sid in m.scenario_id:
 q=summary[summary.scenario_id==sid].set_index('method');x=q.loc['mcd'];report.append(f"| {sid} | {q.loc['lrt','rejection_rate']:.4f} | {q.loc['bmlrt','rejection_rate']:.4f} | {x.rejection_rate:.4f} | [{x.ci_lower:.4f}, {x.ci_upper:.4f}] |")
report+=['## Verification outcome',f"{len(checks)} independent numerical checks passed. Detailed audit CSVs record every checked invariant. No manuscript was edited before this assessment was written."]
(r/'INDEPENDENT_SCIENTIFIC_ASSESSMENT_REVIEWER2.md').write_text('\n\n'.join(report)+'\n')
print(json.dumps(dict(checks=len(checks),passed=len(checks),**failure),indent=2))
print(family.to_string(index=False));print(pd.DataFrame(contrasts).to_string(index=False))
