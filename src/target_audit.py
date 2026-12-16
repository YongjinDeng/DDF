"""Independent verification from the supplied target checks and paired organ contrasts."""
from pathlib import Path
import hashlib
import pandas as pd
import numpy as np
base=Path(__file__).resolve().parents[1]
t=base/'data'; src=t/'target3'; out=base/'results';out.mkdir(exist_ok=True)
assert hashlib.sha256((src/'selection.csv').read_bytes()).hexdigest()==(src/'selection.sha256').read_text().strip()
def read(n,root=src):return pd.read_csv(root/(n+'.csv'),float_precision='round_trip')
def check(x,y):np.testing.assert_allclose(x,y,rtol=0,atol=1e-11)
def wr(a,n):a.to_csv(out/('target_'+n+'.csv'),index=False)
bank=read('CANDIDATE_BANK',t).rename(columns={'Patient':'patient'})
b=bank[bank.patient.isin(read('PATIENT_FLOW',t).query('PRIMARY37').Patient)].set_index(['patient','Vector']).sort_index()
c=read('candidates');s=read('selection').set_index(['mm','patient']).sort_index()
r=read('retention').set_index('mm')
z=read('paired').set_index(['mm','patient','organ']).sort_index()
m=read('FINAL_PLAN_STATE_MATRIX',t).set_index(['Patient','PlanID','EvaluationState'])
arms=['A_P0','P1','B_PRV0','C_AVERAGE']; mod=arms[2:]
assert len(c)==5676 and len(b)==1892 and len(s)==111 and len(z)==152
assert s.index.is_unique and z.index.is_unique and b.index.is_unique
c['coverage_failure']=(c.D95<35.625)|(c.V35625<95)
c['hotspot_failure']=c.D2>41.25
assert np.array_equal(c.eligible,~(c.coverage_failure|c.hotspot_failure))
gate=['patient','mm','coverage_failure','hotspot_failure']
pd.testing.assert_series_equal(c.groupby(gate).size().sort_index(),read('gate_counts').set_index(gate).n.sort_index(),check_names=False)
c['A_P0']=c.H+c.Q0;c['P1']=c.H+c.Q1;c['B_PRV0']=c.H+c.Q_PRV;c['C_AVERAGE']=c.H+(c.Q0+c.Q1)/2
cs=c.set_index(['mm','patient','Vector']).sort_index()
switches=[];patients=[]
for mm in [-3,0,3]:
 d=cs.loc[mm]
 assert d.index.equals(b.index)
 cols=['Q0','Q1','Q_PRV']+(['H'] if mm==0 else [])
 np.testing.assert_array_equal(d[cols].values,b[cols].values)
 ok=s.loc[mm].query('passed>0')
 diff=ok[arms]!=s.loc[0].loc[ok.index,arms]
 n=[int(d.eligible.sum()),len(ok),37-len(ok),diff.any(axis=1).sum(),diff.sum().sum(),*diff.sum().values]
 assert n==list(r.loc[mm,['eligible','patients','zero','changed_patients','changed_keys']+arms])
 assert set(z.loc[mm].index)=={(p,o) for p in ok.index for o in ['Stomach','Bowel']}
 for pid in s.loc[mm].index:
  choice=s.loc[(mm,pid)]; f=d.loc[pid];valid=f[f.eligible]
  assert (choice.n,choice.passed)==(len(f),len(valid)) and (f.n_target==choice.n_target).all()
  assert choice.status==('OK' if len(valid) else 'NO_ELIGIBLE_CANDIDATE')
  nov=0
  for a in arms:
   if not len(valid):assert pd.isna(choice[a]);continue
   win=min(valid.index,key=lambda h:(valid.at[h,a],h))
   assert choice[a]==win
   ref=s.loc[(0,pid),a]
   assert ref==m.loc[(pid,a,'S0'),'Vector']
   if mm==-3 and win!=ref:
    # Compare the two candidates at their respective targets. Both are eligible.
    old=cs.loc[(0,pid,win),a]-cs.loc[(0,pid,ref),a]
    new=f.at[ref,a]-f.at[win,a]
    assert min(old,new)>=0
    switches.append([pid,a,ref,win,old,new,b.at[(pid,ref),'GenerationArm'],b.at[(pid,win),'GenerationArm']])
   nov+=int(a in mod and win!=ref)
  patients.append([pid,mm,choice.n_target,100*(choice.n_target/s.loc[(0,pid),'n_target']-1),choice.passed,len(f),int((~f.coverage_failure).sum()),f.V35625.max(),choice.status,nov if len(valid) else np.nan,choice.B_PRV0!=choice.C_AVERAGE if len(valid) else None])
  if not len(valid):continue
  for o in ['Stomach','Bowel']:
   line=z.loc[(mm,pid,o)]
   check(line.change,line.S2-line.S1)
   for st in ['S0','S1','S2']:
    if choice.B_PRV0==choice.C_AVERAGE:check(line[st],0)
    if nov==0:
     k=o+'D0p5cc_Gy'
     check(line[st],m.at[(pid,mod[1],st),k]-m.at[(pid,mod[0],st),k])
P=pd.DataFrame(patients,columns=['patient','mm','target_voxels','target_change_pct','eligible','candidates','pass_coverage','max_V35625_pct','status','changed_PRV_C_keys','distinct_PRV_C'])
W=pd.DataFrame(switches,columns=['patient','arm','nominal_vector','eroded_vector','nominal_score_gap','eroded_score_gap','nominal_source','eroded_source'])
wr(P,'patients');wr(W,'switches')
D=z.loc[-3]-z.loc[0];wr(D.reset_index(),'contrast_shift')
R=[]
for q in read('summary').itertuples():
 x=z.loc[q.mm].xs(q.organ,level='organ')[q.metric]
 ref=z.loc[0].xs(q.organ,level='organ')[q.metric].loc[x.index]
 assert len(x)==q.n
 rng=np.random.default_rng(20261213)
 boot=rng.choice(x.to_numpy(),size=(20000,len(x)),replace=True).mean(axis=1)
 val=[x.mean(),*np.percentile(boot,[2.5,97.5]),ref.mean()]
 check(val,[q.mean,q.lo,q.hi,q.nominal_same_patients])
 if q.metric=='change': check(q.ratio,x.mean()/ref.mean())
 R.append([q.organ,q.mm,q.metric,len(x),*val])
wr(pd.DataFrame(R,columns=['organ','mm','metric','n','mean','lo','hi','nominal_same_patients']),'estimates')
print('PASS: 5676 candidate entries, 111 selection records, 152 paired organ records and 24 summary rows.')
print(P.groupby('mm').target_change_pct.median())
print(P.query('mm==-3').changed_PRV_C_keys.value_counts())
print(P.query('mm==3').groupby(['pass_coverage','eligible']).size())
print(W.groupby(['arm','nominal_source','eroded_source']).size())
print(W[W.arm.isin(mod)][['nominal_score_gap','eroded_score_gap']].describe())
print(D.abs().max())
print(D.abs().groupby(level='patient').max().max(axis=1).sort_values().tail(13))
