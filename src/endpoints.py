"""Paired analyses of stored scores. Reads no images, fluences or dose matrices."""
from pathlib import Path
import numpy as np,pandas as pd
base=Path(__file__).resolve().parents[1]
out=base/'results';out.mkdir(exist_ok=True)
def read(k):return pd.read_csv(base/'data'/(k+'.csv'),float_precision='round_trip')
def eq(x,y):np.testing.assert_allclose(x,y,atol=1e-10,rtol=0)
m=read('FINAL_PLAN_STATE_MATRIX')
raw=read('all_comparisons_input')
de=read('DECOMPOSITION')
floor=read('FLOOR_EXCESS')
flow=read('PATIENT_FLOW')
oc=read('outcomes')
zone=read('zones').query("state=='S2'").groupby(['organ','patient'])[['added30','removed30']].sum()
arms=['A_P0','P1','B_PRV0','C_AVERAGE'];B,C=arms[2:];M='half_C'
orgs=['Stomach','Bowel']
mix=[];pt=[];vs=[];absvals=[];fl=[];s2=[];joint=[]
for co in ['PRIMARY37','FULL38','SENS35']:
 ids=sorted(flow.loc[flow[co],'Patient']);n=len(ids)
 ix=np.random.default_rng(20261213).integers(n,size=(20000,n))
 def stat(x):
  a=np.asarray(x,float);assert a.shape==(n,) and np.isfinite(a).all()
  return [a.mean(),*np.percentile(a[ix].mean(axis=1),[2.5,97.5])]
 low=[];high=[]
 for o in orgs:
  r=raw[(raw.organ==o)&raw.patient.isin(ids)]
  for st in ['S0','S1','S2']:
   mat=m[m.EvaluationState==st]
   d=mat.pivot(index='Patient',columns='PlanID',values=o+'D0p5cc_Gy').loc[ids]
   v=mat.pivot(index='Patient',columns='PlanID',values=o+'V30_cc').loc[ids]
   a=r[r.state==st].pivot(index='patient',columns='arm',values='D05').loc[ids]
   w=r[r.state==st].pivot(index='patient',columns='arm',values='V30').loc[ids]
   eq(a[[B,C]],d[[B,C]]);eq(w[[B,C]],v[[B,C]])
   for ar in arms:absvals.append([co,o,st,ar,n,*stat(d[ar]),*stat(v[ar])])
   mid=(a[B]+a[C])/2;less=(a[M]<a[C])&(a[M]<a[B]);more=(a[M]>a[C])&(a[M]>a[B])
   mix.append([co,o,st,n,*stat(a[M]),*stat(a[M]-a[B]),*stat(a[M]-a[C]),*stat(a[M]-mid),less.sum(),more.sum(),(a[M]<mid).sum(),(a[M]>mid).sum(),(a[M]==mid).sum()])
   if st=='S2':
    low.append(less);high.append(more)
    for ar in arms:s2.append([co,o,ar,n,*stat(d[ar]-d.A_P0)])
    I=oc.query('organ==@o and state=="S2" and arm==@B').set_index('patient').loc[ids,'segment_bound_cc']
    bc=w[B]-I;cc=w[C]-I;U=bc+cc;T=w[M]-I
    assert (bc>=0).all() and (cc>=0).all() and (T>=0).all() and (U>=T).all()
    eq(zone.loc[o].loc[ids].added30,cc);eq(zone.loc[o].loc[ids].removed30,bc)
    eq(bc-T,w[B]-w[M]);eq(U/2-T,(w[C]+w[B])/2-w[M])
    vals=[x.mean() for x in [w[B],w[C],w[M],I,bc,cc,U,T,bc-T,U/2-T]]
    vs.append([co,o,n,*vals,T.sum()/U.sum()])
    for p in ids:
     pt.append([co,p,o,a.at[p,B],a.at[p,C],a.at[p,M],less[p],more[p],a.at[p,M]-mid[p],w.at[p,B],w.at[p,C],w.at[p,M],I[p],bc[p],cc[p],U[p],T[p],bc[p]-T[p],U[p]/2-T[p]])
  for k in ['A_P0','P1']:
   q=de.query('Plan==@k and Organ==@o and Endpoint=="D0p5cc"').set_index('Patient').loc[ids]
   for j in ['0','1']:
    f=floor[(floor.PlanID==k)&(floor.State=='S'+j)&(floor.Organ==o)&(floor.Endpoint=='D0p5cc')].set_index('Patient').loc[ids]
    eq(q['M'+j],q['Fhat'+j]+q['Ehat'+j]);eq(f.Fhat,q['Fhat'+j]);eq(f.Ehat,q['Ehat'+j])
    eq(q['M'+j],m[(m.EvaluationState=='S'+j)&(m.PlanID==k)].set_index('Patient').loc[ids,o+'D0p5cc_Gy'])
   eq(q.DeltaFhat,q.Fhat1-q.Fhat0);eq(q.DeltaEhat,q.Ehat1-q.Ehat0)
   eq(q.DeltaM,q.M1-q.M0);eq(q.DeltaM,q.DeltaFhat+q.DeltaEhat)
   fl.append([co,o,k,n,q.Fhat0.mean(),q.Fhat1.mean(),*stat(q.DeltaFhat),abs(q.DeltaFhat).mean(),q.Ehat0.mean(),q.Ehat1.mean(),*stat(q.DeltaEhat),*stat(q.DeltaM),int((abs(q[['Fhat0','Fhat1']]-35.625)<=.001).sum().sum())])
 joint.append([co,n,(low[0]&low[1]).sum(),(low[0]|low[1]).sum(),(high[0]|high[1]).sum()])
def store(rows,n,cols):
 t=pd.DataFrame(rows,columns=cols.split());t.to_csv(out/(n+'.csv'),index=False)
 if n!='component_patient':print(n);print(t[t.cohort=='PRIMARY37'].round(5).to_string(index=False))
 return t
store(mix,'component_stats','cohort organ state n mix mix_lo mix_hi vs_PRV PRV_lo PRV_hi vs_C C_lo C_hi vs_mid mid_lo mid_hi below_both above_both below_mid above_mid equal_mid')
store(pt,'component_patient','cohort patient organ D_PRV D_C D_mix below_both above_both D_minus_mid V_PRV V_C V_mix I PRV_only C_only discordant retained reduction_vs_PRV reduction_vs_mid')
store(joint,'component_joint','cohort n lower_both_organs lower_any_organ higher_any_organ')
store(vs,'volume_identity','cohort organ n PRV C mix I PRV_only C_only discordant retained vs_PRV vs_mid pooled_share')
store(s2,'third_state','cohort organ arm n difference lo hi')
table=store(fl,'library_partition','cohort organ plan n F0 F1 dF dF_lo dF_hi abs_dF E0 E1 dE dE_lo dE_hi dM dM_lo dM_hi near')
print('within 0.001 Gy',table.query("plan=='P1'").groupby('cohort').near.sum())
store(absvals,'absolute_arms','cohort organ state arm n D05 D_lo D_hi V30 V_lo V_hi')
