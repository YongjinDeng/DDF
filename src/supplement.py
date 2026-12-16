"""Reconcile supplementary counts and paired comparisons using saved scores."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
root = Path(__file__).resolve().parents[1]
def read(name):
    return pd.read_csv(root/'data'/(name+'.csv'),float_precision='round_trip')
ids = read('PATIENT_FLOW').query('PRIMARY37').Patient.sort_values()
ix = np.random.default_rng(20261213).integers(len(ids),size=(20000,len(ids)))
s = read('all_comparisons_input').query("state=='S2'").pivot(index='patient',columns=['arm','organ'],values=['D05','V30']).loc[ids].sort_index(axis=1)
out=[]
for org in ['Stomach','Bowel']:
    for metric in ['D05','V30']:
        for ref in ['B_PRV0','C_AVERAGE','HybridLine']:
            v=(s[metric,'half_C',org]-s[metric,ref,org]).to_numpy()
            lo,hi=np.quantile(v[ix].mean(axis=1),[.025,.975])
            out.append([org,metric,ref,v.mean(),lo,hi])
pd.DataFrame(out,columns=['organ','metric','reference','mean','lo','hi']).to_csv(root/'results/mixture_S2.csv',index=False)
def lower(k):
    return (s['V30',k]-s['V30','B_PRV0']).max(axis=1)<-1e-9
assert (lower('HybridLine') & lower('half_C')).sum()==22
g=read('zones')
c=pd.read_csv(root/'results/CROSSOVER.csv').query("Endpoint=='D0p5cc'")
floors=read('FLOOR_EXCESS').query("PlanID=='A_P0'").rename(columns=str.lower)
key=['patient','organ','state']
a=read('measures').query("arm in ['half_C','half_P0']")
b=read('outcomes').query("arm in ['HybridLine','GuardedLine','GuardedC'] and state!='S2'")
extra=pd.concat([a,b]).groupby(key)[['D05','V30']].min()
rows=[]
for org in ['Stomach','Bowel']:
    z=g[g.organ==org].groupby(['patient','state']).volume.sum().unstack().loc[ids]
    d=c[c.Organ==org].set_index('Patient').loc[ids]
    x,y=z.S1-z.S0,d.Delta1-d.Delta0
    loo=[spearmanr(x.drop(k),y.drop(k)).statistic for k in ids]
    rows.append([org,min(loo),max(loo)])
pd.DataFrame(rows,columns=['organ','loo_min','loo_max']).to_csv(root/'results/volume_loo.csv',index=False)
for name,label,eps,count in [('D0p5cc','D05',.001,6),('V30','V30',0,105)]:
    f=floors.query('endpoint==@name and patient in @ids').set_index(key).fhat
    assert len(f)==148 and (f-extra.loc[f.index,label]>eps).sum()==count
