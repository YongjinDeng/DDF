"""Patient-level replication of the crossover, state contrast and supplementary analyses."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata

base = Path(__file__).resolve().parents[1]
out = base / 'results'
out.mkdir(exist_ok=True)

def read(name):
    return pd.read_csv(base / 'data' / (name + '.csv'), float_precision='round_trip')

def save(name, table):
    pd.DataFrame(table).to_csv(out / (name + '.csv'), index=False)

def indices(n):
    return np.random.default_rng(20261213).integers(n, size=(20000, n))

def summarize(x):
    x = np.asarray(x, float)
    lo, hi = np.percentile(x[indices(len(x))].mean(axis=1), [2.5, 97.5])
    return dict(n=len(x), mean=x.mean(), lo=lo, hi=hi)

def rho(x, y):
    a, b = rankdata(x, axis=-1), rankdata(y, axis=-1)
    a -= a.mean(axis=-1, keepdims=True)
    b -= b.mean(axis=-1, keepdims=True)
    with np.errstate(invalid='ignore', divide='ignore'):
        return (a*b).sum(axis=-1)/(np.linalg.norm(a, axis=-1)*np.linalg.norm(b, axis=-1))

def correlation(x, y):
    a = pd.concat([x, y], axis=1).dropna()
    x, y = a.to_numpy().T
    i = indices(len(x))
    lo, hi = np.nanpercentile(rho(x[i], y[i]), [2.5, 97.5])
    return dict(n=len(x), rho=rho(x, y), lo=lo, hi=hi)

flow = read('PATIENT_FLOW').set_index('Patient').sort_index()
m = read('FINAL_PLAN_STATE_MATRIX')
B, C = 'B_PRV0', 'C_AVERAGE'
assert m.BaseGatePass.all() and not m.Strict4ccPass.any()
assert len(m)==456 and not m.duplicated(['Patient','PlanID','EvaluationState']).any()
tr = ['TargetD95_Gy','TargetV35_pct','TargetD2_Gy','LungLV20_pct','LungRV20_pct']
assert (m.groupby(['Patient','PlanID'])[tr+['Vector']].nunique()==1).all().all()
cross, paired, patient, events, stats, geom, corr, spatial = [], [], [], [], [], [], [], []
raw = read('all_comparisons_input').pivot(index='patient', columns=['arm','organ','state'], values=['D05','V30'])
fixed = read('measures')
zones = read('zones')
distance = read('ct_geometry')
g = read('counts')
a, b = (g.TB-32).clip(lower=0), (g.TS-32).clip(lower=0)
g['geometric'] = np.maximum.reduce([a,b,a+b-g.TBS]) > (g['T']//20)
g['fixed'] = g[['KB','KS']].max(axis=1)>32
assert (~g.geometric | g.fixed).all()
for co in ['PRIMARY37','FULL38','SENS35']:
    ids = flow[flow[co]].index
    def add(organ, key, values):
        stats.append(dict(cohort=co,organ=organ,metric=key,**summarize(values)))
    cg = g[g.patient.isin(ids)]
    geom.append(dict(cohort=co,states=len(cg),geometry=cg.geometric.sum(),
                     extra_K=(cg.fixed & ~cg.geometric).sum(),union=cg.fixed.sum(),unresolved=(~cg.fixed).sum()))
    for k in tr:
        fields = m[m.EvaluationState=='S0'].pivot(index='Patient',columns='PlanID',values=k).loc[ids]
        for ar in fields:
            add('Target/lung', ar+'_'+k, fields[ar])
        add('Target/lung','C-PRV_'+k, fields[C]-fields[B])
    for o in ['Stomach','Bowel']:
        for k, suf in [('D0p5cc','_Gy'),('V30','_cc')]:
            v = m.pivot(index='Patient',columns=['PlanID','EvaluationState'],values=o+k+suf).loc[ids]
            x = v.P1.S0-v.A_P0.S0
            y = v.A_P0.S1-v.P1.S1
            j = (x+y)/2
            add(o, k+'_J',j)
            add(o, k+'_both_positive_fraction',((x>0)&(y>0)).astype(float))
            if co=='FULL38':
                cross.append(pd.DataFrame(dict(Patient=ids,Organ=o,Endpoint=k,Delta0=x,Delta1=y,J=j)))
            if k!='D0p5cc':
                continue
            diff = v[C]-v[B]
            change = diff.S2-diff.S1
            vs_mean = diff.S2-(diff.S0+diff.S1)/2
            for tag,arr in dict(S0=diff.S0,S1=diff.S1,S2=diff.S2,S2_S1=change,S2_S0=diff.S2-diff.S0,S2_design_mean=vs_mean).items():
                add(o,'C-PRV_'+tag,arr)
            if co=='FULL38':
                paired.append(pd.DataFrame(dict(patient=ids,organ=o,diff_S0=diff.S0,diff_S1=diff.S1,
                                               diff_S2=diff.S2,change=change,vs_design_mean=vs_mean)))
            for pair, outcomes in [('S1_S2',{'C-PRV_S2':diff.S2,'C-PRV_S2minusS1':change}),
                                   ('S0_S2',{'PRV-P0_S2':v[B].S2-v.A_P0.S2})]:
                z = distance.query('organ==@o and pair==@pair').set_index('patient').loc[ids]
                for feature in ['median_surface_mm','centroid_mm']:
                    for label, arr in outcomes.items():
                        corr.append(dict(cohort=co,organ=o,pair=pair,feature=feature,outcome=label,**correlation(z[feature],arr)))
            zz = zones[zones.organ==o]
            vol = zz.groupby(['patient','state']).volume.sum().unstack().loc[ids]
            corr.append(dict(cohort=co,organ=o,pair='S0_S1',feature='volume_change',outcome='asymmetry',
                             **correlation(vol.S1-vol.S0,y-x)))
            terms = zz.pivot(index='patient',columns=['zone','state'],values='d05_contrib').loc[ids]
            for st in ['S1','S2']:
                np.testing.assert_allclose(terms.xs(st,axis=1,level=1).sum(axis=1),diff[st],atol=1e-9)
            for zone in zz.zone.unique():
                z = terms[zone]
                for st,arr in [('S1',z.S1),('S2',z.S2),('S2-S1',z.S2-z.S1)]:
                    spatial.append(dict(cohort=co,organ=o,zone=zone,state=st,**summarize(arr)))
        for st in ['S0','S1']:
            for metric in ['V29','V30','V31','Vbar','effective_bixels']:
                v = fixed.query('state==@st and organ==@o').pivot(index='patient',columns='arm',values=metric).loc[ids]
                add(o, 'mixture-PRV_'+metric+'_'+st, v.half_C-v.B)
    vv = raw.loc[ids]
    for ar in [C,'half_C','HybridLine']:
        def delta(key,st):
            return pd.DataFrame({o:vv[key,ar,o,st]-vv[key,B,o,st] for o in ['Stomach','Bowel']})
        d, v = delta('D05','S2'), delta('V30','S2')
        # Match the archived numerical tolerance for the joint PRV comparisons.
        u, low, w = d.max(axis=1)<-1e-9, v.max(axis=1)<-1e-9, d.max(axis=1)>.5
        events.append(dict(cohort=co,arm=ar,n=len(ids),V30down=low.sum(),D05down=u.sum(),all4=(u&low).sum(),
                           up05=w.sum(),V30down_up05=(low&w).sum(),V30down_other=(low&~w&~u).sum()))
        if ar==C:
            s1 = delta('D05','S1').max(axis=1)<-1e-9
            add('joint','both_lower_S1',s1.astype(float))
            add('joint','both_lower_S1_and_S2',(s1&u).astype(float))
        if co=='FULL38':
            flags = pd.DataFrame(dict(V30down=low,D05down=u,up05=w,both=low&u))
            patient.append(pd.concat([d.add_prefix('D05_'),v.add_prefix('V30_'),flags],axis=1).rename_axis('patient').reset_index().assign(arm=ar))
save('CROSSOVER',pd.concat(cross))
save('paired_76',pd.concat(paired))
save('paired_S2',pd.concat(patient))
save('paired_statistics',stats)
save('events',events)
save('geometry',geom)
save('distance_spearman',pd.DataFrame(corr).query('pair!="S0_S1"'))
save('volume_asymmetry',pd.DataFrame(corr).query('pair=="S0_S1"'))
save('zones_check',spatial)
