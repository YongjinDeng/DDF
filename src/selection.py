"""Reconstruct frozen winners from the recorded, full-precision candidate scores."""
import pandas as pd
from pathlib import Path
base=Path(__file__).resolve().parents[1]
bank=pd.read_csv(base/'data/CANDIDATE_BANK.csv',float_precision='round_trip')
plans=pd.read_csv(base/'data/FROZEN_PLAN_PROVENANCE.csv').set_index(['Patient','PlanID'])
assert bank.FullBaseGatePass.all() and len(bank)==1936
assert bank.Patient.nunique()==38 and len(plans)==152 and plans.index.is_unique
for patient,b in bank.groupby('Patient'):
 for arm,q in zip(['A_P0','P1','B_PRV0','C_AVERAGE'],[b.Q0,b.Q1,b.Q_PRV,(b.Q0+b.Q1)/2]):
  w=b.assign(score=b.H+q).sort_values(['score','Vector']).iloc[0]
  assert w.Vector==b.loc[b['SelectedBy_'+arm],'Vector'].item()==plans.at[(patient,arm),'Vector'],(patient,arm)
print('152/152 selections match the released vector ranks')
