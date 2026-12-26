"""Download FRED DGS3MO, calibrate Vasicek by exact MLE, write results/results.json."""
import json, sys, os
sys.path.insert(0,'src')
import pandas as pd
from short_rate_models import *
url="https://fred.stlouisfed.org/graph/fredgraph.csv?id=DGS3MO&cosd=2015-01-01"
df=pd.read_csv(url,parse_dates=['observation_date']).dropna(subset=['DGS3MO'])
w=df.set_index('observation_date')['DGS3MO'].resample('W-FRI').last().dropna()/100
k,th,sg,_=calibrate_vasicek(w.values,1/52); r0=float(w.iloc[-1])
sim=simulate_vasicek(r0,k,th,sg,5,260,20000); simc=simulate_cir(r0,k,th,sg,5,260,20000)
out={"data":f"FRED DGS3MO weekly (Fri), 2015-01-01 to {w.index[-1].date()}, n={len(w)}",
 "last_3m_rate":round(r0,4),"vasicek_mle":{"kappa":round(k,4),"theta":round(th,4),"sigma":round(sg,4)},
 "bond_5y_vasicek":round(float(vasicek_bond(r0,k,th,sg,5)),4),
 "bond_5y_cir_same_params":round(float(cir_bond(r0,k,th,sg,5)),4),
 "sim_5y_vasicek_mean":round(float(sim[:,-1].mean()),4),
 "sim_5y_vasicek_neg_share":round(float((sim[:,-1]<0).mean()),4),
 "sim_5y_cir_mean":round(float(simc[:,-1].mean()),4),
 "sim_5y_cir_neg_share":round(float((simc[:,-1]<0).mean()),4)}
os.makedirs('results',exist_ok=True); json.dump(out,open('results/results.json','w'),indent=2); print(out)
