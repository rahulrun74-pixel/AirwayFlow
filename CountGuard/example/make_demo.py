"""Deterministic simulated counts; not a biological dataset."""
from pathlib import Path
import numpy as np
import pandas as pd
rng=np.random.default_rng(42)
out=Path(__file__).parent
n=400
baseline=rng.lognormal(3.5,1.2,n)
data={}
for name in ["CTRL_1","CTRL_2","CTRL_3","TRT_1","TRT_2","TRT_3","TRT_low"]:
    means=baseline.copy()
    if name.startswith("TRT"): means[:80]*=3
    if name=="TRT_low":
        means*=.025
    data[name]=rng.poisson(means)
pd.DataFrame({"gene_id":[f"SIM_{i+1:04}" for i in range(n)],**data}).to_csv(out/"counts.csv",index=False)
# Deliberately shuffled to demonstrate sample-ID alignment.
pd.DataFrame({"sample_id":list(data)[::-1],"condition":["treated" if x.startswith("TRT") else "control" for x in list(data)[::-1]]}).to_csv(out/"metadata.csv",index=False)
