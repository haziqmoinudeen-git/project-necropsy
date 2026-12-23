"""Linear-spline quantile models and independent split calibration."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, eye, hstack


def design(count):
    x=(np.asarray(count)-1298.25)/500
    return np.column_stack([np.ones(len(x)),x,*[np.maximum(0,x-k) for k in (-1,0,1)]])


def predict(x_train,y_train,x_test,tau):
    x=design(x_train)
    n,k=x.shape
    a=hstack([csr_matrix(x),eye(n),-eye(n)],format="csr")
    result=linprog(np.r_[np.zeros(k),np.full(n,tau),np.full(n,1-tau)],
                   A_eq=a,b_eq=y_train,bounds=[(None,None)]*k+[(0,None)]*(2*n),method="highs")
    assert result.success
    return design(x_test)@result.x[:k]


def run(data):
    rng=np.random.default_rng(5801)
    train,cal,test=np.split(rng.permutation(len(data)),[420,560])
    x=data.KOs_per_genome.to_numpy()
    rows=[]
    for name,y in [("Mb",data.base_pairs.to_numpy()/1e6),("proteins",data.proteins.to_numpy())]:
        lo,hi=[predict(x[train],y[train],np.r_[x[cal],x[test],1298.25],q) for q in (.025,.975)]
        low,high=np.minimum(lo,hi),np.maximum(lo,hi)
        score=np.maximum.reduce([low[:140]-y[cal],y[cal]-high[:140],np.zeros(140)])
        shift=np.sort(score)[int(np.ceil(141*.95))-1]
        observed=y[test]
        a,b=low[140:-1],high[140:-1]
        local=np.abs(x[test]-1298.25)<=150
        rows.append(dict(target=name,n_train=len(train),n_cal=len(cal),n_test=len(test),n_local=local.sum(),
                         interval_lo=low[-1],interval_hi=high[-1],calibration_add=shift,
                         calibrated_lo=low[-1]-shift,calibrated_hi=high[-1]+shift,
                         uncalibrated_coverage=np.mean((observed>=a)&(observed<=b)),
                         calibrated_coverage=np.mean((observed>=a-shift)&(observed<=b+shift)),
                         local_calibrated_coverage=np.mean(((observed>=a-shift)&(observed<=b+shift))[local])))
    return pd.DataFrame(rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    run(pd.read_csv(a.input)).to_csv(a.output,sep="\t",index=False)
