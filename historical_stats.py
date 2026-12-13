"""Independent cache-to-endpoint implementation. Never imports a legacy science function."""
import csv
import math
import warnings
from statistics import NormalDist
import numpy as np
import pandas as pd


def require(test, detail):
    if not test:
        raise ValueError(detail)

def first_declaration(scores, rule):
    s = np.asarray(scores, dtype=float)
    if rule["family"] == "ema":
        values = [s[0]]
        beta = rule["beta"]
        for x in s[1:]:
            values.append(beta * values[-1] + (1-beta)*x)
        s = np.asarray(values)
    above = s > rule["c"]
    window = rule.get("k",1)
    if len(s) < window:
        return None
    runs = np.lib.stride_tricks.sliding_window_view(above,window)
    hits = np.flatnonzero(runs.all(axis=1))
    return int(hits[0]+window) if hits.size else None

def classify(scores, oracle, rule):
    tau = first_declaration(scores,rule)
    positive_steps = np.flatnonzero(oracle) + 1
    first = int(positive_steps[0]) if len(positive_steps) else None
    y = bool(oracle[tau-1]) if tau is not None else None
    return dict(tau=tau, Y_tau=y, T_first=first,ever_oracle_success=first is not None,
                false_stop=int(y is False),valid_stop=int(y is True),no_detection=int(y is None),
                outcome="N" if y is None else ("V" if y else "F"),
                valid_delay=tau-first if y else None)

def fpr(scores, truth):
    negatives = ~np.asarray(truth,dtype=bool)
    total = int(negatives.sum())
    fp = int(np.count_nonzero(np.asarray(scores)[negatives] > .6))
    return total,fp,fp/total if total else np.nan

def cp_order(maxima,rank):
    return float(np.sort(maxima)[rank-1])

def intervals(g, draws, split, rid):
    n=len(g)
    def ratio(num,den):
        return np.divide(num,den,out=np.full(len(den),np.nan),where=den>0)
    def bootstrap(metric, series):
        available=series[np.isfinite(series)]
        limits=np.quantile(available,[.025,.975],method="linear") if len(available) else (np.nan,np.nan)
        return dict(metric=metric,method="paired_whole_episode_percentile_bootstrap95",
                    lower95=limits[0],upper95=limits[1],replicates=len(series),
                    valid_replicates=len(available),undefined_replicates=len(series)-len(available),
                    estimate=point[metric],numerator=np.nan,denominator=np.nan)
    rec=[]
    point=dict(N=n,N_oracle_success=int(g.ever_oracle_success.sum()))
    for m,col,conditional in [("false_stop_rate","false_stop",False),("valid_stop_rate","valid_stop",False),
                              ("none_rate","no_detection",False),("valid_detection_rate","valid_stop",True)]:
        x=g[col].to_numpy(dtype=int)
        z=g.ever_oracle_success.to_numpy(dtype=int) if conditional else np.ones(n,int)
        a=int(x.sum()); b=int(z.sum()); point[col]=a
        p=a/b if b else np.nan
        point[m]=p
        q=NormalDist().inv_cdf(.975)
        if b:
            center=(a+q*q/2)/(b+q*q)
            half=q*math.sqrt(a*(1-p)+q*q/4)/(b+q*q)
            lo,hi=max(0.,center-half),min(1.,center+half)
        else:
            lo=hi=np.nan
        rec.append(dict(metric=m,method="Wilson95_episode_proportion",lower95=lo,upper95=hi,
                        numerator=a,denominator=b,estimate=p,replicates=0,valid_replicates=0,undefined_replicates=0))
        rec.append(bootstrap(m,ratio(x[draws].sum(axis=1),z[draws].sum(axis=1))))
    delays=g.valid_delay.to_numpy(dtype=float)
    for name,func in [("median",np.nanmedian),("mean",np.nanmean),("max",np.nanmax)]:
        m=name+"_valid_delay"
        point[m]=float(func(delays)) if np.isfinite(delays).any() else np.nan
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",RuntimeWarning)
            rec.append(bootstrap(m,func(delays[draws],axis=1)))
    if rid=="B0":
        rates=g.frame_FPR.to_numpy()
        false=g.false_stop.to_numpy()
        observed=rates.mean()
        fb=rates[draws].mean(axis=1)
        rb=false[draws].mean(axis=1)
        ratio_draws=np.divide(rb,fb,out=np.full(len(fb),np.nan),where=fb>1e-12)
        for m,p,rep in [("episode_weighted_frame_FPR",observed,fb),
                        ("FERA",false.mean()-observed,rb-fb),
                        ("descriptive_risk_ratio",false.mean()/observed if observed>1e-12 else np.nan,ratio_draws)]:
            point[m]=p;rec.append(bootstrap(m,rep))
        point.update(oracle_reversion_events=int(g.reversions.sum()),
                     oracle_reversion_episodes=int((g.reversions>0).sum()),
                     never_success_false=int(((g.false_stop==1)&g.T_first.isna()).sum()),
                     pre_eventual_false=int(((g.false_stop==1)&(g.tau<g.T_first)).sum()),
                     post_success_reversion_false_stops=int(((g.false_stop==1)&(g.tau>g.T_first)).sum()))
    for row in rec:
        row.update(split=split,rule_id=rid,n_episodes=n)
    point.update(split=split,rule_id=rid)
    return point,rec

