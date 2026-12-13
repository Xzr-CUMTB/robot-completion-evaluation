from pathlib import Path
import csv, json
import numpy as np, pandas as pd
from historical_stats import classify,fpr,intervals

def rebuild_tables(P,dest):
    d=pd.read_csv(P/'trajectories.csv.gz',float_precision='round_trip')
    expected=json.loads((P/'reference.json').read_text('utf8'))
    rules=json.loads((P/'rules.json').read_text('utf8'))
    rng=np.random.default_rng(20260914)
    epi=[];points=[];ci=[]
    for split,n in [('DEV24',24),('HOLDOUT23',23)]:
        draws=rng.integers(n,size=(10000,n))
        sets=list(d[d.split==split].groupby('slot',sort=True))
        assert len(sets)==n
        if split=='DEV24':
            max_scores=sorted(q.loc[~q.oracle_success,'success_current'].max() for _,q in sets)
            assert max_scores[22]==rules['HOLDOUT23'][-1]['c']==0.92578125
        for rule in rules[split]:
            rr=[]
            for slot,q in sets:
                assert q.step.tolist()==list(range(1,301)) and q.init_state_index.nunique()==1
                y=q.oracle_success.to_numpy();s=q.success_current.to_numpy()
                a=classify(s,y,rule);nneg,nfp,rate=fpr(s,y)
                a.update(slot=slot,split=split,rule_id=rule['id'],init_state_index=q.init_state_index.iloc[0],
                         frame_FPR=rate,negative_frames=nneg,false_positive_frames_B0=nfp,
                         reversions=int(np.count_nonzero(y[:-1]&~y[1:])))
                rr.append(a)
            epi.extend(rr)
            point,bounds=intervals(pd.DataFrame(rr),draws,split,rule['id'])
            points.append(point);ci.extend(bounds)
    e,p,v=map(pd.DataFrame,[epi,points,ci])
    for label,f,cols in [('EPISODE_RESULTS',e,['split','rule_id','slot']),('POINTS',p,['split','rule_id']),('INTERVALS',v,['split','rule_id','metric','method'])]:
        a=pd.read_csv(P/('INDEPENDENT_'+label+'.csv'),float_precision='round_trip')[f.columns]
        compare=lambda x:x.fillna(value=np.nan).set_index(cols,verify_integrity=True).sort_index().sort_index(axis=1)
        pd.testing.assert_frame_equal(compare(f),compare(a),check_dtype=False,atol=1e-12,rtol=0)
        f.to_csv(dest/(label+'.csv'),index=False)
    def triple(r):return ' / '.join(str(int(x)) for x in [r.false_stop,r.valid_stop,r.no_detection])
    t2=[expected['table2'][0]]+[[row[0]] for row in expected['table2'][1:]]
    for split in rules:
        r=p[(p.split==split)&(p.rule_id=='B0')].iloc[0]
        def ci95(metric,w=False):
            row=v[(v.split==split)&(v.rule_id=='B0')&(v.metric==metric)&v.method.str.startswith('Wilson' if w else 'paired')].iloc[0]
            return f"{100*row.estimate:.2f} [{100*row.lower95:.2f}, {100*row.upper95:.2f}]"
        vals=[r.N,triple(r),ci95('false_stop_rate',True),ci95('episode_weighted_frame_FPR'),ci95('FERA'),
              f'{r.N_oracle_success} / {r.N-r.N_oracle_success}',int(r.oracle_reversion_episodes),int(r.oracle_reversion_events),int(r.pre_eventual_false),int(r.never_success_false),int(r.post_success_reversion_false_stops)]
        for row,x in zip(t2[1:],vals,strict=True):row.append(str(x))
    t3=[expected['table3'][0]]
    for k,rule in enumerate(rules['HOLDOUT23'],1):
        row=p[(p.rule_id==rule['id'])&(p.split=='HOLDOUT23')].iloc[0]
        t3.append([expected['table3'][k][0],triple(row),f'{100*row.valid_detection_rate:.2f}',f'{row.median_valid_delay:.0f} / {row.mean_valid_delay:.2f} / {row.max_valid_delay:.0f}'])
    wide=e[e.split=='HOLDOUT23'].pivot(index='slot',columns='rule_id',values='outcome')
    mat=pd.crosstab(wide.B0,wide.P_k8).reindex(index=list('FVN'),columns=list('FVN'),fill_value=0)
    mat.loc['Total']=mat.sum(axis=0);mat['Total']=mat.sum(axis=1)
    t4=[expected['table4'][0]]+[[expected['table4'][k][0],*map(str,row)] for k,row in enumerate(mat.values,1)]
    for num,table in enumerate([t2,t3,t4],2):
        assert table==expected[f'table{num}'],table
        with (dest/f'Table{num}.csv').open('w',newline='',encoding='utf8') as f:csv.writer(f).writerows(table)
    print('Tables 2-4 reproduced at submitted precision. Checked',len(e),'rule records,',len(v),'interval records.')

def decode(x):
    if not isinstance(x,dict):return x
    if 'df' in x:return pd.DataFrame.from_dict(decode(x['df']),orient='tight')
    if 'series' in x:return decode(x['series']).iloc[:,0].rename(decode(x['name']))
    if 'map' in x:return {decode(k):decode(v) for k,v in x['map']}
    if 'nd' in x:return np.array(decode(x['nd']),dtype=x['type'])
    if 'tuple' in x:return tuple(map(decode,x['tuple']))
    if 'list' in x:return list(map(decode,x['list']))
    if 'float' in x:return float(x['float'])
    raise ValueError('unrecognized serialized type')
