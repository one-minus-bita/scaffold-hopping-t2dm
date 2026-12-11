"""Can the 72-pair shortlist (Table 2) be reproduced from Supplementary File 6 by a simple rule?"""
import pandas as pd
d=pd.read_csv('data/processed/docking_long.csv'); t2=pd.read_csv('data/raw/sciRep2025_table2_72pairs.csv')
ok=d[d.dock_status=='ok']
isref=(ok.source=='DrugBank_reference')|((ok.target=='ABCC8')&(ok.compound_id=='Z01'))   # glyburide = approved drug sitting in ZINC list
ref=ok[isref]; cand=ok[~isref]
sel=set(zip(t2.gene,t2.compound_id)); out=[]
for t,g in cand.groupby('target'):
    r=ref[ref.target==t]
    def passes(rule):
        res=set()
        for c,a,p in zip(g.compound_id,g.affinity,g.pocket):
            rr=r if rule=='any_pocket_weakest_ref' else r[r.pocket==p]
            if len(rr)==0: continue
            th=rr.affinity.min() if rule=='same_pocket_strongest_ref' else rr.affinity.max()
            if a<=th: res.add((t,c))
        return res
    n_sel=len([k for k in sel if k[0]==t and k[1]!='Z01' or (k[0]==t and k[0]!='ABCC8' and k[1]=='Z01')])
    row=dict(target=t,docked_candidates=len(g),in_table2=len([k for k in sel if k[0]==t and not(t=='ABCC8' and k[1]=='Z01')]))
    for rule in ['same_pocket_weakest_ref','same_pocket_strongest_ref','any_pocket_weakest_ref']:
        P=passes(rule); row[rule+'_pass']=len(P); row[rule+'_overlap']=len(P&sel)
    out.append(row)
x=pd.DataFrame(out); x.loc['sum']=x.sum(numeric_only=True); x.loc['sum','target']='ALL'
x.to_csv('results/selection_rule_audit.csv',index=False); print(x.to_string(index=False))
# pocket composition: same-pocket vs other-pocket vs reference
rp=ref.groupby('target').pocket.agg(lambda s:','.join(sorted(set(s)))).rename('reference_pockets')
cp=cand.merge(rp,on='target'); cp['same_pocket_as_ref']=[p in rps.split(',') for p,rps in zip(cp.pocket,cp.reference_pockets)]
s=cp.groupby('target').same_pocket_as_ref.agg(['sum','count']); s['frac']=(s['sum']/s['count']).round(2); s=s.join(rp)
s.to_csv('results/same_pocket_fraction.csv'); print(s)
cp.to_csv('data/processed/docking_with_pocket_flag.csv',index=False)
