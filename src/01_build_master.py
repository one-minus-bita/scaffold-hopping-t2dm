"""Merge Sci Rep 2025 supplementary tables (S1-S6) + Tables 2-4 into a tidy benchmark skeleton.
Outputs (data/processed): docking_long.csv, master_compounds.csv ; results/reconciliation.json"""
import pandas as pd, numpy as np, re, json
R='data/raw/'; P='data/processed/'
ab={'MAPK8IP1':'MAPK8'}
def ff(df,cols):
    for c in cols: df[c]=df[c].replace('',pd.NA).ffill()
    return df
# ---- S6 docking (long)
s6=pd.read_csv(R+'S6_docking.csv',dtype=str).fillna('')
s6=ff(s6,['Target no.','Target name'])
s6=s6[s6['Ligand No.']!=''].copy()
s6['target']=s6['Target name'].replace(ab)
s6['name_s6']=s6['Ligand name'].str.split('\n').str[0].str.strip()
s6['affinity']=pd.to_numeric(s6['Binding Affinity'],errors='coerce')
s6['pocket']=s6['Binding Pocket']
s6['dock_status']=np.where(s6.affinity.notna(),'ok',np.where(s6['Binding Affinity']!='',s6['Binding Affinity'],s6['Binding Pocket']))
s6['local_id']=s6['Ligand No.']
# ---- S1 NPASS
s1=pd.read_csv(R+'S1_npass.csv',dtype=str).fillna('')
s1=ff(s1,['Target no.','Target name'])
tmap=dict(zip(s6['Target no.'],s6['target']))
s1['target']=s1['Target no.'].map(tmap)
s1=s1[s1['NP No.']!=''].rename(columns={'NP No.':'compound_id','NPASS NP name':'name','NPASS ID':'npass_id','PubChem ID':'pubchem_cid','Plant scientific name':'plant'})
# ---- S2 ZINC
s2=pd.read_csv(R+'S2_zinc.csv',dtype=str).fillna('')
s2['Target no.']=s2['Target no.'].replace('',pd.NA).ffill()
z=s2[s2['NP No.']!=''].copy()
z['target']=z['Target no.'].map(tmap)
z=z.rename(columns={'NP No.':'compound_id','ZINC NP name':'name','ZINC ID':'zinc_id'})[['target','compound_id','name','zinc_id']]
# ---- S3 DrugBank refs (index within target == D number)
s3=pd.read_csv(R+'S3_drugbank.csv',dtype=str).fillna('')
s3['Target no.']=s3['Target no.'].replace('',pd.NA).ffill(); s3['Target name']=s3['Target name'].replace('',pd.NA).ffill()
s3['target']=s3['Target no.'].map(lambda x: tmap[str(int(float(x)))] if pd.notna(x) else None)
s3['idx']=s3['DRUGBANK drug relations'].str.extract(r'^\s*(\d+)\)')[0].astype(int)
s3['compound_id']=s3['idx'].map(lambda i:f'D{i:02d}')
s3['name']=s3['DRUGBANK drug relations'].str.replace(r'^\s*\d+\)\s*','',regex=True).str.replace(r'\(\s*DB\d+\s*\)','',regex=True).str.strip()
s3['drugbank_id']=s3['DRUGBANK drug relations'].str.extract(r'(DB\d+)')[0]
s3=s3.rename(columns={'PubChem ID':'pubchem_cid','Chemical formula':'formula'})
# ---- map docking rows to global compound ids
norm=lambda s:re.sub(r'[^a-z0-9]','',s.lower())
def gid(r):
    if r.local_id.startswith('C'): return r.local_id
    if r.local_id.startswith('D'): return f'{r.target}:{r.local_id}'   # drug ids are target-specific
    zz=z[(z.target==r.target)&(z.name.map(norm)==norm(r.name_s6))]
    return zz.compound_id.iloc[0] if len(zz) else f'{r.target}:{r.local_id}?'
s6['compound_id']=s6.apply(gid,axis=1)
s6['source']=s6.local_id.str[0].map({'C':'NPASS','D':'DrugBank_reference','Z':'ZINC12'})
# reference pocket per target (drugs only; Z01 Glyburide in ABCC8 behaves as a reference-like ZINC drug)
dock=s6[['target','compound_id','local_id','source','name_s6','affinity','pocket','dock_status']].copy()
dock.to_csv(P+'docking_long.csv',index=False)
# ---- master compound table (unique molecules)
npc=s1.drop_duplicates('compound_id')[['compound_id','name','npass_id','pubchem_cid','plant']].assign(source='NPASS')
zc=z.assign(source='ZINC12')[['compound_id','name','zinc_id','source']]
dr=s3[['target','compound_id','name','drugbank_id','pubchem_cid','formula']].assign(source='DrugBank_reference')
dr['compound_id']=dr.target+':'+dr.compound_id
master=pd.concat([npc,zc,dr.drop(columns='target')],ignore_index=True)
# flags
t2=pd.read_csv(R+'sciRep2025_table2_72pairs.csv',dtype={'compound_id':str})
master['in_table2_72']=master.compound_id.isin(t2.compound_id)
md=pd.read_csv(R+'sciRep2025_table3_4_md.csv',dtype={'complex_no':str})
master['md_complex']=master.compound_id.map(md.groupby('compound_id').complex_no.apply(lambda s:';'.join(s)))
s5=pd.read_csv(R+'S5_ro5_exceptions.csv',dtype=str)
true_ids={'Plantagineoside A':'C11','Digoxin':'C27','Digitoxin':'C87','Taiwaniaflavone':'C320','Selaginellin':'C353','Selaginellin M':'C354','Acarbose':'C459'}
master['ro5_exception_S5']=master.compound_id.isin(true_ids.values())
manual_prov={'C107':'synthetic (AKT inhibitor)','C111':'synthetic (JNK inhibitor SP600125)','C112':'synthetic (p38 inhibitor SB202190)','C456':'synthetic drug (gefitinib)',
 'C74':'synthetic drug (warfarin)','C65':'synthetic drug (ethacrynic acid)','C109':'semisynthetic (rohitukine analogue)','C56':'microbial (Streptomyces), not plant',
 'Z01':'synthetic drug (glyburide)','Z02':'synthetic melatonin analogue','Z04':'synthetic (ZINC; verify)','C54':'environmental PAH (combustion product)'}
master['provenance_flag_manual']=master.compound_id.map(manual_prov)   # my reading from compound identity - verify with NP_Score/COCONUT
master['smiles']=''   # fill with src/02_fetch_smiles.py (needs PubChem access)
master.to_csv(P+'master_compounds.csv',index=False)
# ---- reconciliation checks
rec={}
# (a) S1 vs S6 names / counts
c6=s6[s6.source=='NPASS']
rec['S1_C_rows']=int(len(s1)); rec['S1_unique_C']=int(s1.compound_id.nunique()); rec['S6_C_rows']=int(len(c6)); rec['S6_unique_C']=int(c6.compound_id.nunique())
k1=set(zip(s1.target,s1.compound_id)); k6=set(zip(c6.target,c6.compound_id))
rec['in_S1_not_S6']=sorted(map(str,k1-k6)); rec['in_S6_not_S1']=sorted(map(str,k6-k1))
m=s1.merge(c6,on=['target','compound_id']); 
bad=m[m.apply(lambda r: norm(r['name'])[:8]!=norm(r['name_s6'])[:8],axis=1)]
rec['name_mismatch_S1_S6']=bad[['target','compound_id','name','name_s6']].values.tolist()
# (b) Table 2 vs S6
t2m=t2.merge(dock.rename(columns={'compound_id':'cid_s6'}),left_on=['gene','compound_id'],right_on=['target','cid_s6'],how='left')
rec['table2_pairs']=int(len(t2)); rec['table2_unique_compounds']=int(t2.compound_id.nunique())
rec['table2_unique_NPASS_C']=int(t2[t2.compound_id.str.startswith('C')].compound_id.nunique())
rec['table2_ZINC_entries']=t2[t2.compound_id.str.startswith('Z')][['gene','compound_id','name']].values.tolist()
rec['table2_not_found_in_S6']=t2m[t2m.affinity.isna()][['gene','compound_id','name']].values.tolist()
mm=t2m[t2m.affinity.notna()&((t2m.affinity-t2m.docking_score).abs()>0.05)]
rec['table2_score_ne_S6']=mm[['gene','compound_id','name','docking_score','affinity','pocket']].values.tolist()
t2m['pocket']=t2m['pocket']; t2m.drop(columns=['target','cid_s6','local_id']).to_csv(P+'table2_72pairs_with_S6.csv',index=False)
# (c) Table 3/4 vs S6
m3=md.merge(dock,left_on=['protein','compound_id'],right_on=['target','compound_id'],how='left')
rec['table3_score_ne_S6']=m3[(m3.affinity-m3.docking_table3).abs()>0.05][['complex_no','protein','ligand','docking_table3','affinity']].values.tolist()
rec['md_rmsd_sorted_by_complex']=bool((md.rmsd_A.diff().dropna()>=0).all())
# (d) S5 exceptions
ex=[]
for _,r in s5.iterrows():
    n=r['Natural compound name']; cid=true_ids[n]
    d=dock[(dock.compound_id==cid)]
    ex.append(dict(S5_id=r['No.'],name=n,id_in_S1_S6=cid,S1_name_for_S5_id=s1[s1.compound_id==r['No.']].name.iloc[0],
        docked=d[['target','affinity','pocket']].values.tolist(),in_table2=cid in set(t2.compound_id)))
rec['ro5_exceptions']=ex
# (e) funnel
rec['S4_total_ligands']=529; rec['docking_rows']=int(len(dock)); rec['docking_failed']=dock[dock.dock_status!='ok'][['target','compound_id','name_s6','dock_status']].values.tolist()
json.dump(rec,open('results/reconciliation.json','w'),indent=1,default=str)
print(json.dumps({k:(v if not isinstance(v,list) or len(v)<12 else f'{len(v)} items') for k,v in rec.items()},indent=1,default=str)[:6000])
