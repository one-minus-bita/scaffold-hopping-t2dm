"""Run LOCALLY (needs internet; PubChem was unreachable from the build sandbox).
Fills the 'smiles' column of data/processed/master_compounds.csv from PubChem CIDs."""
import pandas as pd, requests, io, time
m=pd.read_csv('data/processed/master_compounds.csv',dtype=str)
cids=sorted({c for c in m.pubchem_cid.dropna().str.replace(',','') if c.isdigit()})
out=[]
for i in range(0,len(cids),100):
    chunk=cids[i:i+100]
    r=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/'+','.join(chunk)+'/property/IsomericSMILES/CSV',timeout=60)
    r.raise_for_status(); out.append(pd.read_csv(io.StringIO(r.text),dtype=str)); time.sleep(0.4)
s=pd.concat(out); s.columns=['pubchem_cid','smiles_new'] if s.shape[1]==2 else s.columns
m=m.merge(s[['pubchem_cid','smiles_new']],on='pubchem_cid',how='left'); m['smiles']=m.smiles_new.fillna(m.smiles); m=m.drop(columns='smiles_new')
m.to_csv('data/processed/master_compounds.csv',index=False)
print('SMILES filled:',m.smiles.notna().sum(),'/',len(m),'| missing:',m[m.smiles.isna()].compound_id.tolist()[:30])
# ZINC12-only entries (Z02-Z09 without PubChem CID) must be resolved manually from ZINC/PubChem by name.
