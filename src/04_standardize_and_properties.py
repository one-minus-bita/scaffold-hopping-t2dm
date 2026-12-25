"""Standardise, Murcko scaffold, Ro5 (RDKit), QED, PAINS/Brenk alerts, NP-likeness (if Contrib available)."""
import pandas as pd, sys
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski, QED, RDConfig
from rdkit.Chem.MolStandardize import rdMolStandardize as S
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
src=sys.argv[1] if len(sys.argv)>1 else 'data/processed/master_compounds.csv'
dst=sys.argv[2] if len(sys.argv)>2 else 'data/processed/master_standardized.csv'
m=pd.read_csv(src,dtype=str)
lf=S.LargestFragmentChooser(); un=S.Uncharger(); te=S.TautomerEnumerator()
cat=lambda c:FilterCatalog(FilterCatalogParams(c))
pains=FilterCatalogParams(); pains.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS); pains=FilterCatalog(pains)
brenk=FilterCatalogParams(); brenk.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK); brenk=FilterCatalog(brenk)
try:
    import os; sys.path.append(os.path.join(RDConfig.RDContribDir,'NP_Score')); import npscorer; npm=npscorer.readNPModel()
except Exception as e: npm=None; print('NP_Score unavailable (',e,') -> install Contrib or use COCONUT lookup')
rows=[]
for _,r in m.iterrows():
    d=dict(compound_id=r.compound_id)
    mol=Chem.MolFromSmiles(r.smiles) if isinstance(r.smiles,str) and r.smiles else None
    if mol is None: rows.append(d); continue
    mol=te.Canonicalize(un.uncharge(lf.choose(mol)))
    mw,lp,hbd,hba=Descriptors.MolWt(mol),Crippen.MolLogP(mol),Lipinski.NumHDonors(mol),Lipinski.NumHAcceptors(mol)
    d.update(std_smiles=Chem.MolToSmiles(mol),murcko=MurckoScaffold.MurckoScaffoldSmiles(mol=mol),MW=mw,cLogP=lp,HBD=hbd,HBA=hba,
             RotB=Lipinski.NumRotatableBonds(mol),ro5_viol=int(mw>500)+int(lp>5)+int(hbd>5)+int(hba>10),QED=QED.qed(mol),
             pains=int(pains.HasMatch(mol)),brenk=len(brenk.GetMatches(mol)))
    if npm: d['np_score']=npscorer.scoreMol(mol,npm)
    rows.append(d)
out=m.merge(pd.DataFrame(rows),on='compound_id',how='left'); out.to_csv(dst,index=False); print('wrote',dst,len(out))
