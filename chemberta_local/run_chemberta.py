"""Run on your own computer (needs internet for the one-time model download from huggingface.co).
    pip install torch transformers pandas numpy
    python3 run_chemberta.py
Reads chemberta_input.csv (columns id, smiles_iso, smiles_flat; ~5,000 molecules; ALL SMILES re-canonicalised with one RDKit pipeline so that no
source-specific SMILES notation, e.g. Kekule vs aromatic, can leak into the embeddings), writes chemberta_embeddings.npz (arrays: ids, emb [isomeric], emb_flat [no stereo]).
Model: DeepChem/ChemBERTa-77M-MTR (ChemBERTa-2); embedding = mean of the last hidden state over non-padding tokens (384 dimensions)."""
import numpy as np, pandas as pd, torch
from transformers import AutoTokenizer, AutoModel
df = pd.read_csv("chemberta_input.csv"); name = "DeepChem/ChemBERTa-77M-MTR"
tok = AutoTokenizer.from_pretrained(name); mod = AutoModel.from_pretrained(name).eval()
def embed(smi, bs=32):
    out = []
    with torch.no_grad():
        for i in range(0, len(smi), bs):
            b = tok(smi[i:i + bs], return_tensors="pt", padding=True, truncation=True, max_length=512)
            h = mod(**b).last_hidden_state; m = b["attention_mask"].unsqueeze(-1).float(); out.append(((h * m).sum(1) / m.sum(1)).numpy())
            if (i // bs) % 20 == 0: print(i, "/", len(smi), flush=True)
    return np.vstack(out)
E = embed(df.smiles_iso.tolist()); F = embed(df.smiles_flat.tolist())
np.savez_compressed("chemberta_embeddings.npz", ids=df.id.values, emb=E, emb_flat=F)
print("saved", E.shape, F.shape, "| any NaN:", bool(np.isnan(E).any() or np.isnan(F).any()))

