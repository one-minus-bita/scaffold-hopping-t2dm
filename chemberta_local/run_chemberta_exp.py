"""Run on your own computer (needs internet for the one-time model download from huggingface.co).
    pip install torch transformers pandas numpy
    python3 run_chemberta_exp.py
Reads chemberta_input_exp.csv (6,899 molecules; columns id, smiles_iso, smiles_flat, smiles_raw, raw_source, smiles_rand1..3) and writes
exp_chemberta.npz with arrays: ids (molecule ids) and one embedding matrix per notation: emb (isomeric canonical; used for the benchmark),
emb_flat, emb_raw (notation as delivered by ChEMBL / NPASS / COCONUT), emb_rand1..3 (randomised atom order).
Model: DeepChem/ChemBERTa-77M-MTR (ChemBERTa-2); embedding = mean of the last hidden state over non-padding tokens (384 dimensions). Takes about 10-20 minutes on a laptop CPU."""
import numpy as np, pandas as pd, torch
from transformers import AutoTokenizer, AutoModel
df = pd.read_csv("chemberta_input_exp.csv"); name = "DeepChem/ChemBERTa-77M-MTR"
tok = AutoTokenizer.from_pretrained(name); mod = AutoModel.from_pretrained(name).eval()
def embed(smi, bs=32):
    out = []
    with torch.no_grad():
        for i in range(0, len(smi), bs):
            b = tok(smi[i:i + bs], return_tensors="pt", padding=True, truncation=True, max_length=512)
            h = mod(**b).last_hidden_state; m = b["attention_mask"].unsqueeze(-1).float(); out.append(((h * m).sum(1) / m.sum(1)).numpy())
            if (i // bs) % 40 == 0: print(i, "/", len(smi), flush=True)
    return np.vstack(out)
res = {"ids": df.id.values}
for key, col in [("emb", "smiles_iso"), ("emb_flat", "smiles_flat"), ("emb_raw", "smiles_raw"), ("emb_rand1", "smiles_rand1"), ("emb_rand2", "smiles_rand2"), ("emb_rand3", "smiles_rand3")]:
    s = df[col].fillna(df.smiles_iso).tolist(); print(key); res[key] = embed(s)
np.savez_compressed("exp_chemberta.npz", **res); print("saved", {k: v.shape for k, v in res.items()})
