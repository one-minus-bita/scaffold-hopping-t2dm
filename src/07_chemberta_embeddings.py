"""RUN LOCALLY (needs huggingface.co and torch; not reachable from the build sandbox, so this script is UNTESTED).
Mean-pooled ChemBERTa-2 embeddings (DeepChem/ChemBERTa-77M-MTR) for data/processed/features/index.csv -> chemberta.npy"""
import numpy as np, pandas as pd, torch
from transformers import AutoTokenizer, AutoModel
idx = pd.read_csv("data/processed/features/index.csv"); name = "DeepChem/ChemBERTa-77M-MTR"
tok, mod = AutoTokenizer.from_pretrained(name), AutoModel.from_pretrained(name).eval(); out = []
with torch.no_grad():
    for s in idx.std_smiles:
        b = tok(s, return_tensors="pt", truncation=True, max_length=512); h = mod(**b).last_hidden_state
        m = b["attention_mask"].unsqueeze(-1); out.append(((h * m).sum(1) / m.sum(1)).squeeze(0).numpy())
np.save("data/processed/features/chemberta.npy", np.vstack(out)); print("saved", len(out), "embeddings")
