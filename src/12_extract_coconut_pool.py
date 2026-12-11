"""Extract (id, smiles, molecular_weight, np_likeness) from the COCONUT CSV/XLSX download, keep 150-1000 Da -> data/raw/coconut_or_np_pool_full.csv (all rows, no sampling)."""
import sys, csv, openpyxl
src, out = sys.argv[1], sys.argv[2]
wb = openpyxl.load_workbook(src, read_only=True); ws = wb.active
it = ws.iter_rows(values_only=True); hdr = list(next(it)); want = ["identifier", "canonical_smiles", "molecular_weight", "np_likeness"]
ix = [hdr.index(c) for c in want if c in hdr]; names = [hdr[i] for i in ix]; print(names, ix, flush=True)
n = k = 0
with open(out, "w", newline="") as f:
    w = csv.writer(f); w.writerow(names)
    for r in it:
        n += 1; row = [r[i] for i in ix]
        try:
            mw = float(row[names.index("molecular_weight")])
        except (TypeError, ValueError): continue
        if row[1] and 150 <= mw <= 1000: w.writerow(row); k += 1
        if n % 100000 == 0: print(n, k, flush=True)
print("rows read", n, "kept", k)
