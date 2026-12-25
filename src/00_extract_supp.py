import docx, glob, sys, pandas as pd, os
A=sys.argv[1]; OUT=sys.argv[2]
def tab(pat):
    f=glob.glob(os.path.join(A,pat))[0]
    t=docx.Document(f).tables[0]
    rows=[[c.text.strip() for c in r.cells] for r in t.rows]
    return pd.DataFrame(rows[1:],columns=rows[0])
for name,pat in [('S1_npass','*File_1*'),('S2_zinc','*File_2*'),('S3_drugbank','*File_3*'),('S4_counts','*File_4*'),('S5_ro5_exceptions','*File_5*'),('S6_docking','*File_6*')]:
    d=tab(pat); d.to_csv(f'{OUT}/{name}.csv',index=False); print(name,d.shape)
