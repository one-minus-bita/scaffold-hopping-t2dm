"""Pose-based pocket descriptors for the PPARG re-screen.
Reads Vina *_out.pdbqt files (NOT the prepared input ligands), takes MODEL 1,
and reports: affinity, contact residues (heavy atoms <= CUT A from the pose),
Jaccard overlap and centroid distance to each reference-drug pose.
It deliberately assigns NO pocket letter: the A/B rule is fixed separately.
Usage: python src/20_assign_pockets.py --poses DIR --out rescreen/pose_descriptors.csv
"""
import argparse, glob, os, re, sys
import numpy as np, pandas as pd

CUT = 4.5
REC = "rescreen/receptor/3U9Q_chainA.pdbqt"
ANCH = {"pio": "rescreen/anchors/pioglitazone_4829_out.pdbqt",
        "rosi": "rescreen/anchors/rosiglitazone_77999_out.pdbqt",
        "trog": "rescreen/anchors/troglitazone_5591_out.pdbqt"}

def heavy(l): return not l[77:79].strip().startswith("H")

def read_receptor(p):
    names, xyz = [], []
    for l in open(p):
        if l.startswith(("ATOM", "HETATM")) and heavy(l):
            names.append(l[17:20].strip() + str(int(l[22:26])))
            xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return np.array(names), np.array(xyz)

def read_model1(p):
    aff, n_models, atoms, in1 = None, 0, [], False
    for l in open(p):
        if l.startswith("MODEL"):
            n_models += 1; in1 = (n_models == 1)
        elif "VINA RESULT" in l and aff is None:
            aff = float(l.split()[3])
        elif in1 and l.startswith(("ATOM", "HETATM")) and heavy(l):
            atoms.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return aff, n_models, np.array(atoms)

def contacts(rn, rx, lig):
    d = np.linalg.norm(rx[:, None, :] - lig[None, :, :], axis=2).min(1)
    return set(rn[d <= CUT])

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--poses", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rn, rx = read_receptor(REC)
    anc = {}
    for k, p in ANCH.items():
        aff, _, lig = read_model1(p); anc[k] = (contacts(rn, rx, lig), lig.mean(0))
    rows, skipped = [], []
    for p in sorted(glob.glob(os.path.join(a.poses, "*_out.pdbqt"))):
        m = re.search(r"(RS\d{3})", os.path.basename(p)) or re.match(r"(\d+)_", os.path.basename(p))
        aff, nm, lig = read_model1(p)
        if aff is None or len(lig) == 0: skipped.append(p); continue
        c, cen = contacts(rn, rx, lig), lig.mean(0)
        r = {"code": m.group(1) if m else os.path.basename(p), "file": os.path.basename(p),
             "affinity_model1": aff, "n_models": nm, "n_contacts": len(c),
             "cx": round(cen[0], 2), "cy": round(cen[1], 2), "cz": round(cen[2], 2)}
        for k, (ac, acen) in anc.items():
            r[f"jacc_{k}"] = round(len(c & ac) / len(c | ac), 3)
            r[f"dist_{k}"] = round(float(np.linalg.norm(cen - acen)), 2)
        r["contact_residues"] = " ".join(sorted(c))
        rows.append(r)
    pd.DataFrame(rows).to_csv(a.out, index=False)
    print(f"wrote {len(rows)} poses -> {a.out}; skipped (no docked poses): {len(skipped)}")
    if skipped: print("  e.g.", os.path.basename(skipped[0]))

if __name__ == "__main__": main()
