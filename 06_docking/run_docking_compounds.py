#!/usr/bin/env python3
"""Production docking of formula compounds for targets that passed the re-docking gate."""
from __future__ import annotations
import csv, json, re, subprocess, sys, time, urllib.parse, urllib.request
from pathlib import Path
from datetime import datetime
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from meeko import MoleculePreparation, PDBQTWriterLegacy

import sys
sys.path.insert(0, "config")
from config import ROOT, FIG_ROOT, VINA_BIN  # noqa: E402
RES = ROOT / "05_results/netpharm_stage4_20261216"
NP = ROOT / "05_results/netpharm"
DOCK = RES / "docking"
VINA = VINA_BIN
SEED = 20261216
EXHAUSTIVENESS = 16

PREFERRED = [
    ("tcm00192", "quercetin"),
    ("tcm00154", "kaempferol"),
    ("tcm01563", "wogonin"),
    ("tcm02096", "baicalein"),
    ("tcm02676", "naringenin"),
    ("tcm00769", "formononetin"),
    ("tcm00955", "isorhamnetin"),
]

def log(msg):
    print(f"{datetime.now().strftime('%Y-%m-%d %H:%M:%S')} | {msg}", flush=True)

def pubchem_smiles(name: str):
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/" + urllib.parse.quote(name) + "/property/ConnectivitySMILES,CanonicalSMILES,IsomericSMILES/JSON"
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        props = json.loads(r.read().decode())["PropertyTable"]["Properties"][0]
    return props.get("IsomericSMILES") or props.get("CanonicalSMILES") or props.get("ConnectivitySMILES")

def mol_to_pdbqt(mol, out_pdbqt: Path):
    mol = Chem.AddHs(mol, addCoords=True)
    if mol.GetNumConformers() == 0:
        AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
        try: AllChem.MMFFOptimizeMolecule(mol)
        except Exception: AllChem.UFFOptimizeMolecule(mol)
    prep = MoleculePreparation()
    setup = prep.prepare(mol)[0]
    pdbqt_string, is_ok, error_msg = PDBQTWriterLegacy.write_string(setup)
    if not is_ok: raise RuntimeError(error_msg)
    out_pdbqt.write_text(pdbqt_string)

def smiles_to_pdbqt(smiles, out_pdbqt: Path):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None: raise RuntimeError("bad smiles")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3(); params.randomSeed = SEED
    if AllChem.EmbedMolecule(mol, params) != 0:
        AllChem.EmbedMolecule(mol, AllChem.ETKDG())
    try: AllChem.MMFFOptimizeMolecule(mol)
    except Exception: AllChem.UFFOptimizeMolecule(mol)
    mw = Descriptors.MolWt(Chem.RemoveHs(mol))
    if mw > 800: raise RuntimeError(f"MW {mw}")
    mol_to_pdbqt(mol, out_pdbqt)
    return mw

def run_vina(receptor, ligand, out_pdbqt, center, size):
    log_out = out_pdbqt.with_suffix(".vina.log")
    cmd = [VINA, "--receptor", str(receptor), "--ligand", str(ligand), "--out", str(out_pdbqt),
           "--center_x", f"{center[0]:.3f}", "--center_y", f"{center[1]:.3f}", "--center_z", f"{center[2]:.3f}",
           "--size_x", f"{size[0]:.3f}", "--size_y", f"{size[1]:.3f}", "--size_z", f"{size[2]:.3f}",
           "--exhaustiveness", str(EXHAUSTIVENESS), "--seed", str(SEED), "--verbosity", "1"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    log_out.write_text(r.stdout + "\n" + r.stderr)
    if r.returncode != 0: raise RuntimeError(r.stderr[-500:])
    for line in r.stdout.splitlines():
        if re.match(r"^1\s+", line.strip()):
            return float(line.split()[1])
    return None

# load redock passes
redock = list(csv.DictReader(open(DOCK / "redock_validation_20261216.csv")))
passed = [r for r in redock if r.get("status") == "pass"]
log(f"passed targets: {[r['gene'] for r in passed]}")

pairs = list(csv.DictReader(open(NP / "TCMSP_12herbs_compound_targets_20261215.csv")))
comps_meta = {c["MOL_ID"]: c for c in csv.DictReader(open(NP / "TCMSP_12herbs_active_compounds_20261215.csv"))}

results = []
smiles_cache = {}
for r in passed:
    gene = r["gene"]; pdb_id = r["pdb"]
    center = [float(r["center_x"]), float(r["center_y"]), float(r["center_z"])]
    size = [float(r["size_x"]), float(r["size_y"]), float(r["size_z"])]
    rms = float(r["rmsd"]); raff = float(r["affinity_kcal_mol"])
    rec = DOCK / "receptors" / f"{gene}_{pdb_id}_rec.pdbqt"
    linked = {row["MOL_ID"] for row in pairs if row["Target"].upper() == gene}
    todo = [(mid, name) for mid, name in PREFERRED if mid in linked][:6]
    log(f"=== dock {gene} n={len(todo)} ===")
    for mid, name in todo:
        if name not in smiles_cache:
            try:
                smiles_cache[name] = pubchem_smiles(name); time.sleep(0.2)
            except Exception as e:
                smiles_cache[name] = None; log(f"  smiles fail {name}: {e}")
        smi = smiles_cache[name]
        if not smi:
            results.append({"gene": gene, "pdb": pdb_id, "MOL_ID": mid, "name": name, "status": "smiles_not_found"})
            continue
        try:
            lig = DOCK / "ligands" / f"{mid}.pdbqt"
            mw = smiles_to_pdbqt(smi, lig)
            out = DOCK / "dock" / f"{gene}_{pdb_id}_{mid}_out.pdbqt"
            aff = run_vina(rec, lig, out, center, size)
            meta = comps_meta.get(mid, {})
            results.append({
                "gene": gene, "pdb": pdb_id, "MOL_ID": mid, "name": name, "smiles": smi, "MW": mw,
                "OB": meta.get("OB"), "DL": meta.get("DL"),
                "affinity_kcal_mol": aff, "status": "ok",
                "exhaustiveness": EXHAUSTIVENESS, "seed": SEED,
                "center_x": center[0], "center_y": center[1], "center_z": center[2],
                "size_x": size[0], "size_y": size[1], "size_z": size[2],
                "redock_rmsd": rms, "redock_affinity": raff,
            })
            log(f"  {mid} {name}: {aff}")
        except Exception as e:
            results.append({"gene": gene, "pdb": pdb_id, "MOL_ID": mid, "name": name, "smiles": smi, "status": f"error:{e}"})
            log(f"  {mid} error: {e}")

# write
keys = []
for row in results:
    for k in row:
        if k not in keys: keys.append(k)
with open(DOCK / "docking_results_20261216.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(results)
log(f"DONE n={len(results)} ok={sum(1 for x in results if x.get('status')=='ok')}")
