#!/usr/bin/env python3
"""Receptor preparation and co-crystal ligand re-docking with the RMSD gate."""
from __future__ import annotations
import csv, json, re, subprocess, sys, time, urllib.parse, urllib.request
from pathlib import Path
from datetime import datetime
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from meeko import MoleculePreparation, PDBQTWriterLegacy
from Bio.PDB import PDBParser, PDBIO, Select

import sys
sys.path.insert(0, "config")
from config import ROOT, FIG_ROOT, VINA_BIN  # noqa: E402
RES = ROOT / "05_results/netpharm_stage4_20261216"
NP = ROOT / "05_results/netpharm"
DOCK = RES / "docking"
VINA = VINA_BIN
SEED = 20261216
EXHAUSTIVENESS = 16
RMSD_GATE = 2.0

TARGETS = [
    {"gene": "PTGS2", "pdb": "5KIR", "chain": "A", "lig": "RCX", "resseq": 601,
     "note": "human COX-2 + rofecoxib; cartilage DEG + PPI hub"},
    {"gene": "PPARG", "pdb": "2PRG", "chain": "A", "lig": "BRL", "resseq": 1,
     "note": "human PPARgamma + rosiglitazone; PPI hub"},
    {"gene": "MAPK14", "pdb": "1KV2", "chain": "A", "lig": "B96", "resseq": 391,
     "note": "human p38alpha + diaryl urea inhibitor; intersection"},
    {"gene": "DPP4", "pdb": "1X70", "chain": "A", "lig": "715", "resseq": 801,
     "note": "human DPP4 + inhibitor; cartilage DEG"},
]

# Preferred TCM compounds with PubChem-resolvable names (intersection-linked)
PREFERRED = [
    ("tcm00192", "quercetin"),
    ("tcm00154", "kaempferol"),
    ("tcm01563", "wogonin"),
    ("tcm02096", "baicalein"),
    ("tcm02676", "naringenin"),
    ("tcm00769", "formononetin"),
    ("tcm00955", "isorhamnetin"),
    ("tcm00252", "stigmasterol"),
    ("tcm00243", "beta-sitosterol"),
    ("tcm00749", "oleanolic acid"),
]

for d in ["pdb", "ligands", "receptors", "redock", "dock", "logs"]:
    (DOCK / d).mkdir(parents=True, exist_ok=True)

log_lines = []
def log(msg: str):
    line = f"{datetime.now().strftime('%Y-%m-%d %H:%M:%S')} | {msg}"
    print(line, flush=True)
    log_lines.append(line)

def fetch(url: str, dest: Path):
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": "koa-dtjb-docking/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        dest.write_bytes(r.read())
    return dest

def download_pdb(pdb_id: str) -> Path:
    dest = DOCK / "pdb" / f"{pdb_id.lower()}.pdb"
    return fetch(f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb", dest)

class LigandSelect(Select):
    def __init__(self, chain, resname, resseq):
        self.chain, self.resname, self.resseq = chain, resname, resseq
    def accept_residue(self, residue):
        het, seq, ic = residue.get_id()
        if not het.strip() or het == "W":
            return 0
        return (residue.get_parent().id == self.chain and residue.get_resname().strip() == self.resname
                and seq == self.resseq)

class ProteinSelect(Select):
    def __init__(self, chain):
        self.chain = chain
    def accept_residue(self, residue):
        het, seq, ic = residue.get_id()
        if residue.get_resname() in ("HOH", "WAT") or het == "W":
            return 0
        if residue.get_parent().id != self.chain:
            return 0
        if het.strip():
            return 0
        return 1

def residue_atoms_coords(structure, chain, resname, resseq):
    coords = []
    for res in structure[0][chain]:
        het, seq, ic = res.get_id()
        if res.get_resname().strip() == resname and seq == resseq:
            for atom in res:
                if atom.element != "H":
                    coords.append(atom.coord.copy())
    return np.array(coords) if coords else None

def box_from_coords(coords, padding=8.0):
    mn = coords.min(axis=0) - padding
    mx = coords.max(axis=0) + padding
    center = (mn + mx) / 2.0
    size = np.maximum(mx - mn, 18.0)
    return center, size

def mol_to_pdbqt(mol, out_pdbqt: Path):
    mol = Chem.AddHs(mol, addCoords=True)
    if mol.GetNumConformers() == 0:
        AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
        try:
            AllChem.MMFFOptimizeMolecule(mol)
        except Exception:
            AllChem.UFFOptimizeMolecule(mol)
    prep = MoleculePreparation()
    setups = prep.prepare(mol)
    setup = setups[0]
    pdbqt_string, is_ok, error_msg = PDBQTWriterLegacy.write_string(setup)
    if not is_ok:
        raise RuntimeError(error_msg)
    out_pdbqt.write_text(pdbqt_string)
    return out_pdbqt

def smiles_to_pdbqt(smiles, out_pdbqt: Path):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise RuntimeError("bad smiles")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3(); params.randomSeed = SEED
    if AllChem.EmbedMolecule(mol, params) != 0:
        AllChem.EmbedMolecule(mol, AllChem.ETKDG())
    try:
        AllChem.MMFFOptimizeMolecule(mol)
    except Exception:
        AllChem.UFFOptimizeMolecule(mol)
    mw = Descriptors.MolWt(Chem.RemoveHs(mol))
    if mw > 800:
        raise RuntimeError(f"MW too large {mw:.1f}")
    mol_to_pdbqt(mol, out_pdbqt)
    return mol, mw

def protein_to_pdbqt(pdb_in, chain, pdbqt_out: Path):
    parser = PDBParser(QUIET=True)
    st = parser.get_structure("r", str(pdb_in))
    io = PDBIO(); io.set_structure(st)
    clean_pdb = pdbqt_out.with_suffix(".clean.pdb")
    io.save(str(clean_pdb), ProteinSelect(chain))
    r = subprocess.run(["obabel", str(clean_pdb), "-O", str(pdbqt_out), "-xr"], capture_output=True, text=True)
    if r.returncode != 0 or pdbqt_out.stat().st_size < 100:
        raise RuntimeError(r.stderr)
    return pdbqt_out

def run_vina(receptor, ligand, out_pdbqt, center, size):
    log_out = out_pdbqt.with_suffix(".vina.log")
    cmd = [VINA, "--receptor", str(receptor), "--ligand", str(ligand), "--out", str(out_pdbqt),
           "--center_x", f"{center[0]:.3f}", "--center_y", f"{center[1]:.3f}", "--center_z", f"{center[2]:.3f}",
           "--size_x", f"{size[0]:.3f}", "--size_y", f"{size[1]:.3f}", "--size_z", f"{size[2]:.3f}",
           "--exhaustiveness", str(EXHAUSTIVENESS), "--seed", str(SEED), "--verbosity", "1"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    log_out.write_text(r.stdout + "\n" + r.stderr)
    if r.returncode != 0:
        raise RuntimeError(r.stderr[-800:])
    best = None
    for line in r.stdout.splitlines():
        if re.match(r"^1\s+", line.strip()):
            best = float(line.split()[1]); break
    return best

def pdbqt_to_mol(pdbqt_path: Path):
    sdf = pdbqt_path.with_suffix(".sdf")
    subprocess.run(["obabel", str(pdbqt_path), "-O", str(sdf)], check=True, capture_output=True)
    mols = [m for m in Chem.SDMolSupplier(str(sdf), removeHs=False) if m is not None]
    return mols[0] if mols else None

def rmsd_sym(mol_ref, mol_pose):
    a = Chem.RemoveHs(mol_ref); b = Chem.RemoveHs(mol_pose)
    try:
        return float(AllChem.GetBestRMS(a, b))
    except Exception:
        if a.GetNumAtoms() != b.GetNumAtoms():
            return float("nan")
        c1 = a.GetConformer().GetPositions(); c2 = b.GetConformer().GetPositions()
        return float(np.sqrt(((c1 - c2) ** 2).sum(axis=1).mean()))

def pubchem_smiles(name: str):
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/" + urllib.parse.quote(name) + "/property/CanonicalSMILES,IsomericSMILES/JSON"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "koa-dtjb/1.0"})
        with urllib.request.urlopen(req, timeout=60) as r:
            props = json.loads(r.read().decode())["PropertyTable"]["Properties"][0]
        return props.get("IsomericSMILES") or props.get("CanonicalSMILES")
    except Exception:
        return None

def compounds_for_gene(gene: str, max_n=6):
    pairs = list(csv.DictReader(open(NP / "TCMSP_12herbs_compound_targets_20261215.csv")))
    comps = {c["MOL_ID"]: c for c in csv.DictReader(open(NP / "TCMSP_12herbs_active_compounds_20261215.csv"))}
    linked_ids = {row["MOL_ID"] for row in pairs if row["Target"].upper() == gene}
    out = []
    for mid, pname in PREFERRED:
        if mid in linked_ids:
            meta = comps.get(mid, {})
            out.append({"MOL_ID": mid, "name": pname, "OB": float(meta.get("OB", "nan")), "DL": float(meta.get("DL", "nan"))})
    # fill with other non-acid small names if needed
    if len(out) < max_n:
        for row in pairs:
            if row["Target"].upper() != gene:
                continue
            mid = row["MOL_ID"]
            if any(x["MOL_ID"] == mid for x in out):
                continue
            name = row["Molecule_name"].split(",")[0].strip()
            if re.search(r"(?i)acid|glycoside|glucoside|saponin", name):
                continue
            if len(name) > 30:
                continue
            meta = comps.get(mid, {})
            out.append({"MOL_ID": mid, "name": name, "OB": float(meta.get("OB", "nan")), "DL": float(meta.get("DL", "nan"))})
            if len(out) >= max_n:
                break
    return out[:max_n]

def write_csv(path: Path, rows):
    if not rows:
        path.write_text(""); return
    keys = []
    for r in rows:
        for k in r:
            if k not in keys: keys.append(k)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)

meta = {
    "vina_version": subprocess.run([VINA, "--version"], capture_output=True, text=True).stdout.strip(),
    "exhaustiveness": EXHAUSTIVENESS, "seed": SEED, "rmsd_gate_angstrom": RMSD_GATE,
    "datetime_Asia_Shanghai": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    "meeko": "0.8.0", "rdkit": Chem.rdBase.rdkitVersion,
    "note": "No MD. Formal docking only after co-crystal redock RMSD<=2A.",
}
(DOCK / "docking_run_meta_20261216.json").write_text(json.dumps(meta, indent=2))
log(f"meta {meta}")

redock_rows, results, smiles_cache = [], [], {}

for t in TARGETS:
    gene, pdb_id, chain, lig, resseq = t["gene"], t["pdb"], t["chain"], t["lig"], t["resseq"]
    log(f"=== {gene} {pdb_id} lig={lig} resseq={resseq} ===")
    try:
        pdb_path = download_pdb(pdb_id)
        st = PDBParser(QUIET=True).get_structure(pdb_id, str(pdb_path))
        coords = residue_atoms_coords(st, chain, lig, resseq)
        if coords is None:
            log(f"FAIL {gene}: ligand atoms not found"); redock_rows.append({**t, "status": "ligand_not_found"}); continue
        center, size = box_from_coords(coords, padding=8.0)
        log(f"box center={center.tolist()} size={size.tolist()}")
        rec_pdbqt = protein_to_pdbqt(pdb_path, chain, DOCK / "receptors" / f"{gene}_{pdb_id}_rec.pdbqt")

        # extract crystal ligand
        lig_pdb = DOCK / "ligands" / f"{gene}_{pdb_id}_{lig}_xtal.pdb"
        io = PDBIO(); io.set_structure(st); io.save(str(lig_pdb), LigandSelect(chain, lig, resseq))
        xtal_sdf = DOCK / "ligands" / f"{gene}_{pdb_id}_{lig}_xtal.sdf"
        subprocess.run(["obabel", str(lig_pdb), "-O", str(xtal_sdf), "-h"], check=True, capture_output=True)
        mol_xtal = Chem.SDMolSupplier(str(xtal_sdf), removeHs=False)[0]
        if mol_xtal is None:
            log(f"FAIL {gene}: ligand parse"); redock_rows.append({**t, "status": "ligand_parse_fail"}); continue
        smi = Chem.MolToSmiles(Chem.RemoveHs(mol_xtal))
        redock_in = DOCK / "ligands" / f"{gene}_{pdb_id}_{lig}_redock_input.pdbqt"
        smiles_to_pdbqt(smi, redock_in)
        out_redock = DOCK / "redock" / f"{gene}_{pdb_id}_{lig}_redock_out.pdbqt"
        aff = run_vina(rec_pdbqt, redock_in, out_redock, center, size)
        pose = pdbqt_to_mol(out_redock)
        rms = rmsd_sym(mol_xtal, pose) if pose is not None else float("nan")
        passed = (rms == rms) and rms <= RMSD_GATE
        log(f"redock affinity={aff} rmsd={rms:.4f} pass={passed}")
        redock_rows.append({**t, "status": "pass" if passed else "rmsd_fail", "rmsd": rms,
                            "affinity_kcal_mol": aff, "co_ligand_smiles": smi,
                            "center_x": center[0], "center_y": center[1], "center_z": center[2],
                            "size_x": size[0], "size_y": size[1], "size_z": size[2]})
        if not passed:
            continue

        comps = compounds_for_gene(gene, max_n=6)
        log(f"{gene} compounds: {[c['MOL_ID']+':'+c['name'] for c in comps]}")
        for c in comps:
            if c["name"] in smiles_cache:
                smi_c = smiles_cache[c["name"]]
            else:
                smi_c = pubchem_smiles(c["name"]); smiles_cache[c["name"]] = smi_c; time.sleep(0.25)
            if not smi_c:
                results.append({**c, "gene": gene, "pdb": pdb_id, "status": "smiles_not_found"}); log(f"  {c['name']}: no SMILES"); continue
            try:
                lig_out = DOCK / "ligands" / f"{c['MOL_ID']}.pdbqt"
                _, mw = smiles_to_pdbqt(smi_c, lig_out)
                dock_out = DOCK / "dock" / f"{gene}_{pdb_id}_{c['MOL_ID']}_out.pdbqt"
                aff_c = run_vina(rec_pdbqt, lig_out, dock_out, center, size)
                results.append({"gene": gene, "pdb": pdb_id, "MOL_ID": c["MOL_ID"], "name": c["name"],
                                "smiles": smi_c, "MW": mw, "OB": c["OB"], "DL": c["DL"],
                                "affinity_kcal_mol": aff_c, "status": "ok",
                                "exhaustiveness": EXHAUSTIVENESS, "seed": SEED,
                                "center_x": center[0], "center_y": center[1], "center_z": center[2],
                                "size_x": size[0], "size_y": size[1], "size_z": size[2],
                                "redock_rmsd": rms, "redock_affinity": aff})
                log(f"  {c['MOL_ID']} {c['name']}: {aff_c}")
            except Exception as e:
                results.append({**c, "gene": gene, "pdb": pdb_id, "status": f"error:{e}", "smiles": smi_c})
                log(f"  {c['MOL_ID']} error: {e}")
    except Exception as e:
        log(f"FAIL {gene}: {e}")
        redock_rows.append({**t, "status": f"error:{e}"})

write_csv(DOCK / "redock_validation_20261216.csv", redock_rows)
write_csv(DOCK / "docking_results_20261216.csv", results)
(DOCK / "logs" / "docking_pipeline_20261216.log").write_text("\n".join(log_lines))
log(f"DONE n_redock={len(redock_rows)} n_dock_rows={len(results)}")
