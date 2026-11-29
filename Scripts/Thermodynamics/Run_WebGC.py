#!/usr/bin/env python
"""Regenerate ``Biochemistry/Thermodynamics/ModelSEED/ModelSEED_GroupContribution.tsv``
by running MFAToolkit's WebGCM mode directly against the current ModelSEED
compound structures (one SDF molecule per cpd, SMILES preferred).

WebGC is the rebuilt MFAToolkit binary's single/batch group-contribution
endpoint (``mfatoolkit WebGCM in.sdf out.tsv``); the output schema is
``ESTIMATED ENERGY;ESTIMATE UNCERTAINTY;GROUPS;CHARGE FROM GROUPS;CHARGE FROM
INPUT;FORMULA;NOTES``, one row per input molecule, in input order. This script
re-keys rows to ``compound_id`` and writes the table in the committed schema
(``compound_id status dg_kcal_per_mol dgerr_kcal_per_mol charge formula
groups note``) that ``_thermo_helpers.parse_modelseed_gc_table`` reads.

Skips compounds without SMILES, with 'R' in the formula (residues), and with
SMILES longer than --smi-max chars (MFAToolkit's cycle finder hangs on giant
polymers); skipped compounds get a ``no_structure``/``too_large`` status row
so the table keeps one row per compound.

Environment:
  MFATOOLKIT_DIR  MFAToolkit source checkout with bin/mfatoolkit built
                  (default: /scratch/seaver/Claude_Projects/MSD_Structures/MFAToolkit)
  WEBGC_WORKDIR   scratch dir for the SDF and raw output (default: a tmp dir)

Usage:  Run_WebGC.py [--smi-max 500] [--limit N]
"""
import argparse
import csv
import glob
import json
import os
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _thermo_helpers as th                                     # noqa: E402

MFA_DEFAULT = "/scratch/seaver/Claude_Projects/MSD_Structures/MFAToolkit"
SMI_MAX_DEFAULT = 500


def build_sdf(workdir, smi_max):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")

    sdf_path = os.path.join(workdir, "all_compounds.sdf")
    manifest_path = os.path.join(workdir, "all_compounds.ids")
    writer = Chem.SDWriter(sdf_path)
    ids, skipped = [], {"no_smiles": [], "r_group": [], "too_large": [], "bad_smiles": []}
    for path in sorted(glob.glob(th._root("Biochemistry", "compound_*.json"))):
        with open(path) as fh:
            for c in json.load(fh):
                smi = c.get("smiles")
                formula = c.get("formula") or ""
                cid = c.get("id")
                if not smi:
                    skipped["no_smiles"].append(cid)
                    continue
                if "R" in formula:
                    skipped["r_group"].append(cid)
                    continue
                if len(smi) > smi_max:
                    skipped["too_large"].append(cid)
                    continue
                mol = Chem.MolFromSmiles(smi)
                if mol is None:
                    skipped["bad_smiles"].append(cid)
                    continue
                try:
                    mol = Chem.AddHs(mol)
                    AllChem.Compute2DCoords(mol)
                    mol.SetProp("_Name", cid)
                    writer.write(mol)
                except Exception:
                    skipped["bad_smiles"].append(cid)
                    continue
                ids.append(cid)
    writer.close()
    with open(manifest_path, "w") as fh:
        fh.write("\n".join(ids) + "\n")
    return sdf_path, manifest_path, ids, skipped


def run_webgcm(mfa_dir, sdf_path, out_tsv):
    binary = os.path.join(mfa_dir, "bin", "mfatoolkit")
    if not os.path.exists(binary):
        raise SystemExit(f"MFAToolkit binary not found at {binary}; "
                         f"set MFATOOLKIT_DIR or build it in the mfatoolkit env")
    # WebGCM resolves its etc/ databases relative to the binary's dir
    proc = subprocess.run([binary, "WebGCM", os.path.abspath(sdf_path),
                           os.path.abspath(out_tsv)],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"mfatoolkit WebGCM exited {proc.returncode}: "
                         f"{proc.stderr[-500:]}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--smi-max", type=int, default=SMI_MAX_DEFAULT)
    ap.add_argument("--limit", type=int, default=0,
                    help="process only the first N compounds (smoke test)")
    ap.add_argument("--mfa-dir", default=os.environ.get("MFATOOLKIT_DIR", MFA_DEFAULT))
    ap.add_argument("--workdir", default=os.environ.get("WEBGC_WORKDIR"))
    ap.add_argument("--out", default=th.thermo_path("ModelSEED",
                                                   "ModelSEED_GroupContribution.tsv"))
    args = ap.parse_args()

    workdir = args.workdir or tempfile.mkdtemp(prefix="webgc_")
    os.makedirs(workdir, exist_ok=True)
    sdf_path, manifest_path, ids, skipped = build_sdf(workdir, args.smi_max)
    if args.limit:
        ids = ids[:args.limit]
        # truncate the SDF/manifest is overkill for a smoke test; just note it
        print(f"LIMIT set: running WebGCM on full SDF but labeling first {args.limit} only")
    print(f"SDF: {len(ids):,} compounds -> {sdf_path}")
    for k, v in skipped.items():
        print(f"  skipped {k}: {len(v):,}")

    raw_tsv = os.path.join(workdir, "webgcm_raw.tsv")
    run_webgcm(args.mfa_dir, sdf_path, raw_tsv)

    with open(manifest_path) as fh:
        manifest = [l.strip() for l in fh if l.strip()]
    with open(raw_tsv) as fh:
        header = fh.readline().rstrip("\n").split(";")
        rows = [l.rstrip("\n") for l in fh]
    while rows and (rows[-1].startswith("Error reading") or rows[-1] == ""):
        rows.pop()
    if len(rows) != len(manifest):
        print(f"WARN: {len(rows)} output rows vs {len(manifest)} input ids", file=sys.stderr)

    skipped_by_id = {}
    for k, v in skipped.items():
        for cid in v:
            skipped_by_id[cid] = k

    out_path = args.out
    with open(out_path, "w", newline="") as fh:
        fh.write("# source=MFAToolkit WebGCM  input=ModelSEED compound structures "
                 "(compound_*.json SMILES via SDF)  convention=A (H+ = -9.5 kcal/mol, "
                 "H in compound dGf)  units=kcal/mol  regenerated by Run_WebGC.py\n")
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["compound_id", "status", "dg_kcal_per_mol", "dgerr_kcal_per_mol",
                    "charge", "formula", "groups", "note"])
        for cid, row in zip(manifest, rows):
            parts = row.split(";")
            energy = parts[0] if parts else ""
            try:
                float(energy)
                status, dg, dge = "ok", energy, parts[1] if len(parts) > 1 else ""
                groups = parts[2] if len(parts) > 2 else ""
                charge = parts[3] if len(parts) > 3 else ""
                formula = parts[5] if len(parts) > 5 else ""
                note = ";".join(parts[6:]) if len(parts) > 6 else ""
            except ValueError:
                status, dg, dge = "no_groups", "", ""
                groups = parts[2] if len(parts) > 2 else ""
                charge = parts[3] if len(parts) > 3 else ""
                formula = parts[5] if len(parts) > 5 else ""
                note = row
            w.writerow([cid, status, dg, dge, charge, formula, groups, note])
        # compounds skipped at SDF build time still get a row so the table is
        # one-row-per-compound
        for cid, k in skipped_by_id.items():
            if cid in manifest:
                continue
            w.writerow([cid, k, "", "", "", "", "",
                        "excluded before WebGCM (see status)"])
    n_ok = sum(1 for r in rows if r.split(";")[0].replace(".", "", 1).replace("-", "", 1).isdigit())
    print(f"wrote {out_path}: {len(manifest):,} labeled rows ({n_ok:,} with numeric dG)")


if __name__ == "__main__":
    main()
