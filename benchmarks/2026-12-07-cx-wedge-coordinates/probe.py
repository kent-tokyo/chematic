import argparse
import hashlib
import itertools
import json
import sys
import time
from pathlib import Path
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem
import chematic

RDLogger.DisableLog("rdApp.*")
parser = argparse.ArgumentParser(
    description="Probe RDKit-generated CXSMILES coordinates and hand-selected waves"
)
parser.add_argument("--corpus", type=Path, required=True)
parser.add_argument("--triage", type=Path, required=True)
parser.add_argument("--output", type=Path, required=True)
parser.add_argument(
    "--and-group",
    action="store_true",
    help="group configured tetrahedral atoms after wave selection",
)
args = parser.parse_args()
corpus = args.corpus.read_text().splitlines()
raw = json.loads(args.triage.read_text())
if (
    hashlib.sha256(args.corpus.read_bytes()).hexdigest()
    != "f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f"
):
    parser.error("unexpected corpus hash")
if (
    hashlib.sha256(args.triage.read_bytes()).hexdigest()
    != "dbf39f1e4a9e84355b736306d25833c028311c9134500a5787158391cc409229"
):
    parser.error("unexpected triage hash")
if rdBase.rdkitVersion != "2026.09.3":
    parser.error("expected RDKit 2026.09.3")
indices = [r["i"] for r in raw["rows"] if r["result"] == "identity_mismatch"]
rows = []
for idx in indices:
    t = time.monotonic()
    orig = Chem.MolFromSmiles(corpus[idx])
    row = {"i": idx}
    if not orig or orig.GetNumHeavyAtoms() > 45:
        row["status"] = "too_large_or_invalid"
        rows.append(row)
        continue
    base = Chem.MolToSmiles(orig, canonical=False)
    norm = Chem.MolFromSmiles(base)
    unknown = [
        x
        for x in Chem.FindPotentialStereo(norm)
        if x.specified == Chem.StereoSpecified.Unspecified
    ]
    if not unknown or any(x.type != Chem.StereoType.Atom_Tetrahedral for x in unknown):
        row["status"] = "unsupported_unknown_type"
        rows.append(row)
        continue
    m = Chem.AddHs(norm)
    if AllChem.EmbedMolecule(m, randomSeed=42, maxAttempts=100) != 0:
        row["status"] = "embed_failed"
        rows.append(row)
        continue
    m = Chem.RemoveHs(m)
    cx = Chem.MolToCXSmiles(m, canonical=False)
    if cx.split(" |")[0] != base:
        row["status"] = "smiles_order_changed"
        rows.append(row)
        continue
    # CX bond numbers include ring-closure ordering and are not necessarily
    # RDKit's post-parse bond indices. Ask RDKit which pairs are valid, then
    # require the complete marked input to match the source before testing.
    options = []
    for item in unknown:
        center = item.centeredOn
        valid = []
        for bond_idx in range(m.GetNumBonds()):
            candidate = cx[:-1] + f",w:{center}.{bond_idx}|"
            parsed = Chem.MolFromSmiles(candidate)
            if parsed is not None and any(
                x.centeredOn == center
                and x.type == Chem.StereoType.Atom_Tetrahedral
                and x.specified
                in (Chem.StereoSpecified.Unspecified, Chem.StereoSpecified.Unknown)
                for x in Chem.FindPotentialStereo(parsed)
            ):
                valid.append(f"{center}.{bond_idx}")
        options.append(valid)
    if any(not x for x in options):
        row["status"] = "no_available_wave_bond"
        rows.append(row)
        continue
    expected = Chem.MolToSmiles(orig)
    direct = None
    selected = None
    for combination in itertools.islice(itertools.product(*options), 256):
        if len({p.split(".")[1] for p in combination}) != len(combination):
            continue
        marked = cx[:-1] + ",w:" + ",".join(combination) + "|"
        parsed = Chem.MolFromSmiles(marked)
        if parsed and Chem.MolToSmiles(parsed) == expected:
            direct = parsed
            selected = marked
            break
    if direct is None:
        row["status"] = "rdkit_input_not_exact"
        rows.append(row)
        continue
    cx = selected
    if args.and_group:
        centers = [
            atom.GetIdx()
            for atom in direct.GetAtoms()
            if atom.GetChiralTag()
            in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        ]
        if not centers:
            row["status"] = "no_specified_stereo"
            rows.append(row)
            continue
        cx = cx[:-1] + ",&1:" + ",".join(map(str, centers)) + "|"
        direct = Chem.MolFromSmiles(cx)
        if direct is None or len(direct.GetStereoGroups()) != 1:
            row["status"] = "rdkit_group_generation_failed"
            rows.append(row)
            continue
        row["group_size"] = len(centers)
    try:
        out = chematic.normalize_cxsmiles_wavy_checked(cx)
        reread = Chem.MolFromSmiles(out)
        row["status"] = "returned"
        if args.and_group:
            row["group_exact"] = bool(reread) and Chem.MolToCXSmiles(
                reread
            ) == Chem.MolToCXSmiles(direct)
        row["exact"] = bool(reread) and Chem.MolToSmiles(reread) == expected
        row["conformers"] = reread.GetNumConformers() if reread else 0
        matches = (
            reread.GetSubstructMatches(
                direct, uniquify=False, useChirality=True, maxMatches=1000
            )
            if reread
            else ()
        )
        if matches and reread.GetNumConformers():
            row["best_max_coordinate_difference"] = min(
                max(
                    abs(
                        direct.GetConformer().GetAtomPosition(i)[d]
                        - reread.GetConformer().GetAtomPosition(j)[d]
                    )
                    for i, j in enumerate(match)
                    for d in range(3)
                )
                for match in matches
            )
        row["has_wedge"] = "wU:" in cx or "wD:" in cx
    except Exception as e:
        row["status"] = "rejected"
        row["error"] = str(e)
    row["seconds"] = round(time.monotonic() - t, 3)
    rows.append(row)
    print(idx, row, flush=True)
result = {
    "mode": "and_group" if args.and_group else "waves",
    "rdkit": rdBase.rdkitVersion,
    "python": sys.version,
    "corpus_sha256": hashlib.sha256(args.corpus.read_bytes()).hexdigest(),
    "triage_sha256": hashlib.sha256(args.triage.read_bytes()).hexdigest(),
    "extension_sha256": hashlib.sha256(
        Path(chematic.chematic.__file__).read_bytes()
    ).hexdigest(),
    "note": "132 exposed identity failures; RDKit generates coordinates and validates candidate wavy bonds; excludes RDKit inputs not returning exact canonical isomeric smiles; same-reader verification only",
    "rows": rows,
    "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
}
args.output.write_text(json.dumps(result, indent=2) + "\n")
