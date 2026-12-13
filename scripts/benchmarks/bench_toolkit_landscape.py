#!/usr/bin/env python3
"""Same-host, same-input timing of common cheminformatics operations across toolkits.

Toolkits: chematic, RDKit, Open Babel (openbabel 3.2.1), Indigo (epam.indigo),
CDK (JPype), FPSim2 and chemfp (similarity only; chemfp under its free base
license, so its lane is the 50,000-row `similarity_50k`). Every toolkit runs in its own process
(``run --toolkit X``) on the same prepared inputs; ``report`` builds the table.

Subcommands
-----------
prepare  Deterministic sample of ChEMBL chemreps (default 1,000,000 rows,
         seed 20261209) -> corpus.smi; 100k-record SDF with RDKit 2D
         coordinates (shared SDF-read input); similarity queries; MCS pairs
         (consecutive ChEMBL rows, usually one series).
run      All operations for one toolkit. Each operation has a row cap and a
         wall-clock budget; when the budget runs out the operation stops and
         reports the rows it finished (``truncated``). Per-row time is over
         the rows actually done, which are a random sample of the corpus.
report   Markdown table + JSON summary.

Timing is single-threaded per operation unless the operation name ends in
``_mt`` (4 threads; RDKit and chematic expose batch APIs for these).
Outputs are not compared bit-for-bit across toolkits: different toolkits
legitimately differ (canonical SMILES spelling, logP models, ECFP hashing).
Each operation records an equivalence class and an output digest plus a few
cross-checkable counts (InChI string, substructure hit counts, MW sum) so
gross disagreements are visible. Nothing here is a release claim on its own;
read the record's README for host and versions.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import math
import heapq
import json
import os
import platform
import random
import resource
import sys
import time
from pathlib import Path

SEED = 20261209
SMARTS = ["c1ccccc1", "[OH]c", "C(=O)N", "[#7;R]", "[CX3](=O)[OX2H1]",
          "[NX3;H2,H1;!$(NC=O)]", "c1ccc2ccccc2c1", "[#6]~[#7]~[#6]=[#8]"]
# operation -> (row cap, equivalence note)
# Batch APIs run on chunks so 1M molecules are never held at once (runner memory).
MT_CHUNK = 100_000

OPS = {
    "parse": (1_000_000, "same-task: SMILES -> molecule (each toolkit's own sanitization)"),
    "canonical_smiles": (1_000_000, "same-task: parse + canonical SMILES (spelling differs)"),
    "inchi": (100_000, "checked: parse + standard InChI (string compared)"),
    "ecfp4": (1_000_000, "same-task: parse + radius-2 2048-bit Morgan/ECFP4 (hashing differs except chematic rdkit_ecfp4 = RDKit)"),
    "descriptors": (1_000_000, "same-task: parse + MW, logP, TPSA (logP models differ)"),
    "substructure": (200_000, "checked: pre-parsed molecules x 8 SMARTS, single query per call (hit counts compared)"),
    "sdf_read": (100_000, "same-task: read V2000 SDF records with 2D coordinates"),
    "sdf_write": (100_000, "same-task: write molecules read from the SDF back to SDF"),
    "standardize": (100_000, "same-task: largest fragment + neutralize, canonical SMILES out (chematic; RDKit LargestFragmentChooser + Uncharger)"),
    "tautomer_standardize": (20_000, "same-task: chematic default standardize vs RDKit Cleanup + Uncharge + TautomerEnumerator.Canonicalize"),
    "mcs": (200, "same-task: MCS of consecutive ChEMBL pairs, 10 s timeout"),
    "mcs_aligned": (200, "checked: same 200 pairs with RDKit FindMCS defaults on both sides (element compare, "
                         "bond-order compare, bonds-first objective, 10 s timeout); completion status and MCS "
                         "atom/bond counts compared per pair"),
    "similarity": (100, "checked: 100 queries, Tanimoto >= 0.7, Morgan r2 2048 over the corpus (hit counts compared)"),
    "similarity_50k": (100, "checked: 100 queries, Tanimoto >= 0.7, Morgan r2 2048 over the first 50,000 corpus rows (chemfp's free base-license limit); hit counts compared"),
    "embed_mmff": (500, "not-equivalent: add H + 3D embed (seed 42) + MMFF94 optimize; chematic rdkit_embed/rdkit_mmff_optimize, RDKit ETKDGv3 + MMFFOptimizeMolecule, Open Babel make3D (no quality check)"),
    "ecfp4_mt": (1_000_000, "same-task: parse + ECFP4 with 4 threads (batch APIs)"),
    "substructure_mt": (1_000_000, "checked: 8 SMARTS over the corpus with 4 threads (library/batch APIs)"),
}


def sha(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def peak_rss_mb(value, system):
    """Convert getrusage's bytes on macOS and KiB on Linux to MiB."""
    return value // (1024 * 1024) if system == 'darwin' else value // 1024


# ---------------------------------------------------------------------------
# prepare
# ---------------------------------------------------------------------------

def prepare(a):
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if a.chemreps.endswith(".gz") else open
    rows = []
    with opener(a.chemreps, "rt", encoding="utf-8") as f:
        header = f.readline().rstrip("\n").split("\t")
        ci, si = header.index("chembl_id"), header.index("canonical_smiles")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) > si and p[si]:
                rows.append((p[ci], p[si]))
    pairs_src = rows[: 2 * 10_000]
    rng = random.Random(SEED)
    sample = rng.sample(rows, min(a.n, len(rows)))
    (out / "corpus.smi").write_text("".join(f"{s} {c}\n" for c, s in sample))
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdDepictor
    RDLogger.DisableLog("rdApp.*")
    w = Chem.SDWriter(str(out / "records.sdf"))
    written = 0
    for c, s in sample:
        if written >= OPS["sdf_read"][0]:
            break
        m = Chem.MolFromSmiles(s)
        if m is None:
            continue
        rdDepictor.Compute2DCoords(m)
        m.SetProp("_Name", c)
        w.write(m)
        written += 1
    w.close()
    queries = [s for _, s in rng.sample(sample, OPS["similarity"][0])]
    pairs = [[pairs_src[2 * i][1], pairs_src[2 * i + 1][1]] for i in range(OPS["mcs"][0])]
    (out / "inputs.json").write_text(json.dumps({"queries": queries, "mcs_pairs": pairs}))
    meta = {"rows_in_source": len(rows), "corpus_rows": len(sample), "sdf_records": written,
            "seed": SEED, "corpus_sha256": hashlib.sha256((out / "corpus.smi").read_bytes()).hexdigest(),
            "sdf_sha256": hashlib.sha256((out / "records.sdf").read_bytes()).hexdigest()}
    (out / "prepare.json").write_text(json.dumps(meta, indent=1))
    print(json.dumps(meta))


# ---------------------------------------------------------------------------
# toolkit adapters: each returns a dict of callables; missing ops are skipped
# ---------------------------------------------------------------------------

def adapter_chematic():
    import chematic
    from importlib.metadata import version

    def parse(s):
        try:
            return chematic.from_smiles(s)
        except Exception:
            return None

    def sdf_read(path):
        return [r for r in chematic.iter_sdf(path)]

    def sdf_mols(path):
        # Molecule + name + 2D coordinates, so writing keeps the input layout
        # (as RDKit/Open Babel/Indigo/CDK molecules read from SDF do).
        out = []
        for block in open(path).read().split("$$$$\n"):
            if block.strip():
                try:
                    out.append(chematic.from_mol_block_with_coords(block))
                except Exception:
                    pass
        return out

    def sdf_write(mols, path):
        with open(path, "w") as f:
            for m, name, coords in mols:
                f.write(m.to_mol_block_2d(coords, name=name))
                f.write("$$$$\n")

    def similarity_build(db):
        return chematic.PreparedFingerprintIndex.from_smiles(db, fp="rdkit_ecfp4", population_sorted=True)

    def similarity_search(index, q, thr):
        return len(index.search_threshold(q, thr, k=len(index)))

    def ecfp4_mt(smis):
        n = 0
        for i in range(0, len(smis), MT_CHUNK):
            batch = chematic.MoleculeBatch.from_smiles(smis[i:i + MT_CHUNK])
            n += len(batch.rdkit_ecfp_config(2, 2048))
        return n

    def substructure_mt(smis, patterns):
        parsed = chematic.bulk.parse(smis)
        keep = [i for i, m in enumerate(parsed) if m is not None]
        mols = [parsed[i] for i in keep]
        return [[keep[j] for j in chematic.bulk.substructure_match(p, mols)] for p in patterns]

    def mcs(m1, m2):
        r = chematic.find_mcs([m1, m2], timeout_ms=10_000)
        return None if r is None else r.atom_count

    def mcs_aligned(m1, m2, max_search_nodes=None):
        # RDKit FindMCS defaults: CompareElements, CompareOrder, bonds-first objective.
        smarts, timed_out = chematic.find_mcs_smarts_checked(
            [m1, m2], timeout_ms=10_000, bond_compare="order", bond_count_first=True,
            max_search_nodes=max_search_nodes)
        return smarts, not timed_out

    def embed_mmff(m):
        mh = m.add_hydrogens()
        xyz = mh.rdkit_embed(random_seed=42)
        if not xyz:
            return None
        try:
            mh.rdkit_mmff_optimize(xyz)
        except ValueError:
            # No MMFF94 parameters (e.g. As, Zn): RDKit's MMFFOptimizeMolecule
            # returns -1 for these and keeps the embedded coordinates.
            pass
        return 1.0

    return {
        "version": version("chematic"),
        "embed_mmff": embed_mmff,
        "parse": parse,
        "canonical_smiles": lambda m: m.smiles,
        "inchi": lambda m: m.inchi,
        "ecfp4": lambda m: m.rdkit_ecfp4(),
        "descriptors": lambda m: (m.rdkit_mw, m.logp, m.tpsa),
        "smarts": chematic.compile_smarts,
        "match": lambda m, q: q.matches(m),
        "sdf_read": sdf_read,
        "sdf_mols": sdf_mols,
        "sdf_write": sdf_write,
        "standardize": lambda m: m.largest_fragment().neutralize().smiles,
        "tautomer_standardize": lambda m: m.standardize().smiles,
        "mcs": mcs,
        "mcs_aligned": mcs_aligned,
        "similarity_build": similarity_build,
        "similarity_search": similarity_search,
        "ecfp4_mt": ecfp4_mt,
        "substructure_mt": substructure_mt,
    }


def adapter_rdkit():
    import rdkit
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import Crippen, Descriptors, rdFMCS, rdMolDescriptors
    from rdkit.Chem import rdFingerprintGenerator as rfg
    from rdkit.Chem import rdSubstructLibrary
    from rdkit.Chem.MolStandardize import rdMolStandardize
    RDLogger.DisableLog("rdApp.*")
    gen = rfg.GetMorganGenerator(radius=2, fpSize=2048)

    def sdf_write(mols, path):
        w = Chem.SDWriter(path)
        for m in mols:
            w.write(m)
        w.close()

    chooser = rdMolStandardize.LargestFragmentChooser()
    uncharger = rdMolStandardize.Uncharger()
    enumerator = rdMolStandardize.TautomerEnumerator()

    def standardize(m):
        return Chem.MolToSmiles(uncharger.uncharge(chooser.choose(m)))

    def tautomer_standardize(m):
        return Chem.MolToSmiles(enumerator.Canonicalize(uncharger.uncharge(rdMolStandardize.Cleanup(m))))

    def mcs(m1, m2):
        return rdFMCS.FindMCS([m1, m2], timeout=10).numAtoms

    def similarity_build(db):
        fps = []
        for s in db:
            m = Chem.MolFromSmiles(s)
            if m is not None:
                fps.append(gen.GetFingerprint(m))
        return fps

    def similarity_search(fps, q, thr):
        qfp = gen.GetFingerprint(Chem.MolFromSmiles(q))
        return sum(1 for x in DataStructs.BulkTanimotoSimilarity(qfp, fps) if x >= thr)

    def ecfp4_mt(smis):
        n = 0
        for i in range(0, len(smis), MT_CHUNK):
            mols = [m for m in (Chem.MolFromSmiles(s) for s in smis[i:i + MT_CHUNK]) if m is not None]
            n += len(gen.GetFingerprints(mols, numThreads=4))
        return n

    def substructure_mt(smis, patterns):
        holder = rdSubstructLibrary.CachedTrustedSmilesMolHolder()
        lib = rdSubstructLibrary.SubstructLibrary(holder)
        keep = []
        for i, s in enumerate(smis):
            m = Chem.MolFromSmiles(s)
            if m is not None:
                lib.AddMol(m)
                keep.append(i)
        return [sorted(keep[j] for j in lib.GetMatches(Chem.MolFromSmarts(p), numThreads=4,
                                                         maxResults=10**9))
                for p in patterns]

    def mcs_aligned(m1, m2):
        r = rdFMCS.FindMCS([m1, m2], maximizeBonds=True, timeout=10)
        return (r.smartsString or None), not r.canceled

    from rdkit.Chem import AllChem

    def embed_mmff(m):
        mh = Chem.AddHs(m)
        if AllChem.EmbedMolecule(mh, randomSeed=42) != 0:
            return None
        AllChem.MMFFOptimizeMolecule(mh)
        return 1.0

    return {
        "version": rdkit.__version__,
        "embed_mmff": embed_mmff,
        "parse": Chem.MolFromSmiles,
        "canonical_smiles": Chem.MolToSmiles,
        "inchi": Chem.MolToInchi,
        "ecfp4": gen.GetFingerprint,
        "descriptors": lambda m: (Descriptors.MolWt(m), Crippen.MolLogP(m), rdMolDescriptors.CalcTPSA(m)),
        "smarts": Chem.MolFromSmarts,
        "match": lambda m, q: m.HasSubstructMatch(q),
        "sdf_read": lambda path: [m for m in Chem.SDMolSupplier(path)],
        "sdf_mols": lambda path: [m for m in Chem.SDMolSupplier(path) if m is not None],
        "sdf_write": sdf_write,
        "standardize": standardize,
        "tautomer_standardize": tautomer_standardize,
        "mcs": mcs,
        "mcs_aligned": mcs_aligned,
        "similarity_build": similarity_build,
        "similarity_search": similarity_search,
        "ecfp4_mt": ecfp4_mt,
        "substructure_mt": substructure_mt,
    }


def adapter_openbabel():
    from openbabel import openbabel as ob
    from openbabel import pybel
    ob.obErrorLog.SetOutputLevel(0)
    logp = ob.OBDescriptor.FindType("logP")
    tpsa = ob.OBDescriptor.FindType("TPSA")

    def parse(s):
        try:
            return pybel.readstring("smi", s)
        except Exception:
            return None

    def smarts(p):
        q = ob.OBSmartsPattern()
        q.Init(p)
        return q

    def sdf_write(mols, path):
        out = pybel.Outputfile("sdf", path, overwrite=True)
        for m in mols:
            out.write(m)
        out.close()

    def embed_mmff(m):
        m.make3D(forcefield="mmff94", steps=200)
        return 1.0

    return {
        "version": ob.OBReleaseVersion(),
        "embed_mmff": embed_mmff,
        "parse": parse,
        "canonical_smiles": lambda m: m.write("can").split("\t")[0].strip(),
        "inchi": lambda m: m.write("inchi").strip(),
        "ecfp4": lambda m: m.calcfp("ecfp4").bits,
        "descriptors": lambda m: (m.molwt, logp.Predict(m.OBMol), tpsa.Predict(m.OBMol)),
        "smarts": smarts,
        "match": lambda m, q: q.Match(m.OBMol),
        "sdf_read": lambda path: [m for m in pybel.readfile("sdf", path)],
        "sdf_mols": lambda path: [m for m in pybel.readfile("sdf", path)],
        "sdf_write": sdf_write,
    }


def adapter_indigo():
    from indigo import Indigo
    from indigo.inchi import IndigoInchi
    indigo = Indigo()
    indigo.setOption("ignore-stereochemistry-errors", True)
    inchi = IndigoInchi(indigo)

    def parse(s):
        try:
            return indigo.loadMolecule(s)
        except Exception:
            return None

    def match(m, q):
        return indigo.substructureMatcher(m).match(q) is not None

    def sdf_write(mols, path):
        w = indigo.writeFile(path)
        for m in mols:
            w.sdfAppend(m)
        w.close()

    return {
        "version": indigo.version(),
        "parse": parse,
        "canonical_smiles": lambda m: m.canonicalSmiles(),
        "inchi": inchi.getInchi,
        "descriptors": lambda m: (m.molecularWeight(), m.logP(), m.tpsa()),
        "smarts": indigo.loadSmarts,
        "match": match,
        "sdf_read": lambda path: [m.clone() for m in indigo.iterateSDFile(path)],
        "sdf_mols": lambda path: [m.clone() for m in indigo.iterateSDFile(path)],
        "sdf_write": sdf_write,
    }


def adapter_cdk():
    import jpype
    import jpype.imports  # noqa: F401
    jar = os.environ.get("CDK_JAR", "cdk.jar")
    jpype.startJVM("-Xmx8g", classpath=[jar], convertStrings=True)
    from java.io import FileReader, FileWriter
    from org.openscience.cdk.fingerprint import CircularFingerprinter
    from org.openscience.cdk.inchi import InChIGeneratorFactory
    from org.openscience.cdk.io import SDFWriter
    from org.openscience.cdk.io.iterator import IteratingSDFReader
    from org.openscience.cdk.qsar.descriptors.molecular import TPSADescriptor, XLogPDescriptor
    from org.openscience.cdk.silent import SilentChemObjectBuilder
    from org.openscience.cdk.smarts import SmartsPattern
    from org.openscience.cdk.smiles import SmiFlavor, SmilesGenerator, SmilesParser
    from org.openscience.cdk.tools.manipulator import AtomContainerManipulator
    builder = SilentChemObjectBuilder.getInstance()
    sp = SmilesParser(builder)
    sg = SmilesGenerator(SmiFlavor.Absolute)
    fpr = CircularFingerprinter(CircularFingerprinter.CLASS_ECFP4, 2048)
    tpsa, xlogp = TPSADescriptor(), XLogPDescriptor()
    inchi_factory = InChIGeneratorFactory.getInstance()

    def parse(s):
        try:
            return sp.parseSmiles(s)
        except Exception:
            return None

    def read_sdf(path):
        r = IteratingSDFReader(FileReader(path), builder)
        r.setSkip(True)  # skip records CDK cannot read (e.g. V3000 dative bonds)
        out = []
        while r.hasNext():
            out.append(r.next())
        r.close()
        return out

    def sdf_write(mols, path):
        w = SDFWriter(FileWriter(path))
        for m in mols:
            w.write(m)
        w.close()

    def match(m, q):
        return q.matches(m)

    return {
        "version": str(jpype.JClass("org.openscience.cdk.CDK").getVersion()),
        "parse": parse,
        "canonical_smiles": sg.create,
        "inchi": lambda m: inchi_factory.getInChIGenerator(m).getInchi(),
        "ecfp4": fpr.getBitFingerprint,
        "descriptors": lambda m: (AtomContainerManipulator.getMass(m, AtomContainerManipulator.MolWeight),
                                  xlogp.calculate(m).getValue().doubleValue(),
                                  tpsa.calculate(m).getValue().doubleValue()),
        "smarts": SmartsPattern.create,
        "match": match,
        "sdf_read": read_sdf,
        "sdf_mols": read_sdf,
        "sdf_write": sdf_write,
    }


def adapter_fpsim2():
    import FPSim2
    import tempfile
    from FPSim2 import FPSim2Engine
    from FPSim2.io import create_db_file

    def similarity_build(db):
        h5 = os.path.join(tempfile.mkdtemp(), "db.h5")
        create_db_file(((s, i + 1) for i, s in enumerate(db)), h5, "smiles", "Morgan",
                       {"radius": 2, "fpSize": 2048})
        return FPSim2Engine(h5)

    def similarity_search(engine, q, thr):
        return len(engine.similarity(q, thr, n_workers=1))

    return {"version": FPSim2.__version__, "similarity_build": similarity_build,
            "similarity_search": similarity_search}


def adapter_chemfp():
    import chemfp
    import chemfp.search
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import rdFingerprintGenerator as rfg
    RDLogger.DisableLog("rdApp.*")
    gen = rfg.GetMorganGenerator(radius=2, fpSize=2048)

    def fp_bytes(smi):
        m = Chem.MolFromSmiles(smi)
        return None if m is None else bytes.fromhex(DataStructs.BitVectToFPSText(gen.GetFingerprint(m)))

    def similarity_build(db):
        pairs = [(str(i), b) for i, b in enumerate(fp_bytes(s) for s in db) if b is not None]
        return chemfp.load_fingerprints(pairs, chemfp.Metadata(num_bits=2048), reorder=True)

    def similarity_search(arena, q, thr):
        return len(chemfp.search.threshold_tanimoto_search_fp(fp_bytes(q), arena, threshold=thr))

    return {"version": chemfp.__version__, "similarity_50k_build": similarity_build,
            "similarity_search": similarity_search}


ADAPTERS = {"chematic": adapter_chematic, "rdkit": adapter_rdkit, "openbabel": adapter_openbabel,
            "indigo": adapter_indigo, "cdk": adapter_cdk, "fpsim2": adapter_fpsim2,
            "chemfp": adapter_chemfp}


# ---------------------------------------------------------------------------
# run
# ---------------------------------------------------------------------------

def timed_rows(items, fn, budget, digest_of=None):
    """Apply fn to each item until the budget runs out. Returns stats."""
    h = hashlib.sha256()
    done = fails = 0
    extra = 0.0
    durations = []
    slow = []  # min-heap of the 5 slowest rows: (seconds, index)
    t0 = time.perf_counter()
    for x in items:
        ts = time.perf_counter()
        try:
            r = fn(x)
        except Exception:
            r = None
        el = time.perf_counter() - ts
        durations.append(el)
        if len(slow) < 5:
            heapq.heappush(slow, (el, done))
        elif el > slow[0][0]:
            heapq.heapreplace(slow, (el, done))
        done += 1
        if r is None:
            fails += 1
        elif digest_of is not None:
            v = digest_of(r)
            if isinstance(v, float):
                extra += v
            else:
                h.update(str(v).encode())
                h.update(b"\n")
        if done % 1000 == 0 and time.perf_counter() - t0 > budget:
            break
    dt = time.perf_counter() - t0
    # Nearest-rank quantiles cover every attempted row, including failures.
    # Sorting runs after the throughput timer stops.
    durations.sort()
    latency_us = {
        name: durations[math.ceil(fraction * done) - 1] * 1e6
        for name, fraction in (("p50", .5), ("p95", .95), ("p99", .99),
                               ("p99.9", .999), ("max", 1))
    } if durations else {}
    return {"rows": done, "failures": fails, "seconds": dt, "us_per_row": dt / max(done, 1) * 1e6,
            "row_latency_us": latency_us,
            "truncated": done < len(items), "digest": h.hexdigest()[:16], "sum": extra,
            "slowest": [{"row": i, "seconds": round(s, 4),
                         "input": items[i][:120] if isinstance(items[i], str) else None}
                        for s, i in sorted(slow, reverse=True)]}


def run(a):
    out = Path(a.out)
    if a.cap:
        for op, (cap, note) in list(OPS.items()):
            OPS[op] = (min(cap, a.cap), note)
    tk = ADAPTERS[a.toolkit]()
    smis = [l.split()[0] for l in (out / "corpus.smi").read_text().splitlines() if l.strip()]
    inputs = json.loads((out / "inputs.json").read_text())
    results = {"toolkit": a.toolkit, "version": tk["version"], "python": sys.version.split()[0],
               "platform": platform.platform(), "cpu_count": os.cpu_count(),
               "budget_s": a.budget, "ops": {}}
    only = set(a.only.split(",")) if a.only else None
    rec = results["ops"]

    def want(op, *keys):
        return (only is None or op in only) and all(k in tk for k in keys)

    def save():
        (out / f"result-{a.toolkit}.json").write_text(json.dumps(results, indent=1))

    def log(op):
        r = rec[op]
        r["max_rss_mb"] = peak_rss_mb(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, sys.platform)
        print(f"{a.toolkit:9s} {op:18s} rows={r.get('rows')} {r.get('us_per_row', 0):10.2f} us/row "
              f"fail={r.get('failures')} trunc={r.get('truncated')} rss={r['max_rss_mb']}MB", flush=True)
        for s in r.get("slowest", [])[:3]:
            print(f"    slow row {s['row']}: {s['seconds']:.3f} s  {s['input']}", flush=True)
        save()

    parse = tk.get("parse")
    if want("parse", "parse"):
        rec["parse"] = timed_rows(smis[: OPS["parse"][0]], parse, a.budget)
        log("parse")
    for op, key, dig in [("canonical_smiles", "canonical_smiles", lambda s: s),
                         ("inchi", "inchi", lambda s: s),
                         ("ecfp4", "ecfp4", lambda fp: 1),
                         ("descriptors", "descriptors", lambda d: float(d[0]))]:
        if want(op, "parse", key):
            f = tk[key]

            def fn(s, f=f):
                m = parse(s)
                return None if m is None else f(m)
            rec[op] = timed_rows(smis[: OPS[op][0]], fn, a.budget, dig)
            if op == "inchi":
                rec[op]["inchi_sha256"] = rec[op].pop("digest")
            log(op)
    if want("substructure", "parse", "smarts", "match"):
        mols = [m for m in (parse(s) for s in smis[: OPS["substructure"][0]]) if m is not None]
        qs = [tk["smarts"](p) for p in SMARTS]
        hits = []
        t0 = time.perf_counter()
        for q in qs:
            hits.append(sum(1 for m in mols if tk["match"](m, q)))
        dt = time.perf_counter() - t0
        n = len(mols) * len(qs)
        rec["substructure"] = {"rows": n, "molecules": len(mols), "seconds": dt,
                               "us_per_row": dt / max(n, 1) * 1e6, "hits": hits, "truncated": False}
        del mols
        log("substructure")
    sdf = str(out / "records.sdf")
    if want("sdf_read", "sdf_read"):
        t0 = time.perf_counter()
        recs = tk["sdf_read"](sdf)
        dt = time.perf_counter() - t0
        rec["sdf_read"] = {"rows": len(recs), "failures": sum(1 for r in recs if r is None),
                           "seconds": dt, "us_per_row": dt / max(len(recs), 1) * 1e6, "truncated": False}
        del recs
        log("sdf_read")
    if want("sdf_write", "sdf_mols", "sdf_write"):
        mols = tk["sdf_mols"](sdf)
        path = str(out / f"tmp-{a.toolkit}.sdf")
        t0 = time.perf_counter()
        tk["sdf_write"](mols, path)
        dt = time.perf_counter() - t0
        rec["sdf_write"] = {"rows": len(mols), "seconds": dt, "us_per_row": dt / max(len(mols), 1) * 1e6,
                            "bytes": os.path.getsize(path), "truncated": False}
        os.remove(path)
        del mols
        log("sdf_write")
    for op in ("standardize", "tautomer_standardize"):
        if want(op, "parse", op):
            def fn(s, f=tk[op]):
                m = parse(s)
                return None if m is None else f(m)
            rec[op] = timed_rows(smis[: OPS[op][0]], fn, a.budget, lambda s: s)
            log(op)
    if want("mcs", "parse", "mcs"):
        pairs = [(parse(x), parse(y)) for x, y in inputs["mcs_pairs"][: OPS["mcs"][0]]]
        sizes = []
        t0 = time.perf_counter()
        for m1, m2 in pairs:
            try:
                sizes.append(tk["mcs"](m1, m2))
            except Exception:
                sizes.append(None)
        dt = time.perf_counter() - t0
        times_ok = [s for s in sizes if s is not None]
        rec["mcs"] = {"rows": len(pairs), "seconds": dt, "us_per_row": dt / max(len(pairs), 1) * 1e6,
                      "failures": len(pairs) - len(times_ok), "atoms_sum": sum(times_ok),
                      "sizes_sha": sha(json.dumps(sizes))[:16], "truncated": len(pairs) < len(inputs['mcs_pairs'])}
        log("mcs")
    if want("mcs_aligned", "parse", "mcs_aligned"):
        original_pairs = inputs["mcs_pairs"][: OPS["mcs_aligned"][0]]
        pairs = [(parse(x), parse(y)) for x, y in original_pairs]
        rows = []
        t_all = time.perf_counter()
        for (m1, m2), source_pair in zip(pairs, original_pairs):
            t0 = time.perf_counter()
            try:
                if a.toolkit == 'chematic':
                    smarts, completed = tk["mcs_aligned"](m1, m2, a.mcs_max_nodes)
                else:
                    smarts, completed = tk["mcs_aligned"](m1, m2)
                err = None
                category = code = message = None
            except Exception as e:
                smarts, completed, err = None, False, type(e).__name__
                category, code, message = getattr(e, 'category', None), getattr(e, 'code', None), str(e)
            rows.append({"smarts": smarts, "completed": completed, "error": err,
                         "error_category": category, "error_code": code,
                         "error_message": message, "inputs": source_pair,
                         "seconds": round(time.perf_counter() - t0, 5)})
        dt = time.perf_counter() - t_all
        for i, r in enumerate(rows):
            # A pair that ends early without completing (not at the timeout)
            # is worth a look: print it so the log alone reproduces it.
            if not r["completed"] and r["seconds"] < 9.0:
                print(f"mcs_aligned early stop: pair {i} {r['seconds']:.2f} s error={r['error']} "
                      f"smiles={inputs['mcs_pairs'][i][0]} . {inputs['mcs_pairs'][i][1]}", flush=True)
        rec["mcs_aligned"] = {"rows": len(pairs), "seconds": dt, "us_per_row": dt / max(len(pairs), 1) * 1e6,
                              "completed": sum(r["completed"] for r in rows), "pairs": rows,
                              "max_search_nodes": a.mcs_max_nodes,
                              "truncated": len(pairs) < len(inputs['mcs_pairs'])}
        log("mcs_aligned")
    if want("similarity", "similarity_build", "similarity_search"):
        t0 = time.perf_counter()
        index = tk["similarity_build"](smis)
        build = time.perf_counter() - t0
        hits = []
        t0 = time.perf_counter()
        for q in inputs["queries"]:
            hits.append(tk["similarity_search"](index, q, 0.7))
        dt = time.perf_counter() - t0
        rec["similarity"] = {"rows": len(hits), "db_size": len(smis), "build_seconds": build,
                             "seconds": dt, "us_per_row": dt / len(hits) * 1e6, "hits": hits,
                             "truncated": False}
        del index
        log("similarity")
    if want("similarity_50k", "similarity_search") and (
            "similarity_50k_build" in tk or "similarity_build" in tk):
        build_fn = tk.get("similarity_50k_build", tk.get("similarity_build"))
        db = smis[:50_000]
        t0 = time.perf_counter()
        index = build_fn(db)
        build = time.perf_counter() - t0
        hits = []
        t0 = time.perf_counter()
        for q in inputs["queries"]:
            hits.append(tk["similarity_search"](index, q, 0.7))
        dt = time.perf_counter() - t0
        rec["similarity_50k"] = {"rows": len(hits), "db_size": len(db), "build_seconds": build,
                                 "seconds": dt, "us_per_row": dt / len(hits) * 1e6, "hits": hits,
                                 "truncated": False}
        del index
        log("similarity_50k")
    if want("embed_mmff", "parse", "embed_mmff"):
        def fn(s):
            m = parse(s)
            return None if m is None else tk["embed_mmff"](m)
        rec["embed_mmff"] = timed_rows(smis[: OPS["embed_mmff"][0]], fn, a.budget)
        log("embed_mmff")
    if want("ecfp4_mt", "ecfp4_mt"):
        part = smis[: OPS["ecfp4_mt"][0]]
        t0 = time.perf_counter()
        n = tk["ecfp4_mt"](part)
        dt = time.perf_counter() - t0
        rec["ecfp4_mt"] = {"rows": len(part), "fingerprints": n, "seconds": dt,
                           "us_per_row": dt / len(part) * 1e6, "threads": 4, "truncated": False}
        log("ecfp4_mt")
    if want("substructure_mt", "substructure_mt"):
        part = smis[: OPS["substructure_mt"][0]]
        t0 = time.perf_counter()
        ids = tk["substructure_mt"](part, SMARTS)
        dt = time.perf_counter() - t0
        hits = [len(x) for x in ids]
        (out / f"hitids-{a.toolkit}-substructure_mt.json").write_text(json.dumps(ids))
        rec["substructure_mt"] = {"rows": len(part) * len(SMARTS), "seconds": dt,
                                  "us_per_row": dt / (len(part) * len(SMARTS)) * 1e6, "hits": hits,
                                  "threads": 4, "note": "includes parsing/library build", "truncated": False}
        log("substructure_mt")
    save()


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------

def substructure_mt_id_diffs(out, cap=30):
    """Row-level diff of the 4-thread SMARTS hits (ChEMBL id + SMILES) between toolkits."""
    files = {p.name.split("-")[1]: json.loads(p.read_text())
             for p in sorted(out.glob("hitids-*-substructure_mt.json"))}
    if "chematic" not in files or len(files) < 2:
        return []
    corpus = [l.split() for l in (out / "corpus.smi").read_text().splitlines() if l.strip()]
    lines, record = [], {}
    for other in [t for t in files if t != "chematic"]:
        for k, pat in enumerate(SMARTS):
            a, b = set(files["chematic"][k]), set(files[other][k])
            if a == b:
                continue
            only_c, only_o = sorted(a - b), sorted(b - a)
            record[f"{other}:{pat}"] = {"only_chematic": [corpus[i] for i in only_c],
                                        "only_" + other: [corpus[i] for i in only_o]}
            lines.append(f"- substructure_mt `{pat}`: {len(only_c)} rows only chematic, "
                         f"{len(only_o)} rows only {other}")
            for tag, rows in (("chematic", only_c), (other, only_o)):
                for i in rows[:cap]:
                    lines.append(f"  - only {tag}: row {i} {' '.join(corpus[i][1:])} `{corpus[i][0]}`")
    if not record:
        lines.append("- substructure_mt hit rows: identical sets for every pattern")
    (out / "substructure_mt-diffs.json").write_text(json.dumps(record, indent=1))
    return lines


def mcs_aligned_check(res, order, cap=20):
    """Per-pair MCS agreement (atoms, bonds) on pairs both toolkits finished within the timeout."""
    have = [t for t in order if "mcs_aligned" in res[t]["ops"]]
    if "chematic" not in have or len(have) < 2:
        return []
    try:
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
    except ImportError:
        return ["- mcs_aligned: RDKit not importable in the report step; counts not compared"]

    def size(smarts):
        if not smarts:
            return (0, 0)
        q = Chem.MolFromSmarts(smarts)
        return (-1, -1) if q is None else (q.GetNumAtoms(), q.GetNumBonds())

    lines = []
    ca = res["chematic"]["ops"]["mcs_aligned"]["pairs"]
    for other in [t for t in have if t != "chematic"]:
        ob = res[other]["ops"]["mcs_aligned"]["pairs"]
        both = [i for i in range(min(len(ca), len(ob))) if ca[i]["completed"] and ob[i]["completed"]]
        same = [i for i in both if size(ca[i]["smarts"]) == size(ob[i]["smarts"])]
        t_c = sum(ca[i]["seconds"] for i in both)
        t_o = sum(ob[i]["seconds"] for i in both)
        ratio = f"{t_o / t_c:.1f}x" if t_c else "n/a"

        def p95(rows, idx):
            xs = sorted(rows[i]["seconds"] for i in idx)
            return xs[min(len(xs) - 1, int(0.95 * len(xs)))] if xs else float("nan")

        lines.append(
            f"- mcs_aligned vs {other}: completed chematic {sum(r['completed'] for r in ca)}/{len(ca)}, "
            f"{other} {sum(r['completed'] for r in ob)}/{len(ob)}; both completed {len(both)}, "
            f"same atom/bond counts {len(same)}/{len(both)}; time on both-completed pairs "
            f"chematic {t_c:.2f} s, {other} {t_o:.2f} s ({ratio}); p95 per pair on both-completed "
            f"pairs chematic {p95(ca, both):.3f} s, {other} {p95(ob, both):.3f} s")
        diff = [i for i in both if i not in set(same)]
        for i in diff[:cap]:
            lines.append(f"  - pair {i}: chematic {size(ca[i]['smarts'])} vs {other} {size(ob[i]['smarts'])}")
        only = [i for i in range(min(len(ca), len(ob))) if ca[i]["completed"] != ob[i]["completed"]]
        for i in only[:cap]:
            lines.append(f"  - pair {i}: completed chematic={ca[i]['completed']} ({ca[i]['seconds']:.2f} s) "
                         f"{other}={ob[i]['completed']} ({ob[i]['seconds']:.2f} s); sizes "
                         f"{size(ca[i]['smarts'])} vs {size(ob[i]['smarts'])}")
    return lines


def report(a):
    out = Path(a.out)
    res = {}
    for p in sorted(out.glob("result-*.json")):
        r = json.loads(p.read_text())
        res[r["toolkit"]] = r
    order = [t for t in ["chematic", "rdkit", "openbabel", "indigo", "cdk", "fpsim2", "chemfp"]
             if t in res]
    lines = ["| operation | rows measured | " + " | ".join(f"{t} {res[t]['version']}" for t in order)
             + " | fastest | chematic vs next |", "|" + "---|" * (len(order) + 4)]
    summary = {}
    for op, (_, note) in OPS.items():
        cells, vals, rows = [], {}, {}
        for t in order:
            r = res[t]["ops"].get(op)
            if not r:
                cells.append("–")
                continue
            us = r["us_per_row"]
            vals[t] = us
            rows[t] = r["rows"]
            mark = "*" if r.get("truncated") else ""
            cells.append(f"{us:,.2f} µs{mark}")
        if not vals:
            continue
        best = min(vals, key=vals.get)
        ratio = ""
        if "chematic" in vals and len(vals) > 1:
            other = min((v, t) for t, v in vals.items() if t != "chematic")
            ratio = f"{other[0] / vals['chematic']:.2f}x ({other[1]})"
        summary[op] = {"us_per_row": vals, "rows": rows, "fastest": best, "note": note}
        low, high = min(rows.values()), max(rows.values())
        count = f"{low:,}" if low == high else f"{low:,}–{high:,}"
        lines.append(f"| {op} | {count} | " + " | ".join(cells) + f" | {best} | {ratio} |")
    lines.append("")
    lines.append("µs per row (lower is better); `*` = stopped at the time budget, rows done are a random "
                 "sample. `chematic vs next` > 1 means chematic is faster than the fastest other toolkit.")
    lines.append("")
    for op, (cap, note) in OPS.items():
        lines.append(f"- **{op}**: {note}")
    checks = []
    for op in ["substructure", "substructure_mt", "similarity", "similarity_50k"]:
        hv = {t: res[t]["ops"][op].get("hits") for t in order if op in res[t]["ops"]}
        if hv:
            checks.append(f"- {op} hit counts: " + "; ".join(f"{t} {v}" for t, v in hv.items()))
    inchi = {t: res[t]["ops"]["inchi"].get("inchi_sha256") for t in order if "inchi" in res[t]["ops"]}
    if inchi:
        checks.append("- InChI output digest (same digest = identical strings for all rows done): "
                      + "; ".join(f"{t} {v}" for t, v in inchi.items()))
    checks += substructure_mt_id_diffs(out)
    checks += mcs_aligned_check(res, order)
    if checks:
        lines += ["", "Cross-checks:", ""] + checks
    (out / "table.md").write_text("\n".join(lines) + "\n")
    (out / "summary.json").write_text(json.dumps({"toolkits": {t: {k: res[t][k] for k in
                                                   ("version", "python", "platform", "cpu_count", "budget_s")}
                                                   for t in order}, "ops": summary}, indent=1))
    print("\n".join(lines))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--chemreps", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--n", type=int, default=1_000_000)
    r = sub.add_parser("run")
    r.add_argument("--toolkit", choices=sorted(ADAPTERS), required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--budget", type=float, default=600.0, help="seconds per operation")
    r.add_argument("--only", default=None, help="comma-separated operations")
    r.add_argument("--cap", type=int, default=None, help="extra row cap for every operation (smoke runs)")
    r.add_argument("--mcs-max-nodes", type=int, default=None, help="chematic MCS search-node limit")
    q = sub.add_parser("report")
    q.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.cmd == 'run' and ((a.cap is not None and a.cap < 1)
                           or (a.mcs_max_nodes is not None and (a.mcs_max_nodes < 1 or a.toolkit != 'chematic'
                               or (a.only and 'mcs_aligned' not in a.only.split(','))))):
        ap.error('cap and MCS node limit must be positive; node limit applies only to chematic mcs_aligned')
    {"prepare": prepare, "run": run, "report": report}[a.cmd](a)


if __name__ == "__main__":
    main()
