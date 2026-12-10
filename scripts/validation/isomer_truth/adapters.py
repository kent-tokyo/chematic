"""One adapter per compared tool (frozen by hash with the candidate).

Formats: ``smi`` (SMILES), ``mol`` (V2000), ``mol3`` (V3000), ``cdxml``,
``cdx`` (input only, bytes). Every adapter exposes

* ``convert(src_fmt, data, dst_fmt) -> str`` (default options; 2D layout
  is generated only when the input has no coordinates and the target is a
  drawing),
* ``canonical(src_fmt, data) -> str`` (canonical isomeric SMILES),
* ``supports(src_fmt, dst_fmt) -> bool``.

Errors propagate as exceptions; the runner records them as ``failed``
(or ``refused_typed`` when the tool raised its own documented error type).
"""
from __future__ import annotations

import os
from typing import ClassVar

DRAWINGS = {"mol", "mol3", "cdxml"}


class RDKitAdapter:
    name = "rdkit"

    def __init__(self):
        from rdkit import Chem, RDLogger, rdBase
        RDLogger.DisableLog("rdApp.*")
        self.Chem = Chem
        self.version = rdBase.rdkitVersion

    def supports(self, src, dst):
        if dst == "cdx":
            return False
        if src == "cdx":
            return self.Chem.HasChemDrawCDXSupport()
        return True

    def _read(self, fmt, data):
        Chem = self.Chem
        if fmt == "smi":
            m = Chem.MolFromSmiles(data)
        elif fmt in ("mol", "mol3"):
            m = Chem.MolFromMolBlock(data)
        elif fmt in ("cdxml", "cdx"):
            p = Chem.CDXMLParserParams()
            p.format = Chem.CDXMLFormat.CDXML if fmt == "cdxml" else Chem.CDXMLFormat.CDX
            mols = Chem.MolsFromCDXML(data, p)
            m = mols[0] if len(mols) == 1 else None
        else:
            raise ValueError(fmt)
        if m is None:
            raise ValueError("RDKit could not read the input")
        return m

    def convert(self, src, data, dst):
        Chem = self.Chem
        m = self._read(src, data)
        if dst == "smi":
            return Chem.MolToSmiles(m)
        if m.GetNumConformers() == 0:
            from rdkit.Chem import rdDepictor
            rdDepictor.Compute2DCoords(m)
        if dst == "mol":
            return Chem.MolToMolBlock(m)
        if dst == "mol3":
            return Chem.MolToV3KMolBlock(m)
        if dst == "cdxml":
            return Chem.MolToCDXMLBlock(m)
        raise ValueError(dst)

    def canonical(self, src, data):
        return self.Chem.MolToSmiles(self._read(src, data))


class OpenBabelAdapter:
    name = "openbabel"
    FMT: ClassVar[dict] = {"smi": "smi", "mol": "mol", "mol3": "mol", "cdxml": "cdxml", "cdx": "cdx"}

    def __init__(self):
        from openbabel import openbabel as ob
        ob.obErrorLog.SetOutputLevel(0)
        self.ob = ob
        self.version = ob.OBReleaseVersion()

    def supports(self, src, dst):
        return dst != "cdx"

    def _read(self, fmt, data):
        ob = self.ob
        conv = ob.OBConversion()
        if not conv.SetInFormat(self.FMT[fmt]):
            raise ValueError(fmt)
        m = ob.OBMol()
        if isinstance(data, bytes):
            import tempfile
            with tempfile.NamedTemporaryFile(suffix=".cdx", delete=False) as fh:
                fh.write(data)
            try:
                ok = conv.ReadFile(m, fh.name)
            finally:
                os.unlink(fh.name)
        else:
            ok = conv.ReadString(m, data)
        if not ok or m.NumAtoms() == 0:
            raise ValueError("Open Babel could not read the input")
        return m

    def convert(self, src, data, dst):
        ob = self.ob
        m = self._read(src, data)
        if dst in DRAWINGS and not m.Has2D() and not m.Has3D():
            gen = ob.OBOp.FindType("gen2D")
            gen.Do(m)
        conv = ob.OBConversion()
        conv.SetOutFormat(self.FMT[dst])
        if dst == "mol3":
            conv.AddOption("3", ob.OBConversion.OUTOPTIONS)
        out = conv.WriteString(m)
        if dst == "smi":
            out = out.split()[0] if out.strip() else ""
        return out

    def canonical(self, src, data):
        m = self._read(src, data)
        conv = self.ob.OBConversion()
        conv.SetOutFormat("can")
        return conv.WriteString(m).split()[0]


class CDKAdapter:
    name = "cdk"

    def __init__(self, jar=None):
        import jpype
        import jpype.imports
        jar = jar or os.environ.get("CDK_JAR", "cdk.jar")
        if not jpype.isJVMStarted():
            jpype.startJVM("-Xmx4g", classpath=[jar], convertStrings=True)
        from java.io import StringReader, StringWriter
        from org.openscience.cdk import CDK
        from org.openscience.cdk.io import (
            MDLV2000Reader,
            MDLV2000Writer,
            MDLV3000Reader,
            MDLV3000Writer,
        )
        from org.openscience.cdk.layout import StructureDiagramGenerator
        from org.openscience.cdk.silent import AtomContainer, SilentChemObjectBuilder
        from org.openscience.cdk.smiles import SmiFlavor, SmilesGenerator, SmilesParser
        self.j = {"StringReader": StringReader, "StringWriter": StringWriter,
                  "MDLV2000Reader": MDLV2000Reader, "MDLV2000Writer": MDLV2000Writer,
                  "MDLV3000Reader": MDLV3000Reader, "MDLV3000Writer": MDLV3000Writer,
                  "SDG": StructureDiagramGenerator, "AtomContainer": AtomContainer,
                  "SmiFlavor": SmiFlavor, "SmilesGenerator": SmilesGenerator}
        self.sp = SmilesParser(SilentChemObjectBuilder.getInstance())
        self.version = str(CDK.getVersion())

    def supports(self, src, dst):
        return src not in ("cdx", "cdxml") and dst not in ("cdx", "cdxml")

    def _read(self, fmt, data):
        j = self.j
        if fmt == "smi":
            return self.sp.parseSmiles(data)
        reader = (j["MDLV3000Reader"] if "V3000" in data.splitlines()[3] else j["MDLV2000Reader"])(
            j["StringReader"](data))
        m = reader.read(j["AtomContainer"]())
        reader.close()
        return m

    def convert(self, src, data, dst):
        j = self.j
        m = self._read(src, data)
        if dst == "smi":
            return str(j["SmilesGenerator"](j["SmiFlavor"].Stereo | j["SmiFlavor"].AtomicMass).create(m))
        if src == "smi":
            sdg = j["SDG"]()
            sdg.generateCoordinates(m)
        sw = j["StringWriter"]()
        w = (j["MDLV2000Writer"] if dst == "mol" else j["MDLV3000Writer"])(sw)
        w.write(m)
        w.close()
        return str(sw.toString())

    def canonical(self, src, data):
        return str(self.j["SmilesGenerator"](self.j["SmiFlavor"].Absolute).create(self._read(src, data)))


class ChematicAdapter:
    name = "chematic"
    FMT: ClassVar[dict] = {"smi": "smiles", "mol": "mol", "mol3": "mol_v3000", "cdxml": "cdxml"}

    def __init__(self):
        import chematic
        self.c = chematic
        self.version = getattr(chematic, "__version__", "unknown")

    def supports(self, src, dst):
        return dst != "cdx"

    def convert(self, src, data, dst):
        if src == "cdx":
            return self.c.convert(data, "cdx", {"smi": "smi", "mol": "mol", "cdxml": "cdxml"}[dst])
        return self.c.convert_format(data, self.FMT[src], self.FMT[dst])

    def canonical(self, src, data):
        c = self.c
        reader = {"smi": c.from_smiles, "mol": c.from_mol_block, "mol3": c.from_mol_v3000,
                  "cdxml": c.from_cdxml}[src]
        m = reader(data)
        m = m[0] if isinstance(m, list) else m
        return m.smiles()


ADAPTERS = {"rdkit": RDKitAdapter, "openbabel": OpenBabelAdapter, "cdk": CDKAdapter,
            "chematic": ChematicAdapter}
