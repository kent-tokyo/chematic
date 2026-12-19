"""Toolkit-free unit tests for the referee (python -m unittest)."""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from referee import identity as I
from referee import molfile as M
from referee import smiles as S

SAME = [
    ("O[P@@H](OCC)=O", "O[P@H](OCC)=O"), ("[O-][P@@](C)(OCC)=O", "[O-][P@](C)(OCC)=O"),
    ("C1/N=C/C=C1", "C1N=CC=C1"),
    ("F/C=C/F", "F/C=C/F"), ("C(\\F)=C/F", "F/C=C/F"),
    ("N[C@@H](C)C(=O)O", "C[C@H](N)C(=O)O"), ("N[C@@H](C)C(=O)O", "OC(=O)[C@@H](N)C"),
    ("c1ccccc1", "C1=CC=CC=C1"), ("c1ccc2[nH]ccc2c1", "C1=CC=C2NC=CC2=C1"),
    ("C[C@H]1CC[C@@H](C)CC1", "C[C@@H]1CC[C@H](C)CC1"),
    ("CC(C)[C@H](C)C", "CC(C)C(C)C"),
    ("O[C@H]1[C@@H](O)[C@@H](O)1", "O[C@@H]1[C@H](O)[C@H](O)1"),
    ("C[S@](=O)c1ccccc1", "O=[S@@](C)c1ccccc1"), ("[C@@H](F)(Cl)Br", "F[C@H](Cl)Br"),
    ("O=C([C@@](C([H])([H])[H])([H])N([H])[H])O[H]", "N[C@@H](C)C(=O)O"),
    # 1-substituted adamantane: bridgeheads carry no stereo information
    ("OC1=CC=CC=C1[C@]23C[C@@H]4C[C@H](C2)C[C@@H](C4)C3", "Oc1ccccc1C12CC3CC(CC(C3)C1)C2"),
    ("O=c1cccc[nH]1", "O=C1C=CC=CN1"),
]
DIFFERENT = [
    ("C[P@@](=O)(OC)c1ccccc1", "C[P@](=O)(OC)c1ccccc1"),
    ("F/C=C/F", "F/C=C\\F"), ("N[C@@H](C)C(=O)O", "N[C@H](C)C(=O)O"),
    ("C[C@H]1CC[C@@H](C)CC1", "C[C@H]1CC[C@H](C)CC1"),
    ("C[S@](=O)c1ccccc1", "C[S@@](=O)c1ccccc1"), ("N[C@@H](C)C(=O)O", "NC(C)C(=O)O"),
    ("[13CH3][C@@H](O)C", "C[C@@H](O)C"),
    ("CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2", "CC1(C)[C@H]2CC[C@]1(C)C(=O)C2"),  # camphor enantiomers
]
ROUNDTRIP = ["O=S(/C=C(\\C=C\\C(=O)O)/C(=C/C)/Cl)(=O)O", "C1(/C([O-])=C/C(/C)=C/C(C(=O)O)=O)=CC=CC=C1", "C(=C\\C=C\\C=C/C)/C",
             "N[C@@H](C)C(=O)O", "F/C=C/F", "CC/C=C(/C)C[C@@H](O)[C@H](Cl)CC/C=C\\C",
             "O=C(O)[C@@H]1C[C@H](O)CN1", "C[C@]12CC[C@H]3[C@@H](CC=C4C[C@@H](O)CC[C@]34C)[C@@H]1CC[C@@H]2O"]


class Identity(unittest.TestCase):
    def test_same(self):
        for a, b in SAME:
            self.assertTrue(I.identical(S.parse(a), S.parse(b)), (a, b))

    def test_different(self):
        for a, b in DIFFERENT:
            self.assertFalse(I.identical(S.parse(a), S.parse(b)), (a, b))

    def test_writer_roundtrip(self):
        for s in ROUNDTRIP:
            m = S.parse(s)
            for seed in range(20):
                self.assertTrue(I.identical(m, S.parse(S.write(m, seed=seed))), (s, seed))

    def test_grade_classes(self):
        t = S.parse("N[C@@H](C)C(=O)O")
        self.assertEqual(I.grade(t, S.parse("N[C@H](C)C(=O)O"))["outcome"], "stereo_flip")
        self.assertEqual(I.grade(t, S.parse("NC(C)C(=O)O"))["outcome"], "stereo_loss")
        self.assertEqual(I.grade(t, S.parse("NCCC(=O)O"))["outcome"], "constitution_change")
        u = S.parse("NC(C)C(=O)O")
        self.assertEqual(I.grade(u, t)["outcome"], "false_assignment")

    def test_lone_pair_first_flagged(self):
        self.assertTrue(S.parse("[S@](=O)(C)c1ccccc1").flags)


class Molfile(unittest.TestCase):
    def test_wedge_2d(self):
        # (R)-CHFClBr drawn with one wedge to F
        block = """
  referee         2D

  4  3  0  0  1  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
    0.8660   -0.5000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
   -0.8660   -0.5000    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  1
  1  3  1  0
  1  4  1  0
M  END
"""
        m = M.parse(block)
        self.assertIn(0, m.tetra)
        # Br (lower left) -> Cl (lower right) -> F (top, raised), H behind: S
        self.assertTrue(I.identical(m, S.parse("F[C@@H](Cl)Br")))
        self.assertFalse(I.identical(m, S.parse("F[C@H](Cl)Br")))

    def test_ez_both_substituents_one_side_is_ambiguous(self):
        # 2-methylbut-2-ene-like end: C1 carries C0 and C4 drawn on one side
        # of the double bond C1=C2, so its E/Z is undefined.
        block = """
  referee         2D

  5  4  0  0  0  0  0  0  0  0999 V2000
   -1.0000    0.8000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.3000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    0.8000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
   -0.6000    1.2000    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  2  0
  3  4  1  0
  2  5  1  0
M  END
"""
        m = M.parse(block)
        self.assertNotIn((1, 2), m.db)
        self.assertIn(("ambiguous_ez", (1, 2)), m.flags)
        # Drawn apart, the same bond is read.
        m = M.parse(block.replace("   -0.6000    1.2000", "   -0.6000   -1.2000"))
        self.assertIn((1, 2), m.db)



class Ccd(unittest.TestCase):
    def test_fixture(self):
        from referee import ccd
        exp = {"TA1": "N[C@@H](C)C(=O)O", "TA2": "F/C=C/C(=O)O",
               "TA3": "C[S@](=O)c1ccccc1", "TA4": "C[C@H]1CC[C@@H](C)CC1"}
        path = os.path.join(os.path.dirname(__file__), "fixtures", "mini_components.cif")
        seen = 0
        for name, lines in ccd.iter_blocks(path):
            truth, info = ccd.build(ccd.parse_block(lines))
            self.assertIsNotNone(truth, info)
            self.assertTrue(I.identical(truth, S.parse(exp[name])), name)
            seen += 1
        self.assertEqual(seen, 4)


class Inputs(unittest.TestCase):
    def test_generated_inputs_read_back(self):
        import runner
        from referee import ccd
        from referee import cdxml as X
        path = os.path.join(os.path.dirname(__file__), "fixtures", "mini_components.cif")
        for name, lines in ccd.iter_blocks(path):
            truth, _ = ccd.build(ccd.parse_block(lines))
            inputs, notes = runner.make_inputs(name, truth, truth.coords)
            self.assertEqual(notes, [], name)
            for order, inp in inputs.items():
                for fmt, text in inp.items():
                    reader = {"smi": S.parse, "cdxml": X.parse}.get(fmt, M.parse)
                    self.assertTrue(I.identical(truth, reader(text)), (name, order, fmt))

    def test_cdx_roundtrip(self):
        from referee import ccd, cdx, generator
        path = os.path.join(os.path.dirname(__file__), "fixtures", "mini_components.cif")
        for name, lines in ccd.iter_blocks(path):
            truth, _ = ccd.build(ccd.parse_block(lines))
            c2, w = generator.drawing(truth, truth.coords, 0)
            self.assertTrue(I.identical(truth, cdx.parse(cdx.write(truth, c2, w))), name)


if __name__ == "__main__":
    unittest.main()


class Categories(unittest.TestCase):
    def test_hard_case_categories(self):
        from referee import categories as C
        cases = {
            "C[S@](=O)c1ccccc1": "hetero_centre",
            "C1=2[N@@]3CC4=C([N@](CC2C=C(C=C1)C)C3)C=CC(=C4)C": "bridgehead_n",
            "C1CCC/C=C\\CCCC1": "medium_ring_ez",
            "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2": "bridgehead_c",
            "[2H][C@](C)(O)c1ccccc1": "isotope_centre",
            "C[N+](C)(C)[C@@H](C)C(=O)O": "charged_neighbour",
            "C/C=C/C=C/C": "conjugated_ez",
            "C[C@H]1C[C@@H](C)C[C@H](C)C[C@@H](C)C[C@H](C)C[C@@H]1C": "many_centres",
            "CCO": None,
        }
        for smi, want in cases.items():
            self.assertEqual(C.category(I.cleanup(S.parse(smi))), want, smi)


class SymmetricUnspecifiedStereo(unittest.TestCase):
    def test_phosphine_topology_screen_is_conservative(self):
        import scan_cipvs_phosphines as scan

        for smiles, expected in [
            ("P(C)(F)Cl", 1),
            ("P(C)(C)C", 1),  # the screen does not decide ligand equivalence
            ("[P+](C)(F)Cl", 0),
            ("P(C)(F)=O", 0),
            ("P(C)(F)(Cl)Br", 0),
        ]:
            self.assertEqual(len(scan.candidate_atoms(S.parse(smiles))), expected, smiles)

    def test_cleanup_prunes_inverted_center_before_permuting_spectators(self):
        from unittest.mock import patch

        molecule = S.parse("C[C@H](F)Cl.C.C.C.C.C.C.C.C")
        with patch.object(I, "MAX_MAPPINGS", 2):
            with self.assertRaises(I.TooSymmetric):
                list(I.mappings(molecule, molecule))
            result = I.cleanup(molecule)
        self.assertEqual(result.tetra, molecule.tetra)
        self.assertEqual(result.bonds, molecule.bonds)

    def test_stereo_search_limit_reports_indeterminate(self):
        from unittest.mock import patch

        molecule = S.parse("C[C@H](F)Cl")
        with patch.object(I, "MAX_STEREO_SEARCH_STATES", 1):
            with self.assertRaises(I.TooSymmetric):
                I.cleanup(molecule)

    def test_support_colors_preserve_all_stereo_valid_automorphisms(self):
        for smi in ("F/C=C/F", "C[C@H]1CC[C@@H](C)CC1",
                    "O[C@H]1[C@@H](O)[C@@H](O)1", "C[C@H](O)C"):
            mol = S.parse(smi)
            graph = I._stereo_support_graph(mol)
            unrestricted = list(I.mappings(mol, mol))
            restricted = list(I.mappings(mol, mol, graph, graph))
            for target in [mol, *(I.invert(mol, el) for el in I.specified_elements(mol))]:
                expected = {tuple(sorted(m.items())) for m in unrestricted if I.stereo_equal(mol, target, m)}
                actual = {tuple(sorted(m.items())) for m in restricted if I.stereo_equal(mol, target, m)}
                self.assertEqual(actual, expected, smi)
                self.assertEqual(I._stereo_isomorphism_exists(mol, target, graph, graph), bool(expected), smi)

    def test_pruned_isomorphism_matches_unrestricted_across_distinct_molecules(self):
        pairs = SAME + DIFFERENT + [("C[C@H](F)Cl", "C[C@H](F)Br"), ("C", "CC")]
        for left, right in pairs:
            a, b = I.cleanup(S.parse(left)), I.cleanup(S.parse(right))
            expected = any(I.stereo_equal(a, b, mapping) for mapping in I.mappings(a, b))
            actual = I._stereo_isomorphism_exists(a, b, I._stereo_support_graph(a), I._stereo_support_graph(b))
            self.assertEqual(actual, expected, (left, right))

    def test_cleanup_preserves_unspecified_symmetric_mixture_under_mapping_limit(self):
        from unittest.mock import patch

        molecule = S.parse("C.C.C.C")
        with patch.object(I, "MAX_MAPPINGS", 1):
            result = I.cleanup(molecule)
        self.assertEqual(result.tetra, {})
        self.assertFalse(any(value is not None for value in result.db.values()))
        self.assertEqual(len(result.atoms), len(molecule.atoms))
        self.assertEqual(result.bonds, molecule.bonds)
