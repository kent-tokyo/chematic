use super::*;
use crate::chem_diff::DiffStatus;

fn run(input: &str, from: &str, to: &str, policy: HubCheckPolicy) -> HubCheckedConversion {
    hub_convert_checked(input.as_bytes(), from, to, &HubOptions::default(), policy).unwrap()
}

#[test]
fn smiles_to_sdf_and_back_preserve_chemistry() {
    let smiles =
        "C[C@H](N)C(=O)O alanine\nF/C=C/F difluoroethene\nc1ccccc1O phenol\n[13CH4] methane\n";
    for to in ["sdf", "mol", "smi", "cml"] {
        let result = run(smiles, "smi", to, HubCheckPolicy::Strict);
        for r in &result.records {
            let diff = r
                .diff
                .as_ref()
                .unwrap_or_else(|| panic!("{to} {}: {:?}", r.index, r.error));
            assert!(
                r.accepted,
                "{to} record {}: {:?}",
                r.index,
                diff.differences().collect::<Vec<_>>()
            );
        }
        assert_eq!(result.accepted, 4, "{to}");
        let out = String::from_utf8(result.accepted_output()).unwrap();
        assert!(!out.is_empty());
    }
}

#[test]
fn plain_mol2_from_smiles_is_caught_losing_stereo() {
    // Plain MOL2 written from a record without coordinates has no geometry
    // to carry the stereocentre (the case `hub_convert_to_mol2_checked`
    // exists for); the check must say so.
    let result = run(
        "C[C@H](N)C(=O)O\nCCO\n",
        "smi",
        "mol2",
        HubCheckPolicy::Strict,
    );
    let lost = &result.records[0];
    assert!(!lost.accepted);
    let diff = lost.diff.as_ref().unwrap();
    assert_eq!(diff.status("tetrahedral_stereo"), Some(DiffStatus::Lost));
    assert!(result.records[1].accepted);
    let allow = run(
        "C[C@H](N)C(=O)O\n",
        "smi",
        "mol2",
        HubCheckPolicy::AllowLoss,
    );
    assert!(allow.records[0].accepted);
}

#[test]
fn xyz_output_rejects_lost_stereo_and_reports_it() {
    // XYZ keeps coordinates only; stereo comes back from 3D only when the
    // geometry is there. Written from a SMILES record (no coordinates) the
    // hub refuses or the read-back loses the stereo.
    let result = run("C[C@H](N)O\n", "smi", "xyz", HubCheckPolicy::Strict);
    let r = &result.records[0];
    assert!(!r.accepted, "{r:?}");
    let lenient = run("C[C@H](N)O\n", "smi", "xyz", HubCheckPolicy::ReportOnly);
    assert_eq!(lenient.records.len(), 1);
}

#[test]
fn inchi_output_drops_isotope_free_details_only_when_supported() {
    let result = run("C[C@H](N)C(=O)O\n", "smi", "inchi", HubCheckPolicy::Strict);
    let r = &result.records[0];
    if let Some(diff) = &r.diff {
        assert_eq!(
            diff.status("tetrahedral_stereo"),
            Some(DiffStatus::Preserved),
            "{diff:?}"
        );
    }
}

#[test]
fn lost_aspects_follow_the_policy() {
    // SMILES output from a record with atom maps keeps them; a CML title
    // round trip is reported in fields.
    let result = run(
        "[CH3:1][OH:2] mapped\n",
        "smi",
        "smi",
        HubCheckPolicy::Strict,
    );
    let r = &result.records[0];
    assert!(r.accepted, "{r:?}");
    assert!(
        r.fields
            .iter()
            .any(|f| f.field == "title" && f.status == "preserved")
    );
    assert_eq!(
        HubCheckPolicy::parse("allow-loss"),
        Some(HubCheckPolicy::AllowLoss)
    );
    assert!(HubCheckPolicy::Strict.rejects(DiffStatus::Lost));
    assert!(!HubCheckPolicy::AllowLoss.rejects(DiffStatus::Lost));
    assert!(HubCheckPolicy::AllowLoss.rejects(DiffStatus::Changed));
}

/// Corpus sweep: SMILES -> each format, checked. Prints accepted counts and
/// the aspects behind rejections (`--nocapture`). Runs on the first 40 rows
/// by default; `SWEEP_ROWS`, `SWEEP_FORMATS` and `SWEEP_SDF` widen it.
#[test]
fn corpus_checked_conversion_sweep() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
    );
    let n: usize = std::env::var("SWEEP_ROWS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(40);
    let text: String = std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .take(n)
        .map(|l| format!("{}\n", l.split_whitespace().next().unwrap_or("")))
        .collect();
    let formats = std::env::var("SWEEP_FORMATS")
        .unwrap_or_else(|_| "sdf,mol,smi,cml,mol2,cdxml,cdx,mrv,pdb,inchi,xyz,can".into());
    let (text, from) = match std::env::var("SWEEP_SDF") {
        Ok(sdf) => (std::fs::read_to_string(sdf).unwrap(), "sdf"),
        Err(_) => (text, "smi"),
    };
    for to in formats.split(',') {
        let result = match hub_convert_checked(
            text.as_bytes(),
            from,
            to,
            &HubOptions::default(),
            HubCheckPolicy::Strict,
        ) {
            Ok(r) => r,
            Err(e) => {
                eprintln!("{to}: {e}");
                continue;
            }
        };
        let mut causes = std::collections::BTreeMap::<String, usize>::new();
        let mut example = std::collections::BTreeMap::<String, String>::new();
        for r in result.records.iter().filter(|r| !r.accepted) {
            let key = match &r.diff {
                Some(d) => d
                    .differences()
                    .map(|a| format!("{}:{}", a.aspect, a.status.as_str()))
                    .collect::<Vec<_>>()
                    .join("+"),
                None => format!(
                    "error:{}",
                    r.error
                        .as_deref()
                        .unwrap_or("?")
                        .chars()
                        .take(60)
                        .collect::<String>()
                ),
            };
            *causes.entry(key.clone()).or_default() += 1;
            example.entry(key).or_insert_with(|| {
                if from == "sdf" {
                    r.title.clone()
                } else {
                    text.lines().nth(r.index).unwrap_or("").to_string()
                }
            });
        }
        eprintln!(
            "{to}: accepted {}/{}",
            result.accepted,
            result.records.len()
        );
        for (k, v) in causes {
            eprintln!("    {v:5} {k}   e.g. {}", example[&k]);
        }
    }
}

#[test]
fn unusable_formats_and_policy_names_are_refused() {
    let convert = |from: &str, to: &str| {
        hub_convert_checked(
            b"CCO\n",
            from,
            to,
            &HubOptions::default(),
            HubCheckPolicy::Strict,
        )
    };
    assert!(matches!(
        convert("smi", "nope"),
        Err(HubError::UnknownFormat(_))
    ));
    assert!(matches!(
        convert("smi", "fchk"),
        Err(HubError::NotWritable(_))
    ));
    assert!(matches!(
        convert("smi", "svg"),
        Err(HubError::NotReadable(_))
    ));
    assert!(matches!(
        convert("nope", "sdf"),
        Err(HubError::UnknownFormat(_))
    ));
    assert_eq!(
        HubCheckPolicy::parse("report"),
        Some(HubCheckPolicy::ReportOnly)
    );
    assert_eq!(
        HubCheckPolicy::parse("report_only"),
        Some(HubCheckPolicy::ReportOnly)
    );
    assert_eq!(HubCheckPolicy::parse("lenient"), None);
    assert!(!HubCheckPolicy::ReportOnly.rejects(DiffStatus::Changed));
    assert!(HubCheckPolicy::AllowLoss.rejects(DiffStatus::Unverified));
}

#[test]
fn records_without_a_comparison_are_unverified() {
    let record = HubCheckedRecord {
        index: 0,
        title: String::new(),
        accepted: false,
        output: None,
        diff: None,
        fields: Vec::new(),
        error: Some("write: failed".into()),
    };
    assert_eq!(record.worst(), DiffStatus::Unverified);
    let result = run("C[C@H](N)O\n", "smi", "sdf", HubCheckPolicy::Strict);
    assert_eq!(result.records[0].worst(), DiffStatus::Preserved);
}
#[test]
fn format_errors_and_field_checks() {
    let opts = HubOptions::default();
    let input = b"CCO ethanol\n";
    assert!(matches!(
        hub_convert_checked(
            input,
            "smi",
            "no-such-format",
            &opts,
            HubCheckPolicy::Strict
        ),
        Err(HubError::UnknownFormat(_))
    ));
    assert!(matches!(
        hub_convert_checked(
            input,
            "no-such-format",
            "sdf",
            &opts,
            HubCheckPolicy::Strict
        ),
        Err(HubError::UnknownFormat(_))
    ));
    if let Some(f) = HUB_FORMATS.iter().find(|f| f.read && !f.write) {
        assert!(matches!(
            hub_convert_checked(input, "smi", f.id, &opts, HubCheckPolicy::Strict),
            Err(HubError::NotWritable(_))
        ));
    }
    if let Some(f) = HUB_FORMATS.iter().find(|f| f.write && !f.read) {
        assert!(matches!(
            hub_convert_checked(input, "smi", f.id, &opts, HubCheckPolicy::Strict),
            Err(HubError::NotReadable(_))
        ));
    }
    assert_eq!(
        HubCheckPolicy::parse("report"),
        Some(HubCheckPolicy::ReportOnly)
    );
    assert_eq!(HubCheckPolicy::parse("lenient"), None);
    assert!(!HubCheckPolicy::ReportOnly.rejects(DiffStatus::Changed));

    // A titled SD record with data fields and 3D coordinates, written to
    // formats that keep different parts of it.
    let sdf = "ethanol
  chematic          3D

  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.1000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    1.0000    0.2000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
M  END
> <ID>
1

$$$$
";
    let mut seen = std::collections::BTreeSet::new();
    for to in ["sdf", "smi", "xyz", "cml", "mol2", "pdb", "inchi"] {
        let Ok(result) =
            hub_convert_checked(sdf.as_bytes(), "sdf", to, &opts, HubCheckPolicy::ReportOnly)
        else {
            continue;
        };
        for r in &result.records {
            let _ = r.worst();
            for f in &r.fields {
                seen.insert(format!("{}:{}", f.field, f.status));
            }
        }
    }
    assert!(seen.contains("title:preserved"), "{seen:?}");
    assert!(seen.contains("properties:lost"), "{seen:?}");
    assert!(seen.contains("coordinates:lost"), "{seen:?}");
    // A SMILES record gains coordinates in SDF.
    let r = run("CCO ethanol\n", "smi", "sdf", HubCheckPolicy::Strict);
    let fields: Vec<String> = r.records[0]
        .fields
        .iter()
        .map(|f| format!("{}:{}", f.field, f.status))
        .collect();
    assert!(
        fields.contains(&"coordinates:inferred".to_string()),
        "{fields:?}"
    );
    let empty = HubCheckedRecord {
        index: 0,
        title: String::new(),
        accepted: false,
        output: None,
        diff: None,
        fields: Vec::new(),
        error: None,
    };
    assert_eq!(empty.worst(), DiffStatus::Unverified);
}
#[test]
fn structures_that_cannot_be_written_or_read_back_are_errors() {
    let opts = HubOptions::default();
    // No graph and no coordinates: most writers refuse it.
    let empty = HubStructure {
        title: "nothing".into(),
        atomic_numbers: vec![6],
        ..Default::default()
    };
    let mut errors = std::collections::BTreeSet::new();
    for f in HUB_FORMATS.iter().filter(|f| f.read && f.write) {
        let r = hub_check_structure(0, &empty, f.id, &opts, HubCheckPolicy::Strict);
        if let Some(e) = &r.error {
            errors.insert(e.split(':').next().unwrap_or("").to_string());
        }
    }
    assert!(errors.contains("write"), "{errors:?}");
    // Changed data fields: the SD writer keeps them, so edit one by hand.
    let mut s = hub_read_bytes("smi", b"CCO ethanol\n", &opts)
        .unwrap()
        .remove(0);
    s.properties = vec![("A".into(), "1".into()), ("B".into(), "2".into())];
    let r = hub_check_structure(0, &s, "sdf", &opts, HubCheckPolicy::ReportOnly);
    assert!(
        r.fields.iter().any(|f| f.field == "properties"),
        "{:?}",
        r.fields
    );
}
#[test]
fn changed_properties_and_read_back_failures() {
    let options = HubOptions::default();
    let mol = chematic_smiles::parse("CCO").unwrap();
    let mut source = HubStructure::from_molecule(mol.clone(), None, "ethanol");
    source.properties = vec![("a".into(), "1".into()), ("b".into(), "2".into())];
    let mut back = source.clone();
    back.properties = vec![("a".into(), "1".into())];
    let fields = checked::field_checks(&source, &back);
    let p = fields.iter().find(|f| f.field == "properties").unwrap();
    assert_eq!(p.status, "changed");
    assert!(p.detail.contains("1 fields"), "{}", p.detail);

    // SD data values holding a record separator break the read-back: an
    // empty second record, or a complete one.
    let check = |value: &str| {
        let mut t = HubStructure::from_molecule(mol.clone(), None, "t");
        t.properties = vec![("k".into(), value.into())];
        hub_check_structure(0, &t, "sdf", &options, HubCheckPolicy::Strict)
    };
    let r = check("1\n$$$$\nCCO\n");
    assert!(!r.accepted);
    assert!(
        r.error.as_deref().unwrap().starts_with("read-back:"),
        "{r:?}"
    );
    let r = check("1\n$$$$\nsecond\n\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n");
    assert!(!r.accepted);
    assert!(r.error.is_some(), "{r:?}");
}

#[test]
fn required_fields_control_acceptance_independently() {
    let sdf = "ethanol\n  chematic          3D\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.5000    0.0000    0.1000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    1.0000    0.2000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\n  2  3  1  0\nM  END\n> <ID>\n1\n\n$$$$\n";
    let legacy = run(sdf, "sdf", "smi", HubCheckPolicy::Strict);
    assert!(legacy.records[0].accepted);
    assert!(
        legacy.records[0]
            .fields
            .iter()
            .any(|f| f.field == "properties" && f.status == "lost")
    );
    let check = |to, spec| {
        hub_convert_checked_with_options(
            sdf.as_bytes(),
            "sdf",
            to,
            &HubOptions::default(),
            HubCheckOptions::parse(spec).unwrap(),
        )
        .unwrap()
    };
    for spec in [
        "strict+properties",
        "strict+coordinates",
        "report_only+properties",
    ] {
        let result = check("smi", spec);
        assert!(
            !result.records[0].accepted,
            "{spec}: {:?}",
            result.records[0]
        );
        assert!(result.accepted_output().is_empty());
    }
    assert!(check("smi", "strict+title").records[0].accepted);
    assert!(check("sdf", "strict+title+properties+coordinates").records[0].accepted);
    assert_eq!(HubCheckOptions::parse("strict+properties+properties"), None);
    assert_eq!(HubCheckOptions::parse("strict+unknown"), None);
    assert_eq!(
        serde_json::to_string(&HubCheckOptions::parse("strict+properties+title").unwrap()).unwrap(),
        "\"strict+title+properties\""
    );
}

#[test]
fn extended_policy_parses_canonicalizes_and_preserves_legacy_grammar() {
    let spec = HubCheckSpec::parse("strict+energy+title+cell+partial_charges").unwrap();
    assert_eq!(
        serde_json::to_string(&spec).unwrap(),
        "\"strict+title+cell+partial_charges+energy\""
    );
    assert_eq!(
        HubCheckSpec::parse("strict+title"),
        HubCheckOptions::parse("strict+title").map(Into::into)
    );
    for name in [
        "cell",
        "formal_charges",
        "partial_charges",
        "charge",
        "multiplicity",
        "energy",
        "residues",
        "dimensionality",
    ] {
        assert!(
            HubCheckSpec::parse(&format!("report_only+{name}")).is_some(),
            "{name}"
        );
        assert!(
            HubCheckSpec::parse(&format!("strict+{name}+{name}")).is_none(),
            "{name}"
        );
    }
    for bad in ["strict+unknown", "strict+", "+cell", "strict+title+title"] {
        assert!(HubCheckSpec::parse(bad).is_none());
    }
}

#[test]
fn extended_field_checks_report_losses_changes_and_invalid_values() {
    let mol = chematic_smiles::parse("CC").unwrap();
    let mut source = HubStructure::from_molecule(mol, None, " title ");
    source.positions = Some(vec![[0., 0., 0.], [1., 0., 0.]]);
    source.cell = Some([[2., 0., 0.], [0., 2., 0.], [0., 0., 2.]]);
    source.formal_charges = Some(vec![Some(0), Some(1)]);
    source.partial_charges = Some(vec![-0.2, 0.2]);
    source.charge = Some(1);
    source.multiplicity = Some(2);
    source.energy_hartree = Some(-20.0);
    source.residues = Some(vec![HubResidueAtom::default(), HubResidueAtom::default()]);
    source.two_dimensional = true;
    let unchanged = checked::field_checks(&source, &source);
    for name in [
        "cell",
        "formal_charges",
        "partial_charges",
        "charge",
        "multiplicity",
        "energy",
        "residues",
        "dimensionality",
    ] {
        assert_eq!(
            unchanged.iter().find(|f| f.field == name).unwrap().status,
            "preserved",
            "{name}"
        );
    }
    let mut target = source.clone();
    target.title = "title".into();
    target.cell = None;
    target.formal_charges = None;
    target.partial_charges = None;
    target.charge = None;
    target.multiplicity = None;
    target.energy_hartree = None;
    target.residues = None;
    target.two_dimensional = false;
    let fields = checked::field_checks(&source, &target);
    let status = |name| fields.iter().find(|f| f.field == name).unwrap().status;
    assert_eq!(status("title"), "changed");
    for name in [
        "cell",
        "formal_charges",
        "partial_charges",
        "charge",
        "multiplicity",
        "energy",
        "residues",
    ] {
        assert_eq!(status(name), "lost", "{name}");
    }
    assert_eq!(status("dimensionality"), "changed");
    let inferred = checked::field_checks(&target, &source);
    for name in [
        "cell",
        "formal_charges",
        "partial_charges",
        "charge",
        "multiplicity",
        "energy",
        "residues",
    ] {
        assert_eq!(
            inferred.iter().find(|f| f.field == name).unwrap().status,
            "inferred",
            "{name}"
        );
    }
    for name in [
        "cell",
        "formal_charges",
        "partial_charges",
        "charge",
        "multiplicity",
        "energy",
        "residues",
        "dimensionality",
    ] {
        let spec = HubCheckSpec::parse(&format!("report_only+{name}")).unwrap();
        assert!(fields.iter().any(|f| spec.rejects_field(f)), "{name}");
    }
    let mut target = source.clone();
    target.partial_charges.as_mut().unwrap()[0] = f64::NAN;
    target.formal_charges = Some(vec![]);
    target.energy_hartree = Some(f64::INFINITY);
    target.multiplicity = Some(0);
    target.cell.as_mut().unwrap()[0][0] = f64::NAN;
    target.residues = Some(vec![]);
    let fields = checked::field_checks(&source, &target);
    for name in [
        "partial_charges",
        "formal_charges",
        "energy",
        "multiplicity",
        "cell",
        "residues",
    ] {
        assert_eq!(
            fields.iter().find(|f| f.field == name).unwrap().status,
            "unverified",
            "{name}"
        );
        let spec = HubCheckSpec::parse(&format!("strict+{name}")).unwrap();
        assert!(fields.iter().any(|f| spec.rejects_field(f)));
    }
}

#[test]
fn required_coordinates_reject_nonfinite_lengths_and_overflow() {
    let mol = chematic_smiles::parse("C").unwrap();
    let mut source = HubStructure::from_molecule(mol, None, "x");
    source.positions = Some(vec![[0., 0., 0.]]);
    let spec = HubCheckSpec::parse("strict+coordinates").unwrap();
    for invalid in [
        vec![],
        vec![[f64::NAN, 0., 0.]],
        vec![[f64::INFINITY, 0., 0.]],
    ] {
        let mut target = source.clone();
        target.positions = Some(invalid);
        let fields = checked::field_checks(&source, &target);
        let coords = fields.iter().find(|f| f.field == "coordinates").unwrap();
        assert_eq!(coords.status, "unverified");
        assert!(spec.rejects_field(coords));
    }
    let mut target = source.clone();
    source.positions = Some(vec![[f64::MAX, 0., 0.]]);
    target.positions = Some(vec![[-f64::MAX, 0., 0.]]);
    let fields = checked::field_checks(&source, &target);
    assert_eq!(
        fields
            .iter()
            .find(|f| f.field == "coordinates")
            .unwrap()
            .status,
        "unverified"
    );
}

#[test]
fn duplicate_properties_are_reported_with_correct_missing_count() {
    let mol = chematic_smiles::parse("C").unwrap();
    let mut source = HubStructure::from_molecule(mol, None, "x");
    source.properties = vec![("id".into(), "1".into()), ("id".into(), "1".into())];
    let mut target = source.clone();
    target.properties.pop();
    let fields = checked::field_checks(&source, &target);
    let props = fields.iter().find(|f| f.field == "properties").unwrap();
    assert_eq!(props.status, "changed");
    assert!(props.detail.contains("1 fields"));
}

#[test]
fn extra_cell_requirement_rejects_real_xyz_conversion() {
    let mol = chematic_smiles::parse("C").unwrap();
    let mut source = HubStructure::from_molecule(mol, None, "methane");
    source.positions = Some(vec![[0., 0., 0.]]);
    source.cell = Some([[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]]);
    let legacy = hub_check_structure_with_options(
        0,
        &source,
        "xyz",
        &HubOptions::default(),
        HubCheckOptions::parse("report_only").unwrap(),
    );
    assert!(legacy.accepted, "{legacy:?}");
    let record = hub_check_structure_with_spec(
        0,
        &source,
        "xyz",
        &HubOptions::default(),
        HubCheckSpec::parse("report_only+cell").unwrap(),
    );
    assert!(!record.accepted, "{record:?}");
    assert!(
        record
            .fields
            .iter()
            .any(|field| field.field == "cell" && field.status == "lost")
    );
}

#[test]
fn unresolved_source_stereo_is_reported_when_the_output_cannot_be_written() {
    let input = include_str!("../../tests/fixtures/cipvs-3d-alkene/VS254-orig.2d.mol");
    // VASP needs a unit cell, so there is no output to compare with the input.
    let result = hub_convert_checked_with_input_stereo(
        input.as_bytes(),
        "mol",
        "vasp",
        &HubOptions::default(),
        HubCheckSpec::from(HubCheckOptions::from(HubCheckPolicy::Strict)),
    )
    .unwrap();
    assert_eq!((result.accepted, result.rejected), (0, 1));
    let record = &result.records[0];
    assert!(record.diff.is_none());
    assert!(record.error.as_ref().unwrap().contains("needs a cell"));
    let stereo: Vec<_> = record
        .fields
        .iter()
        .filter(|f| f.field == "source_stereo")
        .collect();
    assert_eq!(stereo.len(), 1);
    assert_eq!(stereo[0].status, "unverified");
    assert!(stereo[0].detail.contains("wedge/hash"));
}

#[test]
fn sdf_query_conditions_stay_with_their_record() {
    let record = |name: &str, extra: &str| {
        format!(
            "{name}\n\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\n    1.5000    0.0000    0.0000 C   0  0\n  1  2  1  0\n{extra}M  END\n"
        )
    };
    // An empty record and a data line that starts with `$$$$` are not records.
    let sdf = format!(
        "{}> <note>\n$$$$x\n\n$$$$\n$$$$\n{}$$$$\n{}$$$$\n",
        record("a", ""),
        record("b", "M  SUB  1   1   2\n"),
        record("c", ""),
    );
    let read = crate::hub_read("sdf", &sdf, &HubOptions::default()).unwrap();
    let conditions: Vec<bool> = read
        .iter()
        .map(|s| s.properties.iter().any(|(k, _)| k == "_query_conditions"))
        .collect();
    assert_eq!(conditions, [false, true, false]);
}
