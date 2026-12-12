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
    for spec in [
        "strict+properties",
        "strict+coordinates",
        "report_only+properties",
    ] {
        let result = run(sdf, "sdf", "smi", HubCheckPolicy::parse(spec).unwrap());
        assert!(
            !result.records[0].accepted,
            "{spec}: {:?}",
            result.records[0]
        );
        assert!(result.accepted_output().is_empty());
    }
    assert!(
        run(
            sdf,
            "sdf",
            "smi",
            HubCheckPolicy::parse("strict+title").unwrap()
        )
        .records[0]
            .accepted
    );
    assert!(
        run(
            sdf,
            "sdf",
            "sdf",
            HubCheckPolicy::parse("strict+title+properties+coordinates").unwrap()
        )
        .records[0]
            .accepted
    );
    assert_eq!(HubCheckPolicy::parse("strict+properties+properties"), None);
    assert_eq!(HubCheckPolicy::parse("strict+unknown"), None);
    assert_eq!(
        serde_json::to_string(&HubCheckPolicy::parse("strict+properties+title").unwrap()).unwrap(),
        "\"strict+title+properties\""
    );
}
