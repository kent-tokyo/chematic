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
/// the aspects behind rejections; run with --ignored --nocapture.
#[test]
#[ignore = "corpus sweep"]
fn corpus_checked_conversion_sweep() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
    );
    let n: usize = std::env::var("SWEEP_ROWS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1000);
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
