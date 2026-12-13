//! JSON manifests shared by the Python and WASM batch adapters.
use crate::{
    BatchCanonicalRecord, BatchCanonicalResult, BatchCanonicalStreamResult, BatchCanonicalization,
};
use serde_json::{Value, json};

/// Convert a terminal record to the stable binding JSON shape.
pub fn record(record: &BatchCanonicalRecord) -> Value {
    match &record.result {
        BatchCanonicalization::Accepted { canonical_smiles } => json!({
            "input_index": record.input_index, "input": record.input,
            "status": "accepted", "canonical_smiles": canonical_smiles,
            "error": null, "error_stage": null,
        }),
        BatchCanonicalization::Rejected { error } => json!({
            "input_index": record.input_index, "input": record.input,
            "status": "rejected", "error": error, "error_stage": "parse",
        }),
    }
}

/// Convert a bounded batch to the stable binding JSON shape.
pub fn batch(result: &BatchCanonicalResult) -> Value {
    let records: Vec<_> = result.records.iter().map(record).collect();
    json!({
        "schema_version": 1, "operation": "canonicalize_smiles", "status": "complete",
        "record_count": records.len(), "input_count": result.input_count,
        "accepted_count": result.accepted_count, "rejected_count": result.rejected_count,
        "refused_count": result.refused_count, "skipped_count": result.skipped_count,
        "all_succeeded": result.all_succeeded(), "records": records,
    })
}

/// Convert a stream result to the stable binding JSON shape.
pub fn stream(result: &BatchCanonicalStreamResult) -> Value {
    let complete = result.stream_complete;
    json!({
        "schema_version": 1, "operation": "canonicalize_smiles_stream",
        "input_kind": "unknown_length_stream",
        "status": if complete { "complete" } else { "incomplete" },
        "observed_input_count": result.observed_input_count,
        "completed_count": result.records.len(), "accepted_count": result.accepted_count,
        "rejected_count": result.rejected_count, "refused_count": 0, "skipped_count": 0,
        "unprocessed_observed_count": result.unprocessed_observed_count,
        "unread_input": if complete { json!(0) } else { json!("unknown") },
        "all_succeeded": result.all_succeeded(),
        "terminal_reason": result.terminal_reason.map(|reason| reason.as_str()),
        "records": result.records.iter().map(record).collect::<Vec<_>>(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{SmilesBatchCanonicalizer, StreamTerminalReason};

    #[test]
    fn bounded_batch_keeps_complete_record_schema() {
        let canonicalizer = SmilesBatchCanonicalizer::default();
        let result = canonicalizer.canonicalize_with_result(["C", "("]);
        let value = batch(&result);
        assert_eq!(value["operation"], "canonicalize_smiles");
        assert_eq!(value["record_count"], 2);
        assert_eq!(value["accepted_count"], 1);
        assert_eq!(value["rejected_count"], 1);
        assert_eq!(value["all_succeeded"], false);
        assert_eq!(
            value["records"][0],
            json!({"input_index": 0, "input": "C", "status": "accepted", "canonical_smiles": "C", "error": null, "error_stage": null})
        );
        assert_eq!(value["records"][1]["input"], "(");
        assert_eq!(value["records"][1]["status"], "rejected");
        assert_eq!(value["records"][1]["error_stage"], "parse");
        assert!(value["records"][1]["error"].is_string());
        assert!(value["records"][1].get("canonical_smiles").is_none());
    }

    #[test]
    fn stream_reports_all_terminal_reasons_and_unprocessed_inputs() {
        for (reason, label) in [
            (StreamTerminalReason::Cancelled, "cancelled"),
            (StreamTerminalReason::TimeLimit, "time_limit"),
            (StreamTerminalReason::ResourceLimit, "resource_limit"),
            (StreamTerminalReason::ProducerError, "producer_error"),
            (StreamTerminalReason::ConsumerClosed, "consumer_closed"),
        ] {
            let mut source = SmilesBatchCanonicalizer::default().stream();
            source.observe("C");
            source.observe("(");
            source.process_next();
            let value = stream(&source.stop(reason));
            assert_eq!(value["terminal_reason"], label);
            assert_eq!(value["status"], "incomplete");
            assert_eq!(value["observed_input_count"], 2);
            assert_eq!(value["completed_count"], 1);
            assert_eq!(value["unprocessed_observed_count"], 1);
            assert_eq!(value["unread_input"], "unknown");
            assert_eq!(value["all_succeeded"], false);
        }
        let result = SmilesBatchCanonicalizer::default().stream().finish();
        let value = stream(&result);
        assert_eq!(value["status"], "complete");
        assert_eq!(value["unread_input"], 0);
        assert!(value["terminal_reason"].is_null());
    }
}
