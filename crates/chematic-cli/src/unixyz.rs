use crate::format_record::emit;

pub(super) fn convert(
    text: &str,
    inspect: bool,
    from_json: bool,
    max_bytes: usize,
) -> Result<String, String> {
    let limits = chematic_mol::UnixyzParseLimits {
        max_input_bytes: max_bytes,
        ..Default::default()
    };
    let record = if from_json {
        chematic_mol::parse_unixyz_json(text, &limits)
    } else {
        chematic_mol::parse_unixyz_with_limits(text, &limits)
    };
    emit(record, inspect, serde_json::to_string_pretty, |r| {
        chematic_mol::write_unixyz_with_limits(r, &limits)
    })
}
