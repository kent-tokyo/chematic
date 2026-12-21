use crate::format_record::{emit, pretty_line};

pub(super) fn convert(
    text: &str,
    inspect: bool,
    from_json: bool,
    angstrom: bool,
    max_bytes: usize,
) -> Result<String, String> {
    let l = chematic_mol::ViewmolParseLimits {
        max_input_bytes: max_bytes,
        ..Default::default()
    };
    let r = if from_json {
        chematic_mol::parse_viewmol_json(text, &l)
    } else {
        chematic_mol::parse_viewmol_with_limits(text, &l)
    };
    if angstrom {
        let r = r.map_err(|e| e.to_string())?;
        let p = r
            .positions_angstrom_with_limits(&l)
            .map_err(|e| e.to_string())?;
        pretty_line(serde_json::to_string_pretty(&p))
    } else {
        emit(r, inspect, serde_json::to_string_pretty, |r| {
            chematic_mol::write_viewmol_with_limits(r, &l)
        })
    }
}
