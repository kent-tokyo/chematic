//! `chematic convert` through the conversion hub, with byte-level I/O so
//! binary formats (ChemDraw CDX) can be read and written.

use super::*;

pub(crate) struct ConvertArgs {
    pub input_format: String,
    pub output_format: String,
    pub input: Option<PathBuf>,
    pub output: Option<PathBuf>,
    pub max_input_bytes: usize,
    pub all_frames: bool,
    pub no_bond_perception: bool,
    pub pdb_explicit_connectivity: bool,
    /// MOL2 only: [`chematic_mol::hub_convert_to_mol2_checked`] JSON (the
    /// same defaults as Python `convert_to_mol2_checked` and WASM
    /// `convert_to_mol2_checked_json`).
    pub checked: bool,
}

pub(crate) fn convert(a: ConvertArgs) -> Result<(), String> {
    let ConvertArgs {
        input_format,
        output_format,
        input,
        output,
        max_input_bytes,
        all_frames,
        no_bond_perception,
        pdb_explicit_connectivity,
        checked,
    } = a;
    let bytes = read_limited_bytes(input.as_ref(), max_input_bytes)?;
    let input_format = if input_format.eq_ignore_ascii_case("auto") {
        let name = input.as_ref().map(|p| p.to_string_lossy().into_owned());
        let head = String::from_utf8_lossy(&bytes[..bytes.len().min(1 << 20)]);
        bytes
            .starts_with(b"VjCD0100")
            .then_some("cdx")
            .or_else(|| chematic_mol::hub_detect_format(name.as_deref(), &head))
            .ok_or("could not detect the input format; pass --input-format")?
            .to_string()
    } else {
        input_format
    };
    let output_format = if output_format.eq_ignore_ascii_case("auto") {
        let name = output
            .as_ref()
            .map(|p| p.to_string_lossy().into_owned())
            .ok_or("--output-format auto needs an --output file name")?;
        chematic_mol::hub_detect_format(Some(&name), "")
            .ok_or("could not tell the output format from the file name")?
            .to_string()
    } else {
        output_format
    };
    let options = chematic_mol::HubOptions {
        frames: if all_frames {
            chematic_mol::HubFrames::All
        } else {
            chematic_mol::HubFrames::Last
        },
        perceive_bonds: !no_bond_perception,
        pdb_explicit_connectivity,
        max_input_bytes,
        ..chematic_mol::HubOptions::default()
    };
    if checked {
        if chematic_mol::hub_format(&output_format).map(|f| f.id) != Some("mol2") {
            return Err("--checked needs --output-format mol2".into());
        }
        let text = String::from_utf8(bytes).map_err(|e| format!("input is not UTF-8: {e}"))?;
        let result = chematic_mol::hub_convert_to_mol2_checked(
            &text,
            &input_format,
            &options,
            &chematic_mol::HubMol2CheckOptions::default(),
        )
        .map_err(|e| e.to_string())?;
        let json = serde_json::to_string(&result).map_err(|e| e.to_string())?;
        return write_output(output.as_ref(), &format!("{json}\n"));
    }
    let binary = |f: &str| {
        chematic_mol::hub_format(f).is_some_and(|f| matches!(f.id, "cdx" | "png" | "stl"))
    };
    if binary(&input_format) || binary(&output_format) {
        let converted =
            chematic_mol::hub_convert_bytes(&bytes, &input_format, &output_format, &options)
                .map_err(|e| e.to_string())?;
        return write_output_bytes(output.as_ref(), &converted);
    }
    let text = String::from_utf8(bytes).map_err(|e| format!("batch input is not UTF-8: {e}"))?;
    let legacy = conversion_format::format_name(&input_format).is_some()
        && conversion_format::format_name(&output_format).is_some();
    let converted = if legacy && !all_frames && !no_bond_perception && !pdb_explicit_connectivity {
        convert_text(&text, &input_format, &output_format)?
    } else {
        chematic_mol::hub_convert(&text, &input_format, &output_format, &options)
            .map_err(|e| e.to_string())?
    };
    write_output(output.as_ref(), &converted)
}

pub(crate) fn read_limited_bytes(
    path: Option<&PathBuf>,
    max_input_bytes: usize,
) -> Result<Vec<u8>, String> {
    if max_input_bytes > MAX_INPUT_BYTES {
        return Err(format!(
            "requested input limit exceeds CLI maximum ({MAX_INPUT_BYTES} bytes)"
        ));
    }
    let mut bytes = Vec::new();
    let read_result = match path {
        Some(path) => {
            let file = fs::File::open(path).map_err(|e| format!("read {}: {e}", path.display()))?;
            file.take(max_input_bytes.saturating_add(1) as u64)
                .read_to_end(&mut bytes)
        }
        None => io::stdin()
            .take(max_input_bytes.saturating_add(1) as u64)
            .read_to_end(&mut bytes),
    };
    read_result.map_err(|e| format!("read input: {e}"))?;
    if bytes.len() > max_input_bytes {
        return Err(format!(
            "input exceeds --max-input-bytes ({max_input_bytes})"
        ));
    }
    Ok(bytes)
}

pub(crate) fn write_output_bytes(path: Option<&PathBuf>, text: &[u8]) -> Result<(), String> {
    if text.len() > MAX_OUTPUT_BYTES {
        return Err(format!(
            "output exceeds maximum size of {MAX_OUTPUT_BYTES} bytes"
        ));
    }
    match path {
        Some(path) => fs::write(path, text).map_err(|e| format!("write {}: {e}", path.display())),
        None => io::stdout()
            .write_all(text)
            .map_err(|e| format!("write stdout: {e}")),
    }
}
