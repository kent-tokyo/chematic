//! `hub_convert <in-format|auto> <out-format> <file> [all]`: print the
//! conversion, or `ERROR: ...` (probe for validation scripts).
fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 4 {
        eprintln!("usage: hub_convert <in|auto> <out> <file> [all]");
        std::process::exit(2);
    }
    let bytes = std::fs::read(&args[3]).expect("read input");
    let text = String::from_utf8_lossy(&bytes);
    let input = if args[1] == "auto" {
        match chematic_mol::hub_detect_format(Some(&args[3]), &text) {
            Some(id) => id.to_string(),
            None => {
                println!("ERROR: format not detected");
                return;
            }
        }
    } else {
        args[1].clone()
    };
    let mut options = chematic_mol::HubOptions::default();
    if args.get(4).map(String::as_str) == Some("all") {
        options.frames = chematic_mol::HubFrames::All;
    }
    if args[2] == "cdxml2cdx" {
        use std::io::Write as _;
        match chematic_mol::cdxml_to_cdx(&text) {
            Ok(b) => {
                let _ = std::io::stdout().write_all(&b);
            }
            Err(e) => println!("ERROR: {e}"),
        }
        return;
    }
    if args[2] == "cdx2cdxml" {
        match chematic_mol::cdx_to_cdxml(&bytes) {
            Ok(t) => print!("{t}"),
            Err(e) => println!("ERROR: {e}"),
        }
        return;
    }
    match chematic_mol::hub_convert_bytes(&bytes, &input, &args[2], &options) {
        Ok(out) => {
            use std::io::Write as _;
            let _ = std::io::stdout().write_all(&out);
        }
        Err(e) => println!("ERROR: {e}"),
    }
}
