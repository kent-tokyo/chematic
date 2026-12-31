//! Read one V2000 record. Run in a fresh process to isolate native failures.
use chematic_inchi::native::{standard_inchi, standard_inchi_key, standard_inchi_with_positions};
use std::ffi::{CStr, CString, c_char, c_int};
use std::io::{self, Read};

#[repr(C)]
#[derive(Default)]
struct Output {
    inchi: *mut c_char,
    aux: *mut c_char,
    message: *mut c_char,
    log: *mut c_char,
}

// inchi_api.h, linked by chematic-inchi's native-inchi feature.
unsafe extern "C" {
    fn MakeINCHIFromMolfileText(
        input: *const c_char,
        options: *mut c_char,
        out: *mut Output,
    ) -> c_int;
    fn FreeINCHI(out: *mut Output);
}

fn reference(text: &str) -> Result<String, String> {
    let input = CString::new(text).map_err(|e| e.to_string())?;
    let mut out = Output::default();
    let mut options = [0 as c_char];
    // SAFETY: input and empty options are NUL terminated and live across the call.
    // Copy the API-owned string before releasing all four fields once.
    unsafe {
        let code = MakeINCHIFromMolfileText(input.as_ptr(), options.as_mut_ptr(), &mut out);
        let result = if matches!(code, 0 | 1) && !out.inchi.is_null() {
            Ok(CStr::from_ptr(out.inchi).to_string_lossy().into_owned())
        } else {
            Err(format!("reference status {code}"))
        };
        FreeINCHI(&mut out);
        result
    }
}

fn emit(result: Result<String, String>) {
    match result.and_then(|s| {
        if !s.starts_with("InChI=1S/") {
            return Err(format!("unexpected output: {s}"));
        }
        let key = standard_inchi_key(&s).map_err(|e| format!("key: {e:?}"))?;
        Ok((s, key))
    }) {
        Ok((s, key)) => println!("{s}\t{key}"),
        Err(e) => println!("ERROR\t{}", e.replace(['\r', '\n', '\t'], " ")),
    }
}

fn main() -> io::Result<()> {
    let mut text = String::new();
    io::stdin().read_to_string(&mut text)?;
    emit(reference(&text));
    match chematic_mol::parse_mol_with_coords_3d(&text) {
        Ok((mol, _, coords)) => {
            let xyz: Vec<_> = coords.into_iter().map(|(x, y, z)| [x, y, z]).collect();
            emit(standard_inchi(&mol).map_err(|e| format!("generation: {e:?}")));
            emit(
                standard_inchi_with_positions(&mol, &xyz).map_err(|e| format!("generation: {e:?}")),
            );
        }
        Err(e) => {
            for _ in 0..2 {
                emit(Err(format!("parse: {e:?}")));
            }
        }
    }
    emit(
        chematic_mol::mol2000::parse_mol_drawing(&text)
            .map_err(|e| format!("parse: {e:?}"))
            .and_then(|d| {
                chematic_inchi::native::standard_inchi_from_drawing(
                    &d.mol,
                    &d.positions,
                    &d.radicals,
                )
                .map_err(|e| format!("generation: {e:?}"))
            }),
    );
    Ok(())
}
