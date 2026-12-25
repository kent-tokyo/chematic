#![no_main]

//! Chemical names to structures: the systematic reader and the OPSIN port.

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Ok(name) = std::str::from_utf8(data) else {
        return;
    };
    let _ = chematic_chem::name_to_mol(name);
    let _ = chematic_iupac::opsin::read_lenient(name);
});
