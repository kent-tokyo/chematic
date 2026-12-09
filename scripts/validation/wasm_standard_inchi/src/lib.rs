static mut OUT: [u8; 65536] = [0; 65536];
#[no_mangle] pub extern "C" fn buf() -> *mut u8 { core::ptr::addr_of_mut!(OUT) as *mut u8 }
/// input: SMILES in buf (len n); output: "inchi\tkey" in buf; returns len
#[no_mangle] pub extern "C" fn run(n: usize) -> usize {
    let s = unsafe { std::str::from_utf8(&OUT[..n]).unwrap().to_string() };
    let r = match chematic_smiles::parse(&s) {
        Ok(m) => match chematic_inchi::standard_inchi(&m) {
            Ok(i) => { let k = chematic_inchi::standard_inchi_key(&i).unwrap_or_else(|e| format!("ERR {e}")); format!("{i}\t{k}") }
            Err(e) => format!("ERR {e}"),
        },
        Err(e) => format!("PARSE {e:?}"),
    };
    unsafe { OUT[..r.len()].copy_from_slice(r.as_bytes()); }
    r.len()
}
