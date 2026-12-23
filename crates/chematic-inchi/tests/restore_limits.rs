//! Components with very many atoms are restored or refused on a 2 MiB stack.

use chematic_inchi::parse_inchi;

#[test]
fn large_components_return_on_a_small_stack() {
    std::thread::Builder::new()
        .stack_size(2 * 1024 * 1024)
        .spawn(|| {
            for text in [
                "InChI=1S/C2000",
                "InChI=1S/C20000",
                "InChI=1S/C2000/q+2000000000",
                "InChI=1S/C2H6/p+2000000000",
            ] {
                let _ = parse_inchi(text);
            }
        })
        .unwrap()
        .join()
        .unwrap();
}
