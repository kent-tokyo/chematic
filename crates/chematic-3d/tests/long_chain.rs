//! Placement of very long chains on a 2 MiB stack.

#[test]
fn long_chains_are_placed_on_a_small_stack() {
    std::thread::Builder::new()
        .stack_size(2 * 1024 * 1024)
        .spawn(|| {
            let mol = chematic_smiles::parse(&"C".repeat(20_000)).unwrap();
            for coords in [
                chematic_3d::generate_coords(&mol),
                chematic_3d::generate_coords_connectivity_ordered(&mol),
            ] {
                assert!(coords.points.iter().all(|p| p.x.is_finite()));
            }
        })
        .unwrap()
        .join()
        .unwrap();
}
