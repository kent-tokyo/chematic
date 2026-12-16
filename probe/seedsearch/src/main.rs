use chematic_3d::rdkit_embed::{etkdg_embed_corrected_checked, RdkitEmbedOptions};
fn main() {
    let text = std::fs::read_to_string(std::env::args().nth(1).unwrap()).unwrap();
    for smi in text.lines().filter(|l| !l.is_empty()) {
        let Ok(m) = chematic_smiles::parse(smi) else { continue };
        let mol = chematic_chem::add_hydrogens(&m);
        for seed in 1..=10 {
            let opts = RdkitEmbedOptions { random_seed: seed, et_version: 4, ..Default::default() };
            let Ok(first) = etkdg_embed_corrected_checked(&mol, &opts, 1) else { continue };
            if first.coordinates.is_none() && first.geometry_rejections == 1 {
                let rec = etkdg_embed_corrected_checked(&mol, &opts, 2).unwrap();
                println!("HIT {} s{} {:?} {} {} {}", mol.atom_count(), seed, rec.seed, rec.attempts, rec.geometry_rejections, smi);
            }
        }
    }
}
