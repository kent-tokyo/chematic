use chematic_chem::{DescriptorCache, DescriptorEntry, mqn};

fn entry(mw: f64) -> DescriptorEntry {
    DescriptorEntry {
        mw: Some(mw),
        ..Default::default()
    }
}

#[test]
fn re_putting_a_key_replaces_its_entry() {
    let cache = DescriptorCache::new(4);
    cache.put("CCO".into(), entry(1.0));
    cache.put("CCO".into(), entry(2.0));
    assert_eq!(cache.get("CCO").unwrap().mw, Some(2.0));
}

#[test]
fn ring_triple_bonds_count_in_their_own_mqn_slot() {
    let ring = mqn(&chematic_smiles::parse("C1CCCC#CCC1").unwrap());
    let chain = mqn(&chematic_smiles::parse("CCCC#CCCC").unwrap());
    assert_ne!(ring, chain);
}
