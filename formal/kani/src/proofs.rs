use crate::bitvec::{BitVec2048, BitVecN};

/// Any of the 2^2048 fixed-width vectors.
fn any_vector() -> BitVec2048 {
    BitVec2048::from_words(kani::any())
}

/// Any index below `limit`.
fn any_below(limit: usize) -> usize {
    let index = kani::any();
    kani::assume(index < limit);
    index
}

/// Fails the proof when reached. Not a panic, so `should_panic` does not
/// accept it: together they say that every input panics before this point.
fn must_not_return() {
    unsafe { std::hint::unreachable_unchecked() }
}

#[kani::proof]
fn new_is_all_zero() {
    let vector = BitVec2048::new();
    assert!(!vector.get(any_below(2048)));
    assert_eq!(vector.popcount(), 0);
}

#[kani::proof]
fn set_changes_only_its_bit() {
    let before = any_vector();
    let (bit, other) = (any_below(2048), any_below(2048));
    let mut after = before.clone();
    after.set(bit);
    assert_eq!(after.get(other), other == bit || before.get(other));
}

#[kani::proof]
#[kani::should_panic]
fn set_rejects_every_index_out_of_range() {
    let bit = kani::any();
    kani::assume(bit >= 2048);
    any_vector().set(bit);
    must_not_return();
}

#[kani::proof]
#[kani::should_panic]
fn get_rejects_every_index_out_of_range() {
    let bit = kani::any();
    kani::assume(bit >= 2048);
    any_vector().get(bit);
    must_not_return();
}

#[kani::proof]
#[kani::unwind(33)]
fn and_or_are_bitwise() {
    let (a, b) = (any_vector(), any_vector());
    let bit = any_below(2048);
    assert_eq!(a.and(&b).get(bit), a.get(bit) && b.get(bit));
    assert_eq!(a.or(&b).get(bit), a.get(bit) || b.get(bit));
}

#[kani::proof]
#[kani::unwind(33)]
fn popcount_at_most_2048() {
    assert!(any_vector().popcount() <= 2048);
}

fn check_fold(bits: usize) {
    let vector = any_vector();
    let folded = vector.fold(bits);
    let bit = any_below(2048);
    let mut parity = false;
    if bit < bits {
        for part in 0..2048 / bits {
            parity ^= vector.get(bit + part * bits);
        }
    }
    assert_eq!(folded.get(bit), parity);
}

#[kani::proof]
#[kani::unwind(33)]
fn fold_1024_is_xor_of_parts() {
    check_fold(1024);
}

#[kani::proof]
#[kani::unwind(33)]
fn fold_512_is_xor_of_parts() {
    check_fold(512);
}

#[kani::proof]
#[kani::unwind(33)]
fn fold_256_is_xor_of_parts() {
    check_fold(256);
}

#[kani::proof]
#[kani::unwind(33)]
#[kani::should_panic]
fn fold_rejects_every_other_width() {
    let bits = kani::any();
    kani::assume(bits != 256 && bits != 512 && bits != 1024);
    BitVec2048::new().fold(bits);
    must_not_return();
}

#[kani::proof]
#[kani::unwind(33)]
fn parity_fold_128_is_xor_of_parts() {
    let vector = any_vector();
    let folded = vector.parity_fold_128();
    let bit = any_below(128);
    let mut parity = false;
    for part in 0..16 {
        parity ^= vector.get(bit + part * 128);
    }
    assert_eq!((folded[bit / 64] >> (bit % 64)) & 1 == 1, parity);
}

#[kani::proof]
#[kani::unwind(33)]
fn conversions_keep_every_bit() {
    let vector = any_vector();
    let bit = any_below(2048);
    let (n, m) = (vector.to_bitvecn(), BitVecN::from_bitvec2048(&vector));
    assert_eq!((n.bit_width(), m.bit_width()), (2048, 2048));
    assert_eq!(n.get(bit), vector.get(bit));
    assert_eq!(m.get(bit), vector.get(bit));
    assert_eq!(n.to_bitvec2048().unwrap().get(bit), vector.get(bit));
}

/// One word: `count_ones` is the number of set bit positions.
#[kani::proof]
#[kani::unwind(65)]
fn count_ones_counts_set_bits() {
    let word: u64 = kani::any();
    let mut set = 0;
    for bit in 0..64 {
        set += (word >> bit) as u32 & 1;
    }
    assert_eq!(word.count_ones(), set);
}

/// With `count_ones_counts_set_bits`, `popcount` is the number of set bits.
#[kani::proof]
#[kani::unwind(33)]
fn popcount_adds_every_word_once() {
    let words: [u64; 32] = kani::any();
    let mut sum = 0;
    for word in words {
        sum += word.count_ones();
    }
    assert_eq!(BitVec2048::from_words(words).popcount(), sum);
}

#[kani::proof]
#[kani::unwind(33)]
#[kani::solver(z3)]
fn intersection_popcount_counts_the_and() {
    let (a, b) = (any_vector(), any_vector());
    assert_eq!(a.intersection_popcount(&b), a.and(&b).popcount());
}

#[kani::proof]
#[kani::unwind(257)]
fn bytes_keep_bit_positions() {
    let words: [u64; 32] = kani::any();
    let bytes = BitVec2048::from_words(words).to_le_bytes();
    for (index, byte) in bytes.into_iter().enumerate() {
        assert_eq!(byte, (words[index / 8] >> (index % 8 * 8)) as u8);
    }
}

/// `BitVecN` of one width, with any contents: set, get, popcount and bytes.
fn check_width(bits: usize) {
    let mut vector = BitVecN::new(bits);
    let mut expected = [false; 104];
    let mut count = 0;
    for bit in 0..bits {
        if kani::any() {
            vector.set(bit);
            expected[bit] = true;
        }
        count += u32::from(expected[bit]);
    }
    assert_eq!(vector.bit_width(), bits);
    assert_eq!(vector.popcount(), count);
    let bytes = vector.to_le_bytes();
    assert_eq!(bytes.len(), bits.div_ceil(8));
    for bit in 0..bytes.len() * 8 {
        assert_eq!((bytes[bit / 8] >> (bit % 8)) & 1 == 1, expected[bit]);
        if bit < bits {
            assert_eq!(vector.get(bit), expected[bit]);
        }
    }
}

macro_rules! widths {
    ($($name:ident: $bits:literal,)*) => {$(
        #[kani::proof]
        #[kani::unwind(105)]
        fn $name() {
            check_width($bits);
        }
    )*};
}

widths! {
    n_width_1: 1,
    n_width_7: 7,
    n_width_63: 63,
    n_width_64: 64,
    n_width_65: 65,
    n_width_100: 100,
}

#[kani::proof]
#[kani::unwind(4)]
#[kani::should_panic]
fn n_set_rejects_every_index_out_of_range() {
    let mut vector = BitVecN::new(130);
    let bit = kani::any();
    kani::assume(bit >= 130);
    vector.set(bit);
    must_not_return();
}

#[kani::proof]
#[kani::unwind(4)]
#[kani::should_panic]
fn n_get_rejects_every_index_out_of_range() {
    let vector = BitVecN::new(130);
    let bit = kani::any();
    kani::assume(bit >= 130);
    vector.get(bit);
    must_not_return();
}
