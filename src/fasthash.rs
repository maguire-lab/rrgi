//! A fast, non-cryptographic hasher for the big internal lookup tables.
//!
//! The k-mer tables hold tens of millions of packed-integer keys that are only ever probed by
//! value: no output order depends on them (the maps whose order reaches the report are
//! `IndexMap`s), so the standard library's SipHash is pure overhead. This is the FxHash
//! multiply-rotate-xor construction used by rustc, kept here so the crate stays dependency-free.

use std::hash::{BuildHasherDefault, Hasher};

const SEED: u64 = 0x51_7c_c1_b7_27_22_0a_95;

#[derive(Default, Clone, Copy)]
pub struct FxHasher {
    hash: u64,
}

impl FxHasher {
    #[inline]
    fn add(&mut self, word: u64) {
        self.hash = (self.hash.rotate_left(5) ^ word).wrapping_mul(SEED);
    }
}

impl Hasher for FxHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let mut b = bytes;
        while b.len() >= 8 {
            self.add(u64::from_ne_bytes(b[..8].try_into().unwrap()));
            b = &b[8..];
        }
        if b.len() >= 4 {
            self.add(u32::from_ne_bytes(b[..4].try_into().unwrap()) as u64);
            b = &b[4..];
        }
        for &x in b {
            self.add(x as u64);
        }
    }
    #[inline]
    fn write_u8(&mut self, i: u8) {
        self.add(i as u64)
    }
    #[inline]
    fn write_u32(&mut self, i: u32) {
        self.add(i as u64)
    }
    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.add(i)
    }
    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.add(i as u64)
    }
    #[inline]
    fn write_u128(&mut self, i: u128) {
        self.add(i as u64);
        self.add((i >> 64) as u64);
    }
    #[inline]
    fn finish(&self) -> u64 {
        self.hash
    }
}

pub type FxBuild = BuildHasherDefault<FxHasher>;
pub type FxMap<K, V> = std::collections::HashMap<K, V, FxBuild>;
pub type FxSet<K> = std::collections::HashSet<K, FxBuild>;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn behaves_as_a_hash_table() {
        let mut m: FxMap<u128, &str> = FxMap::default();
        for i in 0..10_000u128 {
            m.insert(i * 0x9e37_79b9, "x");
        }
        assert_eq!(m.len(), 10_000);
        for i in 0..10_000u128 {
            assert_eq!(m.get(&(i * 0x9e37_79b9)), Some(&"x"));
        }
        assert_eq!(m.get(&1), None);
    }

    #[test]
    fn distinguishes_both_halves_of_a_u128() {
        let mut s: FxSet<u128> = FxSet::default();
        assert!(s.insert(1u128 << 100));
        assert!(s.insert(1u128));
        assert!(!s.insert(1u128));
        assert_eq!(s.len(), 2);
    }

    #[test]
    fn hashes_strings_of_every_tail_length() {
        let mut s: FxSet<String> = FxSet::default();
        for n in 0..20 {
            assert!(s.insert("a".repeat(n)));
        }
        assert_eq!(s.len(), 20);
        assert!(s.contains("aaaaaaaaaaaaa"));
    }
}
