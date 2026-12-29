//! The `sassy` alphabet for tags: its `Iupac`, where a tag's `N` also matches a [`NO_CALL`].

use sassy::profiles::{Iupac, Profile};

/// A read base other than A, C, G, T or U. `sassy` pads a read with `X`, which no tag base matches.
pub(crate) const NO_CALL: u8 = b'x';

/// `Iupac` with a tag's `N` matching a [`NO_CALL`] too.
#[derive(Clone, Debug)]
pub struct TagBases {
    iupac: Iupac,
    /// The code of `N`, when the tag has one.
    any: Option<usize>,
}

impl Profile for TagBases {
    type A = <Iupac as Profile>::A;
    type B = <Iupac as Profile>::B;
    const N_CHARS: usize = Iupac::N_CHARS;

    fn encode_pattern(tag: &[u8]) -> (Self, Vec<Self::A>) {
        let (iupac, codes) = Iupac::encode_pattern(tag);
        let any = tag
            .iter()
            .position(|&base| is_any(base))
            .map(|at| codes[at]);
        (Self { iupac, any }, codes)
    }

    #[inline(always)]
    fn encode_char(base: u8) -> u8 {
        Iupac::encode_char(base)
    }

    #[inline(always)]
    fn encode_ref(&self, read: &[u8; 64], out: &mut Self::B) {
        self.iupac.encode_ref(read, out);
        if let Some(any) = self.any.filter(|_| read.contains(&NO_CALL)) {
            for (at, &base) in read.iter().enumerate() {
                out[any] |= u64::from(base == NO_CALL) << at;
            }
        }
    }

    #[inline(always)]
    fn eq(code: &Self::A, read: &Self::B) -> u64 {
        Iupac::eq(code, read)
    }

    #[inline(always)]
    fn alloc_out() -> Self::B {
        Iupac::alloc_out()
    }

    #[inline(always)]
    fn n_bases(&self) -> usize {
        self.iupac.n_bases()
    }

    #[inline(always)]
    fn valid_seq(seq: &[u8]) -> bool {
        Iupac::valid_seq(seq)
    }

    #[inline(always)]
    fn is_match(tag: u8, read: u8) -> bool {
        Iupac::is_match(tag, read) || (is_any(tag) && read == NO_CALL)
    }

    #[inline(always)]
    fn reverse_complement(seq: &[u8]) -> Vec<u8> {
        Iupac::reverse_complement(seq)
    }

    #[inline(always)]
    fn complement(seq: &[u8]) -> Vec<u8> {
        Iupac::complement(seq)
    }

    #[inline(always)]
    fn supports_overhang() -> bool {
        Iupac::supports_overhang()
    }
}

/// Whether a tag base is an `N`, which matches every read base.
pub(crate) const fn is_any(tag_base: u8) -> bool {
    tag_base.eq_ignore_ascii_case(&b'N')
}
