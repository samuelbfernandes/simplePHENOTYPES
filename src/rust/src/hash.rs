//! Stable content hash for pedigree keys (DECISION-024).
//!
//! FNV-1a with the 128-bit parameters of the FNV specification (RFC 9923, "The
//! FNV Non-Cryptographic Hash Algorithm"; the 128-bit FNV prime is
//! 2^88 + 2^8 + 0x3B), over the UTF-8 bytes of a canonical text encoding built
//! in R. Deterministic and independent of R, package and dependency versions,
//! so a pedigree key computed today is the key the same individual gets after
//! an upgrade.

use extendr_api::prelude::*;

const FNV128_OFFSET: u128 = 0x6c62272e07bb014262b821756295c58d;
/// The full prime; `fnv_update` uses its shift form, tests check the two agree.
#[cfg(test)]
const FNV128_PRIME: u128 = 0x0000000001000000000000000000013b;

/// One FNV-1a-128 round per byte of `bytes`, continuing from state `h`.
///
/// The prime is 2^88 + 0x13b, so `h * prime = (h << 88) + h * 0x13b (mod 2^128)`:
/// a shift and a small multiply instead of a full 128-bit product.
#[inline]
fn fnv_update(mut h: u128, bytes: impl IntoIterator<Item = u8>) -> u128 {
    for b in bytes {
        h ^= u128::from(b);
        h = (h << 88).wrapping_add(h.wrapping_mul(0x13b));
    }
    h
}

/// FNV-1a-128 of a byte slice.
pub fn fnv1a_128(bytes: &[u8]) -> u128 {
    fnv_update(FNV128_OFFSET, bytes.iter().copied())
}

/// Hex (32 lower-case digits) FNV-1a-128 of each input string.
/// @noRd
#[extendr]
pub fn stable_hash_core(x: Vec<String>) -> Vec<String> {
    x.iter()
        .map(|s| format!("{:032x}", fnv1a_128(s.as_bytes())))
        .collect()
}

/// Founder pedigree hashes without building the strand texts.
///
/// For founder `j` the hashed text is `prefix[j]` followed by, for each strand
/// (cis, then trans), `"1[" nrow ":" <one ASCII digit per marker> "]"` -- exactly
/// the text the R code assembles for a digit strand -- but the digits are fed to
/// the hash straight from the integer column, so no per-founder string exists.
/// `cis` and `trans` are `nrow` x `prefix.len()` column-major matrices holding
/// whole numbers 0..=9.
/// @noRd
#[extendr]
pub fn founder_hash_core(
    prefix: Vec<String>,
    cis: &[i32],
    trans: &[i32],
    nrow: i32,
) -> std::result::Result<Vec<String>, String> {
    let nrow = usize::try_from(nrow).map_err(|_| format!("nrow must be >= 0, got {}", nrow))?;
    let n = prefix.len();
    if nrow.checked_mul(n) != Some(cis.len()) || cis.len() != trans.len() {
        return Err(format!(
            "{} founders of {} markers need {} entries per strand, got {} and {}",
            n,
            nrow,
            nrow.saturating_mul(n),
            cis.len(),
            trans.len()
        ));
    }
    let header = format!("1[{}:", nrow);
    let mut out = Vec::with_capacity(n);
    for (j, pre) in prefix.iter().enumerate() {
        let mut h = fnv_update(FNV128_OFFSET, pre.bytes());
        for strand in [cis, trans] {
            h = fnv_update(h, header.bytes());
            let col = &strand[j * nrow..(j + 1) * nrow];
            if let Some(v) = col.iter().find(|&&v| !(0..=9).contains(&v)) {
                return Err(format!(
                    "strand values must be whole numbers 0..9, got {}",
                    v
                ));
            }
            h = fnv_update(h, col.iter().map(|&v| b'0' + v as u8));
            h = fnv_update(h, *b"]");
        }
        out.push(format!("{:032x}", h));
    }
    Ok(out)
}

extendr_module! {
    mod hash;
    fn stable_hash_core;
    fn founder_hash_core;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_input_is_the_offset_basis() {
        assert_eq!(fnv1a_128(b""), FNV128_OFFSET);
    }

    #[test]
    fn prime_is_two_pow_88_plus_two_pow_8_plus_0x3b() {
        assert_eq!(FNV128_PRIME, (1u128 << 88) + (1u128 << 8) + 0x3b);
    }

    #[test]
    fn known_answer_vectors() {
        // FNV-1a, 128 bit, from the reference test suite of the FNV
        // specification (RFC 9923): "a" and "foobar".
        assert_eq!(
            format!("{:032x}", fnv1a_128(b"a")),
            "d228cb696f1a8caf78912b704e4a8964"
        );
        assert_eq!(
            format!("{:032x}", fnv1a_128(b"foobar")),
            "343e1662793c64bf6f0d3597ba446f18"
        );
    }

    #[test]
    fn distinct_inputs_differ_and_repeat_equally() {
        assert_ne!(fnv1a_128(b"a"), fnv1a_128(b"b"));
        assert_eq!(fnv1a_128(b"founder|A|P1"), fnv1a_128(b"founder|A|P1"));
        assert_ne!(fnv1a_128(b"founder|A|P1"), fnv1a_128(b"founder|B|P1"));
    }

    #[test]
    fn shift_form_of_the_prime_matches_the_full_product() {
        let mut h = FNV128_OFFSET;
        for b in b"founder|A|P1|0110" {
            h ^= u128::from(*b);
            h = h.wrapping_mul(FNV128_PRIME);
        }
        assert_eq!(h, fnv1a_128(b"founder|A|P1|0110"));
    }

    #[test]
    fn founder_hash_equals_hashing_the_assembled_text() {
        // 2 founders x 3 markers, column-major
        let cis = [0, 1, 1, 9, 0, 3];
        let trans = [1, 1, 0, 0, 0, 0];
        let prefix = vec!["P1|".to_string(), "P2|".to_string()];
        let got = founder_hash_core(prefix, &cis, &trans, 3).unwrap();
        let want = |p: &str, c: &str, t: &str| {
            format!(
                "{:032x}",
                fnv1a_128(format!("{p}1[3:{c}]1[3:{t}]").as_bytes())
            )
        };
        assert_eq!(got[0], want("P1|", "011", "110"));
        assert_eq!(got[1], want("P2|", "903", "000"));
    }

    #[test]
    fn founder_hash_rejects_bad_input() {
        assert!(founder_hash_core(vec!["a".into()], &[0, 1], &[0], 2).is_err());
        assert!(founder_hash_core(vec!["a".into()], &[10], &[0], 1).is_err());
        assert!(founder_hash_core(vec!["a".into()], &[-1], &[0], 1).is_err());
    }
}
