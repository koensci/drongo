//! Pure-Rust BGZF (Blocked GNU Zip Format, SAMv1 spec) streaming writer re-exported
//! from [`genomics_core::io::bgzf`], producing `.fragments.bed.gz`, `.pairs.gz`, and
//! `.variants.vcf.gz` files that are simultaneously standard `gzip` readable AND directly
//! `tabix`-indexable.

pub use genomics_core::io::bgzf::{
    compress_bgzf_block, BgzfWriter, BGZF_EOF_BLOCK, BGZF_MAX_BLOCK_SIZE,
};

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::read::MultiGzDecoder;
    use flate2::Compression;
    use std::io::{Read, Write};

    #[test]
    fn test_bgzf_roundtrip_and_eof_marker() {
        let mut payload = Vec::new();
        for i in 0..20_000u32 {
            writeln!(payload, "chr1\t{}\t{}\t.\t1", i * 10, i * 10 + 150).unwrap();
        }
        let mut out = Vec::new();
        {
            let mut w = BgzfWriter::new(&mut out, Compression::fast());
            w.write_all(&payload).unwrap();
            w.finish().unwrap();
        }
        assert_eq!(&out[0..4], &[0x1f, 0x8b, 0x08, 0x04]);
        assert_eq!(&out[12..14], b"BC");
        assert_eq!(&out[out.len() - 28..], &BGZF_EOF_BLOCK);

        let mut dec = MultiGzDecoder::new(&out[..]);
        let mut decoded = Vec::new();
        dec.read_to_end(&mut decoded).unwrap();
        assert_eq!(decoded, payload);
    }
}
