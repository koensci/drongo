//! Single-pass spike-in normalization & microbial / viral / vector / cross-species QC
//! (`.microbial.tsv`) powered by [`genomics_qc::microbial`] and [`genomics_qc::vector_cassettes`],
//! with a thin [`build_microbial_screen`] adapter bridging [`MmapAnn`] -> [`MicrobialPanelView`].

pub use genomics_qc::microbial::{
    builtin_microbial_panel, builtin_microbial_screen, default_classify_spikein,
    default_classify_spikein as classify_spikein_kind, is_vector_taxon, summarize_microbial,
    write_microbial_tsv, MicrobialAccum, MicrobialPanelView, MicrobialQcReport,
    MicrobialScreenIndex, MicrobialTaxonInfo, MicrobialTaxonSummary, OwnedMicrobialPanel,
    SpikeInSpecies,
};
pub use genomics_qc::vector_cassettes::{BUILTIN_VECTOR_CASSETTES, GRCH38_COLLIDING_VECTOR_K21};

use crate::ann::{MicrobialCategory, MmapAnn};

/// Build a [`MicrobialScreenIndex`] combining the 17 built-in PerturbAtlas 21-mer cassettes
/// with the optional `.lann`/`.sann` microbial, viral, cross-species, and chromatin spike-in panel.
pub fn build_microbial_screen<'a>(ann: Option<&'a MmapAnn>) -> MicrobialScreenIndex<'a> {
    let panel = ann
        .filter(|a| !a.microbial_kmers().is_empty() && !a.microbial_taxa().is_empty())
        .map(|a| {
            let taxa = a
                .microbial_taxa()
                .iter()
                .map(|t| MicrobialTaxonInfo {
                    name: a.get_str(t.name).to_owned(),
                    accession: a.get_str(t.accession).to_owned(),
                    category: MicrobialCategory::from_u32(t.category),
                    indexed_kmers: t.indexed_kmers,
                })
                .collect();
            MicrobialPanelView {
                k: a.microbial_k(),
                stride_shift: a.microbial_stride_shift(),
                taxa,
                kmers: a.microbial_kmers(),
            }
        });
    MicrobialScreenIndex::new(panel, default_classify_spikein)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_builtin_vector_cassette_detection_and_rpm_floor() {
        let screen = build_microbial_screen(None);
        let mut acc = MicrobialAccum::new(0);
        let puro = BUILTIN_VECTOR_CASSETTES[0].2;
        for off in (0..puro.len() - 60).step_by(20) {
            screen.screen_unmapped_pair(&puro[off..off + 60], &[], &mut acc);
        }
        let rep = summarize_microbial(&screen, &acc, 100_000, SpikeInSpecies::Auto, 500);
        assert!(
            rep.vector_hits_summary.contains("PuroR_pac"),
            "expected PuroR_pac in {}",
            rep.vector_hits_summary
        );

        // NovaSeq index-hopping guard: same reads at 100M total depth (<1.0 RPM) downgrade to Trace
        let rep_hop = summarize_microbial(&screen, &acc, 100_000_000, SpikeInSpecies::Auto, 500);
        assert_eq!(rep_hop.vector_hits_summary, "None");
        assert!(rep_hop
            .all_detected
            .iter()
            .any(|r| r.name == "PuroR_pac" && r.status == "Trace"));
    }

    #[test]
    fn test_zero_paralog_crosstalk_between_cas9_and_cre_cassettes() {
        let screen = build_microbial_screen(None);
        for &(target, paralog) in &[
            ("SpCas9_core", "dCas9_Gilbert"),
            ("dCas9_Gilbert", "SpCas9_core"),
            ("Cre_P1", "iCre"),
            ("iCre", "Cre_P1"),
        ] {
            let seq = BUILTIN_VECTOR_CASSETTES
                .iter()
                .find(|c| c.0 == target)
                .unwrap()
                .2;
            let mut acc = MicrobialAccum::new(0);
            for off in (0..seq.len() - 75).step_by(25) {
                screen.screen_unmapped_pair(&seq[off..off + 75], &[], &mut acc);
            }
            let rep = summarize_microbial(&screen, &acc, 100_000, SpikeInSpecies::Auto, 500);
            assert!(rep.vector_hits_summary.contains(target));
            assert!(
                !rep.all_detected.iter().any(|r| r.name == paralog),
                "{target} cross-talked into {paralog}"
            );
        }
    }
}
