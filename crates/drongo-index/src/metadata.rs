//! Built-in GRCh38 biological metadata embedded into `.didx v1`:
//! - Autosomal centromere midpoints (p/q arm split)
//! - Non-PAR `chrX` and X-degenerate MSY `chrY` sex-dosage regions (excluding XTR & ampliconic palindromes)
//! - Curated focal TSGs (hom-del) and oncogenes (ecDNA amplicons)
//! - Curated non-coding regulatory mutation hotspots (`TERT` promoter C228T/C250T, `PLEKHS1`, `SDHD`, `LMO1`, `TAL1`, etc.)
//! - 18 core NIST STRBase GRCh38 forensic STR loci (`AMEL` + 17 ATCC/PowerPlex/CODIS autosomal STRs)

/// Standard GRCh38 autosomal centromere midpoints (1-based, matching Loris `cnv.rs`).
pub fn grch38_centromere(canon_loris_chrom: &str) -> u32 {
    match canon_loris_chrom {
        "1" => 123_400_000,
        "2" => 93_900_000,
        "3" => 90_900_000,
        "4" => 50_000_000,
        "5" => 48_800_000,
        "6" => 59_800_000,
        "7" => 60_100_000,
        "8" => 45_200_000,
        "9" => 43_000_000,
        "10" => 39_800_000,
        "11" => 53_400_000,
        "12" => 35_500_000,
        "13" => 17_700_000,
        "14" => 17_200_000,
        "15" => 19_000_000,
        "16" => 36_800_000,
        "17" => 25_100_000,
        "18" => 18_500_000,
        "19" => 26_200_000,
        "20" => 28_100_000,
        "21" => 12_000_000,
        "22" => 15_000_000,
        "X" => 60_600_000,
        "Y" => 10_400_000,
        _ => 0,
    }
}

/// GRCh38 non-PAR `chrX` interval (0-based half-open `[start, end)`).
pub const GRCH38_CHRX_NON_PAR: (u32, u32) = (2_781_480, 155_701_382);

/// GRCh38 high-confidence X-degenerate MSY `chrY` intervals (0-based half-open `[start, end)`),
/// strictly excluding PAR1 (`< 2.78 Mb`), the X-transposed region (`2.90–6.65 Mb`, >98.7% identical
/// to `Xq21.3`), pericentromeric satellite (`10.0–12.6 Mb`), and Yq ampliconic palindromes (`> 16.0 Mb`).
pub const GRCH38_CHRY_MSY_XDEG: &[(u32, u32)] = &[
    (2_781_480, 2_900_000),  // SRY / RPS4Y1 / ZFY proximal Yp
    (6_650_000, 10_000_000), // AMELY / TBL1Y / PRKY-free / USP9Y-flank Yp
    (12_600_000, 16_000_000), // DDX3Y / UTY / TMSB4Y / KDM5D / EIF1AY proximal Yq
];

#[inline]
pub fn is_grch38_chry_msy_xdeg(start: u32, end: u32) -> bool {
    GRCH38_CHRY_MSY_XDEG
        .iter()
        .any(|&(s, e)| start >= s && end <= e)
}

#[inline]
pub fn is_grch38_chrx_non_par(start: u32, end: u32) -> bool {
    start >= GRCH38_CHRX_NON_PAR.0 && end <= GRCH38_CHRX_NON_PAR.1
}

/// Curated cancer driver genes annotated onto 25 kb / 100 kb CNV bins (`(canon_chrom, start, end, gene, is_tsg)`).
pub const BUILTIN_CNV_DRIVERS: &[(&str, u32, u32, &str, bool)] = &[
    // Tumor suppressor genes (focal homozygous deletions)
    ("9", 21_967_751, 21_995_301, "CDKN2A", true),
    ("10", 87_863_113, 87_971_930, "PTEN", true),
    ("13", 48_303_747, 48_481_890, "RB1", true),
    ("17", 7_661_779, 7_687_538, "TP53", true),
    ("17", 31_094_927, 31_377_677, "NF1", true),
    ("1", 26_696_031, 26_782_104, "ARID1A", true),
    ("3", 52_401_008, 52_410_008, "BAP1", true),
    ("18", 51_028_394, 51_085_045, "SMAD4", true),
    ("13", 32_315_086, 32_400_266, "BRCA2", true),
    ("17", 43_044_295, 43_170_245, "BRCA1", true),
    ("19", 1_205_798, 1_228_434, "STK11", true),
    ("11", 108_222_484, 108_369_102, "ATM", true),
    // Oncogenes (ecDNA / focal amplicons)
    ("2", 15_940_550, 15_947_007, "MYCN", false),
    ("7", 55_019_017, 55_211_628, "EGFR", false),
    ("8", 127_735_434, 127_742_951, "MYC", false),
    ("12", 68_808_172, 68_850_686, "MDM2", false),
    ("12", 57_747_727, 57_756_013, "CDK4", false),
    ("11", 69_641_156, 69_654_474, "CCND1", false),
    ("17", 39_700_064, 39_728_658, "ERBB2", false),
    ("7", 116_672_196, 116_798_377, "MET", false),
    ("8", 38_411_138, 38_468_834, "FGFR1", false),
    ("12", 25_205_246, 25_250_929, "KRAS", false),
    ("19", 29_811_991, 29_824_312, "CCNE1", false),
    ("1", 204_516_379, 204_558_120, "MDM4", false),
];

/// Curated GRCh38 non-coding regulatory mutation hotspots (1-based genomic coordinates, `+`-strand alleles).
/// Includes `TERT` promoter C228T (`chr5:1,295,113 G>A`) & C250T (`chr5:1,295,135 G>A`), `PLEKHS1`,
/// `SDHD`, `WDR74`, `DPH3`, `LMO1` enhancer SNV, and `TAL1` neo-enhancer insertion window.
pub struct BuiltinRegHotspot {
    pub chrom: &'static str,
    pub pos_1based: u32,
    pub ref_base: u8,
    pub alt_base: u8,
    pub is_indel_window: bool,
    pub gene: &'static str,
    pub label: &'static str,
}

pub const BUILTIN_REG_HOTSPOTS: &[BuiltinRegHotspot] = &[
    BuiltinRegHotspot {
        chrom: "5",
        pos_1based: 1_295_113,
        ref_base: b'G',
        alt_base: b'A',
        is_indel_window: false,
        gene: "TERT",
        label: "TERT_promoter_C228T",
    },
    BuiltinRegHotspot {
        chrom: "5",
        pos_1based: 1_295_135,
        ref_base: b'G',
        alt_base: b'A',
        is_indel_window: false,
        gene: "TERT",
        label: "TERT_promoter_C250T",
    },
    BuiltinRegHotspot {
        chrom: "5",
        pos_1based: 1_295_114,
        ref_base: b'G',
        alt_base: b'A',
        is_indel_window: false,
        gene: "TERT",
        label: "TERT_promoter_CC228TT",
    },
    BuiltinRegHotspot {
        chrom: "10",
        pos_1based: 113_751_831,
        ref_base: b'G',
        alt_base: b'A',
        is_indel_window: false,
        gene: "PLEKHS1",
        label: "PLEKHS1_promoter_hotspot1",
    },
    BuiltinRegHotspot {
        chrom: "10",
        pos_1based: 113_751_834,
        ref_base: b'C',
        alt_base: b'T',
        is_indel_window: false,
        gene: "PLEKHS1",
        label: "PLEKHS1_promoter_hotspot2",
    },
    BuiltinRegHotspot {
        chrom: "11",
        pos_1based: 112_086_562,
        ref_base: b'C',
        alt_base: b'T',
        is_indel_window: false,
        gene: "SDHD",
        label: "SDHD_promoter_ETS",
    },
    BuiltinRegHotspot {
        chrom: "3",
        pos_1based: 16_264_979,
        ref_base: b'C',
        alt_base: b'T',
        is_indel_window: false,
        gene: "DPH3",
        label: "DPH3_promoter_ETS",
    },
    BuiltinRegHotspot {
        chrom: "11",
        pos_1based: 8_268_909,
        ref_base: b'G',
        alt_base: b'A',
        is_indel_window: false,
        gene: "LMO1",
        label: "LMO1_enhancer_MYB",
    },
    BuiltinRegHotspot {
        chrom: "1",
        pos_1based: 47_239_296,
        ref_base: b'A',
        alt_base: b'A',
        is_indel_window: true,
        gene: "TAL1",
        label: "TAL1_superenhancer_ins",
    },
];

/// Definition of one core GRCh38 NIST STRBase forensic STR locus (`AMEL` + 17 ATCC/CODIS loci).
/// Coordinates are 0-based half-open `[repeat_start, repeat_end)` on GRCh38.
pub struct BuiltinStrLocus {
    pub name: &'static str,
    pub chrom: &'static str,
    pub repeat_start: u32,
    pub repeat_end: u32,
    pub motif_len: u8,
    pub ref_allele_int: u8,
    pub ref_allele_micro: u8,
    pub is_amel: bool,
    pub is_compound: bool,
}

pub const BUILTIN_STR_LOCI_GRCH38: &[BuiltinStrLocus] = &[
    // AMELX intron 1 6-bp deletion locus (chrX: 106 bp amplicon vs chrY: 112 bp amplicon)
    BuiltinStrLocus {
        name: "AMEL",
        chrom: "X",
        repeat_start: 11_296_840,
        repeat_end: 11_296_860,
        motif_len: 0,
        ref_allele_int: 0,
        ref_allele_micro: 0,
        is_amel: true,
        is_compound: false,
    },
    BuiltinStrLocus {
        name: "CSF1PO",
        chrom: "5",
        repeat_start: 150_076_323,
        repeat_end: 150_076_375,
        motif_len: 4,
        ref_allele_int: 13,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: false,
    },
    BuiltinStrLocus {
        name: "D5S818",
        chrom: "5",
        repeat_start: 123_775_555,
        repeat_end: 123_775_599,
        motif_len: 4,
        ref_allele_int: 11,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: false,
    },
    BuiltinStrLocus {
        name: "D7S820",
        chrom: "7",
        repeat_start: 84_160_225,
        repeat_end: 84_160_277,
        motif_len: 4,
        ref_allele_int: 13,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: false,
    },
    BuiltinStrLocus {
        name: "D13S317",
        chrom: "13",
        repeat_start: 82_148_024,
        repeat_end: 82_148_068,
        motif_len: 4,
        ref_allele_int: 11,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: false,
    },
    BuiltinStrLocus {
        name: "D16S539",
        chrom: "16",
        repeat_start: 86_352_701,
        repeat_end: 86_352_745,
        motif_len: 4,
        ref_allele_int: 11,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: false,
    },
    BuiltinStrLocus {
        name: "TH01",
        chrom: "11",
        repeat_start: 2_171_087,
        repeat_end: 2_171_115,
        motif_len: 4,
        ref_allele_int: 7,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: false,
    },
    BuiltinStrLocus {
        name: "TPOX",
        chrom: "2",
        repeat_start: 1_489_652,
        repeat_end: 1_489_684,
        motif_len: 4,
        ref_allele_int: 8,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: false,
    },
    BuiltinStrLocus {
        name: "vWA",
        chrom: "12",
        repeat_start: 5_983_976,
        repeat_end: 5_984_044,
        motif_len: 4,
        ref_allele_int: 17,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: true,
    },
    BuiltinStrLocus {
        name: "D3S1358",
        chrom: "3",
        repeat_start: 45_540_738,
        repeat_end: 45_540_802,
        motif_len: 4,
        ref_allele_int: 16,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: true,
    },
    BuiltinStrLocus {
        name: "D8S1179",
        chrom: "8",
        repeat_start: 124_894_864,
        repeat_end: 124_894_916,
        motif_len: 4,
        ref_allele_int: 13,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: true,
    },
    BuiltinStrLocus {
        name: "D18S51",
        chrom: "18",
        repeat_start: 63_281_666,
        repeat_end: 63_281_738,
        motif_len: 4,
        ref_allele_int: 18,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: false,
    },
    BuiltinStrLocus {
        name: "D19S433",
        chrom: "19",
        repeat_start: 29_926_233,
        repeat_end: 29_926_289,
        motif_len: 4,
        ref_allele_int: 14,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: true,
    },
    BuiltinStrLocus {
        name: "D21S11",
        chrom: "21",
        repeat_start: 19_181_972,
        repeat_end: 19_182_099,
        motif_len: 4,
        ref_allele_int: 29,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: true,
    },
    BuiltinStrLocus {
        name: "D2S1338",
        chrom: "2",
        repeat_start: 218_014_857,
        repeat_end: 218_014_949,
        motif_len: 4,
        ref_allele_int: 23,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: true,
    },
    BuiltinStrLocus {
        name: "FGA",
        chrom: "4",
        repeat_start: 154_587_735,
        repeat_end: 154_587_823,
        motif_len: 4,
        ref_allele_int: 22,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: true,
    },
    BuiltinStrLocus {
        name: "Penta_D",
        chrom: "21",
        repeat_start: 43_636_207,
        repeat_end: 43_636_272,
        motif_len: 5,
        ref_allele_int: 13,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: false,
    },
    BuiltinStrLocus {
        name: "Penta_E",
        chrom: "15",
        repeat_start: 96_831_014,
        repeat_end: 96_831_039,
        motif_len: 5,
        ref_allele_int: 5,
        ref_allele_micro: 0,
        is_amel: false,
        is_compound: false,
    },
];
