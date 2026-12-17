# Drongo

<img src="docs/figures/drongo_logo.png" align="right" width="165" alt="Drongo logo" />

**Pure-Rust, zero-BAM, single-pass genomic profiler and sample authenticator for short-read chromatin sequencing (ATAC-seq, CUT&RUN, CUT&Tag, ChIP-seq, Hi-C, Micro-C, HiChIP, and low-pass DNA/Input/IgG).**

`drongo` is the chromatin & 3D-genome counterpart to [**`loris`**](https://github.com/koensci/loris) (RNA-seq genomic profiling), [**`langur`**](https://github.com/koensci/langur) (RNA splicing/APA/expression), [**`spurfowl`**](https://github.com/koensci/spurfowl) (WES & targeted DNA panel profiling), and [**`lanceotron-rs`**](https://github.com/koensci/lanceotron-rs) (deep-learning peak calling). Built in 100% safe pure Rust (`#![forbid(unsafe_code)]`, zero direct `memmap2`), zero external runtime binaries, and strict bitwise determinism across thread counts (`-t 1 == -t 8 == -t 16`).

<br clear="right" />

---

## Why Drongo?

Traditional chromatin and 3D-genome pipelines chain 8–10 external tools (`chromap`/`bowtie2`/`bwa-mem` + `samtools` + `Picard` + `pairtools` + `deepTools bamCoverage` + `ataqv` + `Somalier` + `Kraken2` + `CNVkit` + `GATK` + `WASP`) and burn tens of gigabytes of temporary BAM I/O.

**Drongo v0.3.1** beats `chromap` on wall-clock speed across **ATAC-seq, CUT&RUN, ChIP-seq, and in situ Hi-C** while using **11–25× less dirty RAM** and **retaining base-level alignment information in memory during Pass 1** — emitting analysis-ready BGZF `.fragments.bed.gz` or 4DN `.pairs.gz`, CPM or spike-in-normalized `.bedGraph.gz` / BigWig v4 `.bw` tracks, ENCODE/4DN chromatin & Hi-C QC, `P(s)` contact decay, translocation & ecDNA trans-hub calls, built-in zero-setup DepMap cell-line authentication & *Mycoplasma*/viral/17-cassette vector screening, 18-locus forensic STRs, off-peak DNA CNVs/HomDels/ecDNA, accessible-region variants, and native whole-genome WASP ASCA/ASB in **one zero-BAM pass**.

### Explicit Peak-Calling & Matrix Boundary
Drongo intentionally does **not** compete with dedicated publication peak callers (`lanceotron-rs`, `MACS3`, `SEACR`, `GoPeaks`) or 3D loop/TAD callers (`cooler`, `Juicer`, `mustache`). Instead:
- Emit coordinate-sorted BGZF **`.fragments.bed.gz`** and optional CPM / spike-in-normalized **`.bedGraph.gz` / `.bw`** (UCSC BigWig v4) ready to pipe straight into `lanceotron-rs`, `MACS3`, `SEACR`, or `DiffBind`.
- Under `--assay hic | microc | hichip`, emit coordinate-sorted, `±wobble` deduplicated 4DN BGZF **`.pairs.gz`** ready to load directly into `cooler cload pairs` / `pairix` / `Juicer`, alongside `.hic_qc.tsv`, `.ps_curve.tsv`, and `.trans_hubs.tsv`.
- Run a fast (`< 0.3 s`) internal enriched-window pass strictly to compute **FRiP**, mask peaks for off-peak DNA CNV calling, and focus variant/ASCA calling.
- Accept an optional **`--peaks <bed>`** flag to scope FRiP, variant calling, and WASP ASCA/ASB to an external `lanceotron-rs` / `MACS3` / `SEACR` peak set.

---

## Benchmarks vs. `chromap` (Apple M4 Max, GRCh38, `-t 16`, Warm Cache)

### 1. Full-Depth 4-Assay Public K562 Validation (145.4M Read Pairs)

Every Drongo run below executes the **full `--db loris_grch38_v4_full.lann` zero-BAM stack** (BGZF fragments/pairs, PCR/wobble dedup, ENCODE/4DN QC, DepMap auth, sex dosage, spike-in/microbial/17-cassette vector screen, CNV/HomDel/ecDNA, variants/VCF, WASP, and 18-locus STRs) against `chromap` (`-t 16`, BED/pairs only; `--trim-adapters -q 20` on CUT&RUN, `--trim-adapters` on ChIP-seq):

| Assay & Public SRR | Depth | Drongo Wall | `chromap` Wall | Speedup | Drongo Dirty RAM | `chromap` Dirty RAM | `chr1` Exact / Hi-C `r` | `lanceotron-rs` Peaks (`≥ 0.5`) | Peak Overlap (bp Jaccard) | Auth (`K-562`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **CUT&RUN H3K4me3** (`SRR38445670`) | 13.27M × 50 bp | **6.36 s** | 17.58 s | **2.76×** | **1.13 GiB** | 18.5 GiB | **98.3% / 98.8%** | 11,925 / 12,079 | **93.7% / 95.4%** (`0.900`) | `LOD=14.4` |
| **CUT&RUN CTCF** (`SRR38445663`) | 6.43M × 51 bp | **4.10 s** | 12.21 s | **2.98×** | **0.74 GiB** | 18.3 GiB | **97.9% / 97.6%** | 17,789 / 17,780 | **94.2% / 94.2%** (`0.881`) | `LOD=16.1` |
| **ChIP-seq CTCF** (`SRR36947330`) | 18.21M × 100 bp | **28.32 s** | 60.51 s | **2.14×** | **1.23 GiB** | 19.4 GiB | **97.6%** (±10 bp **99.1%**) | 23,103 / 23,142 | **96.2% / 96.3%** (`0.856`) | `LOD=26.0` |
| **Full ATAC-seq** (`SRR41301417`) | 66.78M × 151 bp | **101.33 s** | 131.83 s | **1.30×** | **1.84 GiB** | 21.4 GiB | **99.4%** (±10 bp **99.6%**) | 38,161 / 37,984 | **95.7% / 94.9%** (`0.881`) | `LOD=24.2` |
| **In Situ Hi-C** (`SRR1658695`, Rao MboI) | 40.70M × 101 bp | **118.38 s** | 153.83 s¹ | **1.30×** | **1.72 GiB** | 19.6 GiB | **`r = 0.99941`** (100 kb cis) | `34.54M` deduped vs `32.22M` raw | `BCR-ABL1`: `12,009` vs `12,065` | `LOD=29.9` |

*¹ `chromap --preset hic` writes uncompressed `.pairs` with PCR deduplication disabled (`Won't remove PCR duplicates`); Drongo writes sorted BGZF `.pairs.gz` with 2-pass `±3 bp` wobble dedup matching `pairtools dedup --max-mismatch 3`.*

### 2. Biological Hallmarks Recovered Automatically Across All 4 K562 Studies
* **Hi-C Translocations & Amplicons (`SRR1658695`):** #1 `Translocation_Candidate` = **`chr9:130–132 Mb (ABL1)` ↔ `chr22:22–24 Mb (BCR)` (`52.5×` fold, `28.5×` local fold)**, plus the 3-way K562 `t(9;13;22)` co-amplicon (`34.7×` / `24.3×`), `t(3;10)` (`30.6×`), `t(6;16)` (`36.4×`), `t(12;21)` (`39.8×`), **`ABL1` `ecDNA_TransHub`** (`Est_CN = 17.65×`, `monoallelic_BAF = 0.885`, `trans_Z = 17.90`), and the canonical 9p21 **`CDKN2A` `Focal_HomDel`** (`4.4 Mb`, `Est_CN = 0.01`, `Log2R = −8.49`).
* **Spike-In & Engineering Vector QC:** Auto-detected the real ***Drosophila melanogaster* spike-in** in `SRR41301417` (`69,225` unique reads, `SpikeIn_Active`) and the real CRISPR/lentiviral cassettes in `SRR36947330` (`SpCas9_core`, `PuroR_pac`, `G418R_neo`, `EGFP`, `mCherry`, `WPRE`, `84–99%` breadth) with **0 false hits** on unmodified Rao 2014 Hi-C.
* **2M PE ATAC Micro-Benchmark (`EV_N_2_2M`, `-t 16`):** **`2.39 s`** default (**837k PE pairs/sec**, **4.8× faster than `chromap`'s `11.47 s`**, `336 MB` dirty RAM, `−51.5%` retired instructions vs v0.1.0).
* **Strict Bitwise Thread Determinism (`-t 1 == -t 8 == -t 16`):** 100% SHA-256 bit-identical across all linear (13/13) and Hi-C (15/15) outputs (differing only in `Elapsed_Secs` and output sample prefix).
* **What's New in v0.3.1:** Upgraded to `genomics-rs` `0.1.2`: canonical **`.gann v1` (`GENANN01`)** databases via shared `genomics_anno::build` (with backwards-compatible `.lann`/`.sann` reading), **built-in zero-setup DepMap (180 SNPs × 1,042 lines) + 8 *Mycoplasma* / 6 virus / 17-cassette vector QC** enabled by default (`--no-qc` to opt out, `-d <.gann>` for full override), unified 2-line deterministic `.qc.tsv` and shared `cohort-qc` (`-i`, `--kinship-min-dp`, `--min-shared-sites`, emitting `.cohort_{qc,kinship,swaps}.tsv`), harmonized CLI flags (`-d/--db`, `--cell-lines-gt`, `--cell-lines-meta`, `--microbial-stride-shift`), and GitHub Actions CI + 4-target prebuilt release workflows.

---

## Architecture & 8 Integrated Modules

1. **Whole-Genome Memory-Mapped Index & Paired-End Mapper (`drongo index`, `drongo profile`)**
   - Zero-copy `mmap` `.didx v1` index (`~4.5 GB` on GRCh38) embedding canonical minimizers, 2-bit packed genome, GTF TSS sites, ENCODE blacklist, `25 kb` & `100 kb` GC/mappability bins, 18 forensic STR anchors, curated non-coding regulatory hotspots (`TERT` C228T/C250T, `PLEKHS1`, `WDR74`, `SDHD`, `DPH3`, `LMO1`, `TAL1`), and optional **co-indexed spike-in genomes** (`--spikein ecoli=ecoli.fa --spikein dm6=dm6.fa`).
   - Assay-aware presets (`--assay atac | cutrun | cuttag | chip | wgs | hic | microc | hichip`), Wave-0 automatic 3'-adapter / NovaSeq poly-G / PE dovetail trimming, branchless 3-phase MLP `lookup_batch` + 2-batch strided probing, provably paralog-safe F1R2/F2R1 anchored mate fast-path (`scan_probes_16` NEON), word-packed 2-bit XOR Hamming + NEON interior-specialized Kogge-Stone banded Gotoh DP, triple-buffered parallel R1/R2 gzip wave I/O, 512-pair sub-chunking with dedicated merge thread, and unshifted internal coordinates with Tn5 `+4/-5` shift applied strictly on BED/track export.
   - Native BGZF **`.fragments.bed.gz`**, **`.bedGraph.gz`**, UCSC **BigWig v4 `.bw`**, and **`.chromatin_qc.tsv`** (insert-size NFR/mono-/di-/tri-nucleosome periodicity, ENCODE TSS enrichment, `chrM %`, NRF/PBC1/PBC2 complexity, internal-window & external-peak FRiP).

2. **3D Chromatin Conformation: Hi-C, Micro-C, Omni-C & HiChIP (`--assay hic | microc | hichip`)**
   - Multi-segment chimeric ligation-junction aligner (packed 8-byte `u64` seed hits, half-aware Pass-B repeat rescue, inline top-5 left/right cluster selection, walk-aware `5unique` / `5any` / `all` / `mask` policies, per-segment MAPQ & clip-stripped downstream slicing).
   - Bounded-RAM external k-way merge sort (`--max-hic-mem-mb`, default `2048 MB`) + 2-pass `±wobble` 2D PCR/optical deduplication (`--hic-dedup-wobble 3`, matching `pairtools dedup --max-mismatch 3`).
   - Emits 4DN v1.0.0 BGZF **`.pairs.gz`** (optional WASP-verified `allele1`/`allele2` columns via `--emit-allele-pairs`), **`.hic_qc.tsv`** (`UU`/`UR`/`RU`/`WW`/`MU`/`UM`/`MM`/`NU`/`UN`/`NN`, `cis`/`trans`/`cis≥20kb`), **`.ps_curve.tsv`** (`log10` contact decay & local slope), and **`.trans_hubs.tsv`** (`2×2 Mb` inter-chromosomal translocations + `ecDNA_TransHub` co-localization), plus streaming zero-`UniqueFragment` DNA sex, CNV/HomDel/amplicon, variant, STR, and DepMap authentication in the exact same single pass.

3. **Spike-In Normalization & Microbial / Viral / 17-Cassette Vector Screen (`.microbial.tsv`)**
   - Supports both co-aligned spike-in genomes in `.didx` and deduplicated unmapped-read k-mer spike-ins (*E. coli*, *S. cerevisiae*, *Drosophila melanogaster*), emitting exact `SpikeIn_Scale_Factor = 10_000 / Unique_SpikeIn_Reads` used directly for `.bedGraph.gz`/`.bw` normalization and `drongo compare`.
   - **Zero-setup built-in QC (enabled by default, no `-d` needed):** screens unmapped reads via `genomics-qc`'s embedded 8 *Mycoplasma* + 6 oncogenic/lab viruses (`EBV`, `HPV16/18`, `SV40`, `HBV`, `Sendai`) + **17-cassette PerturbAtlas engineering/selection panel** (`PuroR_pac`, `BlastR_bsd`, `G418R_neo`, `HygroR_hph`, `EGFP`, `mCherry`, `WPRE`, `SpCas9_core`, `dCas9_Gilbert`, `3xHA_tag`, `3xFLAG_tag`, `Firefly_Luc2`, `Cre_P1`, `iCre`, `rtTA3`, `mAID_IAA17`, `mTagBFP2`), fronted by a 64 KiB blocked Bloom filter with GRCh38 subtraction and a `1.0 RPM` NovaSeq index-hopping guard. Pass `-d <.gann>` for the full gnomAD / spike-in / *Mus musculus* panel, or `--no-qc` to disable built-in QC.

4. **Cell-Line Authentication, Sex Dosage & Cross-Assay Kinship (`.fingerprint.tsv`, `.fp_sites.tsv.gz`, `drongo cohort-qc`)**
   - **Zero-setup built-in DepMap/CCLE authentication (`180` GRCh38 SNPs × `1,042` cell lines)** runs automatically by default when `-d` is omitted (`--no-qc` to opt out); pass `-d <.gann>` (or legacy `.lann`/`.sann`) to add full gnomAD common-BAF sites for broadened single-pass VerifyBamID `Contam_Alpha` MLE and WASP ASCA/ASB.
   - SNP-independent autosomal-normalized `chrX`/`chrY` MSY DNA sex dosage (accurate even at `< 200k` reads on `IgG`/`HA` CUT&RUN).
   - Emits **standardized SAMv1 BGZF `.fp_sites.tsv.gz`** and unified 2-line horizontal **`.qc.tsv`** so `drongo cohort-qc` (or `loris cohort-qc` / `spurfowl cohort-qc`) builds a **3-way cross-assay donor kinship matrix across RNA-seq + WES/DNA + ATAC-seq + CUT&RUN + ChIP-seq + Hi-C** in one command.

5. **In Silico 18-Locus Forensic STR Profiling (`.str.tsv`, `drongo str-merge`)**
   - Direct spanning-read (and PE-stitched) repeat-length genotyping across `AMEL` + 17 core ATCC/PowerPlex/CODIS autosomal STRs (`CSF1PO`, `D5S818`, `D7S820`, `D13S317`, `D16S539`, `TH01`, `TPOX`, `vWA`, `D3S1358`, `D8S1179`, `D18S51`, `D19S433`, `D21S11`, `D2S1338`, `FGA`, `Penta D`, `Penta E`) with microvariant support (`TH01 9.3`) and multi-library pooling (`drongo str-merge`).

6. **Off-Peak DNA CNVs, LOH, Focal HomDels & Putative ecDNA (`.cnv.{arms,segments,amplicons}.tsv`)**
   - Off-peak background binning (`100 kb` or adaptive `500 kb`; full fragments under `--assay wgs`/`hic`/`microc`), adaptive mappability masking, GC-stratified normalization, and an iterative purity/ploidy-aware **7-state Beta-Binomial Viterbi HMM** (`HomDel`, `HemDel`, `Neutral`, `cnLOH`, `Gain_2_1`, `BalGain_2_2`, `Amp_High`).
   - `25 kb` focal detector separating **Putative ecDNA / Focal Amplicons** (off-peak `Log2R`, flank drop-off, monoallelic BAF, and deduplicated outward-facing `RF` circularization pairs or Hi-C trans-hubs) from diploid super-enhancers, plus depth- and flank-gated **Focal HomDels** (`CDKN2A`, `PTEN`, `RB1`).

7. **Accessible-Region SNVs, Left-Normalized Indels & Regulatory Hotspots (`.variants.{tsv,vcf}.gz`)**
   - Pass-1 mismatch/indel extraction with PE discordant-overlap filtering, Tan et al. (2015) left-normalization, 256-way sharded singleton promotion, exact `O(F + Q)` sequenced-base `DP` sweep, Beta-Binomial Phred `QUAL`, DNA artifact filters (`Blacklist`, `LowDepth`, `LowVaf`, `LowQual`, `LowBQ`, `EndDistBias`, `LowFragDiv`, `OrientationBias`, `Homopolymer`), scoped to internal windows or `--peaks <bed>` plus curated regulatory & cancer hotspots.

8. **Native Whole-Genome WASP ASCA/ASB & Paired Comparison (`.asca.snps.tsv.gz`, `drongo compare`)**
   - Selective whole-genome WASP allele-flip verification across all `2^m - 1` (`m <= 4`) SNP combinations + sample-calibrated `(p0_hat, rho_hat)` Beta-Binomial LRT & autosomal BH FDR.
   - `drongo compare` performs paired Case-vs-Control comparison: same-donor kinship check, `Acquired` / `Clonal_Expansion` / `Lost_or_Depleted` / `Control_Inaccessible` variant classification, control-anchored arm CNV + `Delta_BAF` LOH, differential ASCA, and spike-in or CPM normalized chromatin signal shift.

---

## Installation

### From crates.io
Requires Rust `>= 1.87`, `cmake`, and a C compiler (for `zlib-ng` decompression):
```bash
cargo install drongo
```

### From Source
```bash
git clone https://github.com/koensci/drongo.git
cd drongo
cargo build --release
./target/release/drongo --help
```

---

## Quick Start

```bash
# 1. Build whole-genome .didx v1 index (with optional GTF TSSs, blacklist, and co-indexed spike-ins)
drongo index -t 16 \
  --fasta GRCh38.fa.gz \
  --gtf gencode.v49.basic.annotation.gtf.gz \
  --blacklist hg38-blacklist.v2.bed.gz \
  --spikein ecoli=ecoli_K12.fa.gz \
  -o grch38.didx

# 2. Single-pass ATAC-seq profiling + BigWig v4 + DepMap auth + microbial/vector QC + CNVs + variants + WASP ASCA
drongo profile -t 16 \
  -x grch38.didx \
  -d grch38_full.gann \
  --assay atac \
  --emit-bigwig \
  -1 sample_R1.fastq.gz \
  -2 sample_R2.fastq.gz \
  -o results/SAMPLE

# 3. Pipe Drongo's fragments (or BigWig) straight into lanceotron-rs for deep-learning peak calling
lanceotron-rs callPeaks results/SAMPLE.fragments.bed.gz -c 0.5 -o results/SAMPLE_peaks.tsv

# 4. CUT&RUN with automatic spike-in track normalization and SEACR-ready bedGraph
drongo profile -t 16 \
  -x grch38.didx \
  -d grch38_full.gann \
  --assay cutrun \
  --emit-bedgraph --emit-bigwig \
  -1 cutrun_R1.fastq.gz -2 cutrun_R2.fastq.gz \
  -o results/CUTRUN_H3K4me3

# 5. Single-pass Hi-C / Micro-C / HiChIP: 4DN .pairs.gz + ±3bp wobble dedup + P(s) + trans-SV/ecDNA + DepMap/CNV
drongo profile -t 16 \
  -x grch38.didx \
  -d grch38_full.gann \
  --assay hic \
  --walks-policy 5unique \
  --hic-dedup-wobble 3 \
  -1 hic_R1.fastq.gz -2 hic_R2.fastq.gz \
  -o results/HIC_SAMPLE

# 6. Unified cross-assay kinship across Drongo chromatin/Hi-C + Loris RNA-seq + Spurfowl WES/DNA + Langur
drongo cohort-qc \
  -i results/atac_profiles/ results/cutrun_profiles/ results/hic_profiles/ results/loris_rnaseq_profiles/ results/spurfowl_wes_profiles/ \
  --kinship-min-dp 3 \
  --min-shared-sites 15 \
  -o results/cohort

# 7. Pool STRs across shallow libraries (e.g. IgG + HA + ATAC)
drongo str-merge -x grch38.didx --inputs results/IgG.str.tsv results/ATAC.str.tsv -o results/pooled.str.tsv

# 8. Paired Case-vs-Control comparison (treatment vs. control / resistant vs. parental)
drongo compare \
  --case results/RESISTANT \
  --control results/PARENTAL \
  --peaks consensus_peaks.bed \
  -o results/RES_vs_PAR
```

### Zero-Temp-Disk Streaming from `sracha`
```bash
sracha fastq RUN.sra --split interleaved --qual-defline '+' -t 4 -Z --no-progress \
  | drongo -t 12 profile -x grch38.didx -d grch38_full.gann \
      --assay atac --interleaved -1 - --sample-name RUN --emit-bigwig -o results/RUN
```

---

## Output Files

| Output File | Description |
|---|---|
| `<prefix>.fragments.bed.gz` | Coordinate-sorted BGZF nuclear fragments (`+4/-5` shifted for ATAC/CUT&Tag) |
| `<prefix>.pairs.gz` | Coordinate-sorted, `±wobble`-deduped 4DN v1.0.0 BGZF contact pairs (`--assay hic\|microc\|hichip`; optional `allele1`/`allele2`) |
| `<prefix>.bedGraph.gz` / `.bw` | Raw, CPM, or spike-in-normalized coverage tracks (SEACR / LanceOtron / IGV ready) |
| `<prefix>.chromatin_qc.tsv` | Insert-size NFR/nucleosome periodicity, TSS enrichment, `chrM %`, NRF/PBC1/PBC2, FRiP, spike-in scale |
| `<prefix>.hic_qc.tsv` & `.ps_curve.tsv` | 4DN Hi-C pair-type breakdown (`UU`/`UR`/`RU`/`WW`), `cis`/`trans`/`cis≥20kb`, `P(s)` decay & local slope |
| `<prefix>.trans_hubs.tsv` | `2×2 Mb` inter-chromosomal translocation candidates (`t(9;22)`, `t(11;22)`) & `ecDNA_TransHub` calls |
| `<prefix>.qc.tsv` | Unified 2-line horizontal QC table (shared 10-column schema across Drongo/Loris/Spurfowl + chromatin/Hi-C metrics; deterministic) |
| `<prefix>.microbial.tsv` | Spike-ins, *Mycoplasma*, oncogenic/lab viruses, cross-species, and 17 built-in PerturbAtlas cassettes |
| `<prefix>.fingerprint.tsv` & `.fp_sites.tsv.gz` | DepMap/CCLE cell-line ID, 2-line mixture, `Contam_Alpha`, and standardized SAMv1 BGZF kinship sites |
| `<prefix>.str.tsv` | 18-locus forensic STR calls (`AMEL` + 17 CODIS/ATCC STRs) with repeat histograms |
| `<prefix>.cnv.{arms,segments,amplicons}.tsv` | 7-state HMM off-peak DNA CNVs, cnLOH, focal `25 kb` HomDels, and `Putative_ecDNA` |
| `<prefix>.variants.{tsv,vcf}.gz` | Accessible-region & regulatory-hotspot SNVs/left-normalized indels (BGZF VCFv4.2) |
| `<prefix>.asca.snps.tsv.gz` | Native whole-genome WASP-verified Beta-Binomial ASCA/ASB calls |
| `<out>.compare_{summary,variants,cnv,asca}.tsv` & `.compare_signal.tsv.gz` | Paired Case-vs-Control comparison outputs |

---

## License

MIT — see [LICENSE](LICENSE).
