# Drongo (`drongo`)

<img src="docs/figures/drongo_logo.png" align="right" width="165" alt="Drongo logo" />

**Pure-Rust, zero-BAM, single-pass genomic profiler and sample authenticator for short-read chromatin sequencing (ATAC-seq, CUT&RUN, CUT&Tag, ChIP-seq, and low-pass DNA/Input/IgG).**

`drongo` is the chromatin counterpart to [**`loris`**](https://github.com/koensci/loris) (RNA-seq genomic profiling), [**`langur`**](https://github.com/koensci/langur) (RNA splicing/APA/expression), [**`spurfowl`**](https://github.com/koensci/spurfowl) (WES & targeted DNA panel profiling), and [**`lanceotron-rs`**](https://github.com/koensci/lanceotron-rs) (deep-learning peak calling). Built in safe pure Rust (`#![deny(unsafe_code)]`, with `#[allow(unsafe_code)]` scoped strictly to read-only `memmap2::Mmap::map` calls), zero external runtime binaries, and strict bitwise determinism across thread counts (`-t 1 == -t 16`).

<br clear="right" />

---

## Why Drongo?

Traditional chromatin pipelines chain 8–10 external tools (`chromap`/`bowtie2` + `samtools` + `Picard` + `deepTools bamCoverage` + `ataqv` + `Somalier` + `Kraken2` + `CNVkit` + `GATK` + `WASP`) and burn tens of gigabytes of temporary BAM I/O.

**Drongo** beats `chromap` on wall-clock speed and uses **4× less total RSS / 18–43× less dirty RAM** while **retaining base-level alignment information in memory during Pass 1** — emitting analysis-ready `.fragments.bed.gz`, CPM or spike-in-normalized `.bedGraph.gz` / BigWig v4 `.bw` tracks, chromatin QC, sample authentication, 18-locus forensic STRs, off-peak DNA CNVs/ecDNA, accessible-region variants, and native whole-genome WASP ASCA/ASB in **one zero-BAM pass**.

### Explicit Peak-Calling Boundary
Drongo intentionally does **not** compete with dedicated publication peak callers (`lanceotron-rs`, `MACS3`, `SEACR`, `GoPeaks`). Instead:
- Emit coordinate-sorted BGZF **`.fragments.bed.gz`** and optional CPM / spike-in-normalized **`.bedGraph.gz` / `.bw`** (UCSC BigWig v4) ready to pipe straight into `lanceotron-rs`, `MACS3`, `SEACR`, or `DiffBind`.
- Run a fast (`< 0.3 s`) internal enriched-window pass strictly to compute **FRiP**, mask peaks for off-peak DNA CNV calling, and focus variant/ASCA calling.
- Accept an optional **`--peaks <bed>`** flag to scope FRiP, variant calling, and WASP ASCA/ASB to an external `lanceotron-rs` / `MACS3` / `SEACR` peak set.

---

## Benchmark vs. `chromap` (Apple M4 Max, GRCh38, `-t 16`, Warm Cache)

Measured on 2M paired-end human ATAC-seq read pairs (`EV_N_2_2M`, `/usr/bin/time -l`, zero intermediate BAMs):

| Configuration | Wall Time | Speedup vs. `chromap` | Peak RSS | Dirty Footprint |
|---|---:|---:|---:|---:|
| `chromap --preset atac` (BED only) | `11.47 s` | `1.00×` | `20.56 GB` | `19.87 GB` |
| `drongo profile --no-cnv --no-variants --no-wasp` | **`4.28 s`** | **`2.68×`** | `4.77 GB` | **`0.44 GB`** |
| `drongo profile` (fragments + QC + sex + STRs + CNV/ecDNA + variants/VCF) | **`4.40 s`** | **`2.61×`** | `4.80 GB` | **`0.46 GB`** |
| `drongo profile --emit-bigwig --db loris_grch38_v4_full.lann` (**all 7 modules + BigWig v4 + 17-cassette screen + WASP**) | **`5.44–5.62 s`** | **`2.04–2.11×`** | `5.51 GB` | **`1.06 GB`** |

* **Bitwise thread determinism (`-t 1` vs. `-t 16`):** 100% identical across all 11 output files (`fragments.bed.gz`, `variants.{tsv,vcf}.gz`, `asca.snps.tsv.gz`, `cnv.{arms,segments,amplicons}.tsv`, `fp_sites.tsv.gz`, `fingerprint.tsv`, `microbial.tsv`, `str.tsv`).
* **Real-data CNV validation on 2M ATAC pairs (`0.09×` genome depth):** Recovers all **39/39 human autosomal arms** (`Log2R_Sigma = 0.246`), cleanly resolving a whole-arm **1q gain** (`Est_CN = 3.48`, `BalGain_2_2`) and a **27.5 Mb terminal 6p25–6p22 sub-arm gain** (`CN = 3–4`) with `0` false focal amplicons and `0` false HomDels.

---

## Architecture & 7 Integrated Modules

1. **Whole-Genome Memory-Mapped Index & Paired-End Mapper (`drongo index`, `drongo profile`)**
   - Zero-copy `mmap` `.didx v1` index (`~4.5 GB` on GRCh38) embedding canonical minimizers, 2-bit packed genome, GTF TSS sites, ENCODE blacklist, `25 kb` & `100 kb` GC/mappability bins, 18 forensic STR anchors, curated non-coding regulatory hotspots (`TERT` C228T/C250T, `PLEKHS1`, `WDR74`, `SDHD`, `DPH3`, `LMO1`, `TAL1`), and optional **co-indexed spike-in genomes** (`--spikein ecoli=ecoli.fa --spikein dm6=dm6.fa`).
   - Assay-aware presets (`--assay atac | cutrun | cuttag | chip | wgs`), Wave-0 automatic 3'-adapter / NovaSeq poly-G / PE dovetail trimming, word-packed 2-bit XOR Hamming fast path + banded affine-gap Gotoh DP, repeat-anchor mate rescue, 256-way sharded PCR/optical duplicate collapsing (optional UMI support), and unshifted internal coordinates with Tn5 `+4/-5` shift applied strictly on BED/track export.
   - Native BGZF **`.fragments.bed.gz`**, **`.bedGraph.gz`**, UCSC **BigWig v4 `.bw`**, and **`.chromatin_qc.tsv`** (insert-size NFR/mono-/di-/tri-nucleosome periodicity, ENCODE TSS enrichment, `chrM %`, NRF/PBC1/PBC2 complexity, internal-window & external-peak FRiP).

2. **Spike-In Normalization & Microbial / Viral / 17-Cassette Vector Screen (`.microbial.tsv`)**
   - Supports both co-aligned spike-in genomes in `.didx` and deduplicated unmapped-read k-mer spike-ins (*E. coli*, *S. cerevisiae*, *Drosophila melanogaster*), emitting exact `SpikeIn_Scale_Factor = 10_000 / Unique_SpikeIn_Reads` used directly for `.bedGraph.gz`/`.bw` normalization and `drongo compare`.
   - Screens unmapped reads against `.lann`/`.sann` panels (*Mycoplasma* with genome-breadth rRNA guard, `EBV`, `HPV16/18`, `SV40`, `HBV`, `Sendai`, *Mus musculus*) **plus** a built-in, zero-rebuild **17-cassette PerturbAtlas engineering/selection panel** (`PuroR_pac`, `BlastR_bsd`, `G418R_neo`, `HygroR_hph`, `EGFP`, `mCherry`, `WPRE`, `SpCas9_core`, `dCas9_Gilbert`, `3xHA_tag`, `3xFLAG_tag`, `Firefly_Luc2`, `Cre_P1`, `iCre`, `rtTA3`, `mAID_IAA17`, `mTagBFP2`) fronted by a 64 KiB blocked Bloom filter, cross-cassette disambiguation, GRCh38 21-mer subtraction, and a `1.0 RPM` NovaSeq index-hopping guard — 100% aligned with **Loris**.

3. **Cell-Line Authentication, Sex Dosage & Cross-Assay Kinship (`.fingerprint.tsv`, `.fp_sites.tsv.gz`, `drongo cohort-merge`)**
   - Reuses Loris `.lann` / Spurfowl `.sann` DepMap/CCLE databases for Beta-Binomial LOD authentication, BIC-penalized 2-line mixture deconvolution, and reference-free `Contam_Alpha` MLE.
   - SNP-independent autosomal-normalized `chrX`/`chrY` MSY DNA sex dosage (accurate even at `< 200k` reads on `IgG`/`HA` CUT&RUN).
   - Emits **100% Loris-compatible `.fp_sites.tsv.gz`** and `.qc.tsv` so `drongo cohort-merge` (or `loris cohort-merge`) builds a unified **cross-assay donor kinship matrix across RNA-seq + ATAC-seq + CUT&RUN + ChIP-seq** in one command.

4. **In Silico 18-Locus Forensic STR Profiling (`.str.tsv`, `drongo str-merge`)**
   - Direct spanning-read (and PE-stitched) repeat-length genotyping across `AMEL` + 17 core ATCC/PowerPlex/CODIS autosomal STRs (`CSF1PO`, `D5S818`, `D7S820`, `D13S317`, `D16S539`, `TH01`, `TPOX`, `vWA`, `D3S1358`, `D8S1179`, `D18S51`, `D19S433`, `D21S11`, `D2S1338`, `FGA`, `Penta D`, `Penta E`) with microvariant support (`TH01 9.3`) and multi-library pooling (`drongo str-merge`).

5. **Off-Peak DNA CNVs, LOH, Focal HomDels & Putative ecDNA (`.cnv.{arms,segments,amplicons}.tsv`)**
   - Off-peak background binning (`100 kb` or adaptive `500 kb`; full fragments under `--assay wgs`), adaptive mappability masking, GC-stratified normalization, and an iterative purity/ploidy-aware **7-state Beta-Binomial Viterbi HMM** (`HomDel`, `HemDel`, `Neutral`, `cnLOH`, `Gain_2_1`, `BalGain_2_2`, `Amp_High`).
   - `25 kb` focal detector separating **Putative ecDNA / Focal Amplicons** (off-peak `Log2R`, flank drop-off, monoallelic BAF, and deduplicated outward-facing `RF` circularization pairs) from diploid super-enhancers, plus depth- and flank-gated **Focal HomDels** (`CDKN2A`, `PTEN`, `RB1`).

6. **Accessible-Region SNVs, Left-Normalized Indels & Regulatory Hotspots (`.variants.{tsv,vcf}.gz`)**
   - Pass-1 mismatch/indel extraction with PE discordant-overlap filtering, Tan et al. (2015) left-normalization, 256-way sharded singleton promotion, exact `O(F + Q)` sequenced-base `DP` sweep, Beta-Binomial Phred `QUAL`, DNA artifact filters (`Blacklist`, `LowDepth`, `LowVaf`, `LowQual`, `LowBQ`, `EndDistBias`, `LowFragDiv`, `OrientationBias`, `Homopolymer`), scoped to internal windows or `--peaks <bed>` plus curated regulatory & cancer hotspots.

7. **Native Whole-Genome WASP ASCA/ASB & Paired Comparison (`.asca.snps.tsv.gz`, `drongo compare`)**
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
  --db loris_grch38_v4_full.lann \
  --assay atac \
  --emit-bigwig \
  -1 sample_R1.fastq.gz \
  -2 sample_R2.fastq.gz \
  -o results/SAMPLE

# 3. Pipe Drongo's BigWig straight into lanceotron-rs for deep-learning peak calling
lanceotron-rs call -i results/SAMPLE.bw -o results/SAMPLE_peaks.bed

# 4. CUT&RUN with automatic spike-in track normalization and SEACR-ready bedGraph
drongo profile -t 16 \
  -x grch38.didx \
  --db loris_grch38_v4_full.lann \
  --assay cutrun \
  --emit-bedgraph --emit-bigwig \
  -1 cutrun_R1.fastq.gz -2 cutrun_R2.fastq.gz \
  -o results/CUTRUN_H3K27ac

# 5. Unified cross-assay kinship across Drongo chromatin + Loris RNA-seq profiles
drongo cohort-merge \
  --inputs results/atac_profiles/ results/cutrun_profiles/ results/loris_rnaseq_profiles/ \
  --kinship-min-dp 3 \
  -o results/cohort

# 6. Pool STRs across shallow libraries (e.g. IgG + HA + ATAC)
drongo str-merge -x grch38.didx --inputs results/IgG.str.tsv results/ATAC.str.tsv -o results/pooled.str.tsv

# 7. Paired Case-vs-Control comparison (treatment vs. control / resistant vs. parental)
drongo compare \
  --case results/RESISTANT \
  --control results/PARENTAL \
  --peaks consensus_peaks.bed \
  -o results/RES_vs_PAR
```

### Zero-Temp-Disk Streaming from `sracha`
```bash
sracha fastq RUN.sra --split interleaved --qual-defline '+' -t 4 -Z --no-progress \
  | drongo -t 12 profile -x grch38.didx --db loris_grch38_v4_full.lann \
      --assay atac --interleaved -1 - --sample-name RUN --emit-bigwig -o results/RUN
```

---

## Output Files

| Output File | Description |
|---|---|
| `<prefix>.fragments.bed.gz` | Coordinate-sorted BGZF nuclear fragments (`+4/-5` shifted for ATAC/CUT&Tag) |
| `<prefix>.bedGraph.gz` / `.bw` | Raw, CPM, or spike-in-normalized coverage tracks (SEACR / LanceOtron / IGV ready) |
| `<prefix>.chromatin_qc.tsv` | Insert-size NFR/nucleosome periodicity, TSS enrichment, `chrM %`, NRF/PBC1/PBC2, FRiP, spike-in scale |
| `<prefix>.qc.tsv` | Loris-compatible single-sample summary (`Inferred_Sex`, `FP_Status`, `Mycoplasma_Status`, `Viral_Hits`, `Vector_Hits`, `CNV_Baseline_Mode`, `Emitted_Variants`) |
| `<prefix>.microbial.tsv` | Spike-ins, *Mycoplasma*, oncogenic/lab viruses, cross-species, and 17 built-in PerturbAtlas cassettes |
| `<prefix>.fingerprint.tsv` & `.fp_sites.tsv.gz` | DepMap/CCLE cell-line ID, 2-line mixture, `Contam_Alpha`, and Loris-compatible kinship sites |
| `<prefix>.str.tsv` | 18-locus forensic STR calls (`AMEL` + 17 CODIS/ATCC STRs) with repeat histograms |
| `<prefix>.cnv.{arms,segments,amplicons}.tsv` | 7-state HMM off-peak DNA CNVs, cnLOH, focal `25 kb` HomDels, and `Putative_ecDNA` |
| `<prefix>.variants.{tsv,vcf}.gz` | Accessible-region & regulatory-hotspot SNVs/left-normalized indels (BGZF VCFv4.2) |
| `<prefix>.asca.snps.tsv.gz` | Native whole-genome WASP-verified Beta-Binomial ASCA/ASB calls |
| `<out>.compare_{summary,variants,cnv,asca}.tsv` & `.compare_signal.tsv.gz` | Paired Case-vs-Control comparison outputs |

---

## License

MIT — see [LICENSE](LICENSE).
