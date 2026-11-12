# HaploVeloce (v0.1.0) — Technical Notes

## Overview
**HaploVeloce** is a self-contained, multi-threaded C++17 germline small-variant caller (`variantcaller/src/main.cpp`) designed to call SNVs and short indels in diploid human samples aligned to GRCh38 (`chr20`) from Illumina short reads (`PL:ILLUMINA`), PacBio HiFi long reads (`PL:PACBIO`), and Oxford Nanopore R10.4.1 long reads (`PL:ONT`).

## Algorithm

### 1. Parallel Streaming BGZF Decompression & Platform Detection
- **Memory-Mapped BGZF Block Scanner**: Maps the input BAM via `mmap` and scans BGZF block headers (`0x1f 0x8b 0x08 0x04` + `BC` subfield `BSIZE`) to locate block boundaries.
- **Custom 64-Bit Table-Driven DEFLATE Decompressor**: Implements RFC 1951 (uncompressed, fixed Huffman, and dynamic Huffman blocks) using 64-bit bit-buffer lookahead and 9-bit primary fast lookup tables, decompressing batches of 4,096 BGZF blocks (~85 MB compressed / ~260 MB uncompressed) in parallel across worker threads (`std::thread`).
- **Header & Platform Parsing**: Parses `@HD`, `@SQ` (`chr20` target ID), and the first `@RG` line's `PL` and `SM` tags (`PL:PACBIO`, `PL:ONT`, or default `PL:ILLUMINA`). Supports standard CIGAR arrays as well as long-read `CG:B,I` tag CIGARs when `n_cigar_op > 65535`.

### 2. Candidate Generation & Alignment Filtering
- **Alignment & Clip Filtering**:
  - Skips unmapped (`0x4`), secondary (`0x100`), QC-fail (`0x200`), and duplicate (`0x400`) records.
  - Allows supplementary alignments (`0x800`) on long-read platforms (`PL:PACBIO`, `PL:ONT`) when `MAPQ >= 20`, while filtering chimeric short-read supplementary segments.
  - Tracks total high-quality mismatches (`Q >= 20`), total unfiltered mismatches (`mm_all`, catching NovaSeq dark-cycle `Q=11` poly-G/A tails), and adjacent indels per read; filters out severely diverged/mismapped short reads (`mm_cnt >= 7` or `mm_all >= 9`) and suppresses SNV accumulation inside soft/hard-clipped read ends (`left_clip`/`right_clip`, counting `H` + `S`).
- **Paired-End Mate Overlap Deduplication**:
  - Detects overlapping read pairs from short DNA fragments (`tlen < 2 * l_seq`) on `PL:ILLUMINA` where Read 1 and Read 2 overlap on the same template molecule, avoiding double-counting base quality weight in the overlapping segment of the second mate (`overlap_end`).
- **Exact Left-Alignment of Indel Candidates**:
  - Every CIGAR insertion (`I`) and deletion (`D`) is canonicalized by left-shifting through identical reference bases (`ref[anchor] == ref[anchor + dlen]` for deletions; cyclic shifts of `ins_seq` matching `ref[anchor]` for insertions), ensuring consistent anchor coordinates across platforms and aligners (`bwa mem`, `pbmm2`, `minimap2`).

### 3. Local Haplotype Realignment & Repeat/Indel Handling
- **Repeat-Aware Active Region Windowing**:
  - For each candidate indel anchor `p`, computes the local homopolymer (`compute_hp_len`) and tandem repeat extension (`compute_active_end`, scanning up to period 12) and constructs reference haplotype $H_0$ plus up to $K \le 4$ alternate haplotypes $H_1, \dots, H_K$ spanning `[p - 25, active_end + 35)`.
  - Pre-filters weak noise secondary candidates (`cands[k].count * 6 < cands[0].count`) before haplotype construction and suppresses pre-echo/post-echo shadow indels shifted by 1–4 bp inside tandem repeats.
- **Per-Read Haplotype Likelihood Evaluation**:
  - Uses O(1) window-clipping during the CIGAR walk so long reads (14 kb HiFi, up to 500 kb ONT) only evaluate operations overlapping `[win_start, win_end)`.
  - Evaluates each read against $H_0, \dots, H_K$ using three complementary paths:
    1. **Case A (Exact CIGAR Match)**: Reads carrying an indel in `[p - 15, active_end + 15]` whose net length change matches $\Delta L_k$ (and exact inserted base sequence for 1 bp insertions).
    2. **Case B (Read-End Partial Span)**: Short reads terminating inside `[p - 2, active_end + 2]` without a CIGAR indel, aligning the unclipped suffix/prefix directly against $H_0$ vs $H_k$ to rescue indels near read ends (critical at 10x coverage).
    3. **Case C (Full Window Span)**: Reads spanning the full repeat window `[p - 2, active_end + 2]` without a matching CIGAR indel.
- **Multiallelic Unification**:
  - Unifies adjacent or overlapping SNV + indel calls (`1/2`) and multi-repeat-unit indels into valid, non-overlapping multiallelic VCF records (`ALT1,ALT2` with `GT` `1/2`), preventing redundant or conflicting records inside complex tandem repeats.

### 4. Diploid Genotype Model & Platform-Adaptive Filtering
- **SNV Genotyping**:
  - Computes log10 genotype likelihoods (`0/0`, `0/1`, `1/1`, `1/2`) from MAPQ-capped and base-quality-weighted pileup evidence, incorporating strand balance penalties, high-MAPQ fraction checks (`hq_cnt`), local coverage depth adaptation (`loc_depth <= 13` for 10x vs 35x), and homopolymer/clip-zone priors.
- **Indel Genotyping**:
  - Combines per-read haplotype log-likelihoods with platform-specific gap penalties (`PL_ILLUMINA`: `1.35`, `PL_PACBIO`: `1.15`, `PL_ONT`: reduced to `0.60` in homopolymers $\ge 5$ bp and `0.90` in $\ge 4$ bp) and diploid priors (`0/0`, `0/1`, `1/1`, `1/2`).
- **GPU Usage**:
  - None (runs purely on CPU threads via `std::thread`).

## Exact Commands Run

```bash
# 1. Build HaploVeloce
chmod +x variantcaller/build.sh variantcaller/run.sh
variantcaller/build.sh

# 2. Run on 35x Illumina dev slice (chr20:10,000,000-11,000,000)
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa /tmp/out_35x.vcf 8
python3 local_score.py /tmp/out_35x.vcf

# 3. Test multi-batch streaming consistency (BATCH_BLOCKS=64 vs 4096)
diff -u /tmp/out_35x.vcf /tmp/out_35x_b64.vcf

# 4. Run on 10x Illumina subsample, synthetic 35x PacBio HiFi, and synthetic 32x ONT
variantcaller/run.sh /tmp/mini_10x.bam ../dev/mini/ref.fa /tmp/out_10x.vcf 8
variantcaller/run.sh /tmp/mini_pacbio.bam ../dev/mini/ref.fa /tmp/out_pb.vcf 8
variantcaller/run.sh /tmp/mini_ont.bam ../dev/mini/ref.fa /tmp/out_ont.vcf 8
python3 local_score.py /tmp/out_10x.vcf
python3 local_score.py /tmp/out_pb.vcf
python3 local_score.py /tmp/out_ont.vcf

# 5. Clean prebuilt binary before handoff
rm -f variantcaller/haploveloce
```
