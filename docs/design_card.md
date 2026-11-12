# Design card: haploveloce (variantcalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| bcftools | 0.802 | 0.786 |
| clair3 | 0.563 | 0.643 |
| deepvariant | 0.612 | 0.643 |
| gatk | 0.535 | 0.643 |
| freebayes | 0.494 | 0.429 |

bcftools explains the largest share of this tool's components alone (0.786).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 6 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.310.

The reference tools score 0.083 to 0.333 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: bcftools 0.083, clair3 0.286, deepvariant 0.083, gatk 0.292, freebayes 0.333. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| read_and_base_quality | For overlapping proper same-reference pairs, SNV counting heuristically omits bases of the later mate using the mate start and read length, without comparing the two observed bases or adjusting the retained mate's quality. | no family/method fits: overlapping_mate_reconciliation requires agreement-dependent quality increases and disagreement-dependent decreases as well as silencing; positional omission alone does not satisfy that description, and it is neither quality filtering nor coverage downsampling. |
| read_and_base_quality | Missing qualities are replaced by platform-dependent constants, low Illumina qualities are remapped, and distinct effective and reference-zygosity qualities are capped according to base and mapping quality. | no family/method fits: the read-quality slot has empirical covariate recalibration and HMM-derived alignment-aware base quality, neither of which describes these heuristic replacements and caps; their use in the SNV likelihood is covered there, without claiming either adjustment method. |
| candidate_discovery | Previously accepted indel genotypes suppress later candidate anchors and SNVs through a positional mask that can include insertion anchors and one base beyond a deletion. | no family/method fits: genotype-dependent positional exclusion is neither a supporting-count threshold, activity-score region construction nor learned selection; it prevents subsequent genotyping rather than filtering an already inferred call. |
| candidate_discovery | SNV candidate evidence is adjusted by subtracting recorded tip mismatches according to sampled depth and indel proximity, and proposals can be rejected by a comparison of mean reference and alternative mapping qualities. | no family/method fits: these post-accumulation reliability rules alter candidate evidence beyond count/fraction gating; they are not pre-count read filters, per-position activity scores or post-genotype statistical bias tests. |
| local_haplotype_construction | Reference-spliced single-indel alternatives are constructed separately at each retained anchor in a window extended through exact repeats, without joining neighboring allele observations. | no family/method fits: read_allele_windows requires joining observations into literal multi-base sequences observed in reads, while the assembly methods require de Bruijn traversal or multiple alignment; independent reference splicing and repeat-based window extension satisfy neither construction method. Scoring reads against these targets is mapped separately as candidate-haplotype realignment. |
| read_likelihood | Indel read weights combine anchored mismatch scores or best-single-gap residual-mismatch scores with per-read maximum subtraction and asymmetric floors whose alternative-floor condition compares an already-mutated reference score with the original maximum. | no family/method fits: the overall scorer optimizes one gap rather than summing alignments with a pair HMM, and its quality-independent unequal-length branch and score floors are not the stated Phred base-error model. The repeat-dependent gap-error term is mapped separately; this unresolved entry covers the remaining score construction, not another copy of that term. |

Slots in which the mapping found no component: phasing.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 323 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 baadd703ec48.
- Reference library: variantcalling_sota_v1 (bcftools, clair3, deepvariant, gatk, freebayes).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
