# Structure-guided Profile HMM for the Kunitz/BPTI Domain

**An individual graduate bioinformatics project**  
**Author:** Shayan Zanjaniha  
**Laboratory of Bioinformatics I (Lab1) · Google Colab**  
**Data snapshot:** 25 September 2026

## Abstract

**Motivation:** Profile hidden Markov models (HMMs) can represent position-specific patterns in protein families. This individual project builds a Kunitz/BPTI-domain model (Pfam PF00014) from structure-derived sequences and evaluates its sequence-search behavior. **Results:** RCSB screening yielded 165 annotation-verified polymer entities and 262 extracted domain fragments; a greedy 90% identity filter retained 21 structural seeds. Their US-align multiple-structure alignment had a mean TM-score of 0.81832 (normalized by the shorter structure) and mean RMSD of 1.35 Å. MUSCLE alignment produced 53 columns, and the HMM recognized all 21 training sequences. On a balanced benchmark of 358 reviewed positives and 358 sampled negatives, ROC-AUC and average precision were both 0.9972. At the threshold selected on this same benchmark, MCC was 0.9944 (356 true positives, 2 false negatives, 358 true negatives, no false positives). A reviewed Swiss-Prot scan returned 395 candidates, 394 already cross-referenced to PF00014. **Availability and Implementation:** Notebook, outputs, and scripts are available in this GitHub repository and run in Google Colab using RCSB, UniProt, US-align, MUSCLE, and HMMER. **Contact:** Shayan Zanjaniha. **Supplementary Information:** Audit tables and result plots are included in the downloadable notebook output.

**Keywords:** Kunitz domain; PF00014; profile hidden Markov model; structural bioinformatics; HMMER; Swiss-Prot

## Introduction

Kunitz-type protease inhibitor domains are compact, disulfide-rich protein modules found across diverse organisms and protein contexts. Their sequence diversity makes family recognition a useful test case for profile-based homology search. Pfam PF00014 provides an established domain family annotation that can guide retrieval of structure-associated examples and benchmark labels [3,8].

A profile hidden Markov model (profile HMM) represents residue and insertion/deletion patterns across an aligned family. Compared with a single consensus sequence, a profile can encode position-specific conservation and tolerated variation, making it useful for detecting remote sequence relationships [2,3]. Yet a model trained from a small, curated set must be evaluated carefully: training-set recognition alone is not independent evidence, and performance depends on how labels and thresholds are defined.

Here, we developed an educational, reproducible pipeline that starts with experimentally determined structures annotated with PF00014, maps domain intervals onto observed coordinates, reduces near-redundancy, and builds a sequence profile HMM from structure-derived domain sequences. Structural multiple alignment is used as a quality-control view of the seed set, while a MUSCLE sequence alignment supplies the HMMER training input. We then evaluate ranking and thresholded calls against manually reviewed Swiss-Prot records and compare a full reviewed-proteome scan with existing PF00014 cross-references. The aim is a transparent project-scale demonstration, not a replacement for curated database annotation.

## Materials and Methods

### Data retrieval and structure discovery

The workflow queried RCSB PDB polymer entities for PF00014-associated records and rechecked the domain cross-reference and annotated sequence interval for each candidate. Polymer-entity granularity was used to distinguish protein chains within a PDB entry. PDB metadata and coordinate files were retrieved through RCSB services [4]. The data snapshot was retrieved on 25 September 2026; database contents are live and may change.

### Domain-coordinate mapping and curation

For each entity, the annotated one-based domain interval was mapped from entity sequence positions to observed mmCIF coordinates through the structure-asymmetry mapping. Coordinate coverage was calculated as the fraction of the annotated interval represented by observed residues. Candidates were filtered using the notebook’s explicit domain-length, experimental-method, and coordinate requirements. Missing resolution was retained and flagged rather than treated as an automatic exclusion, because some NMR structures do not have a crystallographic resolution value. Selection and extraction audit tables were preserved.

Extracted domain sequences were reduced by a greedy 90% sequence-identity filter. The procedure retained a representative with higher coordinate coverage, then better resolution where available. Since greedy clustering is order-dependent, this cutoff is a pragmatic redundancy filter rather than a phylogenetic analysis. The final domain fragments were checked with US-align multiple-structure alignment (MSTA; `-mm 4`) to assess fold consistency [5]. Structural alignment did not provide the HMMER training alignment.

### Sequence alignment and HMM construction

The final seed FASTA contained observed, structure-derived domain sequences. MUSCLE generated the multiple sequence alignment; the Stockholm-format alignment was supplied to HMMER `hmmbuild` to construct the profile [1,6]. Alignment width, gap fraction, and per-column residue occupancy were recorded. A training-consistency search then checked whether the resulting model detected each seed sequence. This check is descriptive and is not a held-out validation.

### Swiss-Prot benchmark and threshold selection

The benchmark comprised manually reviewed UniProtKB/Swiss-Prot entries labelled positive when they carried a PF00014 Pfam cross-reference and negative when they did not. Training accessions available from structure cross-references were removed; obvious fragments and sequences shorter than the Kunitz-domain scale were excluded. The workflow sampled an equal number of negatives from a bounded reviewed-sequence pool using a recorded random seed (20260924). These cross-reference labels are operational benchmark labels, not biological absolutes. UniProt data were accessed through its REST services [7].

HMMER searches collected hits permissively. Proteins without a reported hit were assigned an infinite E-value and retained as false negatives. Ranking used -log10(E-value); ROC-AUC and average precision (AP) were calculated on the balanced sample. The operating E-value threshold was selected by maximizing the Matthews correlation coefficient (MCC) on this same benchmark. Therefore, the resulting thresholded metrics are exploratory and optimistic; they do not represent an untouched test-set estimate.

### Reviewed Swiss-Prot scan and annotation comparison

The profile was searched against the complete reviewed Swiss-Prot FASTA retrieved for the run. The benchmark-derived threshold defined the candidate list. Candidate accessions were compared with current PF00014 cross-references and categorized as shared, predicted-only, or annotation-only. Predicted-only records were treated as candidates for manual review rather than confirmed novel annotations. The notebook reports best per-protein hits; it does not constitute a domain-coordinate analysis of repeated Kunitz copies.

## Results

### Structure discovery, curation, and alignment

The RCSB query returned 165 candidate polymer entities, all of which passed the PF00014 recheck. The pipeline extracted 262 domain-coordinate fragments and retained 21 nonredundant structural seeds at the 90% identity cutoff. US-align MSTA reported an average aligned length of 49 residues, mean RMSD of 1.35 Å, and mean TM-score of 0.81832 when normalized by the shorter structure (0.79981 normalized by the longer structure; 0.82474 by average length). These aggregate values indicate substantial structural similarity within this curated seed set, while individual outliers remain important to inspect in the per-structure report.

### Profile construction and training consistency

The MUSCLE alignment comprised 21 sequences and 53 columns, with a gap fraction of 0.023. The resulting profile had 53 match states. All 21 training sequences were detected by the model (100% training-hit fraction). This result confirms expected recognition of the model’s own inputs but should not be interpreted as independent sensitivity.

### Benchmark ranking and selected operating point

On the balanced benchmark (358 positives and 358 negatives), ROC-AUC was 0.9972 and AP was 0.9972. Because the sample was balanced, the random-ranking AP baseline is 0.5; AP is conditional on this sampled benchmark and does not estimate precision at the much lower prevalence expected in a full proteome search. Maximum MCC selected an E-value threshold of approximately 0.005078. At that operating point, the confusion matrix contained 356 true positives, 2 false negatives, 358 true negatives, and 0 false positives. Sensitivity was 99.44%, specificity 100%, precision 100%, F1 99.72%, accuracy 99.72%, and MCC 0.9944. Since threshold selection and measurement used the same data, these point metrics are optimistic.

### Full reviewed Swiss-Prot scan

The complete reviewed Swiss-Prot scan produced 395 candidate proteins at the selected threshold. Of these, 394 had an existing PF00014 cross-reference and one was predicted-only. Four annotated proteins were not called at this threshold. This high overlap is consistent with strong agreement to current annotation in the retrieved snapshot, but annotation overlap is not a fully independent validation because the family annotation informs both the benchmark labels and candidate discovery. The single predicted-only result is a review target, not evidence of a newly established family member.

### Workflow overview

![Structure-guided profile HMM workflow](figures/figure1_workflow.png)

*Figure 1. Workflow and separation between the structural QC branch and the sequence-MSA input to HMMER.*

### Benchmark metrics

| Stage / measure | Value | Interpretation |
| --- | --- | --- |
| Candidate PDB polymer entities | 165 | All passed PF00014 annotation recheck |
| Extracted domain fragments | 262 | Coordinate-mapped intervals |
| Nonredundant seed structures | 21 | Greedy 90% sequence-identity filter |
| MSTA mean RMSD | 1.35 Å | Average aligned length 49 residues |
| MSTA mean TM-score | 0.81832 | Normalized by shorter structure |
| Sequence MSA | 21 sequences; 53 columns | Gap fraction 0.023 |
| Training-set hit fraction | 21/21 (100%) | Consistency check only |
| Benchmark sample | 358 positive + 358 negative | Balanced, reviewed Swiss-Prot |
| ROC-AUC / AP | 0.9972 / 0.9972 | AP depends on balanced sampling |
| Selected E-value | 0.005078 | Selected and evaluated on same benchmark |
| Full Swiss-Prot candidate calls | 395 | 394 annotated; 1 predicted-only; 4 annotation-only |


### Confusion matrix and benchmark metrics

![Benchmark performance and confusion matrix](figures/figure2_benchmark.png)

*Figure 2. Ranking metrics and confusion matrix at the E-value threshold selected by maximum MCC on the balanced benchmark. Thresholded performance is optimistic because threshold selection and evaluation used the same sample.*

### Annotation comparison

![Full Swiss-Prot scan and annotation comparison](figures/figure3_scan.png)

*Figure 3. Candidate calls compared with current PF00014 cross-references in the retrieved reviewed Swiss-Prot snapshot.*

## Discussion

This project demonstrates an end-to-end path from structure-informed curation to sequence-profile construction and database-scale search. A useful design choice is the separation of structural QC from HMMER training: US-align summarizes fold similarity among domain fragments, while a MUSCLE sequence alignment of curated domain sequences is the explicit HMM input. That separation makes the provenance of the model reproducible and avoids treating a structural alignment report as if it were the sequence training file.

The structural seed set was small but strongly concordant by the reported aggregate US-align metrics. Its size and annotation-informed ascertainment constrain the scope of inference: the workflow retrieves known PF00014-associated structures rather than discovering a family without prior labels. The 90% identity filter reduces close redundancy but does not eliminate all evolutionary dependence among seeds or benchmark proteins.

The benchmark results show excellent ranking on this curated, balanced sample. The ROC-AUC and AP summarize ranking; the apparent 100% precision and specificity at one E-value cutoff have a different interpretation and should be treated cautiously. The threshold was selected to maximize MCC and evaluated on the same records, so reported operating-point metrics are subject to selection optimism. A confirmatory estimate requires a separate, untouched benchmark, ideally with sequence-cluster-aware separation from training and a prevalence-representative negative set.

The full Swiss-Prot comparison is best viewed as a consistency check. Current PF00014 cross-references are incomplete and may lag biological knowledge; conversely, a model hit alone does not establish domain boundaries or function. The four annotation-only records may reflect threshold choice, sequence context, fragments, repeat architecture, or limitations of a short profile. The one predicted-only record warrants inspection of its alignment, domain coordinates, sequence composition, and independent evidence before any annotation claim.

Reproducibility also depends on the retrieval date and tool versions. The notebook records a run date, random seed, and software versions, and saves audit tables and plots. For a follow-up study, the most important extensions would be an untouched, sequence-clustered test set; calibration or threshold selection on a separate validation split; explicit domain-level `--domtblout` analysis for multi-domain proteins; and sensitivity analyses across seed composition and identity cutoffs.

## Conclusion

A structure-guided sequence profile HMM for Pfam PF00014 was constructed from 21 nonredundant structural seeds and evaluated against reviewed UniProtKB/Swiss-Prot records. The seed structures showed coherent aggregate alignment statistics, and the model ranked the balanced benchmark with ROC-AUC and average precision of 0.9972. At the benchmark-selected threshold, it called 395 reviewed proteins, 394 of which already carried a PF00014 cross-reference. These findings support the notebook as a strong educational demonstration of structural curation, profile construction, and sequence-search evaluation. Independent, cluster-aware validation is required before interpreting thresholded performance as generalizable or treating predicted-only proteins as newly confirmed family members.

## Data Availability

The executed notebook records the retrieval timestamp and random seed and writes a results ZIP containing the profile HMM, alignments, extracted coordinate fragments, selection and validation audit tables, software-version metadata, and plots. The reported snapshot was retrieved at 18:59:55 UTC on 25 September 2026. Database records are live and may change; reruns should be interpreted using their own retrieval dates.

## Code Availability

The Colab notebook and project documentation are available in this repository: [Kunitz profile HMM project](https://github.com/ShayanZanjaniha/kunitz-profile-hmm). The notebook uses RCSB PDB services, UniProt REST services, US-align, MUSCLE, and HMMER.

## Author Contributions

Shayan Zanjaniha designed and implemented the individual course project, performed the analyses, interpreted the outputs, and prepared this manuscript.

## Acknowledgements

This project was completed for Laboratory of Bioinformatics I (Lab1), following the instructor-provided project brief. The analysis relies on the publicly available RCSB PDB, InterPro/Pfam, UniProtKB/Swiss-Prot, US-align, MUSCLE, and HMMER resources.

## Conflict of Interest

The author declares no competing interests.

## References

1. Finn RD, Clements J, Eddy SR. HMMER web server: interactive sequence similarity searching. Nucleic Acids Research. 2011;39(Web Server issue):W29-W37. https://doi.org/10.1093/nar/gkr367.

2. Eddy SR. Profile hidden Markov models. Bioinformatics. 1998;14(9):755-763. https://doi.org/10.1093/bioinformatics/14.9.755.

3. Mistry J, Chuguransky S, Williams L, et al. Pfam: The protein families database in 2021. Nucleic Acids Research. 2021;49(D1):D412-D419. https://doi.org/10.1093/nar/gkaa913.

4. Rose Y, Duarte JM, Lowe R, et al. RCSB Protein Data Bank: Architectural advances towards integrated searching and efficient access to macromolecular structure data from the PDB archive. Journal of Molecular Biology. 2021;433(11):166704. https://doi.org/10.1016/j.jmb.2020.11.003.

5. Zhang C, Freddolino PL, Zhang Y. US-align: Universal structure alignments of proteins, nucleic acids, and macromolecular complexes. Nature Methods. 2022;19:1109-1115. https://doi.org/10.1038/s41592-022-01585-1.

6. Edgar RC. MUSCLE5: High-accuracy alignment ensembles enable unbiased assessments of sequence homology and phylogeny. Nature Communications. 2022;13:6968. https://doi.org/10.1038/s41467-022-34630-w.

7. The UniProt Consortium. UniProt: The Universal Protein Knowledgebase in 2023. Nucleic Acids Research. 2023;51(D1):D523-D531. https://doi.org/10.1093/nar/gkac1052.

8. InterPro. Pfam entry PF00014: Kunitz/BPTI, Bowman-Birk and generally similar proteinase inhibitors. https://www.ebi.ac.uk/interpro/entry/pfam/PF00014/. Accessed 25 September 2026.

## Figure Legends

**Figure 1.** Structure-guided profile-HMM workflow. Domain coordinates are curated from PF00014-annotated RCSB entities; US-align provides structural QC, while a MUSCLE sequence alignment provides the HMMER training input.

**Figure 2.** Benchmark ranking and confusion matrix on 358 PF00014-positive and 358 sampled negative reviewed UniProtKB/Swiss-Prot records. The E-value threshold was optimized and evaluated on this same sample, so the thresholded metrics are exploratory.

**Figure 3.** Full reviewed Swiss-Prot scan compared with current PF00014 annotations. The predicted-only protein is a manual-review candidate; the comparison is not independent biological validation.

