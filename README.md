# A structure-guided profile HMM for Kunitz domains in Swiss-Prot

*Laboratory of Bioinformatics I · Module 2 · University of Bologna*

[Open the notebook in Google Colab](https://colab.research.google.com/drive/1J4E7ho8eZyBjCe3RinwwXT7618f8jlU6)

## Contents

- [Abstract](#abstract)
- [1. Introduction](#1-introduction)
- [2. Materials and methods](#2-materials-and-methods)
  - [Protein labels and structural selection](#21-protein-labels-and-structural-selection)
  - [Structural alignment and redundancy reduction](#22-structural-alignment-and-redundancy-reduction)
  - [Conservation of the Kunitz fold](#23-conservation-of-the-kunitz-fold)
  - [Profile construction and training checks](#24-profile-construction-and-training-checks)
  - [Benchmark design and evaluation criteria](#25-benchmark-design-and-evaluation-criteria)
- [3. Results and discussion](#3-results-and-discussion)
  - [Model selection and validation](#31-model-selection-and-validation)
  - [Independent test performance](#32-independent-test-performance)
  - [Swiss-Prot annotation and error analysis](#33-swiss-prot-annotation-and-error-analysis)
  - [Domain architecture and taxonomic distribution](#34-domain-architecture-and-taxonomic-distribution)
  - [Limitations and possible refinements](#35-limitations-and-possible-refinements)
  - [Reproducibility checks](#36-reproducibility-checks)
- [4. Conclusions](#4-conclusions)
- [Additional Program · BLASTP comparison](#additional-program)

## Abstract

**Aim.** A Kunitz domain can form most of a short inhibitor or occur several times in a long protein. We used experimentally determined structures to build a profile hidden Markov model (HMM) that recognizes this domain in protein sequences and locates its individual copies.

**Results.** We reduced 324 experimental fragments to 39 representatives and built five profiles. After model selection on 470 validation proteins, the selected profile detected 100 of 101 positives and rejected all 101 negatives in the held-out test. Across 576,073 reviewed Swiss-Prot proteins, it detected **394 proteins** and localized **475 Kunitz domains**. Three proteins annotated as Kunitz by both UniProt and Pfam fell below the detection rule.

**Implementation.** The analysis used Python, US-align for structural comparison and HMMER for profile construction and sequence searches.

**Contact.** Repository maintainer `ShayanZanjaniha` on GitHub.

## 1. Introduction

A protein domain is a region that folds into a recognizable three-dimensional structure. Comparing entire proteins can obscure a short domain when the surrounding sequences differ in length and function. We therefore aligned the Kunitz regions themselves and used the resulting pattern to search complete protein sequences.

Bovine pancreatic trypsin inhibitor (BPTI, also called aprotinin) illustrates the features that make this approach useful. Three disulfide bonds stabilize its compact fold. An exposed loop places lysine 15 (Lys15) at the interface with trypsin. Other family members can preserve the fold while carrying different amino acids on the surface.

![The trypsin–BPTI interface in PDB 3TGI](https://github.com/user-attachments/assets/15ff9fea-7360-4c6d-b753-3e000c94dbe7)

**Figure 1. The trypsin–BPTI interface in PDB 3TGI.** On the left, BPTI (orange, chain I) binds to a much larger trypsin molecule (gray, chain E). On the right, Lys15 (red) extends into the binding site. The blue residues lie within 4 Å of the highlighted contact. This distance defines the neighborhood shown in the close-up.

The sulfur atoms in the three cysteine pairs are 2.03 Å apart for Cys5–Cys55, 2.09 Å for Cys14–Cys38 and 2.03 Å for Cys30–Cys51. The bridges bring distant parts of the sequence together and support the loop at the interface. This gives us structural landmarks for aligning the family while allowing the contact residues to vary.

We measured **protein detection** and **domain localization** separately. Detection gives one decision per protein. Localization gives a start and end position for each supported copy. A protein with three copies therefore adds one positive protein and three domain intervals. A family match alone cannot establish inhibitory activity or identify a target protease.

## 2. Materials and methods

We built the profiles from experimental structures, chose the model and cutoff on a validation set, then evaluated that choice on a separate test set. The final search applied the same rule to all reviewed proteins in the database.

### 2.1 Protein labels and structural selection

**Data snapshot — 8 December 2026.** The Swiss-Prot FASTA defined the 576,073 reviewed protein sequences in the study. Each record has a unique identifier, called an **accession**, which we used to connect its sequence, annotations and taxonomy. The Protein Data Bank (PDB) supplied experimental structures for training.

**Protein labels.** We looked for UniProt `DOMAIN` features containing “Kunitz” or “BPTI” and for matches to the Pfam Kunitz family (`PF00014`) obtained through InterPro. We restricted both lists to the same FASTA. One or more annotated copies counted as a single positive label per accession in each list. We kept their residue coordinates separately.

**Table 1. Agreement between UniProt and Pfam at the protein level**

| UniProt feature | Pfam PF00014 | Proteins | Role |
|---|---|---:|---|
| Present | Present | 387 | Candidate positive pool |
| Absent | Absent | 575,668 | Candidate negative pool |
| Present | Absent | 8 | Held out for annotation review |
| Absent | Present | 10 | Held out for annotation review |
| **Total** | | **576,073** | Full search universe |

The two annotations agreed on 387 positives and 575,668 negatives. The remaining 18 proteins had support from just one annotation source, so we set them aside for individual review. Only 0.0672% of Swiss-Prot carried both positive labels. With such a rare family, predicting absence for every protein would give very high accuracy while missing every known positive. We therefore used equal numbers of positives and negatives to compare the models.

**Structural training data.** We retrieved PDB records annotated with PF00014, mapped each annotated interval to its chains in the experimental structure and extracted the observed residues within the interval. This kept binding partners and unrelated domains out of the alignment. We recorded chain identifiers, missing coordinates and the PDB mutation count for each polymer entity. Fragments from mutated structures were retained whenever they met the same quality criteria as all other fragments.

**Table 2. Selection of experimental Kunitz fragments**

| Stage | Count | Selection rule |
|---|---:|---|
| PDB polymer entities retrieved | 205 | Count each protein entity once within its PDB entry |
| Verified PF00014 intervals | 206 | Retain the domain boundaries associated with the family |
| Intervals 35–90 residues long | 204 | Exclude two very short intervals while allowing length variation around the 53-residue mode |
| Extracted chain fragments | 327 | Preserve different experimental copies of eligible intervals during quality assessment |
| Accepted experimental methods | 327 | Admit X-ray, NMR and electron microscopy structures |
| Fragments passing the resolution rule | 324 | Exclude three fragments above 3.5 Å. Keep and flag 27 NMR fragments without numeric resolution |
| Fragments with ≥60% coordinate coverage | 324 | Require observed residues across most of the annotated interval |

**Entities, intervals and fragments count different things.** A polymer **entity** describes a protein sequence within one PDB entry. A **chain** is a physical copy of that entity. An **interval** is the annotated start-to-end region of one Kunitz domain. A **fragment** is the part of that region with observed coordinates in a particular chain. For example, one entity with one Kunitz interval and two copies in the structure can supply two fragments. This explains how 205 entities gave 206 intervals and the 204 length-eligible intervals yielded 327 fragments.

**Resolution and coverage measure different properties.** One ångström (Å) is 0.1 nanometres. A smaller resolution value means finer structural detail. We used **3.5 Å** as a practical upper limit for comparing the overall backbone fold. It excluded the coarsest structures while retaining 297 of 300 fragments with a numerical resolution. The cutoff was a quality-control choice set before model fitting. It was chosen for backbone comparisons, without assuming that every side-chain contact could be resolved at that limit. We retained 27 nuclear magnetic resonance (NMR) fragments separately because they lacked a comparable resolution value.

Coordinate coverage is the fraction of the annotated interval for which residues were observed. A structure can have fine resolution and still lack part of a loop. Requiring at least 60% coverage ensured that most of the domain was present. All 324 fragments remaining after the resolution check met that rule.

![Annotation agreement and structural data quality](https://github.com/user-attachments/assets/6276caa9-b30b-4513-b760-80f7c73142ad)

**Figure 2. Protein labels and quality of the experimental structures.**

- **A · Annotation agreement.** The logarithmic scale makes the 8 UniProt-only and 10 Pfam-only records visible alongside 575,668 double negatives. The large negative class dominates the database.
- **B · Domain length.** Of 206 annotated intervals, 183 (88.8%) span 53 residues. The 35–90 residue window includes that peak and allows variation around it. Two short intervals fell outside the window.
- **C · Resolution.** Among 300 fragments with numerical values, the median was 1.90 Å and the middle half lay between 1.60 and 2.36 Å. The 3.5 Å cutoff removed only three observations at the coarse end of this distribution.
- **D · Observed coordinates.** Of 327 fragments, 304 covered their entire annotated interval. The other 23 were partial. The coverage check let us retain usable partial structures without treating missing coordinates as observed residues.

The resulting **324 fragments** entered the structural alignment. We kept their linked accessions so we could exclude those proteins from the benchmark.

### 2.2 Structural alignment and redundancy reduction

Repeated structures of a well-studied inhibitor can give its sequence disproportionate influence. We first used three-dimensional coordinates to align equivalent residues, then reduced repeated sampling by comparing the sequences of the extracted domains.

US-align superposed the isolated domains in multiple-structure mode (`-mm 4 -mol prot`). This multiple structural alignment placed residues in corresponding spatial positions together even when their amino acids differed. All **324 rows spanned 68 alignment columns** after gaps were standardized. Keeping those columns in FASTA and Stockholm formats allowed us to select rows for HMMER without realigning them.

**Selection rule.** For each local alignment we divided the number of identical residue pairs by all aligned residue pairs to obtain **identity**. We divided the number of aligned pairs by the length of the shorter domain to obtain **coverage**. We grouped a candidate with a retained representative only when identity reached **90%** and coverage reached **80%**. The second condition prevents a short conserved motif from making two different domains appear redundant.

For example, 18 identical pairs among 20 aligned positions give 90% identity. If the shorter domain has 50 residues, coverage is just 40%. The filter keeps the two domains separate because the match covers too little of the sequence.

<details>
<summary>Representative selection and verification</summary>

We sorted sequences by decreasing ungapped length, then by decreasing identifier. The local alignment used +2 for a match, −1 for a mismatch, −8 for opening a gap and −0.5 for extending it. We assigned each candidate to the first retained representative meeting both criteria. If none qualified, we retained the candidate as a new representative.

Every removed fragment had a qualifying representative. Repeating the procedure reproduced the selected identifiers, their order and their aligned sequences.

</details>

**Table 3. Sequence diversity before and after representative selection**

| Measure | Initial alignment | After selection |
|---|---:|---:|
| Domain fragments | 324 | 39 |
| PDB entries | 196 | 36 |
| Distinct mapped Swiss-Prot accessions | 29 | 27 |
| Distinct mapped organism identifiers | 18 | 17 |
| Median fragment length | 53 residues | 53 residues |
| Distinct pairs of alignment rows | 52,326 | 741 |
| Pairs passing both cutoffs in the local alignment | 17,924 | 0 |
| Pairs passing both cutoffs in the structural alignment | 17,733 | 0 |
| Median identity in the structural alignment | 46.15% | 39.22% |

**Diversity retained.** Removing 285 fragments left 39 representatives, about 12% of the original rows. The number of PDB entries fell from 196 to 36, yet the selection retained 27 of 29 mapped Swiss-Prot accessions and 17 of 18 mapped organisms. Many experimental records therefore described the same proteins or close relatives. The organism counts cover only records with a mapping. The median length stayed at 53 residues, so the typical domain size changed little.

**Pairwise comparisons.** With *n* rows, there are *n(n − 1)/2* distinct pairs, giving 52,326 comparisons before filtering and 741 after it. The local alignments used for selection identified 17,924 pairs meeting both cutoffs. Applying the same cutoffs to the structural alignment identified 17,733. The two alignments can pair different residues and place gaps differently, which changes both identity and coverage.

After selection, neither comparison found a pair meeting both cutoffs. Median identity in the structural alignment fell from 46.15% to 39.22%, a decrease of **6.93 percentage points**. The smaller set represents a wider range of sequence differences within the family and still contains homologous domains.

![Sequence identity before and after filtering](https://github.com/user-attachments/assets/83f0b3fd-3d35-4c4b-9b21-6d764652ec03)

**Figure 3. Sequence diversity before and after representative selection.**

- **A · Retention.** The largest reduction is in experimental copies. Most mapped proteins and organisms remain represented, which helps distinguish repeated measurements from biological diversity.
- **B · All pairs.** Blue shows the original alignment and green the representatives. Each histogram uses five-percentage-point bins and divides by its own total pair count. The reduction near 100% identity therefore reflects a change in the distribution, despite the large difference in sample sizes.
- **C · Pairs with broad coverage.** Restricting the comparison to at least 80% coverage leaves 52,003 original pairs and 703 representative pairs. The decline in near-identical pairs persists when short overlaps are removed. The vertical guide marks the identity criterion.
- **D and E · Identity matrices.** Each row and column corresponds to one fragment. The bright diagonal compares each sequence with itself. The large bright block away from the diagonal in the original matrix represents many nearly identical copies. Its disappearance after selection shows where most of the redundancy was concentrated.

![Representative groups and the joint identity and coverage criterion](https://github.com/user-attachments/assets/18e55a10-05f8-43f6-9569-cb049c22a3b0)

**Figure 4. Group sizes and the two conditions for removing a sequence.**

- **A · Group size.** The group represented by 8PTI contains 171 of 324 fragments (52.8%). Sixteen groups contain just one fragment each. Using one row per group prevents a single heavily studied group from occupying more than half the alignment.
- **B · Original pairs.** Each hexagon groups pairs with similar local identity and coverage. The dense region above both thresholds contains the many close, nearly full-length matches counted before selection.
- **C · Retained pairs.** Each dot represents a pair of representatives. Seventeen pairs reach 90% identity over a local segment, but all 17 cover less than 80% of the shorter sequence. The empty region meeting both conditions explains why those pairs remain.

The **39 representatives** formed the input for the structural comparison. We next checked that the more diverse sequences still shared a common fold.

### 2.3 Conservation of the Kunitz fold

We compared all 741 pairs of representatives with US-align. The **TM-score** measures similarity of the overall fold, with values closer to 1 indicating closer agreement. We averaged the two scores obtained by normalizing to each chain length. We also measured the **root-mean-square deviation (RMSD)** of aligned backbone Cα atoms after superposition. A smaller RMSD means that equivalent atoms lie closer together.

**Table 4. Sequence and structural similarity among the 39 representatives**

| Measurement | Observed result | Interpretation |
|---|---:|---|
| Median sequence identity | 39.22% | The typical pair differs at many positions |
| Median pairwise mean TM-score | 0.831 | Many pairs retain a similar fold |
| Middle 50% of mean TM-scores | 0.750–0.899 | The degree of structural conservation varies |
| Median Cα RMSD | 1.28 Å | Corresponding atoms often align closely |
| Median aligned length and coverage | 53 residues, 100% | Typical comparisons span the shorter domain |
| Pairs with ≥80% coverage in both alignments | 703 of 741 | Subset used for the identity versus TM-score plot |
| Spearman correlation in that subset | 0.067 | A weak monotonic relationship in this selected sample |

Median sequence identity was only 39.22%, yet the median of the pairwise TM-scores was 0.831 and the median Cα RMSD was 1.28 Å. The typical alignment covered the entire shorter domain. The structural agreement thus extended across the fold even when most aligned residues differed. We excluded 38 short-coverage comparisons from the correlation analysis to avoid drawing conclusions from short overlaps.

![Sequence identity and structural similarity for the same domain pairs](https://github.com/user-attachments/assets/2f0c3150-723c-40f6-9e6a-afdd2b0f53af)

**Figure 5. Sequence and structure compared for the same pairs.** The three matrices use the same ordering of domains. A given row and column therefore identify the same pair throughout. Yellow marks high sequence identity, dark blue marks high TM-score and darker low-RMSD cells indicate closer atomic agreement. Gray marks insufficient coverage. Several pairs with moderate identity retain both high TM-scores and low RMSD.

In the scatter plot, each point represents one of the 703 pairs with at least 80% coverage in both alignments. The horizontal axis shows identity, the vertical axis shows the mean TM-score and color indicates RMSD. At similar identities the points span a range of TM-scores. The weak rank correlation (Spearman ρ = 0.067) makes identity alone a poor guide to fine differences in fold similarity within these selected representatives. The pairs share domains and the redundancy filter has already removed many close relatives.

To locate the differences, we grouped structures by average-linkage clustering using 1 − mean TM-score as a distance. We selected a central observed structure from each of five clusters and superposed their Cα atoms in PyMOL. These five examples illustrate variation in shape. The training samples were drawn separately from all 39 representatives.

![Superposition of five Kunitz structures](https://github.com/user-attachments/assets/f09f9b15-8da9-4b28-8d76-c34914726491)

**Figure 6. Superposition of five representative Kunitz structures.** Each color follows one experimental backbone. The central segments trace similar paths around the three disulfide bridges shown on the reference. The larger separations occur in exposed loops. This distribution explains how two family members can share the same overall fold while differing locally at the surface. The overlay illustrates the spatial pattern behind the summary values in Figure 5.

![Amino-acid conservation across the 39 aligned representatives](https://github.com/user-attachments/assets/4d8f70d4-8325-4bf8-9e8f-66c7375c914e)

**Figure 7. Amino-acid conservation in the 39-domain alignment.** Each stack represents one alignment column. Its total height indicates how strongly the column favors particular residues, and taller letters identify the dominant amino acids. The six marked cysteines form the three pairs shown in Figure 1. Their prominence agrees with the close overlap of the structural core in Figure 6.

The orange guide marks the position corresponding to BPTI Lys15. Its neighborhood shows more variation than several cysteine positions. We mapped mature BPTI residue numbers through the aligned 8PTI sequence, so a residue number can differ from its column number when gaps precede it. The logo supports a conserved scaffold with scope for variation at the binding surface.

A position-specific model can give strong weight to the conserved sites while tolerating several amino acids at variable sites. We used this property to turn the structural alignment into a sequence-search model.

### 2.4 Profile construction and training checks

We varied the training sample to measure how much the choice of domains affected recognition. Each of five draws selected 31 of the 39 representatives (approximately 80%) without replacement, using seeds **0, 50, 100, 150 and 200**. Draws could overlap. The eight unused domains in any one draw were still members of the structural pool. The independent protein benchmark was assembled separately.

For each sample we kept the structural alignment columns in Stockholm format and ran HMMER `hmmbuild --amino --symfrac 0.5`. The occupancy rule required residues in at least half the weighted sequences for a column to become a consensus position. Each model contained **53 match states** from the original 68 columns.

A **match** state scores an amino acid against the preferences of a consensus position. An **insert** state accommodates extra residues between positions, and a **delete** state skips a position missing from the sequence. These alternatives let a protein match the conserved core even if a loop contains an extra residue or lacks one.

![From experimental structures to five candidate profiles](https://github.com/user-attachments/assets/1a328cb6-f2c2-43d0-a4dc-8555cec53789)

**Figure 8. From experimental structures to five candidate profiles.** The top row runs from left to right. It changes the unit of counting from PDB entities to annotated intervals and then to physical chain fragments. Several chains can contain the same interval, which explains the increase to 327. The lower row runs from right to left. Quality checks leave 324 fragments, structural alignment puts them into 68 columns, and redundancy reduction leaves 39 representatives. Five samples of 31 rows each produce five candidate profiles. The main reduction came from repeated sequences, with only three fragments lost to the resolution rule.

**Reporting a match.** HMMER gives a match a bit score and an expectation value (E-value). A higher bit score means stronger sequence evidence. The E-value estimates the number of chance matches at least this strong expected in a search of the stated size. Smaller values give stronger evidence.

We used `hmmsearch -E 1000` to retain weak sequence matches for inspection and for comparing cutoffs. **E = 1,000 is the reporting ceiling.** It specifies the largest E-value eligible for the sequence report. It sets no quota of 1,000 proteins and gives no percentage probability. The separate option `--domE 1000` controls reporting of individual domains using their conditional E-values.

**Training check.** Each profile reported all 31 of its own ungapped training domains at this permissive ceiling. This confirmed that the profiles could recover their inputs. Measuring recognition of new proteins required a separate benchmark and a stricter rule for calling a protein positive.

### 2.5 Benchmark design and evaluation criteria

The benchmark separated two decisions. Validation determined which profile and cutoff to use. The held-out test measured the performance of that fixed choice on other protein records.

We started with reviewed Swiss-Prot records on which UniProt and Pfam agreed. We excluded entries labelled as incomplete protein fragments, sequences shorter than 35 residues and all 30 PDB-linked accessions, including one without a reviewed lineage mapping. Here the fragment label refers to an incomplete Swiss-Prot record. The structural fragments used for training were deliberately extracted domain regions. The filters left 336 eligible positives. We sampled 336 eligible negatives to balance the classes.

We sorted each accession list and shuffled it with `SPLIT_SEED = 314159`. This fixed random seed reproduces the same approximately 70/30 split within each class. The five seeds in Section 2.4 change only the training domains. Every candidate faced the same validation proteins.

**Table 5. Distinct roles of the structural and protein datasets**

| Input | Composition | Purpose |
|---|---|---|
| Training for each candidate | 31 of 39 aligned domains | Learn the family profile |
| Validation | 235 positives + 235 negatives | Select a model and cutoff on 470 proteins |
| Held-out test | 101 positives + 101 negatives | Evaluate the selected rule on 202 proteins |

The 672 benchmark proteins contributed once each, either to the 470 used for selection or to the 202 reserved for testing. A protein carrying several domains still contributed one decision.

**Classification rule.** For a given cutoff, a protein counted as positive when its sequence E-value was at or below that cutoff. A reported hit above the cutoff counted as negative. A protein absent from the hit report also counted as negative and stayed in the evaluation totals. This distinction allows us to separate a weak match from a missing score.

A **true positive (TP)** is a detected reference positive. A **false negative (FN)** is a missed one. A **true negative (TN)** is a correctly rejected reference negative. A **false positive (FP)** is a reference negative called positive. We selected the model using the Matthews correlation coefficient (MCC), which incorporates all four counts. It ranges from −1 for complete disagreement through 0 for no correlation to +1 for perfect agreement.

<details>
<summary>Metric definitions and treatment of missing scores</summary>

- Sensitivity = TP / (TP + FN). Specificity = TN / (TN + FP).
- Precision = TP / (TP + FP). Accuracy = (TP + TN) / (TP + FP + TN + FN).
- F1 = 2TP / (2TP + FP + FN).
- MCC = (TP × TN − FP × FN) / √[(TP + FP)(TP + FN)(TN + FP)(TN + FN)].

The area under the receiver operating characteristic curve (ROC-AUC) measures how well scores rank positives above negatives. Average precision summarizes precision as recall increases. These ranking measures complement the confusion matrix at one cutoff.

A query with no reported hit received an infinite E-value for classification and a tied ranking score of −300. Other hits were ranked by −log₁₀(E). Reported zero E-values were replaced with the smallest positive floating-point value before taking the logarithm.

</details>

## 3. Results and discussion

### 3.1 Model selection and validation

For each profile we tried zero, every finite sequence E-value observed in validation up to 1,000 and the reporting ceiling itself. We retained the smallest cutoff that achieved the maximum MCC. We ranked the five profiles by validation MCC, breaking ties by the area under the receiver operating characteristic curve (ROC-AUC) and then by ascending seed number.

**Table 6. Validation results at the best cutoff for each profile**

| Seed | Best validation cutoff | TP | FP | TN | FN | MCC | ROC-AUC | Average precision |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 9.6 × 10⁻⁸ | 233 | 0 | 235 | 2 | 0.9915 | 0.9957 | 0.9957 |
| 50 | 8.6 × 10⁻⁷ | 233 | 0 | 235 | 2 | 0.9915 | 0.9957 | 0.9957 |
| 100 | 1.5 × 10⁻⁷ | 233 | 0 | 235 | 2 | 0.9915 | 0.9957 | 0.9957 |
| 150 | 3.5 × 10⁻⁸ | 233 | 0 | 235 | 2 | 0.9915 | 0.9957 | 0.9957 |
| **200** | **9.7 × 10⁻⁵** | **234** | **0** | **235** | **1** | **0.9958** | **0.9979** | **0.9979** |

All five profiles correctly rejected the 235 validation negatives. The first four profiles recovered 233 of 235 positives and missed two. Seed 200 recovered one additional positive, increasing MCC from 0.9915 to 0.9958. That single decision accounts for the advantage. The seed simply identifies a reproducible training sample.

![Validation performance as the E-value cutoff changes](https://github.com/user-attachments/assets/ea40593b-04f8-421a-b9bc-05c19ad450b7)

**Figure 9. Effect of relaxing the validation cutoff.** Moving right along the logarithmic E-value axis admits weaker matches. The upper panels show MCC, which includes all four outcomes, and F1, which balances precision and recall. Both improve as more positives are recovered.

The lower panels explain the improvement. False positives stay at zero throughout the displayed grid, while false negatives decline. The highlighted seed 200 curve reaches one miss at E = 0.000097. The remaining positive had no reported hit, so relaxing the cutoff could not recover it. The 300-point grid illustrates the trend. The observed validation E-values determined the exact cutoff.

**Selected rule.** We fixed **seed 200 and sequence E ≤ 9.7 × 10⁻⁵ (0.000097)** before testing. At this stricter threshold the model still detected all 31 of its training domains.

#### Information content of the fitted profiles

All five profiles had 53 match states and 31 training domains. We compared their summary statistics to see how much their fitted parameters varied. HMMER’s **effective sequence count** expresses the information contributed by related training sequences after weighting and model calibration. It can be fractional even though each input contained 31 actual sequences.

![Information content and effective sequence count across five profiles](https://github.com/user-attachments/assets/39ea1eeb-2768-4ade-9243-5312a0574fd7)

**Figure 10. Information content and effective sequence count across the five profiles.** Each group compares the same five seeds, with seed 200 highlighted in orange. Mean relative entropy measures how far the amino-acid preferences at a typical match position depart from background. It rounds to 1.05 bits for every profile. The divergence of the overall amino-acid composition is similarly stable at 0.19–0.20 bits.

The effective sequence count varies from 2.58 to 2.93. Seed 200 has the lowest value and still detects one additional validation positive. These global measures describe the profiles, but none by itself explains the difference in classification. We therefore examined the model one position at a time.

Figure 7 summarized all 39 representatives. Figure 11 shows the fitted probabilities and scores calculated with PyHMMER for the 31 domains selected by seed 200.

![Residue preferences and transitions of the selected profile](https://github.com/user-attachments/assets/9a652c96-ba6b-43a5-9a44-0c5f6fe53766)

**Figure 11. Residue preferences and alignment paths in the selected profile.**

- **A · Profile logo.** Tall stacks indicate positions whose amino-acid preferences differ strongly from background. Prominent cysteines coincide with the structural landmarks identified earlier.
- **B · Emission probabilities.** Each column shows the probability assigned to each amino acid at one match state. Concentrated probability identifies a restricted site. A broader distribution permits more substitutions.
- **C · Scores relative to background.** Positive scores favor residues that occur more often at that position than expected from background. A relatively rare amino acid can therefore be informative even if another residue has a higher absolute probability.
- **D · State transitions.** These probabilities describe whether an alignment follows the consensus, inserts extra residues or skips a position. Gray terminal cells mark unavailable transitions. This panel describes movement through the model, whereas B and C describe residue choice.
- **E · Information by position.** Low Shannon entropy means that few residues share most of the probability. High relative entropy means that those preferences differ strongly from background. Several cysteine positions combine both properties, consistent with the disulfide-stabilized fold.

<details>
<summary>Calculation of position-specific scores and transition probabilities</summary>

For residue a at position i, the emission score is `log₂[pᵢ(a) / q(a)]`, where q is the HMMER null1 background frequency. A score of +1 bit means twice the background probability. Shannon entropy measures how spread out the probabilities are. Relative entropy (KL divergence) measures how far the distribution is from background. In the profile logo each residue receives its state probability multiplied by the state’s relative entropy.

Outgoing transitions are normalized separately for match, insert and delete states. A high transition probability describes a preferred alignment path. It does not measure amino-acid enrichment.

</details>

**Table 7. Information content of each profile in bits and effective sequence count**

| Seed | Effective sequences | Mean Shannon entropy | Mean positional divergence (KL) | Composition divergence (KL) |
|---:|---:|---:|---:|---:|
| 0 | 2.7965 | 3.3299 | 1.0475 | 0.19 |
| 50 | 2.9176 | 3.3334 | 1.0469 | 0.19 |
| 100 | 2.9327 | 3.3404 | 1.0463 | 0.19 |
| 150 | 2.8798 | 3.3421 | 1.0462 | 0.20 |
| **200** | **2.5770** | **3.3354** | **1.0461** | **0.19** |

For seed 200, the mean position-specific divergence is 1.0461 bits, while the composition divergence is only 0.19 bits. Pooling residues across the whole domain averages away much of the signal at specific positions. The small differences among the five unrounded values explain the nearly equal bars in Figure 10.

The profile assigns strong preferences to specific sites while allowing variation elsewhere. We evaluated the resulting rule on the reserved proteins without further adjustment.

### 3.2 Independent test performance

We ran `hmmsearch` against all 202 held-out proteins and matched the reported hits back to the full list of accessions. The 101 negatives with no reported hit therefore remained in the denominator for specificity. Each test decision used the profile and threshold chosen on validation.

**Table 8. Validation and held-out test performance at E ≤ 9.7 × 10⁻⁵**

| Measure | Validation | Test | Interpretation |
|---|---:|---:|---|
| True positives | 234 | 100 | Positive proteins detected |
| False positives | 0 | 0 | Reference negatives called positive |
| True negatives | 235 | 101 | Reference negatives rejected |
| False negatives | 1 | 1 | Missed reference positives |
| Accuracy | 0.9979 | 0.9950 | Fraction of all decisions correct |
| Precision | 1.0000 | 1.0000 | Fraction of positive calls supported by the reference |
| Sensitivity or recall | 0.9957 | 0.9901 | Fraction of reference positives detected |
| Specificity | 1.0000 | 1.0000 | Fraction of reference negatives rejected |
| F1 | 0.9979 | 0.9950 | Harmonic mean of precision and recall |
| MCC | 0.9958 | 0.9901 | Agreement using all four outcome counts |
| ROC-AUC | 0.9979 | 1.0000 | Separation of positive and negative ranks across cutoffs |
| Average precision | 0.9979 | 1.0000 | Precision summarized over changes in recall |

The model made **201 correct decisions out of 202**. It recovered 100 of 101 positives (99.01% sensitivity) and rejected all 101 negatives (100% observed specificity). All 100 proteins called positive were reference positives, giving 100% observed precision. The single missed positive lowers recall and F1. Validation also had one miss, but it occurred among 235 positives, so its effect on sensitivity was smaller.

![Ranking performance and classification at the fixed threshold](https://github.com/user-attachments/assets/f8b6e283-f86e-41a2-9ba7-9c51bc831254)

**Figure 12. Ranking performance and decisions at the selected cutoff.**

- **Upper panels.** The ROC curve plots the fraction of positives recovered against the fraction of negatives accepted as the threshold varies. The precision–recall curve shows the proportion of correct positive calls at each level of sensitivity. All 101 test positives received a score and ranked above all 101 negatives without a hit. This ordering gives a test ROC-AUC and average precision of 1.0.
- **Lower panels.** The confusion matrices count decisions at the single cutoff chosen during validation. Validation has 234 true positives and one miss. Testing has 100 true positives and one miss. Neither set has a false positive. The curves measure ordering across cutoffs, while the matrices show the consequence of using one specific cutoff. A correctly ranked protein can still fall just outside that boundary.

**The missed test protein.** Both resources identify a 57-residue domain in `A0A1Q1NL17`. The Pfam interval runs from residue 32 to 88. The HMM reported 16.1 bits and E = 0.000110. This value is slightly larger than 0.000097, so the protein counted as a false negative. Increasing the threshold to include it would have used test data for tuning. We kept the decision fixed.

**Table 9. Uncertainty in the test estimates from exact two-sided binomial intervals**

| Test measure | Observed | Estimate | 95% interval |
|---|---:|---:|---:|
| Sensitivity | 100/101 | 99.01% | 94.61–99.97% |
| Specificity | 101/101 | 100% | 96.41–100% |
| Precision | 100/100 | 100% | 96.38–100% |

The 95% intervals show the uncertainty behind the point estimates. Even with 101 correct rejections out of 101, the lower bound for specificity is 96.41%. Precision depends on the proportion of positives in the sample, so 100% observed precision on this balanced set cannot be assumed for Swiss-Prot. Related sequences also limit the independence assumed by the binomial calculation.

#### Sequence similarity across training, validation and test sets

No validation accession appeared in the test set, and the benchmark excluded all PDB-linked accessions. Different proteins can still contain the same short domain. To check for that overlap, we extracted each positive protein’s PF00014 intervals and compared them with the **31 ungapped domain sequences used to train seed 200**.

**Table 10. Positive proteins sharing identical or highly similar domains with the selected training set**

| Set | Positive proteins examined | At least one domain identical to a training sequence | At least one domain meeting both cutoffs | Median identity to nearest training domain |
|---|---:|---:|---:|---:|
| Validation | 235 | 0 | 15 | 61.70% |
| Test | 101 | 0 | 10 | 64.44% |

**Identical domain** means that at least one complete annotated domain in the protein has exactly the same length and amino acid at every position as one of the 31 training domains after alignment gaps are removed. An identical short segment is insufficient. The rest of the protein can be entirely different. Each protein contributes at most once to each count, even if it contains multiple domains.

**Highly similar domains** meet both thresholds from Section 2.2, at least 90% identity over at least 80% of the shorter domain. The last column summarizes the nearest training match for each protein, giving preference to matches meeting the coverage criterion. No benchmark positive contained a complete identical training domain. Still, 15 validation proteins and 10 test proteins had a close training relative. The test therefore measures performance on distinct records that span a range of similarities to training.

A separate comparison paired **validation domains with test domains**. Of 35,217 cross-set domain pairs, 325 met both similarity cutoffs, including 18 identical pairs. These 18 compare the two benchmark subsets with each other. The zero counts in the table compare each subset with training. A protein with multiple domains can contribute several pairs to this second analysis.

### 3.3 Swiss-Prot annotation and error analysis

We applied the selected HMM to **all 576,073 Swiss-Prot sequences (209,202,719 residues)**, including incomplete records and proteins excluded from the benchmark. The full search also includes accessions encountered during model development. Its purpose was to map family members across the database. The held-out test remains the estimate of predictive performance.

HMMER reports evidence for the complete protein and for each region aligned to the model. We used the two levels in sequence.

1. **Screen proteins.** HMMER reported 413 targets with the permissive reporting settings. We retained 394 with a sequence E-value at or below 0.000097. The other 19 appeared in the output but did not qualify as positives.
2. **Locate domains.** For each positive protein we assessed every reported region using its independent domain E-value. This measures the evidence for that region on its own in the search. We kept regions with an independent E-value at or below 0.000097.
3. **Resolve overlapping predictions.** We preferred the higher domain bit score, using the smaller independent E-value to break ties. We discarded a lower-ranked region when it overlapped a retained one by at least half the shorter interval. This avoids counting competing alignments of the same region twice.
4. **Check final coordinates.** The 475 retained intervals had no overlaps within a protein.

**Table 11. Protein detections and domain counts in the reviewed database**

| Method or annotation | Positive proteins | Domain intervals |
|---|---:|---:|
| Selected profile HMM | **394** | **475** |
| UniProt Kunitz/BPTI features | 395 | 488 |
| Pfam PF00014 | 397 | 484 |
| Proteins annotated by both resources | 387 | 474 (Pfam coordinates) |

The profile detected **384 of 387 proteins** labeled positive by both resources and **10 of 18** with conflicting labels. Together these groups account for all 394 positive calls. None of the 575,668 double negatives passed. The final row counts Pfam intervals on the 387 proteins with both annotations. Agreement at the protein level leaves room for different start positions, end positions and numbers of copies, so similar totals alone cannot establish identical domain maps.

#### Missed proteins and disagreements between annotations

The table below lists **all three missed proteins out of the 387 positives supported by both resources**. Each row identifies one Swiss-Prot record by its accession. Only one of the three belonged to the held-out test. The other two came from validation and from outside the benchmark. This explains why the full search has three misses while the test has one.

**Table 12. The three proteins annotated by both UniProt and Pfam that the full search missed**

| Swiss-Prot accession | Benchmark group | Full-search score (bits) | Full-search E-value | UniProt length (residues) | Pfam length (residues) |
|---|---|---:|---:|---:|---:|
| `A0A1Q1NL17` | Test | 16.1 | 0.32 | 57 | 57 |
| `D3GGZ8` | Validation | No reported hit | — | 71 | 39 |
| `O62247` | Outside the benchmark | 17.5 | 0.12 | 50 | 50 |

The score and E-value refer to the HMM search of the entire database. The last two columns give the length of the domain annotated by each resource, in amino acids.

- **`A0A1Q1NL17`** retained its 16.1-bit score. Its E-value increased from 0.000110 in the test set to 0.32 in the full database. Both values exceed the cutoff.
- **`D3GGZ8`** had no reported hit. The resources assign substantially different lengths to its domain, 71 and 39 residues. The boundaries merit review, although the length difference alone cannot explain the miss. Changing a cutoff on the saved scores cannot recover an absent score.
- **`O62247`** had a reported match at E = 0.12. Both annotations give a 50-residue region, yet the sequence evidence was too weak for acceptance. Agreement on length alone cannot guarantee a strong score.

![Test scores and the 18 disputed annotations](https://github.com/user-attachments/assets/2c47d286-321e-4b86-ac9d-86f8b186507a)

**Figure 13. Test scores and the separate review of 18 proteins with conflicting annotations.** The left panel describes the **202 held-out test proteins**. The middle and right panels describe a different group, the **18 Swiss-Prot records on which UniProt and Pfam disagree**. These 18 were excluded from the benchmark. The three misses in the preceding table belong to the group with agreeing annotations.

**Left · Scores in the test set.** The horizontal axis groups bit scores from weaker to stronger. Bar height counts proteins in each score range. All 101 reference positives had reported scores, including the one that failed the E-value cutoff. None of the 101 reference negatives had a reported score. This explains the absence of an orange negative distribution. A missing score is different from a score of zero. The histogram shows the strength of reported matches, while the final decision depends on the E-value.

**Middle · Three decisions for each disputed accession.** Each row represents one protein. The columns show the UniProt annotation, the Pfam annotation and the HMM decision. Green cells indicate presence and pale cells indicate absence. Reading across the first ten rows gives **absent, present, present**. The other eight give **present, absent, absent**. The HMM therefore agrees with Pfam in all 18 rows.

**Right · Evidence behind those decisions.** Each point belongs to the accession in the same row of the middle panel. The horizontal axis is −log₁₀(E), so a smaller E-value places a match farther to the right. The dashed line at about 4.01 represents E = 0.000097. Points on or to the right pass. The ten green squares are accepted Pfam-only proteins. Seven orange circles show UniProt-only proteins with reported but insufficient evidence. The gray cross for `P17726` marks a missing hit, so it has no measured E-value.

For example, `P0DQR1` has E = 5.1 × 10⁻²¹ and falls well to the right of the cutoff. `Q8WPG5` has E = 0.0023 and falls to the left. Together the panels distinguish a strong positive, a reported match that fails and a protein with no reported alignment.

**Interpretation.** Seven of the ten Pfam-only entries were marked as fragments, a category excluded from the benchmark. The full search brought these records back into view. PF00014 also guided the choice of training structures, so agreement with Pfam cannot independently establish which annotation is correct. We kept these 18 cases separate from false-positive and false-negative counts.

#### Effect of database size

**Z is the effective number of target sequences in a search.** HMMER uses it to convert the chance of a match against one random target into an expected number of matches across the search. For a fixed bit score, the sequence E-value is approximately **Z × P**, where *P* is the probability that one random target scores at least that highly. Increasing Z gives more opportunities for chance matches. By default, Z equals the number of sequences searched.

This explains the two E-values for `A0A1Q1NL17`. The same 16.1-bit score gave E = 0.000110 among 202 test sequences and E = 0.32 among 576,073 Swiss-Prot sequences. The larger E-value reflects the larger search space. The sequence itself did not change.

To measure the effect of search size, we repeated the searches with `-Z 470`. We chose 470 because the cutoff was selected on the 470 validation proteins. Each search still used its entire original sequence collection, the same HMM and the same cutoff. Only the effective target count used for significance was fixed.

**Table 13. Protein calls using the actual search size and a fixed search size of 470**

| Search | Native Z | Reported at native Z | Positive at native Z | Positive at Z = 470 | Change in positives |
|---|---:|---:|---:|---:|---:|
| Validation | 470 | 234 | 234 | 234 | 0 |
| Test | 202 | 101 | 100 | 100 | 0 |
| Swiss-Prot | 576,073 | 413 | **394** | 401 | +7 |

**Reading the columns.** *Search* names the collection examined. *Native Z* is the actual number of sequences searched. *Reported at native Z* counts proteins that appeared in the permissive hit report, including weak matches. *Positive at native Z* counts those meeting E ≤ 0.000097 under the original settings. *Positive at Z = 470* applies that cutoff with the target count fixed to the validation size. *Change in positives* subtracts the original positive count from the fixed-Z count.

Validation already used Z = 470, so the counts agree by design. Increasing test Z from 202 to 470 changed no decisions. Decreasing Swiss-Prot Z from 576,073 to 470 reduced the E-values enough for seven additional proteins to pass. A calculation using rounded exported values gave 400 positives, one fewer than the direct fixed-Z search. Rounding can therefore matter close to a cutoff.

The primary Swiss-Prot result remains **394 positive proteins** under the original search settings. The 401 calls quantify sensitivity to changing Z. All copy counts and taxonomic results below use the original 394 proteins.

### 3.4 Domain architecture and taxonomic distribution

**A protein is counted once, even when it carries several Kunitz domains.** We grouped the 475 accepted intervals by protein accession and counted the intervals in each protein. In the table, one row groups proteins that have the same number of accepted copies. Multiplying copies per protein by the number of proteins gives the number of domains contributed by that group.

**Table 14. Distribution of 475 localized domains across 394 HMM-positive proteins**

| Accepted domains in one protein | Proteins in this group | Domains contributed by the group |
|---:|---:|---:|
| 0 | 1 | 0 × 1 = 0 |
| 1 | 344 | 1 × 344 = 344 |
| 2 | 36 | 2 × 36 = 72 |
| 3 | 9 | 3 × 9 = 27 |
| 4 | 1 | 4 × 1 = 4 |
| 5 | 1 | 5 × 1 = 5 |
| 11 | 1 | 11 × 1 = 11 |
| 12 | 1 | 12 × 1 = 12 |
| **Total** | **394 proteins** | **475 domains** |

**Single and repeated domains.** Most positive proteins (344 of 394, or 87.3%) had one accepted domain. Another 49 had at least two and supplied 131 domains. For example, the 36 proteins in the two-copy group contribute 72 intervals while adding only 36 protein calls. Together the single-copy and repeated groups give **344 + 131 = 475 domains**.

**The zero-copy row.** One protein passed the whole-sequence threshold, yet none of its individual regions passed the independent domain threshold. A sequence score can combine evidence from several weak regions. We retained this positive protein without assigning a confident domain location. Thus 393 of the 394 positive proteins had at least one localized domain.

The two proteins with the most copies illustrate how repeated regions appear along a sequence and how closely three methods place their boundaries.

![Tandem Kunitz repeats in O76840 and Q868Z9](https://github.com/user-attachments/assets/54f8930a-f174-497a-a0a8-b1f88b557526)

**Figure 14. Repeated Kunitz domains along two long proteins.** Each protein has its own horizontal scale, starting at residue 1. A colored block spans one domain from its first to its last assigned residue. Green shows the HMM predictions, blue shows Pfam PF00014 matches and orange shows UniProt features. Blocks aligned vertically are three descriptions of the same region. Separate blocks along a single track represent different copies.

- **O76840 (2,167 residues).** The HMM places 11 domains in the latter part of the sequence. The first runs from 1,089 to 1,141 and the second from 1,150 to 1,203. Residues 1,142–1,149 form an eight-residue gap between them. The final domain runs from 1,913 to 1,964. The full span contains a series of distinct repeats separated by intervening sequence.
- **Q868Z9 (2,898 residues).** The HMM places 12 domains along this protein. The first extends from 1,612 to 1,663 and the last from 2,317 to 2,372. The separated blocks show that only parts of this region match the Kunitz profile.

The three tracks place the repeats in similar regions. Small offsets at the block edges show differences in the precise first or last residue assigned to a copy. These two accessions contribute **two protein calls and 23 domains**. Only the green track enters the HMM interval total.

#### Distribution across phyla

A phylum groups related organisms. Phyla differ considerably in the number of reviewed sequences available, so we compared both the number of detections and their frequency within each group. We matched each Swiss-Prot accession to its taxonomy record and found no organism identifier discrepancies.

**Table 15. Kunitz detections and detection rates in the six phyla with positive proteins**

| Phylum | Proteins searched | Positive proteins | Positives per 10,000 searched | Localized domains |
|---|---:|---:|---:|---:|
| Cnidaria | 706 | 57 | 807.37 | 60 |
| Mollusca | 2,222 | 16 | 72.01 | 21 |
| Arthropoda | 14,103 | 93 | 65.94 | 115 |
| Annelida | 221 | 1 | 45.25 | 3 |
| Chordata | 87,350 | 223 | 25.53 | 259 |
| Nematoda | 5,409 | 4 | 7.40 | 17 |

**Reading a row.** *Proteins searched* includes every reviewed protein in that phylum. *Positive proteins* counts the unique accessions that passed the sequence rule. The rate divides the second count by the first and multiplies by 10,000. *Localized domains* counts the accepted regions in those proteins, so a protein with several copies adds more than one to the last column.

For Cnidaria, 57 of 706 proteins passed. This gives **57 ÷ 706 × 10,000 = 807.37** positives per 10,000, equivalent to 8.07%. The observed count remains 57. In Nematoda, four proteins account for 17 domains, illustrating how repeats can make the last column much larger than the number of proteins.

These six phyla account for all 394 positive proteins and 475 domains. The search also included other phyla with no detections. This is why the displayed search counts add up to only part of Swiss-Prot.

![Absolute counts and detection rates by phylum](https://github.com/user-attachments/assets/6ce72156-02ea-4df3-9da0-0172098b2ac9)

**Figure 15. Number and frequency of detected proteins by phylum.** The left panel counts each positive accession once. Chordata contributes the most detections (223), followed by Arthropoda (93). The right panel keeps the same row order and adjusts for the number of reviewed proteins in each group. Chordata has 223 positives among 87,350 sequences, or 25.53 per 10,000 (0.26%). Cnidaria has a smaller observed count but the highest rate, 807.37 per 10,000. The different rankings reflect the different denominators.

Rates in small samples can be sensitive to individual records. For example, the Annelida rate of 45.25 per 10,000 comes from just one positive among 221 sequences. These rates describe the reviewed collection and its sampling patterns. They cannot establish the frequency of Kunitz proteins in natural populations.

### 3.5 Limitations and possible refinements

**Related sequences and the alignment method.** The benchmark excluded training accessions, but ten test positives had a close training relative. Keeping whole sequence-similarity groups together in future splits would measure transfer to more distant relatives. Comparing a sequence-only profile and a structure-guided profile on those same splits would isolate the contribution of structural alignment. The present experiment did not make that comparison.

**Annotation and domain boundaries.** PF00014 helped identify both the structural examples and the reference positives. Independent structural or experimental evidence would help resolve the 18 disagreements. Independently curated start and end positions would also allow direct measurement of boundary accuracy and copy number. The protein-level test measures detection and cannot establish those details.

**Search size.** The seven extra calls in the fixed-Z search show that a numerical E-value cutoff can behave differently when the database size changes. Future comparisons should define the search size in advance or validate a bit-score decision rule on a separate validation set.

### 3.6 Reproducibility checks

All **38 consistency checks** passed. Six compared the selected seed, two validation thresholds, the representative count and the two Swiss-Prot totals with the saved analysis. Thirteen checks covered the validation results and another thirteen covered the test results. One verified the benchmark accessions, labels and split assignments. Five compared the saved HMM files byte for byte using their hashes.

These checks confirm that the reported results agree with the archived run. The held-out test provides the evidence for predictive performance.

The recorded software versions were Python 3.13.18, Biopython 1.88, PyHMMER 0.11.0, PyMOL Open Source 3.2.0a0.post5859 and US-align build 20261019.

## 4. Conclusions

**The structural alignment captured a conserved Kunitz core.** Selecting 39 representatives from 324 fragments reduced the influence of repeated structures while retaining 27 of 29 mapped Swiss-Prot accessions. Median sequence identity fell to 39.22%, yet the median of the pairwise TM-scores was 0.831. The structural overlays and conserved cysteines show why a position-specific model can recognize the family across varied sequences.

**The selected profile recognized nearly all held-out positives.** Among five training samples, seed 200 recovered one additional validation positive without adding a false positive. At the validation-selected E-value cutoff of 0.000097, the model detected 100 of 101 test positives and rejected all 101 negatives (MCC 0.9901). The one miss, `A0A1Q1NL17`, ranked above all test negatives but narrowly failed the cutoff. This distinction between ranking and classification explains the perfect test ROC-AUC alongside one error.

**The full search revealed both single domains and repeated copies.** Across 576,073 reviewed proteins, 394 passed the sequence rule. Of these, 344 contained one accepted domain, 49 contained several and one had no separately supported interval. The resulting 475 nonoverlapping domains include 23 in just two proteins. Chordata supplied the most positive proteins, while Cnidaria had the highest detection rate relative to the number searched.

**The strongest evidence concerns protein-level detection in this collection.** The model recovered 384 of 387 proteins supported by both annotation resources. The other ten positive calls came from the disputed Pfam-only group. Close relatives across datasets and the seven additional calls under fixed Z limit extrapolation to unrelated sequences or different search sizes. Recognition of a family member alone cannot establish its precise domain boundaries, inhibitory function or target specificity.

---

## Additional Program

### Human-reference BLASTP screening for Kunitz domains

The separate exercise on slide 26 used BLASTP to search full protein sequences for local similarity to individual human Kunitz domains. The profile HMM combines residue preferences across structurally aligned examples. Comparing the two approaches on the same proteins allowed us to measure their agreement while preserving the original HMM predictions and threshold.

#### A. Human reference and balanced evaluation panel

We divided the 387 proteins annotated by both resources into **18 human proteins** (taxonomy ID 9606) and **369 nonhuman proteins**. The human group supplied candidate reference domains. All 369 nonhuman positives entered the exercise panel.

To prevent a query from matching itself, we excluded every benchmark accession from the human reference. We extracted eligible PF00014 intervals of 35–90 residues and used `makeblastdb` to build the fixed database of **17 domains from 9 human proteins**. Some proteins contributed multiple intervals. We verified that the stored sequences matched the reference FASTA and that no benchmark accession occurred in it.

We reproduced the original negative sampling order, verified the first 336 benchmark negatives and took the next 33 to reach 369. The balanced panel therefore contained **369 nonhuman positives and 369 sampled negatives**. We reserved all 738 accessions for exclusion from the subsequent Swiss-Prot screen.

#### B. Calibration and matched test

We compared the two methods on exactly the same nonhuman test records. BLASTP used full-length queries against the fixed human-domain database. This kept the target search space constant across the BLASTP searches.

We retained one target per query with `-max_target_seqs 1` and allowed reporting up to E = 1,000. Among reported alignments we selected the smallest E-value, breaking ties by higher bit score. Queries with no reported alignment counted as negative.

After excluding human queries, 650 members of the original benchmark remained. We used 455 for validation and reserved 195 for the matched test. Maximizing validation MCC gave a BLASTP cutoff of **E ≤ 1.3 × 10⁻⁵**. We kept this value fixed for the test and the remaining searches.

We restricted the existing HMM test calls to the same 98 positive and 97 negative nonhuman proteins. Each method retained its own validation-selected cutoff because their scoring systems and target databases differ.

**Table A1. Independent comparison on the same 195 nonhuman test proteins**

| Measure | Profile HMM | Human-reference BLASTP |
|---|---:|---:|
| Sequence E-value cutoff | 9.7 × 10⁻⁵ | 1.3 × 10⁻⁵ |
| True positives / false negatives | 97 / 1 | 98 / 0 |
| True negatives / false positives | 97 / 0 | 97 / 0 |
| Sensitivity | 0.9898 | 1.0000 |
| Specificity | 1.0000 | 1.0000 |
| Precision | 1.0000 | 1.0000 |
| F1 | 0.9949 | 1.0000 |
| MCC | 0.9898 | 1.0000 |
| ROC-AUC | 1.0000 | 1.0000 |
| Average precision | 1.0000 | 1.0000 |

Both methods rejected all 97 negatives and ranked every positive above every negative. BLASTP detected all 98 positives. The HMM detected 97 and missed `A0A1Q1NL17`, the same borderline case described in the main study. This one record explains the differences in sensitivity, F1 and MCC. A single extra correct decision on 195 proteins provides limited evidence for choosing one method over the other in a new population.

#### C. Coverage of the complete balanced panel

We then applied the fixed BLASTP rule to the complete balanced panel. We reused the 650 existing scores and searched the remaining 88 proteins against the same human reference.

**Table A2. BLASTP classifications across the 738 labeled proteins**

| Reference class | BLASTP positive | BLASTP negative | Total |
|---|---:|---:|---:|
| Nonhuman concordant positive | 368 | 1 | 369 |
| Random concordant negative | 0 | 369 | 369 |
| **Total** | **368** | **370** | **738** |

BLASTP detected 368 of 369 positives (99.73%) and rejected all 369 sampled negatives. The 370 negative decisions consist of those 369 correct rejections and one missed positive. The miss lay outside the smaller held-out group. Because this broader panel includes validation records, it measures coverage of the exercise collection. Table A1 provides the independent comparison.

#### D. Prediction on the remaining Swiss-Prot sequences

For the final screen we removed all 18 human positives, including those without a domain in the reference, along with the 369 nonhuman positives and 369 sampled negatives. These 756 accessions were unique. All 18 disputed records remained eligible for screening.

The remaining search included **576,073 − 18 − 369 − 369 = 575,317 queries**.

**Table A3. BLASTP decisions for the remaining Swiss-Prot proteins**

| Outcome | Proteins | Decision |
|---|---:|---|
| Reported alignment at or below the frozen cutoff | 15 | Candidate for review |
| Reported alignment above the cutoff | 558,468 | Negative |
| No reported alignment | 16,834 | Negative |
| **Total** | **575,317** | **One decision per query** |

BLASTP reported an alignment for 558,483 queries. Only 15 met the fixed cutoff of 0.000013. The remaining 558,468 reported matches were too weak, and a further 16,834 queries had no reported alignment. The reporting ceiling therefore had a substantial effect on the size of the output while the stricter cutoff determined the candidate list.

We restricted the existing HMM calls to the same 575,317 accessions. This puts both methods on the same denominator and excludes previously known positives from both counts.

**Table A4. Predictions by annotation group on the same remaining accessions**

| Annotation group | Proteins in remainder | BLASTP positive | HMM positive |
|---|---:|---:|---:|
| Pfam only | 10 | 10 | 10 |
| UniProt only | 8 | 4 | 0 |
| Neither resource | 575,299 | 1 | 0 |
| **Total** | **575,317** | **15** | **10** |

Both methods recovered the ten Pfam-only entries. BLASTP also detected four of the eight UniProt-only proteins and one protein with neither Kunitz annotation. The four UniProt-only cases have conflicting reference labels. Under our benchmark definition, the fifth counts as a false positive because neither resource annotates a Kunitz domain.

**Basis for the fifth call.** Its best local alignment to one of the 17 human Kunitz domains met the fixed BLASTP cutoff (E ≤ 1.3 × 10⁻⁵). We assigned annotation groups after scoring. A short region of similarity can pass this threshold even when the evidence for a complete domain remains uncertain.

**Proposed checks for all five candidates.** A follow-up would measure how much of the reference domain each alignment covers and compare the positions and spacing of the six conserved cysteines with the pattern in Figure 7. In mature BPTI these occur at residues 5, 14, 30, 38, 51 and 55. Allowing for insertions and deletions, a match spanning these sites would support the Kunitz fold more strongly than a short match to one motif. The sequence pattern alone cannot confirm the three disulfide bonds.

**Conclusion.** BLASTP recovered one additional reference positive in the matched test (Table A1). The five additional calls in the wider screen (Table A4) remain candidates for review. Their number alone cannot establish greater sensitivity, especially because PF00014 contributed to both the human reference and the evaluation labels.
