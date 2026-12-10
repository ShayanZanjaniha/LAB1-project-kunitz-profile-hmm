# A structure-guided profile HMM for Kunitz domains in Swiss-Prot

*Laboratory of Bioinformatics I · Module 2 · University of Bologna*

[Open the notebook in Google Colab](https://colab.research.google.com/drive/1J4E7ho8eZyBjCe3RinwwXT7618f8jlU6)

## Contents

- [Abstract](#abstract)
- [1. Introduction](#1-introduction)
- [2. Materials and methods](#2-materials-and-methods)
  - [Data sources and domain selection](#21-data-sources-and-domain-selection)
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
- [References](#references)
- [Additional Program · BLASTP comparison](#additional-program)

## Abstract

**Motivation.** Kunitz domains occur both in short inhibitors and as repeated units in large proteins. We asked whether a profile hidden Markov model (HMM) trained on structurally aligned domains could recognize these different contexts.

**Results.** We selected 39 representatives from 324 experimental fragments and evaluated five profiles. The chosen model detected 100 of 101 held-out positives and rejected all 101 negatives (Matthews correlation coefficient 0.9901). Across 576,073 reviewed Swiss-Prot proteins, it identified 394 positive proteins and 475 nonoverlapping domain intervals. Comparing these calls with existing annotations exposed three missed consensus positives and highlighted the effect of database size on borderline matches.

**Availability and implementation.** The linked Colab notebook implements the analysis in Python using US-align and HMMER.

**Contact.** Repository maintainer `ShayanZanjaniha` on GitHub.

## 1. Introduction

**How can we recognize the same domain in proteins of very different lengths?** We focused on the short region that forms the Kunitz fold. A single profile can then search for that region anywhere along a protein, including several times in the same sequence.

Bovine pancreatic trypsin inhibitor (BPTI), also known as aprotinin, illustrates the structural problem. Three disulfide bonds stabilize a compact α+β fold. A surface loop presents Lys15 to trypsin. In other family members, the scaffold can remain similar even when exposed residues change. This makes the family a useful case for aligning proteins by three-dimensional structure [1, 3, 6].

![The trypsin–BPTI interface in PDB 3TGI](https://github.com/user-attachments/assets/15ff9fea-7360-4c6d-b753-3e000c94dbe7)

**Figure 1. The trypsin–BPTI interface in PDB 3TGI.** The overview shows rat trypsin (chain E, gray) bound to BPTI (chain I, orange). The close-up places Lys15 in red beside protease residues within 4 Å in blue. The measured sulfur–sulfur distances for Cys5–Cys55, Cys14–Cys38 and Cys30–Cys51 were 2.03, 2.09 and 2.03 Å. The three bridges constrain the scaffold that presents the binding loop.

This structure suggested a testable strategy. We would learn which positions stay conserved across experimentally resolved Kunitz domains, then test whether those preferences identify full-length proteins. We treated **protein detection** and **domain localization** as separate outcomes. A protein with three supported copies contributes one protein call and three intervals. A family match alone cannot establish its inhibitory activity or target specificity.

## 2. Materials and methods

**How did we build a model and give it a fair test?** We used structures to learn the family pattern, reviewed sequences to evaluate recognition and a separate validation set to choose the detection threshold. We kept the test labels out of model selection.

### 2.1 Data sources and domain selection

**Which records could serve as training examples and which could serve as reference labels?** We fixed the input snapshot at **8 December 2026, 13:35:56 UTC**. All protein counts use the same Swiss-Prot FASTA, so an accession can be followed from annotation through prediction [2, 3].

**Table 1. Data sources and their roles in the analysis**

| Source | What the notebook retrieved | Why it was needed |
|---|---|---|
| UniProtKB/Swiss-Prot | Reviewed FASTA, domain features and taxonomy | Define the search universe, extract Kunitz/BPTI annotations and obtain denominators by phylum |
| Pfam PF00014 through InterPro | Reviewed protein matches and their sequence coordinates | Cross-check the UniProt labels and extract reference domains |
| RCSB Protein Data Bank | PF00014 polymer entities, chain mappings, methods, resolution and macromolecular coordinates | Build the structural alignment and inspect the fold |

Swiss-Prot supplied the complete proteins. Pfam supplied domain boundaries and a second annotation source. The PDB supplied atomic coordinates. This distinction matters because a single protein can have several domain intervals, and a single interval can be represented by many experimental chains.

We extracted UniProt `DOMAIN` features containing Kunitz or BPTI and retrieved reviewed PF00014 matches from InterPro. We restricted both lists to accessions in the FASTA and assigned each accession to one of four groups. The interval coordinates were kept separately for later analysis.

**Table 2. Agreement between UniProt and Pfam at the protein level**

| UniProt feature | Pfam PF00014 | Proteins | Role |
|---|---|---:|---|
| Present | Present | 387 | Candidate positive pool |
| Absent | Absent | 575,668 | Candidate negative pool |
| Present | Absent | 8 | Held out for annotation review |
| Absent | Present | 10 | Held out for annotation review |
| **Total** | | **576,073** | Full search universe |

The resources agreed on 387 positives and 575,668 negatives. We reserved the 18 disagreements for later review. Only 0.0672% of the entire database had both positive annotations. A classifier that always predicted absence would therefore appear highly accurate while missing the entire family. This motivated a balanced evaluation set.

**Which PDB coordinates should enter the alignment?** We searched RCSB polymer entities annotated with PF00014. An entity describes a distinct molecule in a PDB entry, while a chain is one physical copy. We mapped each family interval to the corresponding mmCIF chains and extracted only observed residues within that interval. This excluded binding partners and unrelated domains on the same chain. We recorded mutations, missing coordinates and chain identifiers so that experimental variants could be traced [1, 6].

**Table 3. Selection of experimental Kunitz fragments**

| Stage | Count | Decision and rationale |
|---|---:|---|
| PDB polymer entities retrieved | 205 | Search at the entity level to distinguish the molecules in one entry |
| Verified PF00014 intervals | 206 | Retain the domain boundaries associated with the family |
| Intervals 35–90 residues long | 204 | Exclude two very short intervals while allowing length variation around the 53-residue mode |
| Extracted chain fragments | 327 | Preserve different experimental copies of eligible intervals during quality assessment |
| Accepted experimental methods | 327 | Admit X-ray, NMR and electron microscopy structures |
| Resolution criterion passed | 324 | Exclude three fragments above 3.5 Å. Keep and flag 27 NMR fragments without numeric resolution |
| At least 60% coordinate coverage | 324 | Require observed residues across most of the annotated interval |

Two intervals fell outside the length range. The remaining 204 intervals yielded 327 fragments because several chains can represent the same interval. Three fragments failed the resolution filter. All 324 remaining fragments met the coverage rule. We retained the 27 NMR fragments without a numeric resolution and excluded them from resolution summaries.

![Annotation agreement and structural data quality](https://github.com/user-attachments/assets/6276caa9-b30b-4513-b760-80f7c73142ad)

**Figure 2. Annotation agreement and structural data quality.** Panel A uses a logarithmic axis to show the 18 disagreements beside the large negative class. In panel B, 183 of 206 PDB intervals span 53 residues. Panel C summarizes 300 fragments with a numeric resolution, with a median of 1.90 Å. Panel D shows complete coordinate coverage for 304 of 327 fragments. Resolution describes the level of detail in a structure. Coverage measures how much of the annotated domain was observed. Both checks were needed.

**Outcome.** The 324 retained domain fragments supplied the alignment input. We kept their linked protein accessions for exclusion from the evaluation sets.

### 2.2 Structural alignment and redundancy reduction

**How could we align equivalent residues without letting a frequently studied protein dominate the model?** We first established positional correspondence in three dimensions. We then selected representatives from the aligned domains so that repeated structural determinations would have less influence on training.

We used US-align in multiple-structure mode (`-mm 4 -mol prot`) to superpose the isolated domains [4]. Spatial correspondence helps align residues that occupy similar positions even after substitutions have reduced sequence identity. We standardized gaps and checked that all **324 rows spanned the same 68 alignment columns**. We retained both FASTA and Stockholm representations so the selected rows could be passed to HMMER without realignment.

**Why require both identity and coverage?** A short conserved motif can match perfectly even when the surrounding domains differ. For each local alignment, we calculated identity as the fraction of paired positions with identical residues. We divided the number of paired positions by the shorter domain length to calculate coverage. We grouped two sequences only if identity was **at least 90%** and coverage was **at least 80%**.

For example, 18 identical pairs among 20 aligned positions give 90% identity. If the shorter domain has 50 residues, coverage is just 40%. The filter keeps the two domains separate because the match covers too little of the sequence.

<details>
<summary>How representatives were selected and checked</summary>

The code sorted sequences by descending ungapped length and then descending identifier. The local alignment used +2 for a match, −1 for a mismatch, −8 for gap opening and −0.5 for extension. The first retained representative meeting both criteria absorbed the candidate. If no representative qualified, the candidate became a new one.

Every removed fragment had a qualifying representative. Replaying the procedure reproduced the saved identifiers, order and aligned sequences. Local alignment determined membership. Identities calculated from the structural alignment provided a separate diagnostic because gap placement can differ.

</details>

**Table 4. Sequence diversity before and after representative selection**

| Measure | Initial alignment | After selection |
|---|---:|---:|
| Domain fragments | 324 | 39 |
| PDB entries | 196 | 36 |
| Reviewed accessions mapped in the lineage data | 29 | 27 |
| Organism identifiers with a mapping | 18 | 17 |
| Median fragment length | 53 aa | 53 aa |
| Unique sequence pairs | 52,326 | 741 |
| Pairs passing both cutoffs in the local alignment | 17,924 | 0 |
| Pairs passing both cutoffs in the structural alignment | 17,733 | 0 |
| Median identity in the structural alignment | 46.15% | 39.22% |

The filter removed 285 fragments but retained 17 of the 18 mapped organism identifiers. Median length stayed at 53 residues. The lower identity after selection therefore reflects less repeated sampling of close sequences, with little change in typical fragment length. One starting fragment lacked a reviewed mapping, so organism counts describe the mapped subset.

![Sequence identity before and after filtering](https://github.com/user-attachments/assets/83f0b3fd-3d35-4c4b-9b21-6d764652ec03)

**Figure 3. Sequence identity before and after filtering.** The original heatmap contains a large block of nearly identical sequences. After filtering, this block largely disappears. The histograms use identical five-percentage-point bins and normalize each distribution by its own pair count. This lets us compare 52,326 original pairs with 741 retained pairs. The dashed line marks identity alone. Different gap placements in local and structural alignments explain the small difference in their original pair counts above both cutoffs.

![Representative groups and the joint identity and coverage criterion](https://github.com/user-attachments/assets/18e55a10-05f8-43f6-9569-cb049c22a3b0)

**Figure 4. Representative groups and the joint identity and coverage criterion.** The largest group, represented by 8PTI, contains 171 of the 324 fragments. Sixteen groups have only one member. The center panel shows pair density before filtering, and the right panel shows individual pairs afterwards. Seventeen retained pairs reach 90% local identity, yet all fall below 80% coverage. The empty outlined region confirms that no retained pair satisfies both criteria.

**Outcome.** We retained **39 representatives**. Each of the 285 excluded fragments had a documented match to a retained representative. We next checked whether the more diverse alignment still described one coherent fold.

### 2.3 Conservation of the Kunitz fold

**Did the selected domains still share the same structure despite their sequence differences?** We compared all 39 × 38 / 2 = 741 unique pairs with US-align. For each pair we averaged the two TM-scores obtained by normalizing to the two chain lengths. A higher TM-score indicates a more similar overall fold. We also calculated the root-mean-square deviation (RMSD) of aligned Cα atoms. A smaller RMSD indicates closer spatial agreement [4].

**Table 5. Sequence and structural similarity among the 39 representatives**

| Measurement | Observed result | Reading |
|---|---:|---|
| Median sequence identity | 39.22% | The typical pair differs at many positions |
| Median pairwise mean TM-score | 0.831 | Many pairs retain a similar fold |
| Middle 50% of mean TM-scores | 0.750–0.899 | The degree of structural conservation varies |
| Median Cα RMSD | 1.28 Å | Corresponding atoms often align closely |
| Median aligned length and coverage | 53 residues, 100% | Typical comparisons span the shorter domain |
| Pairs with ≥80% coverage in both alignments | 703 of 741 | Subset used for the identity versus TM-score plot |
| Spearman correlation in that subset | 0.067 | A weak monotonic relationship in this selected sample |

The typical pair shared fewer than half of its aligned amino acids, yet its mean TM-score was high and its Cα deviation was small. The median alignment covered the full shorter domain. This makes it unlikely that the apparent similarity arose solely from a short matching segment.

![Sequence identity and structural similarity for the same domain pairs](https://github.com/user-attachments/assets/2f0c3150-723c-40f6-9e6a-afdd2b0f53af)

**Figure 5. Sequence identity and structural similarity for the same domain pairs.** Each matrix uses the same cluster order, so a row and column refer to the same pair throughout. Gray cells mark comparisons with insufficient coverage. The scatter plot retains 703 pairs with at least 80% shorter-domain coverage in both alignments. Many moderately similar sequences have high TM-scores. The rank correlation of 0.067 describes this filtered sample, where pairs share domains and the identity range is restricted.

We then asked where the structural differences occur. We clustered the representatives by average linkage on 1 − mean TM-score and chose a central observed structure from each of five clusters. PyMOL aligned their Cα atoms for visual inspection. These five structures illustrate structural diversity and were selected independently of the subsequent training samples.

![Superposition of five Kunitz structures](https://github.com/user-attachments/assets/f09f9b15-8da9-4b28-8d76-c34914726491)

**Figure 6. Superposition of five Kunitz structures.** The central elements overlap closely around the three disulfide bridges shown on the reference structure. Several exposed loops diverge. A single overall similarity score would hide the distinction between the conserved core and the more variable surface.

![Amino-acid conservation across the 39 aligned representatives](https://github.com/user-attachments/assets/4d8f70d4-8325-4bf8-9e8f-66c7375c914e)

**Figure 7. Amino-acid conservation across the 39 aligned representatives.** Tall stacks identify informative columns. The six cysteine guides map the disulfide pairs in Figure 1. The orange guide marks Lys15, surrounded by more variable positions. We transferred mature BPTI numbering through the 8PTI representative, so residue numbers need not equal alignment columns. The prominent cysteines agree with the structural evidence for a conserved scaffold.

**Outcome.** The alignment contained both stable structural landmarks and variable positions. That combination justified fitting a profile that assigns a different amino-acid distribution to each consensus position.

### 2.4 Profile construction and training checks

**Would different choices of representative structures change the model?** We drew five training samples from the same set of 39 domains. Each draw used 80% of the pool, rounded to 31 domains, sampled without replacement. We used seeds **0, 50, 100, 150 and 200** so each draw could be reproduced. The five samples can overlap. The eight unused domains in each draw were never treated as an independent test set.

For every sample we preserved the structural alignment columns in Stockholm format and ran HMMER `hmmbuild --amino --symfrac 0.5` [5]. The occupancy rule determines which columns have enough residue support to become consensus positions. Each of the five profiles had **53 match states** from the original 68 alignment columns.

**Table 6. How a profile HMM represents sequence variation**

| State | Role during alignment |
|---|---|
| Match | Align a residue to a consensus position with its own amino-acid preferences |
| Insert | Allow additional residues between consensus positions |
| Delete | Skip a consensus position when the query lacks that residue |

Together these states allow a candidate sequence to follow the conserved core while accommodating an extra loop residue or a missing position. The profile can therefore score local domains embedded in otherwise unrelated full-length proteins.

![From experimental structures to five candidate profiles](https://github.com/user-attachments/assets/1a328cb6-f2c2-43d0-a4dc-8555cec53789)

**Figure 8. From experimental structures to five candidate profiles.** The upper row follows PDB entities, intervals and chain fragments. The lower row follows quality control, structural alignment, representative selection and profile construction. The increase during chain extraction comes from multiple physical copies. The largest decrease, from 324 to 39, comes from sequence redundancy. Experimental quality filtering alone removed only three fragments.

**Training check.** We searched each model against its own 31 ungapped training domains using `hmmsearch`. All five reported **31/31** at the permissive reporting ceiling of E = 1,000. This check would expose a badly formed alignment or profile, but a model can recognize familiar inputs and still fail on new proteins. We therefore evaluated the five models on the same independent collection of full-length sequences.

### 2.5 Benchmark design and evaluation criteria

**How could we choose a cutoff without using the final test results?** We assigned separate roles to training, validation and testing. Training established the profile parameters. Validation selected the profile and its operating threshold. Only the selected rule was evaluated on the held-out test set.

We kept reviewed Swiss-Prot sequences with concordant labels. We excluded entries described as fragments, sequences shorter than 35 residues and all proteins whose accessions appeared on the list of 30 PDB-linked identifiers. This list covered all linked records, including one without a reviewed lineage mapping in Table 4. These filters left 336 eligible positives. We sampled an equal number of eligible negatives.

We sorted the two accession lists and used `SPLIT_SEED = 314159` to shuffle them reproducibly. We divided each class approximately 70/30. This seed fixes the benchmark. The five seeds in Section 2.4 vary the training domains while leaving the evaluation proteins unchanged.

**Table 7. Distinct roles of the structural and protein datasets**

| Input | Composition | Purpose |
|---|---|---|
| Training for each candidate | 31 of 39 aligned domains | Learn the family profile |
| Validation | 235 positives + 235 negatives | Select a model and cutoff on 470 proteins |
| Held-out test | 101 positives + 101 negatives | Evaluate the selected rule on 202 proteins |

The same 470 validation proteins were available for all five profiles. We reserved 202 proteins for the final test, with 101 in each class. Keeping these records separate prevents a favorable test result from influencing the choice of model.

**How is a search hit converted to a decision?** A bit score summarizes alignment evidence. The E-value estimates the number of chance matches at least as strong expected in a search of that size. Smaller E-values give stronger evidence. We kept weak reported hits up to E = 1,000 for analysis. The actual classification rule was **sequence E ≤ the validation-selected cutoff**. We retained all proteins with no reported hit and classified them as negative.

We counted true positives (TP), false positives (FP), true negatives (TN) and false negatives (FN). We optimized the Matthews correlation coefficient (MCC) because it uses all four counts. Its range runs from −1 for complete disagreement through 0 for no correlation to +1 for perfect agreement.

<details>
<summary>Metric definitions and treatment of missing scores</summary>

- Sensitivity = TP / (TP + FN). Specificity = TN / (TN + FP).
- Precision = TP / (TP + FP). Accuracy = (TP + TN) / (TP + FP + TN + FN).
- F1 = 2TP / (2TP + FP + FN).
- MCC = (TP × TN − FP × FN) / √[(TP + FP)(TP + FN)(TN + FP)(TN + FN)].

The area under the receiver operating characteristic curve (ROC-AUC) measures how well scores rank positives above negatives. Average precision summarizes precision as recall increases. These ranking measures complement the confusion matrix at one cutoff.

A query with no reported hit received an infinite E-value for classification and a tied ranking score of −300. Other hits were ranked by −log₁₀(E). Reported zero E-values were replaced with the smallest positive floating-point value before taking the logarithm.

</details>

**Outcome.** Each candidate faced the same protein-level evaluation, with a predefined selection criterion and an untouched test set.

## 3. Results and discussion

**How well did the profile generalize?** We first compared the candidates on validation proteins, then measured the selected model on the held-out test set. Only after fixing the decision rule did we interpret its predictions across the full database.

### 3.1 Model selection and validation

**Which training sample and E-value threshold gave the best balance of errors?** For each candidate, we evaluated zero, every finite validation E-value up to 1,000 and the reporting ceiling itself. We retained the smallest cutoff attaining the maximum MCC. We ranked profiles by validation MCC, then ROC-AUC and finally ascending seed number if a tie remained.

**Table 8. Validation results at the best cutoff for each profile**

| Seed | Best validation cutoff | TP | FP | TN | FN | MCC | ROC-AUC | Average precision |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 9.6 × 10⁻⁸ | 233 | 0 | 235 | 2 | 0.9915 | 0.9957 | 0.9957 |
| 50 | 8.6 × 10⁻⁷ | 233 | 0 | 235 | 2 | 0.9915 | 0.9957 | 0.9957 |
| 100 | 1.5 × 10⁻⁷ | 233 | 0 | 235 | 2 | 0.9915 | 0.9957 | 0.9957 |
| 150 | 3.5 × 10⁻⁸ | 233 | 0 | 235 | 2 | 0.9915 | 0.9957 | 0.9957 |
| **200** | **9.7 × 10⁻⁵** | **234** | **0** | **235** | **1** | **0.9958** | **0.9979** | **0.9979** |

Four profiles detected 233 of 235 positives. Seed 200 detected 234 and rejected the same 235 negatives. One additional correct decision accounts for its higher MCC. The numeric seed has no biological significance, and the size of a cutoff by itself says little about model quality.

![Validation performance as the E-value cutoff changes](https://github.com/user-attachments/assets/ea40593b-04f8-421a-b9bc-05c19ad450b7)

**Figure 9. Validation performance as the E-value cutoff changes.** Moving right admits weaker matches. The upper panels track MCC and F1. The lower panels show zero false positives across the grid and a decline in false negatives. The highlighted seed 200 reaches one miss at the selected cutoff. That last validation protein had no reported hit, so relaxing the threshold on these scores could not recover it. The 300-point logarithmic grid was used for display. We used the observed values to locate the precise optimum.

**Decision.** We fixed **seed 200 and E ≤ 9.7 × 10⁻⁵** before scoring the test set. The selected profile also recognized all 31 of its own training domains at this stricter threshold.

#### Information content of the fitted profiles

**What distinguished the five profiles?** We compared the saved HMMER statistics to see whether overall composition or information content explained the small performance difference. All five profiles had the same length and the same number of input domains. The effective sequence count describes the contribution of related sequences after model weighting.

![Information content and effective sequence count across five profiles](https://github.com/user-attachments/assets/39ea1eeb-2768-4ade-9243-5312a0574fd7)

**Figure 10. Information content and effective sequence count across five profiles.** Orange identifies the selected model. Mean match-state relative entropy rounds to 1.05 bits for all five profiles. Composition divergence ranges from 0.19 to 0.20 bits. Effective sequence count varies more, from 2.58 to 2.93. Seed 200 has the lowest effective count but recovers one more positive. Global summary statistics alone therefore do not explain the validation ranking.

We examined the selected model position by position with PyHMMER. Figure 7 summarizes all 39 representatives, whereas the following profile uses only the 31 training domains drawn with seed 200.

![Residue preferences and transitions of the selected profile](https://github.com/user-attachments/assets/9a652c96-ba6b-43a5-9a44-0c5f6fe53766)

**Figure 11. Residue preferences and transitions of the selected profile.** Panel A shows the profile logo. Panels B and C distinguish the absolute probability of a residue from its enrichment over background. Panel D shows transitions between match, insert and delete states. Gray terminal cells indicate unavailable transitions. Panel E shows how strongly each position favors particular residues. Several cysteine-rich positions have high information and low uncertainty, consistent with the disulfide-stabilized scaffold in Figure 1.

<details>
<summary>Position-specific scores and exact model statistics</summary>

For residue a at position i, the emission score is `log₂[pᵢ(a) / q(a)]`, where q is the HMMER null1 background frequency. A score of +1 bit means twice the background probability. Shannon entropy measures how spread out the probabilities are. Relative entropy (KL divergence) measures how far the distribution is from background. In the profile logo each residue receives its state probability multiplied by the state’s relative entropy.

Outgoing transitions are normalized separately for match, insert and delete states. A high transition probability describes a preferred alignment path. It does not measure amino-acid enrichment.

**Table 8a. Profile statistics calculated from the saved models, with entropies and divergences in bits**

| Seed | Effective sequences | Mean Shannon entropy | Mean match-state KL | Composition KL |
|---:|---:|---:|---:|---:|
| 0 | 2.7965 | 3.3299 | 1.0475 | 0.19 |
| 50 | 2.9176 | 3.3334 | 1.0469 | 0.19 |
| 100 | 2.9327 | 3.3404 | 1.0463 | 0.19 |
| 150 | 2.8798 | 3.3421 | 1.0462 | 0.20 |
| **200** | **2.5770** | **3.3354** | **1.0461** | **0.19** |

The selected model carries an average of 1.0461 bits of positional information relative to the HMMER background. Composition divergence describes the overall mixture of amino acids, so its smaller value answers a different question. The agreement of the rounded match-state values with Figure 10 also explains why the bars look almost identical.

</details>

The profile captured strong constraints at particular positions alongside variation elsewhere. We next tested the locked rule on proteins that had played no role in choosing it.

### 3.2 Independent test performance

**How many previously held-out proteins did the selected profile classify correctly?** We ran `hmmsearch` on all 202 test sequences and joined the hit table back to the complete list of test accessions. This step kept the 101 negatives with no reported hit in the denominator for specificity.

**Table 9. Validation and held-out test performance at E ≤ 9.7 × 10⁻⁵**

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
| ROC-AUC | 0.9979 | 1.0000 | How well scores separate the classes across cutoffs |
| Average precision | 0.9979 | 1.0000 | Precision summarized over changes in recall |

The selected model made 201 correct decisions in 202 tests. It missed one positive and made no false-positive calls. Test sensitivity was 99.01% and observed specificity was 100%. The validation scores helped select the model, so the test scores provide the more informative estimate of transfer to new records.

![Ranking performance and classification at the fixed threshold](https://github.com/user-attachments/assets/f8b6e283-f86e-41a2-9ba7-9c51bc831254)

**Figure 12. Ranking performance and classification at the fixed threshold.** The upper panels summarize ROC and precision–recall performance across cutoffs. The lower panels show the confusion matrices at the chosen cutoff. Every test positive had a reported hit and ranked above the 101 no-hit negatives, yielding a test ROC-AUC and average precision of 1.0. One of those positives still fell outside the fixed threshold. Perfect separation by rank can therefore coexist with one classification error.

**The missed protein.** Both resources identify a 57-residue domain in `A0A1Q1NL17`. The Pfam interval extends from residue 32 to 88. The profile returned 16.1 bits and E = 0.000110. The cutoff was 0.000097. Raising it after seeing this protein would use the test set to tune the classifier. We kept the original decision and examined the same protein again in the full search.

<details>
<summary>Uncertainty in test performance</summary>

**Table 9a. Exact two-sided binomial intervals for the test set**

| Test measure | Observed | Estimate | 95% interval |
|---|---:|---:|---:|
| Sensitivity | 100/101 | 99.01% | 94.61–99.97% |
| Specificity | 101/101 | 100% | 96.41–100% |
| Precision | 100/100 | 100% | 96.38–100% |

Zero false positives among 101 negatives still leaves uncertainty about performance on future data. In particular, precision on a balanced test set need not transfer to a database where positives are rare. Close relatives may also reduce the effective number of independent observations.

</details>

#### Independence of the test proteins

**Could the high scores reflect overlap with training?** No accession was shared between validation and test or between the benchmark and PDB-linked training records. We then compared each positive protein’s PF00014 intervals with the 31 domains used by seed 200. We searched for exact domain matches and for close matches satisfying the identity and coverage thresholds from Section 2.2.

**Table 10. Similarity of benchmark positives to the selected training domains**

| Positive proteins | Examined | Exact domain match to training | ≥90% identity and ≥80% coverage to training | Median nearest identity |
|---|---:|---:|---:|---:|
| Validation | 235 | 0 | 15 | 61.70% |
| Test | 101 | 0 | 10 | 64.44% |

No positive protein contained an exact training-domain match. However, 10 test positives and 15 validation positives had a close training relative. The accession exclusions therefore prevented direct record reuse while retaining some homologous sequences.

Across validation and test, 325 of 35,217 domain pairs met the high-similarity criterion, including 18 exact pairs. These are pairs of domains, so one protein may contribute more than once. **The test establishes performance on distinct protein records.** Estimating transfer to distant relatives would require splitting entire homology clusters together.

### 3.3 Swiss-Prot annotation and error analysis

**What did the selected profile find when applied to all reviewed proteins?** We kept the model and sequence threshold fixed and searched the complete Swiss-Prot snapshot, including fragments and records excluded from the benchmark. The full scan included proteins used in training and evaluation, so its counts measure database coverage.

We searched **576,073 sequences containing 209,202,719 residues**. HMMER produces a score for the complete sequence and separate scores for the regions aligned to the model. We saved both outputs and applied the following rules in order.

1. **Screen proteins.** At the permissive reporting ceiling of 1,000, HMMER returned 413 targets. We kept the 394 with sequence E ≤ 9.7 × 10⁻⁵.
2. **Locate domains.** Within accepted proteins, we kept regions whose independent domain E-value met the same numerical cutoff. This tests the evidence for each individual region.
3. **Resolve competing regions.** We prioritized the higher domain bit score, breaking ties by the smaller independent E-value. We discarded a lower-ranked region if it overlapped a retained one by at least half the shorter interval. This prevents two alternative alignments from counting as separate copies of the same domain.
4. **Check coordinates.** Across the 475 accepted intervals, no pair within a protein overlapped in the final output.

**Table 11. Protein detections and domain counts in the reviewed database**

| Evidence source | Positive proteins | Domain intervals |
|---|---:|---:|
| Selected profile HMM | **394** | **475** |
| UniProt Kunitz/BPTI features | 395 | 488 |
| Pfam PF00014 | 397 | 484 |
| Positive in both annotation resources | 387 | 474 Pfam intervals on those proteins |

The profile recovered 384 of the 387 concordant positives and ten of the 18 disputed entries. These groups account for all 394 protein calls. None of the 575,668 concordant negatives passed. The totals resemble the annotation counts, but similar totals can conceal differences in individual accessions and domain boundaries.

#### False positives, false negatives and disputed labels

**Which proteins account for the differences?** We reviewed disagreements at accession level. A call against a concordant negative would count as a false positive. No such case occurred. We examined the three false negatives separately from the 18 proteins for which the two annotation sources already disagreed.

**Table 12. Concordant positives missed in the full Swiss-Prot search**

| Accession | Earlier role | Bit score | Full-scan E | Annotated lengths, UniProt / Pfam | Interpretation |
|---|---|---:|---:|---|---|
| `A0A1Q1NL17` | Test | 16.1 | 0.32 | 57 / 57 aa | The borderline test match is less significant in the larger database |
| `D3GGZ8` | Validation | No hit | No hit | 71 / 39 aa | The two resources differ substantially on the extent of the domain |
| `O62247` | Outside the benchmark | 17.5 | 0.12 | 50 / 50 aa | Agreement on interval length coexists with weak profile support |

The two reported alignments were too weak to pass the cutoff. The third protein, D3GGZ8, produced no reported alignment and has substantially different annotated lengths. It is a priority for boundary inspection. Simply changing a cutoff on the saved hit table cannot recover a missing alignment.

![Test scores and the 18 disputed annotations](https://github.com/user-attachments/assets/2c47d286-321e-4b86-ac9d-86f8b186507a)

**Figure 13. Test scores and the 18 disputed annotations.** The left histogram shows reported bit scores with no-hit counts alongside. The middle panel compares the three calls by accession. The right panel places the same disputed proteins on the E-value scale and marks the decision threshold. All ten Pfam-only proteins passed the profile cutoff, while all eight UniProt-only proteins failed. We kept both groups separate from confirmed benchmark errors.

Seven of the ten Pfam-only entries were annotated as fragments. This helps explain why the full search reveals cases missing from the full-length benchmark. PF00014 also guided the choice of training structures. Agreement with Pfam is therefore useful evidence for review, with some shared dependence on the same annotation system.

#### Effect of database size

**Why did a 16.1-bit match have two different E-values?** The same sequence, `A0A1Q1NL17`, gave E = 0.00011 against 202 test proteins and E = 0.32 against all 576,073 sequences. A larger database offers more opportunities for chance matches. To isolate that effect, we repeated the searches with the effective number of targets fixed at the validation size (`-Z 470`).

**Table 13. Sensitivity of protein calls to the effective search size**

| Search | Native Z | Reported targets | Original calls | Calls with Z fixed at 470 | Change |
|---|---:|---:|---:|---:|---:|
| Validation | 470 | 234 | 234 | 234 | 0 |
| Test | 202 | 101 | 100 | 100 | 0 |
| Swiss-Prot | 576,073 | 413 | **394** | 401 | +7 |

The validation and test calls were unchanged. In Swiss-Prot, fixing Z added seven positives. Rescaling the rounded values in the saved tables gave 400 positives, whereas the direct fixed-Z search gave 401. The one-protein difference shows how rounding can affect a borderline match.

**Outcome.** We retained **394 positive proteins** as the primary result because the original protocol used each search’s native database size. The 401-protein result measures sensitivity to a different choice of search size. All domain counts below use the original 394 calls.

### 3.4 Domain architecture and taxonomic distribution

**How do 394 positive proteins account for 475 intervals?** We grouped the accepted coordinates by accession and counted each protein once. Multiplying the number of proteins in each group by its copy count gives that group’s contribution to the interval total.

**Table 14. Accepted Kunitz copies per sequence-positive protein**

| Copies per protein | 0 | 1 | 2 | 3 | 4 | 5 | 11 | 12 | Total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Proteins | 1 | 344 | 36 | 9 | 1 | 1 | 1 | 1 | **394** |
| Domain contribution | 0 | 344 | 72 | 27 | 4 | 5 | 11 | 12 | **475** |

Most positive proteins had a single accepted interval (344/394, 87.3%). The 49 proteins with two or more intervals contributed 131 copies. One protein passed the sequence threshold without an individually significant region. This can happen when the complete sequence accumulates evidence from several weak matches. The zero-copy column retains that sequence-level decision.

We inspected the two highest-copy proteins to see whether the apparent repeats represented separate regions and whether the reference annotations placed them in comparable positions.

![Tandem Kunitz repeats in O76840 and Q868Z9](https://github.com/user-attachments/assets/54f8930a-f174-497a-a0a8-b1f88b557526)

**Figure 14. Tandem Kunitz repeats in O76840 and Q868Z9.** The green, blue and orange tracks show HMM predictions, Pfam matches and UniProt features on the same one-based coordinates. Eleven HMM intervals in O76840 extend from the start of the first match at residue 1,089 to the end of the last at 1,964. Twelve intervals in Q868Z9 span residues 1,612–2,372. Separate blocks recur at similar positions across the three tracks. The two proteins contribute 23 domains, with small differences in the reported endpoints.

#### Distribution across phyla

**Which groups contain the most matches, and where are matches most frequent?** A phylum with more reviewed sequences has more opportunities to contribute positive proteins. We matched every FASTA accession to its taxonomy record and found no organism-ID discrepancies. We then divided each phylum’s number of positive proteins by all reviewed proteins searched in that phylum and multiplied by 10,000.

**Table 15. Phyla with at least one HMM-positive protein**

| Phylum | Reviewed proteins | Positive proteins | Per 10,000 | Accepted domains |
|---|---:|---:|---:|---:|
| Cnidaria | 706 | 57 | 807.37 | 60 |
| Mollusca | 2,222 | 16 | 72.01 | 21 |
| Arthropoda | 14,103 | 93 | 65.94 | 115 |
| Annelida | 221 | 1 | 45.25 | 3 |
| Chordata | 87,350 | 223 | 25.53 | 259 |
| Nematoda | 5,409 | 4 | 7.40 | 17 |

The six rows account for all 394 proteins and 475 domains. Other phyla contributed no positive calls in this snapshot. Copy counts and protein counts can differ substantially even within a small group. For example, four nematode proteins contributed 17 domains.

![Absolute counts and detection rates by phylum](https://github.com/user-attachments/assets/6ce72156-02ea-4df3-9da0-0172098b2ac9)

**Figure 15. Absolute counts and detection rates by phylum.** The left panel counts unique positive proteins. The right panel keeps the same phylum order and adjusts for the number of reviewed entries. Chordata contributes the largest count, 223 of 87,350 entries (0.26%). Cnidaria has the highest rate, 57 of 706 entries (8.07%). The two rankings answer different questions about sample size and frequency.

**Outcome.** Most detected proteins carried a single accepted copy, although the long repeat arrays contribute substantially to the interval total. The phylum rates describe this collection of reviewed proteins. Uneven sampling and annotation effort limit extrapolation to natural populations.

### 3.5 Limitations and possible refinements

**Which parts of the result are most sensitive to the design of the experiment?** The held-out test supports recognition of the family in distinct protein records. Three observations limit a broader claim. Some test proteins have close relatives in training, a fixed E-value depends on the size of the search, and the same family annotation informed several stages of the analysis.

**Table 16. Evidence needed to assess generalization and domain boundaries**

| Limitation | Why it matters | A useful follow-up |
|---|---|---|
| Shared dependence on Pfam | PF00014 informed both structural selection and reference labeling | Review disputed proteins with independent structural or experimental evidence |
| Similar domains across splits | Distinct accessions can contain identical or closely related domains | Hold out entire homology clusters and test transfer to remote relatives |
| No sequence-only training control | We could not isolate the contribution of structural alignment | Build a sequence-only profile from the same training domains and compare it on the same split |
| Protein-level threshold | Correct protein calls can coexist with uncertain interval boundaries or copy numbers | Evaluate predicted intervals against independently curated coordinates |
| Search-space dependence | Seven additional Swiss-Prot proteins passed when Z was fixed to the validation size | Prespecify the target search size or calibrate a bit-score rule for future searches |

A useful next experiment would keep sequence-similarity clusters intact when dividing proteins, then compare structure-guided and sequence-only profiles on exactly those held-out clusters. This would test the contribution of the alignment method separately from the effect of close relatives. Any new cutoff should be selected on validation data before scoring the new test set.

### 3.6 Reproducibility checks

**Can the reported decisions be traced to the saved run?** We compared the analysis against its archived outputs. All 38 checks passed. These checks establish agreement with the recorded run, while the held-out test measures predictive performance.

<details>
<summary>Verification of the saved models, datasets and results</summary>

**Table 17. Consistency checks on the archived analysis**

| Check group | Number | What agreement establishes |
|---|---:|---|
| Key selections and counts | 6 | The main choices and totals match the recorded run |
| Validation measures | 13 | The saved validation results are reproduced |
| Test measures | 13 | The saved test results are reproduced |
| Benchmark membership | 1 | Accessions, class labels and split assignments match |
| Model hashes | 5 | All five HMM files match the stored versions byte for byte |
| **Total** | **38** | **All passed** |

The six key values cover the selected seed, two validation thresholds, the representative count and the two full-scan totals. Each set of 13 measures includes the operating threshold and performance statistics. The membership check covers accession identities, labels and splits. The five hashes check the actual model files.

The final ZIP contained 720 members, including the five models and 17 original notebook figure exports. The notebook verified the archive contents and checked the local and Drive copies against one another using SHA-256.

</details>

<details>
<summary>Software, notebook execution and data reuse</summary>

The saved run used Python 3.13.18, Biopython 1.88, PyHMMER 0.11.0, PyMOL Open Source 3.2.0a0.post5859 and US-align build 20261019. The setup cells check HMMER, NumPy, pandas, SciPy, scikit-learn, Matplotlib, Seaborn and Logomaker.

1. Open `LAB1_Kunitz_Profile_HMM_Colab.ipynb` using the Colab link at the top. The stored outputs can be inspected without rerunning the full analysis. Cell indices below start at zero.
2. For a fresh run, start with a clean runtime and disable the Drive data cache. A live download can produce different counts because the databases change. For an exact replay using the saved archive, place `Kunitz_Profile_HMM_results.zip` at the root of My Drive and enable `SAVE_RESULTS_TO_DRIVE` and `USE_DRIVE_DATA_CACHE`.
3. Follow the executable notebook in cell order. It prepares some independent datasets in advance and generates several figures after scoring. The accessions and thresholds determine which observations enter each evaluation.
4. Inspect the consistency table, prediction counts and archive summary. The optional download cells are commented out. Each follows its corresponding figure-producing cell, so individual figures can be retrieved without changing the analysis.

**Table 17a. Notebook cells associated with each stage of the HMM analysis**

| Notebook cells | Operation | What to inspect |
|---|---|---|
| 1–8 | Configure tools, retrieve reviewed sequences and cross-check annotations | 576,073 accessions and four label groups |
| 11–19 | Search PDB, extract coordinates and perform structural alignment | 327 extracted, 324 retained, 68 alignment columns |
| 21–27 | Sample the benchmark, reduce redundancy and compare structures | 470 validation and 202 test records, 39 representatives, 741 pairs |
| 29–35 | Train or verify five profiles, select the cutoff and evaluate the test | Seed 200, E ≤ 9.7 × 10⁻⁵, one held-out miss |
| 37–39 | Search Swiss-Prot and inspect disagreement with the annotation sources | 394 proteins, 475 intervals and 3 missed concordant positives |
| 41–47 | Audit search size and homology, inspect taxonomy, model parameters and structures | Fixed-Z diagnostic, related pairs, profile and structural figures, consistency checks |
| 50–52 | Generate the report, summarize the analysis and verify the archive | Final counts, figure inventory, model membership and integrity checks |

The benchmark is prepared before the five profiles are fitted, so each candidate sees the same validation proteins. The plotting and audit cells read the saved decisions without selecting a replacement model.

</details>

<details>
<summary>Core HMMER commands for model construction and prediction</summary>

The notebook handles retrieval, structural extraction, sampling, filtering and metric calculation in Python. The following commands reproduce the main external operations from the generated working directory. Reporting ceilings are higher than the final classification cutoffs.

```bash
hmmbuild --amino --symfrac 0.5 -n Kunitz_seed_200 \
  models/kunitz_seed_200.hmm alignments/seed_200.sto

hmmsearch --cpu 2 --tblout results/test_selected_model.tbl -E 1000 \
  models/kunitz_seed_200.hmm alignments/test.fasta

hmmsearch --cpu 2 --tblout results/swissprot_hmmsearch.tbl \
  --domtblout results/swissprot_hmmsearch.domtblout -E 1000 --domE 1000 \
  models/kunitz_seed_200.hmm raw/swissprot_reviewed.fasta
```

The search commands export scores for downstream processing. Applying the frozen cutoff and resolving overlapping domain intervals are separate steps in the Python notebook.

</details>

## 4. Conclusions

**Can a structure-guided profile recognize Kunitz domains in full-length proteins?** In this benchmark, the selected profile detected **100 of 101 positives** and rejected **all 101 negatives**. The conserved core provided useful alignment landmarks even though sequence identity varied substantially among representatives.

The Swiss-Prot search identified **394 proteins and 475 nonoverlapping domain intervals**. Repeated domains explain why these totals differ. The borderline test miss and the seven additional calls in the fixed-size diagnostic show why the search space belongs in any interpretation of the cutoff. The clearest next tests concern distant relatives and the accuracy of domain boundaries.

## References

1. RCSB Protein Data Bank. Structure 3TGI, wild-type rat anionic trypsin complexed with bovine pancreatic trypsin inhibitor.
2. UniProt Consortium. UniProt REST API and sequence annotation. Source of reviewed proteins, domain features and taxonomy.
3. Paysan-Lafosse T et al. (2025). The Pfam protein families database: embracing AI/ML. *Nucleic Acids Research* 53, D523–D534. See the PF00014 family entry.
4. Zhang C, Shine M, Pyle AM, Zhang Y (2022). US-align: universal structure alignments of proteins, nucleic acids and macromolecular complexes. *Nature Methods* 19, 1109–1115.
5. Eddy SR (2011). Accelerated profile HMM searches. *PLoS Computational Biology* 7, e1002195. See the HMMER user guide.
6. Capriotti E. *Project Description*. Laboratory of Bioinformatics I, Module 2, University of Bologna. Course slides 2–24.

---

## Additional Program

### Human-reference BLASTP screening for Kunitz domains

**Can similarity to human Kunitz domains identify the family in nonhuman proteins?** In the separate exercise from slide 26, we used BLASTP to find local similarity to individual human domain sequences. We compared it with the previously selected HMM, which represents residue preferences across an alignment. The HMM predictions and threshold remained fixed throughout.

#### A. Human reference and balanced evaluation panel

**Which sequences belong in the reference, and which should remain available for testing?** We separated the 387 proteins annotated by both resources into **18 human proteins** (taxonomy ID 9606) and **369 nonhuman proteins**. All 369 nonhuman positives belonged to the exercise panel.

We excluded every benchmark accession from the human reference to prevent a query from matching itself. We extracted valid PF00014 intervals of 35–90 residues and used `makeblastdb` to build a target database of **17 domains from 9 human proteins**. The sequences matched the reference FASTA when checked with `blastdbcmd`. No benchmark accession occurred in the reference.

To sample the negative class reproducibly, we replayed the original shuffle, verified that its first 336 eligible negatives matched the original benchmark, and took the next 33. The resulting panel comprised **369 positive and 369 negative proteins**. We reserved all 738 accessions for exclusion from the subsequent database screen.

#### B. Calibration and matched test

**How can the two methods be compared fairly?** We compared decisions on the same nonhuman test proteins, with each threshold selected using validation records. BLASTP used full-length queries against the fixed human-domain database. Keeping the database unchanged held the target search space constant across searches.

We retained one target per query with `-max_target_seqs 1`, allowed reporting up to E = 1,000 and selected the smallest reported E-value, breaking ties by higher bit score. A query with no alignment received a negative call. After excluding human queries, 650 benchmark proteins remained. We selected **BLASTP E ≤ 1.3 × 10⁻⁵** by maximizing MCC on the 455 nonhuman validation proteins and kept it fixed thereafter.

We restricted the existing HMM test predictions to the 98 positive and 97 negative nonhuman accessions. We compared them with BLASTP predictions for exactly those records. Each method retained its own validation-selected threshold because the scoring systems and search spaces differ.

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

Both methods rejected all 97 negatives and ranked every positive above every negative. BLASTP detected 98 of 98 positives and the HMM detected 97. The difference was the same borderline protein, `A0A1Q1NL17`, that narrowly missed the HMM cutoff in the main study. One additional correct decision gives limited evidence for choosing between these methods in other populations.

#### C. Coverage of the complete balanced panel

**Did the result extend to all 369 nonhuman positives?** We applied the frozen BLASTP rule across the full balanced panel, reusing the 650 existing scores and searching the 88 remaining proteins against the same human reference.

**Table A2. BLASTP classifications across the 738 labeled proteins**

| Reference class | BLASTP positive | BLASTP negative | Total |
|---|---:|---:|---:|
| Nonhuman concordant positive | 368 | 1 | 369 |
| Random concordant negative | 0 | 369 | 369 |
| **Total** | **368** | **370** | **738** |

BLASTP detected 368 of 369 positives (99.73%) and rejected all 369 sampled negatives. The missed positive was outside the smaller held-out group. This panel includes validation records, so it measures coverage of the requested collection. Table A1 is the independent comparison.

#### D. Prediction on the remaining Swiss-Prot sequences

**Which additional proteins passed after excluding the known positives and sampled negatives?** We removed all 18 human positives, including those not used as reference sequences, plus the 369 nonhuman positives and 369 sampled negatives. The 18 disputed annotations stayed in the search. We verified that the 756 excluded accessions were unique and disjoint from the remaining queries.

**576,073 − 18 − 369 − 369 = 575,317 queries**

**Table A3. BLASTP decisions for the remaining Swiss-Prot proteins**

| Outcome | Proteins | Decision |
|---|---:|---|
| Reported alignment at or below the frozen cutoff | 15 | Candidate for review |
| Reported alignment above the cutoff | 558,468 | Negative |
| No reported alignment | 16,834 | Negative |
| **Total** | **575,317** | **One decision per query** |

At the reporting ceiling, BLASTP returned alignments for 558,483 queries. Only 15 passed the much stricter classification threshold. Counting all reported alignments would therefore give a misleading estimate of family membership.

We compared the BLASTP calls with the existing full-scan HMM calls **restricted to the same 575,317 accessions**. This avoids comparing 15 remainder candidates with 394 HMM calls from the entire database.

**Table A4. Predictions by annotation group on the same remaining accessions**

| Annotation group | Proteins in remainder | BLASTP positive | HMM positive |
|---|---:|---:|---:|
| Pfam only | 10 | 10 | 10 |
| UniProt only | 8 | 4 | 0 |
| Neither resource | 575,299 | 1 | 0 |
| **Total** | **575,317** | **15** | **10** |

Both methods detected the ten Pfam-only entries. BLASTP found five additional candidates, four supported only by UniProt and one with neither annotation. The last case warrants inspection of alignment coverage, cysteine positions and domain boundaries. A significant local alignment alone cannot establish a newly discovered Kunitz domain.

<details>
<summary>BLAST+ commands, data checks and method reference</summary>

The exercise uses notebook cells 40, 48 and 49. All three use the same human reference and the threshold chosen on nonhuman validation proteins.

```bash
makeblastdb -in alignments/human_kunitz_reference_domains.fasta \
  -out results/human_kunitz_reference_db -dbtype prot -parse_seqids

blastp -query alignments/nonhuman_benchmark_queries.fasta \
  -db results/human_kunitz_reference_db \
  -out results/blastp_nonhuman_benchmark.tsv \
  -outfmt "6 qseqid sseqid evalue bitscore pident length qlen" \
  -evalue 1000 -max_target_seqs 1 -num_threads 2
```

The remainder step constructs a temporary FASTA after checking 756 unique exclusions. The same database, output fields and reporting settings are used throughout. The notebook can reuse the large search when its input signature and checksum agree. It compresses the raw hits and records a classification for every query, including those without reported alignments. The saved panel lists the source of each score.

The human intervals and part of the reference labeling both come from PF00014. Alternative annotations or experimental evidence would help assess the five calls unique to BLASTP.

**Method reference.** Camacho C et al. (2009). BLAST+: architecture and applications. *BMC Bioinformatics* 10, 421. See the NCBI BLAST+ manual.

</details>

**Conclusion.** The human reference recognized all 98 positives in the independent comparison and 368 of 369 across the broader panel. Among the 575,317 remaining proteins, ten candidates were supported by both methods. The five additional BLASTP calls are the cases where further biological review would add the most information.
