# Detecting Kunitz/BPTI domains in Swiss-Prot with a structure-guided profile HMM

*Laboratory 1 · Computational protein analysis*

[Open the notebook in Google Colab](https://colab.research.google.com/drive/1J4E7ho8eZyBjCe3RinwwXT7618f8jlU6)

## Abstract

**Motivation.** A Kunitz domain can form most of a small inhibitor or occupy a short region of a much larger protein. We asked whether a profile hidden Markov model (HMM) trained on structurally aligned domains could detect the family in full-length proteins.

**Results.** We reduced 324 experimental fragments to 39 representatives and compared five models. The selected profile detected **100 of 101 positive test proteins** and rejected **all 101 negatives**. In Swiss-Prot, it identified **394 proteins** containing **475 accepted domain intervals** in total.

**Implementation.** The accompanying Google Colab notebook uses US-align for structural alignment and HMMER for profile construction and search. The analyses below refer to the saved run of 8 December 2026.

## Report guide

| Stage | Question | Main result |
|---|---|---|
| [1. Biological question](#1-biological-question) | What feature do we want to recognize? | A conserved fold within proteins of different lengths |
| [2. Reference labels](#2-reference-labels) | How did we define a positive protein? | 387 proteins supported by both resources |
| [3. Structural alignment](#3-structural-alignment) | Which structures should represent the family? | 39 representatives from 324 aligned domains |
| [4. Model selection](#4-model-selection) | Which model and cutoff should we use? | Seed 200, sequence E ≤ 9.7 × 10⁻⁵ |
| [5. Held-out test](#5-held-out-test) | How well did the fixed rule work? | 201 correct decisions among 202 proteins |
| [6. Swiss-Prot scan](#6-swiss-prot-scan) | How many proteins and domain copies did we find? | 394 proteins, 475 intervals |
| [7. Discussion](#7-discussion) | What conclusions follow from the evidence? | Scope, limitations and next tests |
| [8. Reproducibility](#8-reproducibility) | How can the analysis be checked? | Notebook steps and 38 consistency checks |

[Supplementary figures](#supplementary-figures) · [References](#references) · [Separate exercise on slide 26](#separate-exercise-comparing-blastp-and-the-profile-hmm)

Figure numbers follow the notebook. The figure markers identify where each image belongs. The main results can be read directly from the tables and text.

## 1. Biological question

**Goal.** Recognize a Kunitz domain wherever it occurs in a protein and determine how many copies the protein contains.

A **domain** is a region of a protein that can form a recognizable structural unit. The same domain can occur in different proteins or several times in one protein. A search that compares only the overall lengths or sequences of the proteins can miss what those local regions have in common.

The Kunitz/BPTI family includes small, disulfide-rich domains. In bovine pancreatic trypsin inhibitor (BPTI), the reactive loop presents Lys15 to trypsin. The surrounding scaffold constrains the loop in three dimensions. This makes the family a useful test of whether structural alignment can identify corresponding positions even when amino-acid sequences differ. The reference structure is the rat trypsin–bovine BPTI complex PDB 3TGI.

<img width="3976" height="1590" alt="figure6_3tgi_trypsin_bpti_complex" src="https://github.com/user-attachments/assets/15ff9fea-7360-4c6d-b753-3e000c94dbe7" />


> How BPTI contacts trypsin

<!-- Figure 6 | figure6_3tgi_trypsin_bpti_complex.png | Notebook cell 44 (zero-based) -->

The overview shows trypsin chain E in gray and inhibitor chain I in orange. The close-up shows Lys15 in red and protease residues within 4 Å in blue. We checked the chain and residue identities directly in the coordinates. The three disulfide pairs, Cys5–Cys55, Cys14–Cys38 and Cys30–Cys51, have sulfur–sulfur distances of approximately 2.03, 2.09 and 2.03 Å.

**Interpretation.** The bridges stabilize the scaffold that presents the reactive loop to the enzyme. We therefore looked for positions conserved across the fold, while allowing the loop sequence to vary. Finding this fold alone cannot establish the substrate specificity or inhibitory activity of a new protein.

We separated **detection** from **localization**. Detection asks whether the protein contains evidence for the family. Localization asks where each convincing match begins and ends. For example, the protein `Q868Z9` contributes one positive protein and twelve accepted intervals.

## 2. Reference labels

**Goal.** Establish a fixed set of proteins and reference labels before evaluating any predictions. A benchmark is difficult to interpret if a protein changes category between database downloads.

The source snapshot is dated **8 December 2026, 13:35:56 UTC**. All protein-level comparisons use the same 576,073 reviewed Swiss-Prot accessions. The run used three complementary data sources.

| Source | What the notebook retrieved | Why it was needed |
|---|---|---|
| UniProtKB/Swiss-Prot | Reviewed FASTA, domain features and taxonomy | Define the search universe, extract Kunitz/BPTI annotations and obtain denominators by phylum |
| Pfam PF00014 through InterPro | Reviewed protein matches and their sequence coordinates | Cross-check the UniProt labels and extract reference domains |
| RCSB Protein Data Bank | PF00014 polymer entities, chain mappings, methods, resolution and macromolecular coordinates | Build the structural alignment and inspect the fold |

### 2.1 Assign one label per protein

The code parses UniProt `DOMAIN` features containing Kunitz or BPTI and retrieves PF00014 matches separately. It intersects each list with the searched FASTA and compares them by accession. This avoids counting repeated domains as additional proteins. Both sources draw on existing biological knowledge, so their agreement is an operational reference standard with possible shared biases.

| UniProt feature | Pfam PF00014 | Proteins | Role |
|---|---|---:|---|
| Present | Present | 387 | Candidate positive pool |
| Absent | Absent | 575,668 | Candidate negative pool |
| Present | Absent | 8 | Held out for annotation review |
| Absent | Present | 10 | Held out for annotation review |
| **Total** | | **576,073** | Full search universe |

We used proteins supported by both resources as reference positives and proteins without support from either as reference negatives. We set the 18 disagreements aside so that uncertain labels could be inspected after prediction. Absence of an annotation is weaker evidence than an experimental demonstration that the domain is absent.

### 2.2 Account for class imbalance

Only **0.0672%** of the database had a positive label from both sources. A classifier calling every entry negative would therefore appear highly accurate on the concordant population. The balanced benchmark gives both classes equal weight. The full search then shows how the chosen rule behaves at database scale.

<img width="4684" height="3184" alt="figure1_label_and_structure_quality" src="https://github.com/user-attachments/assets/6276caa9-b30b-4513-b760-80f7c73142ad" />


> Annotation agreement and structural quality

<!-- Figure 1 | figure1_label_and_structure_quality.png | Notebook cell 15 (zero-based) -->

Panel A uses a logarithmic scale to show the small discordant groups alongside the large negative class. Panel B shows that 183 of 206 PDB domain intervals were 53 residues long. Panel C summarizes 300 numeric resolution values with a median of 1.90 Å. Panel D shows complete coordinate coverage for 304 of 327 extracted fragments.

**Interpretation.** The narrow length distribution supports extracting a compact domain. The coordinate records also show why we checked coverage separately from resolution. An experiment can resolve its observed residues well and still leave part of the annotated sequence unmodeled. The counts change from intervals to fragments because a single interval can occur in several chains.

## 3. Structural alignment

**Goal.** Build a training alignment in which each column represents comparable positions in the Kunitz fold. This requires both reliable coordinates and a way to limit the influence of repeatedly studied proteins.

### 3.1 Extract the domain from each structure

A PDB chain can include other domains or a binding partner. Training on an entire complex could teach the model to recognize unrelated sequence. The notebook therefore verifies the PF00014 interval, maps its entity coordinates to each relevant mmCIF chain and extracts only the residues observed inside that interval. It records mutation annotations, missing coordinates and structure identifiers for later inspection.

A polymer entity describes a distinct molecular sequence within a PDB entry. A chain is one physical copy of that entity. For each mapped chain, coordinate coverage was the fraction of the annotated interval for which residues could be observed.

| Stage | Count | Decision and rationale |
|---|---:|---|
| PDB polymer entities retrieved | 205 | Search at the entity level to distinguish the molecules in one entry |
| Verified PF00014 intervals | 206 | Retain the domain boundaries associated with the family |
| Intervals 35–90 residues long | 204 | Exclude two very short intervals while allowing length variation around the 53-residue mode |
| Extracted chain fragments | 327 | Preserve different experimental copies of eligible intervals during quality assessment |
| Accepted experimental methods | 327 | Admit X-ray, NMR and electron microscopy structures |
| Resolution criterion passed | 324 | Exclude three fragments above 3.5 Å. Keep and flag 27 NMR fragments without numeric resolution |
| At least 60% coordinate coverage | 324 | Require observed residues across most of the annotated interval |

The rise from 204 intervals to 327 fragments comes from mappings to multiple chains. The resolution histogram counts fragments, so different fragments may inherit the same experimental resolution. The 27 missing NMR values were excluded from numeric summaries and retained in the structural audit.

<img width="5734" height="2794" alt="figure7_pdb_filtering_funnel" src="https://github.com/user-attachments/assets/1a328cb6-f2c2-43d0-a4dc-8555cec53789" />


> From PDB records to five candidate profiles

<!-- Figure 7 | figure7_pdb_filtering_funnel.png | Notebook cell 22 (zero-based) -->

Read the upper row from left to right and follow the arrows back along the lower row. The workflow moves from 205 entities to 206 intervals, 204 eligible intervals, 327 chain fragments, 324 quality-controlled fragments and 39 representatives. Each of the five profiles used 31 representatives.

**Interpretation.** Only three extracted fragments failed the experimental quality filters. Redundancy reduction removed 285 more from the training pool. Repeated observations of similar domains account for most of the reduction. The increase at chain extraction reflects a change in the unit counted.

### 3.2 Align by structure and reduce redundancy

We used US-align in multiple-structure mode (`-mm 4 -mol prot`) to superpose the isolated domains. Spatial correspondence helps align residues that occupy similar positions even after substitutions have reduced sequence identity. We standardized gaps and checked that all **324 rows spanned the same 68 alignment columns**. We retained both FASTA and Stockholm representations so the selected rows could be passed to HMMER without realignment.

The largest group of near-duplicates contained 171 fragments. If all copies entered training together, one well-studied sequence could dominate the alignment. We compared each candidate against the representatives already retained, using ungapped domain sequences and local alignment. Two conditions had to hold at the same time.

| Criterion | Calculation | Minimum | Why we used it |
|---|---|---:|---|
| Identity | Identical residue pairs / aligned residue pairs | 90% | Identify nearly identical regions |
| Coverage | Aligned residue pairs / shorter domain length | 80% | Require the similarity to extend across most of a domain |

For example, 18 identical residues in an alignment of 20 paired positions give 90% identity. If the shorter domain is 50 residues long, coverage is only 40%. The pair stays separate because matching part of the conserved core is insufficient to classify the complete domains as redundant.

<details>
<summary>How representatives were selected and checked</summary>

The code sorted sequences by descending ungapped length and then descending identifier. The local alignment used +2 for a match, −1 for a mismatch, −8 for gap opening and −0.5 for extension. The first retained representative meeting both criteria absorbed the candidate. If no representative qualified, the candidate became a new one.

Every removed fragment had a qualifying representative. Replaying the procedure reproduced the saved identifiers, order and aligned sequences. Local alignment determined membership. Identities calculated from the structural alignment provided a separate diagnostic because gap placement can differ.

</details>



We retained **39 of 324 fragments (12.0%)** while preserving 17 of the 18 mapped organism identifiers. The median length remained 53 residues. This makes a simple shift toward much shorter fragments an unlikely explanation for the lower median identity.

<img width="4234" height="3334" alt="figure_redundancy_reduction" src="https://github.com/user-attachments/assets/83f0b3fd-3d35-4c4b-9b21-6d764652ec03" />


> Pairwise identity before and after filtering

<!-- Figure 12 | figure_redundancy_reduction.png | Notebook cell 24 (zero-based) -->

The histograms use the same five-percentage-point bins. Each distribution uses its own number of unique sequence pairs as the denominator. The bright block of high identities in the original heatmap largely disappears after selection. The dashed line marks the 90% identity criterion.

**Interpretation.** The median identity in the structural alignment fell from 46.15% to 39.22%. No retained pair passed both redundancy criteria. This demonstrates a change in representation. Its effect on prediction would require a controlled comparison with an unfiltered model. Figure S1 explains why a few high local identities remain.

### 3.3 Check whether the fold survives sequence variation

We examined all 39 × 38 / 2 = **741 unique pairs** of representatives. US-align reports a TM-score normalized to each chain length. We averaged the two values to avoid choosing a privileged chain. We also measured the root-mean-square deviation (RMSD) of aligned Cα atoms. A higher TM-score indicates greater overall structural similarity. A lower RMSD indicates closer superposition of the aligned atoms.

| Measurement | Observed result | Reading |
|---|---:|---|
| Median sequence identity | 39.22% | The typical pair differs at many positions |
| Median pairwise mean TM-score | 0.831 | Many pairs retain a similar fold |
| Middle 50% of mean TM-scores | 0.750–0.899 | The degree of structural conservation varies |
| Median Cα RMSD | 1.28 Å | Corresponding atoms often align closely |
| Median aligned length and coverage | 53 residues, 100% | Typical comparisons span the shorter domain |
| Pairs with ≥80% coverage in both alignments | 703 of 741 | Subset used for the identity versus TM-score plot |
| Spearman correlation in that subset | 0.067 | A weak monotonic relationship in this selected sample |

<img width="1600" height="1152" alt="figure8_structural_seed_superposition" src="https://github.com/user-attachments/assets/f09f9b15-8da9-4b28-8d76-c34914726491" />


> Superposition of five representative structures

<!-- Figure 8 | ![Uploading figure8_structural_seed_superposition.png…]().png | Notebook cell 44 (zero-based) -->

We clustered structures by average linkage using 1 − mean TM-score as the distance. We selected a central observed structure from each of five clusters and superposed their Cα atoms in PyMOL. The three reference disulfides mark the core. The largest visible deviations occur in exposed loops.

**Interpretation.** The compact core supplies useful alignment landmarks while the loops tolerate variation. The five structures illustrate the range of shapes. They were selected for display independently of the five model-training subsets.

<img width="4527" height="3946" alt="figure10_integrated_sequence_structure" src="https://github.com/user-attachments/assets/2f0c3150-723c-40f6-9e6a-afdd2b0f53af" />


> Sequence identity, TM-score and RMSD

<!-- Figure 10 | figure10_integrated_sequence_structure.png | Notebook cell 26 (zero-based) -->

The three matrices share the same structural clustering order. A pair can be followed at the same row and column across panels. Gray cells denote masked comparisons with insufficient coverage. The scatter plot retains 703 pairs that pass the coverage rule in both alignments.

**Interpretation.** Many pairs have moderate sequence identity and similar structures. The low rank correlation is consistent with considerable variation within an already selected fold. Pairs share domains and redundancy filtering has restricted the range of identities, so this observation cannot establish independence between sequence and structure.

<img width="9669" height="3369" alt="figure5_nonredundant_kunitz_sequence_logo" src="https://github.com/user-attachments/assets/4d8f70d4-8325-4bf8-9e8f-66c7375c914e" />


> Residue conservation in the structural alignment

<!-- Figure 5 | figure5_nonredundant_kunitz_sequence_logo.png | Notebook cell 42 (zero-based) -->

The sequence logo summarizes all 39 representatives. Tall stacks mark informative columns. The six cysteine guides map the disulfide pairs from Figure 6. We transferred mature BPTI numbering through the 8PTI representative, so an alignment column number can differ from the residue number. Orange marks Lys15.

**Interpretation.** Several prominent cysteines coincide with disulfide positions. The more variable region around Lys15 helps explain how a shared scaffold can accommodate different binding preferences. A position-specific profile can retain these strong and weak constraints simultaneously.

## 4. Model selection

**Goal.** Choose a training subset and a decision threshold without using test outcomes. We kept the evaluation proteins fixed so that differences between models could be attributed to the profiles and their validation cutoffs.

### 4.1 Keep training, validation and testing separate

The profiles learned from isolated structural domains. We evaluated them on complete protein sequences, where the relevant domain may occupy only a small fraction of the sequence. This distinction mirrors the intended application to Swiss-Prot.

We set aside the 18 disputed annotations and excluded the 30 accessions linked to the quality-controlled PDB records, entries described as fragments and sequences shorter than 35 residues. The 30 identifiers are the full exclusion list. The 29 reviewed mappings in Section 3 count the subset matched to the lineage snapshot. After applying all eligibility criteria, 336 of the original 387 concordant positives remained. We sampled 336 eligible negatives and divided each class in approximately the same 70/30 ratio.

| Input | Composition | Purpose |
|---|---|---|
| Training for each candidate | 31 of 39 aligned domains | Learn the family profile |
| Validation | 235 positives + 235 negatives | Select a model and cutoff on 470 proteins |
| Held-out test | 101 positives + 101 negatives | Evaluate the selected rule on 202 proteins |

Two kinds of random seed controlled different parts of this design.

| Parameter | Value | What changes when it changes? |
|---|---|---|
| `SPLIT_SEED` | `314159` | Which negatives are sampled and how the sorted, shuffled protein lists are divided |
| `MODEL_SEEDS` | `0, 50, 100, 150, 200` | Which 31 structural representatives enter each candidate alignment |

The value 314159 is a fixed starting value for the pseudorandom generator. It has no biological interpretation. Changing it would change the benchmark. The five model seeds vary only the training sample. Their subsets can overlap, and the eight unused representatives in a given draw do not form its test set.

### 4.2 Build five profiles

For each seed, we sampled 80% of the 39 representatives without replacement, rounded to 31. We preserved the aligned columns in a Stockholm file and ran `hmmbuild --amino --symfrac 0.5`. A profile HMM describes which amino acids are likely at each consensus position and how often the alignment follows one of three paths.

| State | Role during alignment |
|---|---|
| Match | Align a residue to a consensus position with its own amino-acid preferences |
| Insert | Allow additional residues between consensus positions |
| Delete | Skip a consensus position when the query lacks that residue |

The occupancy rule allows columns with sufficient residue support to become match states. It explains why the original alignment can contain 68 columns while all five models have **53 match states**. Each model reported all 31 of its training domains at the permissive reporting ceiling. Seed 200 also recovered all 31 at its final cutoff. This is a check that training and search worked. Predictive performance still requires a separate test.

### 4.3 Select the cutoff on validation data

An **E-value** estimates the number of chance matches at least this strong expected for a search of the given size. Lower values provide stronger evidence. We allowed `hmmsearch` to report weak matches up to E = 1,000 so we could evaluate candidate cutoffs. A reported match counted as positive only when the sequence E-value was at or below the chosen cutoff.

We evaluated zero, each observed finite validation E-value up to 1,000 and the ceiling itself. For every cutoff we counted true positives (TP), false positives (FP), true negatives (TN) and false negatives (FN). We maximized the **Matthews correlation coefficient (MCC)** because it uses all four counts. MCC ranges from −1 for complete disagreement to +1 for perfect agreement, with 0 indicating no correlation.

| Seed | Best validation cutoff | TP | FP | TN | FN | MCC | ROC-AUC | Average precision |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 9.6 × 10⁻⁸ | 233 | 0 | 235 | 2 | 0.9915 | 0.9957 | 0.9957 |
| 50 | 8.6 × 10⁻⁷ | 233 | 0 | 235 | 2 | 0.9915 | 0.9957 | 0.9957 |
| 100 | 1.5 × 10⁻⁷ | 233 | 0 | 235 | 2 | 0.9915 | 0.9957 | 0.9957 |
| 150 | 3.5 × 10⁻⁸ | 233 | 0 | 235 | 2 | 0.9915 | 0.9957 | 0.9957 |
| **200** | **9.7 × 10⁻⁵** | **234** | **0** | **235** | **1** | **0.9958** | **0.9979** | **0.9979** |

For tied maxima within a model, we chose the smallest cutoff. Across models, we ranked by MCC, then area under the ROC curve (ROC-AUC), then ascending seed number. **Seed 200 recovered one more validation positive with the same zero false positives.** This small advantage determined the choice. We fixed the model and `E ≤ 0.000097` before evaluating the test set.

<img width="3934" height="1444" alt="figure3_seed_threshold_sensitivity" src="https://github.com/user-attachments/assets/994693a6-6c64-44cb-837a-eae1a69f29bf" />


> How the validation threshold changes the result

<!-- Figure 3 | figure3_seed_threshold_sensitivity.png | Notebook cell 34 (zero-based) -->

Each curve follows one profile as the cutoff becomes more permissive. A step occurs when a newly admitted protein changes the confusion matrix. The highlighted point marks the first cutoff achieving the best validation MCC for seed 200.

**Interpretation.** Several thresholds can give the same decisions between adjacent observed E-values. We used the observed values for optimization and a 300-point logarithmic grid only for plotting. The error counts in Figure S4 explain the shape of the curves.

### 4.4 Inspect what the selected model learned

We read the fitted profile directly with PyHMMER. Unlike the logo of all 39 representatives in Figure 5, this analysis describes the actual probabilities learned from the 31 selected domains.

<img width="5134" height="6034" alt="figure11_selected_hmm_parameter_heatmaps" src="https://github.com/user-attachments/assets/9a652c96-ba6b-43a5-9a44-0c5f6fe53766" />


> Profile logo, emissions, transitions and information

<!-- Figure 11 | figure11_selected_hmm_parameter_heatmaps.png | Notebook cell 42 (zero-based) -->

Panel A shows the profile logo. Panel B reports residue probabilities and panel C shows enrichment relative to the background. Panel D displays the probabilities of moving between states. Gray terminal cells mark unavailable transitions. Panel E compares uncertainty at each position with its information relative to background.

**Interpretation.** A common amino acid can have high probability without being unusually enriched. Reading panels B and C together identifies residues that are especially characteristic of a position. Positions concentrated on a few unusual residues tend to have low uncertainty and high information. The mean information was 1.046 bits per match state. Figure S3 compares all five profiles.

<details>
<summary>How to read the information scores</summary>

For residue a at position i, the emission score is `log₂[pᵢ(a) / q(a)]`, where q is the HMMER null1 background frequency. A score of +1 bit means twice the background probability. Shannon entropy measures how spread out the probabilities are. Relative entropy (KL divergence) measures how far the distribution is from background. In the profile logo each residue receives its state probability multiplied by the state’s relative entropy.

Outgoing transitions are normalized separately for match, insert and delete states. A high transition probability describes a preferred alignment path. It does not measure amino-acid enrichment.

</details>

## 5. Held-out test

**Goal.** Estimate how well the frozen profile and threshold classify proteins that played no role in model selection.

### 5.1 Separate ranking quality from classification accuracy

We searched the 202 test proteins with the selected profile. We joined the search output back to the complete test list so that every protein contributed one decision. Dropping queries with no reported hit would have removed all 101 test negatives and made specificity impossible to estimate correctly.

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

<img width="4234" height="3334" alt="figure2_validation_test_performance" src="https://github.com/user-attachments/assets/f8b6e283-f86e-41a2-9ba7-9c51bc831254" />


> ROC and precision–recall curves with confusion matrices

<!-- Figure 2 | figure2_validation_test_performance.png | Notebook cell 32 (zero-based) -->

The upper panels show performance across thresholds. The ROC curve relates sensitivity to the false-positive rate, while the precision–recall curve shows the fraction of correct positive calls as more positives are recovered. The lower matrices apply the single validation-selected cutoff.

**Interpretation.** All 101 test positives produced a reported match and ranked above all 101 negatives, which had no reported match. This gives perfect ranking. One positive still fell outside the decision threshold, so the fixed rule classified 201 of 202 proteins correctly.

**The missed protein.** Both resources identify a 57-residue domain in `A0A1Q1NL17`. The Pfam interval extends from residue 32 to 88. The profile returned 16.1 bits and E = 0.000110. The cutoff was 0.000097. Raising it after seeing this protein would use the test set to tune the classifier. We kept the original decision and examined the same protein again in the full search.

<details>
<summary>Scoring conventions, worked metrics and 95% confidence intervals</summary>

A query with no reported hit received an infinite E-value for classification and a tied ranking score of −300. Other hits were ranked by −log₁₀(E). Reported zero E-values were replaced with the smallest positive floating-point value before taking the logarithm.

For the test set, sensitivity is 100 / (100 + 1), specificity is 101 / (101 + 0), and accuracy is (100 + 101) / 202. Exact two-sided binomial intervals show how much uncertainty remains with this sample size.

| Test measure | Observed | Estimate | 95% interval |
|---|---:|---:|---:|
| Sensitivity | 100/101 | 99.01% | 94.61–99.97% |
| Specificity | 101/101 | 100% | 96.41–100% |
| Precision | 100/100 | 100% | 96.38–100% |

The test had equal numbers of positives and negatives by design. Database-wide precision depends on the frequency of the family. Related proteins can also reduce the effective number of independent observations.

</details>

### 5.2 Check for overlap and close relatives

An accession identifies a protein record. Different records can still contain very similar domains. We therefore checked both record overlap and similarity between the actual domain sequences.

No accession was shared between validation and test or between the benchmark and PDB-linked training records. We then compared each positive protein’s PF00014 intervals with the 31 domains used by seed 200.

| Positive proteins | Examined | Exact domain match to training | ≥90% identity and ≥80% coverage to training | Median nearest identity |
|---|---:|---:|---:|---:|
| Validation | 235 | 0 | 15 | 61.70% |
| Test | 101 | 0 | 10 | 64.44% |

Among 35,217 validation–test domain comparisons, 325 met the high-similarity rule and 18 were exact domain pairs. These counts refer to pairs, so one protein may contribute more than once. The test measures transfer to distinct accessions in a family containing close relatives. A harder test of remote homology would keep entire similarity clusters together when splitting the data. This audit left the chosen model and test membership unchanged.

## 6. Swiss-Prot scan

**Goal.** Apply the frozen model to the complete reviewed database, locate individual domains and explain disagreement with existing annotations. This search includes proteins used earlier in the project. Its counts describe database coverage, while Section 5 provides the held-out performance estimate.

### 6.1 Count proteins and domain copies separately

We searched **576,073 sequences containing 209,202,719 residues**. HMMER produces a score for the complete sequence and separate scores for the regions aligned to the model. We saved both outputs and applied the following rules in order.

1. **Screen proteins.** At the permissive reporting ceiling of 1,000, HMMER returned 413 targets. We kept the 394 with sequence E ≤ 9.7 × 10⁻⁵.
2. **Locate domains.** Within accepted proteins, we kept regions whose independent domain E-value met the same numerical cutoff. This tests the evidence for each individual region.
3. **Resolve competing regions.** We prioritized the higher domain bit score, breaking ties by the smaller independent E-value. We discarded a lower-ranked region if it overlapped a retained one by at least half the shorter interval. This prevents two alternative alignments from counting as separate copies of the same domain.
4. **Check coordinates.** Across the 475 accepted intervals, no pair within a protein overlapped in the final output.

| Evidence source | Positive proteins | Domain intervals |
|---|---:|---:|
| Selected profile HMM | **394** | **475** |
| UniProt Kunitz/BPTI features | 395 | 488 |
| Pfam PF00014 | 397 | 484 |
| Positive in both annotation resources | 387 | 474 Pfam intervals on those proteins |

**Where the 394 calls came from.** The profile recovered 384 of the 387 concordant positives and ten of the 18 disputed proteins. It called none of the 575,668 concordant negatives positive. Similar totals across methods can conceal disagreements about individual proteins, copies and boundaries.

**Why 475 exceeds 394.** We found one accepted interval in 344 proteins and at least two in 49 proteins. One more protein passed the sequence threshold without any region passing the separate domain threshold. A sequence can accumulate evidence across several weak regions. This accounts for all 394 proteins. Figure S2 reconciles every copy count, and Figure S5 shows the two largest repeat architectures.

### 6.2 Examine misses and disputed annotations

We inspected each concordant positive missed by the full search. The bit score describes the strength of the sequence match, while the E-value also reflects the size of the search.

| Accession | Earlier role | Bit score | Full-scan E | Annotated lengths, UniProt / Pfam | Interpretation |
|---|---|---:|---:|---|---|
| `A0A1Q1NL17` | Test | 16.1 | 0.32 | 57 / 57 aa | The borderline test match is less significant in the larger database |
| `D3GGZ8` | Validation | No hit | No hit | 71 / 39 aa | The two resources differ substantially on the extent of the domain |
| `O62247` | Outside the benchmark | 17.5 | 0.12 | 50 / 50 aa | Agreement on interval length coexists with weak profile support |

The validation miss had no reported alignment. Changing a finite threshold on that result table cannot recover it. The other two proteins had reported alignments, so their calls depend on score calibration. Reviewing sequence coverage, missing residues and domain boundaries would help distinguish distant homologs from annotation problems.

<img width="5734" height="2584" alt="figure9_test_and_discordant_bitscores" src="https://github.com/user-attachments/assets/2c47d286-321e-4b86-ac9d-86f8b186507a" />


> Test scores and the 18 disputed accessions

<!-- Figure 9 | figure9_test_and_discordant_bitscores.png | Notebook cell 38 (zero-based) -->

The left histogram shows reported bit scores and separately lists queries with no hit. The middle panel aligns the UniProt, Pfam and HMM decisions for each disputed accession. The right panel shows sequence E-values, with a separate position for absent matches. The cutoff line belongs on this E-value scale.

**Interpretation.** The profile accepted all ten Pfam-only entries and rejected all eight UniProt-only entries. Seven of the ten Pfam-only entries were fragments. The full scan included them even though the benchmark excluded fragments. PF00014 also guided the selection of structural inputs, so its agreement with the HMM is not independent confirmation of biological function.

### 6.3 Test the effect of database size

The effective number of targets, *Z*, changes the expected number of chance matches. A fixed numerical E-value cutoff can therefore correspond to different score requirements in searches of different sizes. We repeated the searches with `-Z 470`, matching the validation search space, to measure the effect without changing the primary analysis.

| Search | Native Z | Reported targets | Original calls | Calls with Z fixed at 470 | Change |
|---|---:|---:|---:|---:|---:|
| Validation | 470 | 234 | 234 | 234 | 0 |
| Test | 202 | 101 | 100 | 100 | 0 |
| Swiss-Prot | 576,073 | 413 | **394** | 401 | +7 |

For `A0A1Q1NL17` the same 16.1-bit match yielded E = 0.00011 in the test set and E = 0.32 in Swiss-Prot. The sequence stayed the same. The larger search offered many more opportunities for a chance match.

Rescaling the rounded values printed by HMMER gave 400 positives. The direct fixed-Z run gave 401, showing that rounding can affect a borderline decision. We report **394** as the primary result because the original protocol used each database’s native size. The extra seven calls measure sensitivity to that choice.

### 6.4 Compare taxonomic groups

Every searched accession mapped to a taxonomy record, with no organism-ID discrepancies. To distinguish a large collection from a high frequency of matches, we divided positive proteins by all reviewed proteins in each phylum and multiplied by 10,000. The table includes the six phyla with at least one positive call.

| Phylum | Reviewed proteins | Positive proteins | Per 10,000 | Accepted domains |
|---|---:|---:|---:|---:|
| Cnidaria | 706 | 57 | 807.37 | 60 |
| Mollusca | 2,222 | 16 | 72.01 | 21 |
| Arthropoda | 14,103 | 93 | 65.94 | 115 |
| Annelida | 221 | 1 | 45.25 | 3 |
| Chordata | 87,350 | 223 | 25.53 | 259 |
| Nematoda | 5,409 | 4 | 7.40 | 17 |

<img width="4234" height="1534" alt="figure4_taxonomy_and_domain_architecture" src="https://github.com/user-attachments/assets/6ce72156-02ea-4df3-9da0-0172098b2ac9" />


> Absolute counts and within-phylum rates

<!-- Figure 4 | figure4_taxonomy_and_domain_architecture.png | Notebook cell 42 (zero-based) -->

The left panel counts unique positive proteins. The right panel uses the same phylum order and divides by the number of reviewed entries in each group. Chordata contributes 223 calls, whereas Cnidaria contributes 57.

**Interpretation.** Cnidaria has the highest rate because 57 of 706 entries are positive, about 8.07%. Chordata has more positive proteins but only 223 of 87,350 entries, about 0.26%. These rates describe the composition of this Swiss-Prot snapshot. Uneven sampling and annotation effort limit conclusions about prevalence in nature.

## 7. Discussion

The strongest structural observation is that among the 39 retained representatives, the median sequence identity was 39.22% and the median pairwise mean TM-score was 0.831. The fold therefore supplied useful landmarks across variable sequences. The sequence logo and the profile parameters point to the same biological explanation. Some positions strongly constrain the scaffold, while others can accommodate substitutions and changes in loop length.

The strongest predictive result is **100 of 101 held-out positives detected, with no observed false positives among 101 negatives**. The single miss shows why a strong ranking can still lead to a threshold-dependent error. The database search extends this result to a description of where the family occurs and how often it repeats.

### What limits the conclusions?

| Limitation | Why it matters | A useful follow-up |
|---|---|---|
| Shared dependence on Pfam | PF00014 informed both structural selection and reference labeling | Review disputed proteins with independent structural or experimental evidence |
| Similar domains across splits | Distinct accessions can contain identical or closely related domains | Hold out entire homology clusters and test transfer to remote relatives |
| No sequence-only training control | The results show how this pipeline performed, but cannot isolate the effect of structural alignment | Build a sequence-only profile from the same training domains and compare it on the same split |
| Protein-level threshold | Correct protein calls can coexist with uncertain interval boundaries or copy numbers | Evaluate predicted intervals against independently curated coordinates |
| Search-space dependence | Seven additional Swiss-Prot proteins passed when Z was fixed to the validation size | Prespecify the target search size or calibrate a bit-score rule for future searches |

### Conclusion

The structure-guided profile detected the family reliably in this curated test and identified **394 Swiss-Prot proteins and 475 nonoverlapping intervals** under the primary protocol. The three missed proteins and the boundaries of tandem repeats are the most informative cases for follow-up. Identifying the fold provides a basis for functional investigation, while confirming inhibitory activity requires additional evidence.

## 8. Reproducibility

**Goal.** Make it possible to trace every result to the accompanying notebook, identify which inputs were fixed and check whether a later run reproduces the same decisions.

The analysis was run in `Kunitz_Profile_HMM_Colab_revised.ipynb`. The saved outputs can be inspected without rerunning the searches. Cell numbers below start at zero and refer to that version. The analysis creates its working files during execution.

| Notebook cells | Operation | What to inspect |
|---|---|---|
| 1–8 | Configure tools, retrieve reviewed sequences and cross-check annotations | 576,073 accessions and four label groups |
| 11–19 | Search PDB, extract coordinates and perform structural alignment | 327 extracted, 324 retained, 68 alignment columns |
| 21–27 | Sample the benchmark, reduce redundancy and compare structures | 470 validation and 202 test records, 39 representatives, 741 pairs |
| 29–35 | Train or verify five profiles, select the cutoff and evaluate the test | Seed 200, E ≤ 9.7 × 10⁻⁵, one held-out miss |
| 37–39 | Search Swiss-Prot and inspect disagreement with the annotation sources | 394 proteins, 475 intervals and 3 missed concordant positives |
| 41–47 | Audit search size and homology, inspect taxonomy, model parameters and structures | Fixed-Z diagnostic, related pairs, profile and structural figures, consistency checks |
| 50–52 | Generate the report, summarize the analysis and verify the archive | Final counts, figure inventory, model membership and integrity checks |

### How the saved run was checked

All **38 consistency checks** agreed with the saved analysis. They answer a reproducibility question. The test set and the sensitivity analyses answer the separate question of how well the method works.

| Check group | Number | What agreement establishes |
|---|---:|---|
| Key selections and counts | 6 | The main choices and totals match the recorded run |
| Validation measures | 13 | The saved validation results are reproduced |
| Test measures | 13 | The saved test results are reproduced |
| Benchmark membership | 1 | Accessions, class labels and split assignments match |
| Model hashes | 5 | All five HMM files match the stored versions byte for byte |
| **Total** | **38** | **All passed** |

The final archive check separately verified the ZIP contents and integrity. The saved bundle contained 720 members, including five profiles and 17 report figures. When the archive was copied to Drive, the notebook compared the local and copied SHA-256 hashes.

<details>
<summary>Environment, execution order and reuse of saved data</summary>

The saved run used Python 3.13.18, Biopython 1.88, PyHMMER 0.11.0, PyMOL Open Source 3.2.0a0.post5859 and US-align build 20261019. The setup cells check HMMER, NumPy, pandas, SciPy, scikit-learn, Matplotlib, Seaborn and Logomaker.

1. Open the revised notebook in Google Colab. Run the setup and configuration cells before the dependent sections. Check the two seed settings in Section 4 and the data snapshot date.
2. For a fresh run, start with a clean runtime and disable the Drive data cache. A live download can produce different counts because the databases change. For an exact replay using the saved archive, place `Kunitz_Profile_HMM_results.zip` at the root of My Drive and enable `SAVE_RESULTS_TO_DRIVE` and `USE_DRIVE_DATA_CACHE`.
3. Follow the cell order above. The stored model alignments are checked against their expected sampled records.
4. Inspect the consistency table, prediction counts and archive summary. The optional download cells are commented out. Each follows its corresponding figure-producing cell, so individual figures can be retrieved without changing the analysis.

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

## Supplementary figures

### Figure S1

<img width="5358" height="1960" alt="supp_redundancy_assignments_coverage" src="https://github.com/user-attachments/assets/18e55a10-05f8-43f6-9569-cb049c22a3b0" />


> Representative group sizes and the joint redundancy rule

<!-- Figure S1 | supp_redundancy_assignments_coverage.png | Notebook cell 24 (zero-based) -->

The largest group, represented by 8PTI, contained 171 of the 324 fragments. Sixteen groups were singletons and the median group had two members. The middle panel uses density bins for the original pairs, while the right panel shows individual retained pairs. The outlined region marks the joint identity and coverage criteria.

**Interpretation.** Seventeen retained pairs reached 90% identity by local alignment over short stretches. None also covered 80% of the shorter domain. This explains why a high local identity can remain after a correctly applied two-part filter.

### Figure S2

<img width="2400" height="1200" alt="supp_domain_multiplicity" src="https://github.com/user-attachments/assets/4a12e32c-ee47-4341-b0da-85641f3c1c0c" />


> Number of accepted domains per positive protein

<!-- Figure S2 | supp_domain_multiplicity.png | Notebook cell 42 (zero-based) -->

Each bar counts proteins with a given number of accepted intervals. The table shows how multiplying each copy count by its number of proteins recovers the total number of intervals.

**Interpretation.** A single accepted copy was most common, accounting for 344 of 394 proteins (87.3%). The 49 proteins with multiple intervals contribute 131 domains. The zero-copy bar preserves the one sequence-positive protein without an individually significant region.

| Copies per protein | 0 | 1 | 2 | 3 | 4 | 5 | 11 | 12 | Total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Proteins | 1 | 344 | 36 | 9 | 1 | 1 | 1 | 1 | **394** |
| Domain contribution | 0 | 344 | 72 | 27 | 4 | 5 | 11 | 12 | **475** |

### Figure S3

<img width="4234" height="2734" alt="figure12_five_seed_hmm_statistics" src="https://github.com/user-attachments/assets/39ea1eeb-2768-4ade-9243-5312a0574fd7" />


> How the five learned profiles differ

<!-- Figure S3 | figure12_five_seed_hmm_statistics.png | Notebook cell 42 (zero-based) -->

The orange bars identify seed 200. All models used 31 sequences and produced 53 match states. Effective sequence count reflects how the model accounts for related inputs. Match-state KL measures positional information against background, while composition KL summarizes the overall amino-acid mixture. Entropy and divergence are reported in bits.

**Interpretation.** The mean relative entropies all round to 1.05 bits. The selected model had the smallest effective sequence count, yet it recovered one additional validation positive. Similar global summaries can coexist with meaningful differences at individual positions. Selection used validation MCC.

| Seed | Effective sequences | Mean Shannon entropy | Mean match-state KL | Composition KL |
|---:|---:|---:|---:|---:|
| 0 | 2.7965 | 3.3299 | 1.0475 | 0.19 |
| 50 | 2.9176 | 3.3334 | 1.0469 | 0.19 |
| 100 | 2.9327 | 3.3404 | 1.0463 | 0.19 |
| 150 | 2.8798 | 3.3421 | 1.0462 | 0.20 |
| **200** | **2.5770** | **3.3354** | **1.0461** | **0.19** |

### Figure S4

<img width="3934" height="2434" alt="supp_threshold_all_metrics" src="https://github.com/user-attachments/assets/ea40593b-04f8-421a-b9bc-05c19ad450b7" />


> Validation performance across the full threshold grid

<!-- Figure S4 | supp_threshold_all_metrics.png | Notebook cell 34 (zero-based) -->

The four panels track MCC, F1, false positives and false negatives as the E-value cutoff moves from 10⁻¹² to 10³. Each line keeps the same training subset while varying the decision rule.

**Interpretation.** False positives remained at zero throughout the displayed grid. The changes in MCC and F1 came from recovering additional positive proteins. Seed 200 reached one false negative. That protein had no reported hit, so a more permissive cutoff on these saved scores could not recover it.

### Figure S5

<img width="4534" height="1834" alt="supp_multidomain_architecture" src="https://github.com/user-attachments/assets/54f8930a-f174-497a-a0a8-b1f88b557526" />


> Domain boundaries in the two highest-copy proteins

<!-- Figure S5 | supp_multidomain_architecture.png | Notebook cell 42 (zero-based) -->

The tracks compare HMM predictions, Pfam intervals and UniProt features along one-based protein coordinates. The 11 HMM intervals in O76840 span residues 1,089–1,964 of 2,167. The 12 intervals in Q868Z9 span residues 1,612–2,372 of 2,898. Each span runs from the beginning of the first hit to the end of the last.

**Interpretation.** The separate intervals form repeated units in similar regions across the three tracks. Small endpoint differences remain even when the resources agree about the broad architecture. These two proteins contribute 23 domains to the scan while contributing only two positive protein calls.

## References

1. RCSB Protein Data Bank. Structure 3TGI, wild-type rat anionic trypsin complexed with bovine pancreatic trypsin inhibitor.
2. UniProt Consortium. UniProt REST API and sequence annotation. Source of reviewed proteins, domain features and taxonomy.
3. Paysan-Lafosse T et al. (2025). The Pfam protein families database: embracing AI/ML. *Nucleic Acids Research* 53, D523–D534. See the PF00014 family entry.
4. Zhang C, Shine M, Pyle AM, Zhang Y (2022). US-align: universal structure alignments of proteins, nucleic acids and macromolecular complexes. *Nature Methods* 19, 1109–1115.
5. Eddy SR (2011). Accelerated profile HMM searches. *PLoS Computational Biology* 7, e1002195. See the HMMER user guide.
6. Laboratory 1 course brief, `7-ProjectIntro.pdf`. Slides 14–20 describe the structure-guided profile HMM workflow and slides 21–24 cover scientific reporting.

---

## Separate exercise comparing BLASTP and the profile HMM

*Laboratory 1 · Slide 26 · Notebook cells 40, 48 and 49*

This exercise uses the completed HMM results as a fixed baseline. It has its own human reference, validation threshold and evaluation groups. Nothing in this exercise changes the HMM training set, selected seed or Swiss-Prot predictions.

**Goal.** Determine how well human Kunitz domains recognize the family in nonhuman proteins, then screen the remaining Swiss-Prot entries with that same reference. BLASTP finds local similarity to an individual reference sequence. The HMM combines evidence from the residue preferences and gap patterns of an entire alignment.

We used three groups because the exercise contains three different questions.

| Group | Size | Question it answers |
|---|---:|---|
| Shared nonhuman test | 195 | Which method classified the same unseen proteins correctly? |
| Complete balanced panel | 738 | How many of all eligible nonhuman positives did BLASTP recover alongside an equal number of negatives? |
| Swiss-Prot remainder | 575,317 | Which other proteins passed the fixed BLASTP threshold? |

### A. Construct and freeze the human reference

Of the 387 concordant positives, 18 were human (taxonomy ID 9606) and 369 were nonhuman. We excluded all benchmark accessions from the reference to prevent a query from matching itself. We extracted the PF00014 intervals from the remaining human records, checked their boundaries and retained domains of 35–90 residues. The database contained **17 domains from 9 human proteins**. The accession audit confirmed zero overlap between the benchmark and the reference. We verified its sequences against the reference FASTA with `blastdbcmd`.

We used full-length proteins as queries and kept the same small human-domain database as the target. This isolates the local family signal from unrelated regions of the human reference proteins and keeps the target database constant across the BLASTP searches.

We retained one target per query with `-max_target_seqs 1`, allowed reporting up to E = 1,000 and selected the smallest reported E-value, breaking ties by higher bit score. A query with no alignment received a negative call. After excluding human queries, 650 benchmark proteins remained. We selected **BLASTP E ≤ 1.3 × 10⁻⁵** by maximizing MCC on the 455 nonhuman validation proteins and kept it fixed thereafter.

### B. Compare the methods on the same 195 test proteins

We restricted the existing HMM test predictions to the 98 positive and 97 negative nonhuman accessions. We compared them with BLASTP predictions for exactly those records. Each method retained its own validation-selected threshold because the scoring systems and search spaces differ.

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

**The difference was one protein.** BLASTP correctly classified the positive that fell just above the HMM threshold. Both methods ranked every positive above every negative. The difference at the chosen operating points is too small to establish which method will perform better on distant homologs or another release.

### C. Complete the balanced panel required by slide 26

The exercise includes all 369 nonhuman concordant positives. We replayed the original random shuffle, confirmed that the first 336 negatives matched the original benchmark and took the next 33 eligible negatives. This produced 369 negatives without changing the earlier split or thresholds.

We reused the 650 existing BLASTP scores and searched the remaining 88 proteins against the same reference. This avoided repeating identical searches and kept every decision traceable to the original calibration.

| Reference class | BLASTP positive | BLASTP negative | Total |
|---|---:|---:|---:|
| Nonhuman concordant positive | 368 | 1 | 369 |
| Random concordant negative | 0 | 369 | 369 |
| **Total** | **368** | **370** | **738** |

BLASTP detected 368/369 positives (99.73%) and rejected all 369 sampled negatives. This larger panel includes calibration records, so its result describes overall coverage. The 195-protein subset above provides the independent comparison. A miss outside that subset explains why the two results differ.

### D. Screen the remainder of Swiss-Prot

We removed the 18 human positives, the 369 nonhuman positives and the 369 sampled negatives. The 18 disagreements between annotation sources remained available for review. We checked that all exclusions were unique and that no reference or panel accession remained among the queries.

**576,073 − 18 − 369 − 369 = 575,317 queries**

| Outcome | Proteins | Decision |
|---|---:|---|
| Reported alignment at or below the frozen cutoff | 15 | Candidate for review |
| Reported alignment above the cutoff | 558,468 | Negative |
| No reported alignment | 16,834 | Negative |
| **Total** | **575,317** | **One decision per query** |

At the reporting ceiling, BLASTP returned alignments for 558,483 queries. Only 15 passed the much stricter classification threshold. Counting all reported alignments would therefore give a misleading estimate of family membership.

We compared the BLASTP calls with the existing full-scan HMM calls **restricted to the same 575,317 accessions**. This avoids comparing 15 remainder candidates with 394 HMM calls from the entire database.

| Annotation group | Proteins in remainder | BLASTP positive | HMM positive |
|---|---:|---:|---:|
| Pfam only | 10 | 10 | 10 |
| UniProt only | 8 | 4 | 0 |
| Neither resource | 575,299 | 1 | 0 |
| **Total** | **575,317** | **15** | **10** |

**What the five extra calls mean.** Both methods recovered the ten Pfam-only entries. BLASTP also flagged four proteins supported only by UniProt and one lacking either annotation. For that last case the next step would be to inspect the alignment length, coverage, cysteine pattern and domain boundaries. A significant local match alone cannot establish a newly discovered Kunitz domain.

<details>
<summary>Exercise methods, BLAST+ commands and checks</summary>

Cell 40 constructs the reference and calibrates the cutoff. Cell 48 searches the remaining Swiss-Prot proteins. Cell 49 assembles the full balanced panel, reusing the earlier scores. We present the labeled panel first so the reader can assess known cases before interpreting the remaining queries.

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

### Exercise conclusion

On the 195 shared test proteins, BLASTP classified **195/195** correctly and the HMM classified **194/195** correctly. Both rejected all 97 negatives. On the larger balanced panel, BLASTP recovered **368/369** positives. In the remaining database, **10 of the 15** BLASTP candidates also passed the HMM rule. The other five warrant individual review. The one-protein test advantage provides limited evidence for choosing between the methods in a different population.
