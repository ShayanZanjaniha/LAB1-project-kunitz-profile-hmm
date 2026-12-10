# Detecting Kunitz/BPTI domains in Swiss-Prot with a structure-guided profile HMM

A profile hidden Markov model (HMM) learned from experimentally resolved Kunitz domains detected **100 of 101 positives** and rejected **all 101 negatives** in a held-out protein test. Across 576,073 reviewed Swiss-Prot sequences, it identified **394 proteins** and **475 nonoverlapping domain intervals**. A human-reference BLASTP search provided a second way to recognize the family.

[Abstract](#abstract) · [Reference data](#reference-data) · [Structural curation](#structural-curation) · [Model selection](#model-selection) · [Test results](#test-results) · [Swiss-Prot scan](#swiss-prot-scan) · [BLASTP exercise](#blastp-exercise) · [Discussion](#discussion) · [Reproduction](#reproduction) · [Supplementary figures](#supplementary-figures)

<!-- Figure paths are relative to this README. Place the 17 exported PNGs in figures/ beside this file. Keep the original names, including figure_redundancy_reduction.png for Figure 12 and figure12_five_seed_hmm_statistics.png for Figure S3. -->
<!-- Optional author line for publication. Add your name and affiliation here. -->

## Abstract

**Motivation.** Kunitz domains occur as single units and as repeats within larger proteins. Can a model trained on structurally aligned fragments recognize the family in full-length proteins, and how does its performance compare with BLASTP against human domains?

**Results.** Structural screening yielded 324 fragments and 39 nonredundant representatives. Validation selected one of five profiles. On 202 held-out proteins, its Matthews correlation coefficient was 0.9901. On 195 shared nonhuman test proteins, BLASTP classified all entries correctly and the HMM missed one. The HMM detected 394 Swiss-Prot proteins. BLASTP flagged 15 of 575,317 proteins remaining after the exercise exclusions.

**Availability and implementation.** The Python notebook runs in Google Colab using US-align, HMMER and BLAST+.

<!-- **Contact.** Add the corresponding author’s preferred public email address here. -->

**Supplementary information.** The results archive contains alignments, models, per-protein decisions, domain coordinates and diagnostic analyses.

## Biological question

The Kunitz/BPTI family includes small, disulfide-rich domains. In bovine pancreatic trypsin inhibitor (BPTI), the reactive loop presents Lys15 to trypsin. The surrounding scaffold constrains the loop in three dimensions. This makes the family a useful test of whether structural alignment can identify corresponding positions even when amino-acid sequences differ. The reference structure is the rat trypsin–bovine BPTI complex [PDB 3TGI](https://www.rcsb.org/structure/3TGI).

The analysis asks three questions.

1. **Detection.** Can a profile trained on isolated domains identify a protein containing at least one Kunitz domain?
2. **Localization.** Once a protein passes the sequence threshold, where are its candidate copies and how many survive the interval filter?
3. **Comparison.** How well does a human-domain BLASTP reference transfer to nonhuman proteins, and what does it find in the remainder of Swiss-Prot?

A protein contributes one observation to the classification benchmark. A protein with twelve accepted copies contributes twelve observations to the domain count. This distinction determines the denominators throughout the report.

<!-- Insert Figure 6 here. Source: notebook cell 44. -->
![Figure 6. Overall trypsin–BPTI complex and close-up of Lys15 in the binding interface](figures/figure6_3tgi_trypsin_bpti_complex.png)

**Figure 6. The structural reference for the reactive loop.** The left panel shows trypsin chain E in gray and BPTI chain I in orange. The right panel highlights Lys15 in red and nearby protease residues within 4 Å in blue. The notebook verifies the residue identity in the coordinates. The measured sulfur–sulfur distances for Cys5–Cys55, Cys14–Cys38 and Cys30–Cys51 are approximately 2.03, 2.09 and 2.03 Å. The three bridges provide landmarks for interpreting the sequence logo. A family match alone leaves the substrate specificity of an individual protein unresolved.

> Figure and table numbers follow the notebook and its results archive. The sections present them in the order of the scientific questions, so each illustration appears beside the result it explains.

## Reference data

### A fixed set of reviewed proteins

The source snapshot is dated **8 December 2026, 13:35:56 UTC**. All protein-level comparisons use the same 576,073 reviewed Swiss-Prot accessions. The run used three complementary data sources.

| Source | What the notebook retrieved | Why it was needed |
|---|---|---|
| [UniProtKB/Swiss-Prot](https://www.uniprot.org/help/api) | Reviewed FASTA, domain features and taxonomy | Define the search universe, extract Kunitz/BPTI annotations and obtain denominators by phylum |
| [Pfam PF00014 through InterPro](https://www.ebi.ac.uk/interpro/entry/pfam/PF00014/) | Reviewed protein matches and their sequence coordinates | Cross-check the UniProt labels and extract reference domains |
| [RCSB Protein Data Bank](https://www.rcsb.org/) | PF00014 polymer entities, chain mappings, methods, resolution and macromolecular coordinates | Build the structural alignment and inspect the fold |

The code parses UniProt `DOMAIN` features containing Kunitz or BPTI and retrieves PF00014 matches separately. It intersects each list with the searched FASTA and compares them by accession. This avoids counting repeated domains as additional proteins. Both sources draw on existing biological knowledge, so their agreement is an operational reference standard with possible shared biases.

**Table 1A. Reference labels before sampling.** Every reviewed accession belongs to one row.

| UniProt feature | Pfam PF00014 | Proteins | Role |
|---|---|---:|---|
| Present | Present | 387 | Candidate positive pool |
| Absent | Absent | 575,668 | Candidate negative pool |
| Present | Absent | 8 | Held out for annotation review |
| Absent | Present | 10 | Held out for annotation review |
| **Total** | | **576,073** | Full search universe |

Only **0.0672%** of the database had a positive label from both sources. A classifier calling every entry negative would therefore appear highly accurate on the concordant population. The balanced benchmark gives both classes equal weight. The full search then shows how the chosen rule behaves at database scale.

<!-- Insert Figure 1 here. Source: notebook cell 15. -->
![Figure 1. Agreement between UniProt and Pfam, PF00014 interval lengths, structural resolution and coordinate coverage](figures/figure1_label_and_structure_quality.png)

**Figure 1. Label agreement and quality of the structural inputs.** Panel A uses a logarithmic count axis to show the 18 disagreements beside the large negative class. Panel B shows that 183 of 206 intervals were 53 residues long. Panel C summarizes 300 numeric resolution measurements, with a median of 1.90 Å. Panel D shows complete coordinates in 304 of 327 fragments. The other 23 fragments passed the coverage threshold. The panels have different denominators because an annotation interval can appear in multiple experimental chains.

## Structural curation

### From a PDB entity to a domain fragment

A PDB chain can include other domains or a binding partner. Training on an entire complex could teach the model to recognize unrelated sequence. The notebook therefore verifies the PF00014 interval, maps its entity coordinates to each relevant mmCIF chain and extracts only the residues observed inside that interval. It records mutation annotations, missing coordinates and structure identifiers for later inspection.

**Table 1B. Structural screening and the unit counted at each step.**

| Stage | Count | Decision and rationale |
|---|---:|---|
| PDB polymer entities retrieved | 205 | Search at the entity level to distinguish the molecules in one entry |
| Verified PF00014 intervals | 206 | Retain the domain boundaries associated with the family |
| Intervals 35–90 residues long | 204 | Exclude two very short intervals while allowing length variation around the 53-residue mode |
| Extracted chain fragments | 327 | Preserve different experimental copies of eligible intervals during quality assessment |
| Accepted experimental methods | 327 | Admit X-ray, NMR and electron microscopy structures |
| Resolution criterion passed | 324 | Exclude three fragments above 3.5 Å. Keep and flag 27 NMR fragments without numeric resolution |
| At least 60% coordinate coverage | 324 | Require observed residues across most of the annotated interval |
| Nonredundant representatives | 39 | Limit repeated sampling of closely related domains |
| Domains used per candidate | 31 | Vary the training subset while keeping its size fixed |

The rise from 204 intervals to 327 fragments comes from mappings to multiple chains. The resolution histogram counts fragments, so different fragments may inherit the same experimental resolution. The 27 missing NMR values were excluded from numeric summaries and retained in the structural audit.

<!-- Insert Figure 7 here. Source: notebook cell 22. -->
![Figure 7. Flow from 205 polymer entities through 324 aligned chain fragments to 39 representatives and five models](figures/figure7_pdb_filtering_funnel.png)
