# Structure-Guided Profile HMM for the Kunitz/BPTI Domain

**Individual Lab1 project · Graduate Bioinformatics · Author: Shayan Zanjaniha**

A reproducible Google Colab workflow for building and evaluating a student profile hidden Markov model (HMM) for the Kunitz-type protease inhibitor domain **Pfam PF00014**, using experimentally determined structures and reviewed UniProtKB/Swiss-Prot sequences. The project follows the aims in the instructor-provided Laboratory of Bioinformatics I project brief.

> This repository contains an individual Lab1 project. It is self-contained and independent of the author's group Lab2 project.

## Project aims

1. Discover and quality-check PF00014-annotated RCSB PDB polymer entities using the [RCSB Search and Data APIs](https://www.rcsb.org/docs/programmatic-access/web-apis-overview) and the [PF00014 domain record](https://www.ebi.ac.uk/interpro/entry/pfam/PF00014/).
2. Extract domain-only coordinate fragments, report coordinate coverage, and reduce near-redundancy.
3. Use [US-align](https://github.com/pylelab/USalign) multiple-structure alignment (MSTA) as a structural quality check and [MUSCLE](https://drive5.com/muscle/) to create the sequence alignment used to train [HMMER](http://hmmer.org/).
4. Build a profile HMM, check training-set consistency, and evaluate ranking and thresholded calls on a curated, balanced Swiss-Prot benchmark.
5. Search reviewed Swiss-Prot and compare model candidates with current PF00014 cross-references using the [UniProt REST API](https://www.uniprot.org/help/api).

The notebook distinguishes structural evidence from the sequence alignment used by HMMER. US-align output is not used as the HMMER training alignment.

## Manuscript

The full project paper is available in [Markdown](manuscript/Manuscript.md) for reading on GitHub and as a [Word document](manuscript/Manuscript.docx). The paper includes three original figures, result tables, methods, interpretation, and study limitations.

## Presentation

A 13-slide presentation for the individual project is available as a [PowerPoint deck](presentation/Kunitz_Profile_HMM_Project_Presentation.pptx). It summarizes the biological context, structure curation, HMM construction, benchmark results, full Swiss-Prot scan, interpretation, and limitations. The charts and confusion matrix are editable in PowerPoint; slide-by-slide speaker notes include explanations and sources.

## Run in Google Colab

To load the notebook from GitHub in Colab, open Google Colab and choose **File → Open notebook → GitHub**. Search for `ShayanZanjaniha/kunitz-profile-hmm` and select `notebooks/Kunitz_Profile_HMM_Colab.ipynb`.

1. Select **Runtime → Run all** and allow internet access for live RCSB PDB and UniProt retrieval.
2. The first setup cells install the required Python and system tools; a later cell compiles US-align.
3. Review the explanations and plots for structure selection, coordinate coverage, seed-set quality, alignment conservation, benchmark performance, and annotation comparison.
4. Download `Kunitz_Profile_HMM_results.zip` when prompted. Colab runtimes are temporary; copy the project directory to Google Drive if you need to keep intermediate files.

A complete run can take several minutes, depending on service response and the Colab runtime. Restarting with a clean runtime is recommended for a reproducibility check.

## Methods and validation

The notebook records retrieval time, random seed, configurable filters, audit tables, and detected software versions. It queries the RCSB polymer-entity API, rechecks Pfam annotation and domain intervals, extracts coordinate-supported domain regions from mmCIF, applies a greedy sequence identity cutoff, and builds a MUSCLE sequence MSA in Stockholm format for `hmmbuild`. The [RCSB API documentation](https://www.rcsb.org/docs/programmatic-access/web-apis-overview), [PF00014 domain record](https://www.ebi.ac.uk/interpro/entry/pfam/PF00014/), [MUSCLE](https://drive5.com/muscle/), [US-align](https://github.com/pylelab/USalign), and [HMMER](http://hmmer.org/) describe the databases and tools used in these stages.

The independent benchmark uses manually reviewed Swiss-Prot records labeled by the PF00014 cross-reference. It removes available training accessions and samples an equal number of negatives from a bounded reviewed pool. [UniProt's REST API](https://www.uniprot.org/help/api) supplies the reviewed records and cross-references. ROC-AUC and average precision describe ranking on this balanced benchmark. An E-value operating threshold is selected by maximum Matthews correlation coefficient (MCC); the same benchmark is then used to report threshold metrics, so those metrics are exploratory and optimistically biased. Use a second untouched dataset for confirmatory evaluation.

## Interpretation and limitations

- RCSB/Pfam annotations guide structure discovery and interval selection; the structural training set is annotation-informed.
- Coordinate coverage can be incomplete because residues may be unresolved or absent from a construct. Inspect the exported coverage table and low-coverage fragments.
- Greedy identity filtering is order-dependent and is not phylogenetic clustering.
- UniProt annotations may be incomplete or lag database updates. Predicted-only matches are manual-review candidates, not confirmed novel annotations.
- Balanced-sample precision and average precision do not estimate precision across all Swiss-Prot proteins, where domain prevalence differs.
- The model reports per-protein best hits; domain coordinates or repeated Kunitz copies require a domain-level HMMER output such as `--domtblout`.
- Re-run data retrieval to refresh results; database content and software versions may change.
- This academic model is not a clinical or diagnostic tool.

## Outputs

The notebook creates `/content/kunitz_hmm_project/` and a ZIP archive containing:

- `models/kunitz_student.hmm` — the HMMER profile.
- `alignments/` — seed FASTA, MUSCLE alignment, Stockholm HMM input, and benchmark FASTA.
- `domains/` — extracted structure fragments.
- `results/` — candidate records, selection and redundancy audits, validation scores/metrics, error tables, software versions, and a JSON summary.
- `figures/` — structure selection, coordinate coverage, seed QC, alignment conservation, validation curves, threshold/confusion matrix, and Swiss-Prot comparison.

These generated data and figures are intentionally not checked into Git; regenerate them from the notebook to preserve provenance and avoid committing large database downloads.

## Repository layout

```text
.
├── README.md
├── presentation/\n│   └── Kunitz_Profile_HMM_Project_Presentation.pptx\n├── manuscript/
│   ├── Manuscript.md
│   ├── Manuscript.docx
│   └── figures/
│       ├── figure1_workflow.png
│       ├── figure2_benchmark.png
│       └── figure3_scan.png
└── notebooks/
    └── Kunitz_Profile_HMM_Colab.ipynb
```

## Colab environment

The notebook installs its dependencies in the temporary Colab runtime: Python packages for sequence/structure handling and analysis, HMMER for profile construction and searches, MUSCLE for sequence alignment, and a C++ compiler plus Git for building US-align from its [public source repository](https://github.com/pylelab/USalign). No local setup file is needed for the intended Colab workflow.
