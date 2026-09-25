# Structure-Guided Profile HMM for the Kunitz/BPTI Domain

**Individual Lab1 project · Graduate Bioinformatics · Author: Shayan Zanjaniha**

A reproducible Google Colab workflow for building and evaluating a student profile hidden Markov model (HMM) for the Kunitz-type protease inhibitor domain **Pfam PF00014**, using experimentally determined structures and reviewed UniProtKB/Swiss-Prot sequences.

> This repository is an individual Laboratory of Bioinformatics I (Lab1) project. It is self-contained and independent of the author's group Lab2 project.

## Project aims

1. Discover and quality-check PF00014-annotated RCSB PDB polymer entities.
2. Extract domain-only coordinate fragments; report coordinate coverage and reduce near-redundancy.
3. Use US-align multiple-structure alignment (MSTA) as a structural quality check and MUSCLE to create the sequence alignment used to train HMMER.
4. Build a profile HMM, check training-set consistency, and evaluate ranking and thresholded calls on a curated, balanced Swiss-Prot benchmark.
5. Search reviewed Swiss-Prot and compare model candidates with current PF00014 cross-references.

The notebook distinguishes structural evidence from the sequence alignment used by HMMER. US-align output is not used as the HMMER training alignment.

## Run in Google Colab

1. Download [`notebooks/Kunitz_Profile_HMM_Colab.ipynb`](notebooks/Kunitz_Profile_HMM_Colab.ipynb) from this repository.
2. Open [Google Colab](https://colab.research.google.com/), choose **File → Upload notebook**, and select the downloaded notebook.
3. Choose **Runtime → Run all**. The first cell installs system and Python dependencies; another cell compiles US-align. Allow internet access for live RCSB and UniProt retrieval.
4. Review selection, coordinate-coverage, seed-set, alignment, validation, and annotation-comparison plots alongside their captions and interpretation.
5. Download `Kunitz_Profile_HMM_results.zip` when prompted. Colab runtimes are temporary; copy the project directory to Google Drive if you need to keep intermediate files.

A complete run can take several minutes, depending on service response and the Colab runtime. Restarting with a clean runtime is recommended for a reproducibility check.

## Methods and validation

The notebook records retrieval time, random seed, configurable filters, audit tables, and detected software versions. It queries the RCSB polymer-entity API and rechecks Pfam annotation and domain intervals, extracts coordinate-supported domain regions from mmCIF, applies a greedy sequence identity cutoff, and builds a MUSCLE sequence MSA in Stockholm format for `hmmbuild`.

The independent benchmark uses manually reviewed Swiss-Prot records labeled by the PF00014 cross-reference. It removes available training accessions and samples an equal number of negatives from a bounded reviewed pool. ROC-AUC and average precision describe ranking on this balanced benchmark. An E-value operating threshold is selected by maximum Matthews correlation coefficient (MCC); the same benchmark is then used to report threshold metrics, so those metrics are exploratory and optimistically biased. Use a second untouched dataset for confirmatory evaluation.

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
├── CITATION.cff
├── requirements.txt
├── .gitignore
└── notebooks/
    └── Kunitz_Profile_HMM_Colab.ipynb
```

## Dependencies

The Colab notebook installs Python dependencies and HMMER/MUSCLE, and compiles US-align from its public source. For a local Linux environment, install HMMER, MUSCLE, a C++ compiler, and the Python packages listed in [`requirements.txt`](requirements.txt). The notebook is designed and documented for Colab.

## References

- RCSB PDB Search and Data APIs: https://www.rcsb.org/docs/programmatic-access/web-apis-overview
- UniProt REST API: https://www.uniprot.org/help/api
- Pfam PF00014, Kunitz/BPTI domain: https://www.ebi.ac.uk/interpro/entry/pfam/PF00014/
- HMMER: http://hmmer.org/
- MUSCLE: https://drive5.com/muscle/
- US-align: https://github.com/pylelab/USalign
- Course brief: *Laboratory of Bioinformatics I, Module 2 — Project Description* (instructor-provided slides).

Please cite the course materials, software, database resources, and the actual PDB/UniProt records and retrieval date used in your final report.

