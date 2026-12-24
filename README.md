# CBIO311 Capstone Project — Track B: Disease-Associated RNA Variants

Reproducible RNA secondary-structure comparison workflow for **CBIO311** (`cbio311-rna-variant-capstone`), comparing a reference RNA sequence (`REF_RNA_demo`) against a single-nucleotide variant (`VAR_RNA_demo`) using **RNAfold** web server results.

## RNAfold Results Summary

| Sample | Job ID | MFE (kcal/mol) | Ensemble Energy (kcal/mol) | Ensemble Diversity | MFE Frequency (%) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `REF_RNA_demo` | `uYSX6Ik6IO` | -17.40 | -17.51 | 4.02 | 84.13 |
| `VAR_RNA_demo` | `kajuizL7me` | -12.40 | -12.51 | 3.29 | 83.93 |

- **$\Delta\text{MFE}$ (Variant $-$ Reference):** `+5.00 kcal/mol` (less negative MFE in the variant indicates reduced predicted thermodynamic stability relative to the reference).

## Repository Structure

- `data/demo_rna.fasta` — FASTA sequences for `REF_RNA_demo` and `VAR_RNA_demo`.
- `outputs/rnafold_summary.csv` — Tabular RNAfold metrics and dot-bracket summary.
- `src/analyze_rna.py` — FASTA parser, RNA base validator, variant comparator, and report generator.
- `tests/test_pipeline.py` — Automated `pytest` checks for QC, variant detection, and $\Delta\text{MFE}$.
- `run.sh` — Runs the analysis script and test suite.
- `requirements.txt` — Python test dependency (`pytest`).
- `.gitignore` — Excludes cache and virtual environment artifacts.

## Setup & Usage

```bash
pip install -r requirements.txt
bash run.sh
