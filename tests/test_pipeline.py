from pathlib import Path
from src.analyze_rna import compare_variants, load_summary, parse_fasta, validate_rna_sequences


def test_fasta_qc_and_single_mutation():
    base_dir = Path(__file__).resolve().parent.parent
    records = parse_fasta(base_dir / "data" / "demo_rna.fasta")
    validate_rna_sequences(records)

    diff = compare_variants(records["REF_RNA_demo"], records["VAR_RNA_demo"])
    assert diff["mutation_count"] == 1
    assert diff["mismatches"] == [(25, "G", "A")]


def test_summary_mfe_delta():
    base_dir = Path(__file__).resolve().parent.parent
    rows = {r["sample"]: r for r in load_summary(base_dir / "outputs" / "rnafold_summary.csv")}
    delta = round(float(rows["VAR_RNA_demo"]["mfe_kcal_mol"]) - float(rows["REF_RNA_demo"]["mfe_kcal_mol"]), 2)
    assert delta == 5.0
