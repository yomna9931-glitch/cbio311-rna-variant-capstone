import csv
from pathlib import Path


def parse_fasta(fasta_path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    current_id = None
    chunks: list[str] = []

    for raw_line in fasta_path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_id is not None:
                records[current_id] = "".join(chunks).upper()
            current_id = line[1:].split()[0]
            chunks = []
        else:
            chunks.append(line)

    if current_id is not None:
        records[current_id] = "".join(chunks).upper()
    return records


def validate_rna_sequences(records: dict[str, str]) -> None:
    valid_bases = set("AUGC")
    for seq_id, seq in records.items():
        if not seq:
            raise ValueError(f"Empty sequence for {seq_id}")
        invalid = set(seq) - valid_bases
        if invalid:
            raise ValueError(f"Invalid RNA bases in {seq_id}: {sorted(invalid)}")


def compare_variants(ref_seq: str, var_seq: str) -> dict[str, object]:
    max_len = max(len(ref_seq), len(var_seq))
    mismatches = []
    for i in range(max_len):
        r = ref_seq[i] if i < len(ref_seq) else "-"
        v = var_seq[i] if i < len(var_seq) else "-"
        if r != v:
            mismatches.append((i + 1, r, v))
    return {
        "ref_length": len(ref_seq),
        "var_length": len(var_seq),
        "mutation_count": len(mismatches),
        "mismatches": mismatches,
    }


def load_summary(csv_path: Path) -> list[dict[str, str]]:
    with csv_path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def main() -> None:
    base_dir = Path(__file__).resolve().parent.parent
    fasta_path = base_dir / "data" / "demo_rna.fasta"
    summary_path = base_dir / "outputs" / "rnafold_summary.csv"
    report_path = base_dir / "outputs" / "comparison_report.txt"

    records = parse_fasta(fasta_path)
    validate_rna_sequences(records)

    ref_id, var_id = "REF_RNA_demo", "VAR_RNA_demo"
    diff = compare_variants(records[ref_id], records[var_id])

    rows = {r["sample"]: r for r in load_summary(summary_path)}
    ref_mfe = float(rows[ref_id]["mfe_kcal_mol"])
    var_mfe = float(rows[var_id]["mfe_kcal_mol"])
    delta_mfe = round(var_mfe - ref_mfe, 2)

    lines = [
        "CBIO311 RNA Variant Stability Comparison",
        f"Reference ({ref_id}): length={diff['ref_length']}, MFE={ref_mfe} kcal/mol, job={rows[ref_id]['job_id']}",
        f"Variant   ({var_id}): length={diff['var_length']}, MFE={var_mfe} kcal/mol, job={rows[var_id]['job_id']}",
        f"Delta MFE (Variant - Reference): {delta_mfe:+.2f} kcal/mol",
        f"Detected mutations: {diff['mutation_count']} -> {diff['mismatches']}",
    ]
    report_text = "\n".join(lines) + "\n"
    report_path.write_text(report_text, encoding="utf-8")
    print(report_text)


if __name__ == "__main__":
    main()
