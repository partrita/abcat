import csv
import io
from pathlib import Path

from abcat.schemas import BatchAnalysisResult, FullChainAnalysis

VALID_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")


def validate_sequence(seq: str) -> None:
    """Raise ValueError when a sequence contains non-standard amino acids."""
    upper = seq.upper()
    bad_positions: list[tuple[int, str]] = [
        (i, ch) for i, ch in enumerate(upper, start=1) if ch not in VALID_AMINO_ACIDS
    ]
    if bad_positions:
        invalid = sorted({ch for _, ch in bad_positions})
        preview = ", ".join(f"'{ch}' at pos {pos}" for pos, ch in bad_positions[:5])
        if len(bad_positions) > 5:
            preview += f" (+{len(bad_positions) - 5} more)"
        raise ValueError(
            f"Sequence contains invalid characters: {', '.join(invalid)} ({preview}). "
            "Hint: Remove non-standard characters and use only the 20 standard amino acids (ACDEFGHIKLMNPQRSTVWY)."
        )


def parse_input_text(content: str, default_id: str = "query") -> list[tuple[str, str]]:
    """Parse FASTA text or raw sequence lines into (id, sequence) tuples."""
    stripped = content.strip()
    if not stripped:
        return []
    if any(line.lstrip().startswith(">") for line in stripped.splitlines()):
        return parse_fasta(stripped)
    cleaned = clean_sequence(stripped)
    return [(default_id, cleaned)] if cleaned else []


def clean_sequence(seq: str) -> str:
    """Cleans an input amino acid sequence by removing whitespace, line breaks, tabs, non-alphabet characters, and FASTA header if present."""
    if not seq:
        return ""
    import re

    lines = seq.strip().splitlines()
    filtered_lines = []
    for line in lines:
        line_str = line.strip()
        if line_str.startswith(">"):
            continue
        filtered_lines.append(line_str)

    raw = "".join(filtered_lines)
    return "".join(re.findall(r"[A-Za-z]+", raw)).upper()


def parse_fasta(fasta_content: str) -> list[tuple[str, str]]:
    """Parses a FASTA string into a list of (header, sequence) tuples."""
    records = []
    current_header = None
    current_seq = []

    for line in fasta_content.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_header:
                records.append((current_header, clean_sequence("".join(current_seq))))
            current_header = line[1:].strip()
            current_seq = []
        else:
            current_seq.append(line)

    if current_header:
        records.append((current_header, clean_sequence("".join(current_seq))))

    return records


def read_fasta_file(filepath: str | Path) -> list[tuple[str, str]]:
    """Reads a FASTA file from disk and parses records."""
    path = Path(filepath)
    if not path.exists():
        raise FileNotFoundError(f"FASTA file not found: {filepath}")
    with open(path, "r", encoding="utf-8") as f:
        records = parse_fasta(f.read())
    if not records:
        raise ValueError(f"FASTA file is empty or has no valid records: {filepath}")
    return records


def export_json(result: FullChainAnalysis | BatchAnalysisResult) -> str:
    """Exports Pydantic result model to formatted JSON string."""
    return result.model_dump_json(indent=2)


def export_csv(result: FullChainAnalysis | BatchAnalysisResult) -> str:
    """Exports analysis results to CSV format."""
    output = io.StringIO()
    writer = csv.writer(output)

    headers = [
        "Sequence_ID",
        "Chain_Type",
        "Isotype",
        "Subclass",
        "IMGT_Allele",
        "Allotypes",
        "Isoallotypes",
        "CDR1_Seq",
        "CDR2_Seq",
        "CDR3_Seq",
        "V_Domain_Seq",
        "C_Region_Seq",
        "Status",
        "Warnings",
    ]
    writer.writerow(headers)

    analyses: list[FullChainAnalysis] = []
    if isinstance(result, BatchAnalysisResult):
        analyses = result.results
    else:
        analyses = [result]

    for item in analyses:
        seq_id = item.sequence_id
        chain_type = item.v_analysis.chain_type.value if item.v_analysis else "Unknown"
        isotype = item.c_analysis.isotype if item.c_analysis else "Unknown"
        subclass = item.c_analysis.subclass if item.c_analysis else "Unknown"
        imgt_allele_str = (
            item.c_analysis.imgt_allele
            if (item.c_analysis and item.c_analysis.imgt_allele)
            else "None"
        )

        present_isoallotypes = [
            a.allotype
            for a in (item.c_analysis.isoallotypes if item.c_analysis else [])
            if a.status == "present"
        ]

        allotype_str = (
            item.c_analysis.allotype_summary
            if (item.c_analysis and item.c_analysis.allotype_summary)
            else "None"
        )
        isoallotype_str = (
            ";".join(present_isoallotypes) if present_isoallotypes else "None"
        )

        cdr1 = (
            item.v_analysis.cdrs["CDR1"].sequence
            if (item.v_analysis and "CDR1" in item.v_analysis.cdrs)
            else ""
        )
        cdr2 = (
            item.v_analysis.cdrs["CDR2"].sequence
            if (item.v_analysis and "CDR2" in item.v_analysis.cdrs)
            else ""
        )
        cdr3 = (
            item.v_analysis.cdrs["CDR3"].sequence
            if (item.v_analysis and "CDR3" in item.v_analysis.cdrs)
            else ""
        )
        v_seq = item.v_analysis.v_domain_sequence if item.v_analysis else ""
        c_seq = item.c_analysis.c_region_sequence if item.c_analysis else ""

        row = [
            seq_id,
            chain_type,
            isotype,
            subclass,
            imgt_allele_str,
            allotype_str,
            isoallotype_str,
            cdr1,
            cdr2,
            cdr3,
            v_seq,
            c_seq,
            "OK" if item.success else "FAILED",
            ";".join(item.warnings),
        ]
        writer.writerow(row)

    return output.getvalue()
