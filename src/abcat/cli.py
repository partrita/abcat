import sys
from pathlib import Path
from typing import Annotated

import typer
from rich.console import Console
from rich.progress import track
from rich.table import Table

from abcat import analyze_cdomain, analyze_chain, analyze_vdomain
from abcat.schemas import BatchAnalysisResult, FullChainAnalysis
from abcat.utils import (
    clean_sequence,
    export_csv,
    export_json,
    parse_input_text,
    read_fasta_file,
    validate_sequence,
)

app = typer.Typer(
    name="abcat",
    help="abcat: ANARCII V-domain CDR analyzer and Constant domain Allotype classifier",
    add_completion=True,
)
console = Console()
VALID_SCHEMES = {"imgt", "kabat", "martin", "chothia", "aho"}
VALID_FORMATS = {"json", "csv"}


def _validate_options(output_format: str, scheme: str) -> None:
    if output_format.lower() not in VALID_FORMATS:
        raise typer.BadParameter("must be one of: json, csv", param_hint="--format")
    if scheme.lower() not in VALID_SCHEMES:
        raise typer.BadParameter(
            "must be one of: imgt, kabat, martin, chothia, aho", param_hint="--scheme"
        )


def _validate_input_sequence(sequence: str, param_hint: str = "--sequence") -> str:
    cleaned = clean_sequence(sequence)
    if not cleaned:
        raise typer.BadParameter(
            "sequence is empty. Example: abcat analyze EVQLVES...",
            param_hint=param_hint,
        )
    try:
        validate_sequence(cleaned)
    except ValueError as exc:
        raise typer.BadParameter(
            f"{exc} Example: abcat analyze EVQLVES...",
            param_hint=param_hint,
        ) from exc
    return cleaned


def _resolve_records(
    target: str | None,
    sequence: str | None,
    input_file: Path | None,
    *,
    validate_all: bool = True,
) -> list[tuple[str, str]]:
    """Resolve records from flags, positional target, or piped stdin."""
    if sequence:
        return [("query", _validate_input_sequence(sequence, param_hint="--sequence"))]

    if input_file:
        try:
            records = read_fasta_file(input_file)
        except (FileNotFoundError, ValueError) as exc:
            raise typer.BadParameter(str(exc), param_hint="--input") from exc
        if validate_all:
            for seq_id, seq in records:
                try:
                    validate_sequence(seq)
                except ValueError as exc:
                    raise typer.BadParameter(
                        f"{seq_id}: {exc}", param_hint="--input"
                    ) from exc
        return records

    if target:
        path = Path(target)
        try:
            is_file = path.is_file()
        except OSError:
            is_file = False
        if is_file:
            try:
                records = read_fasta_file(path)
            except (FileNotFoundError, ValueError) as exc:
                raise typer.BadParameter(str(exc), param_hint="TARGET") from exc
            if validate_all:
                for seq_id, seq in records:
                    try:
                        validate_sequence(seq)
                    except ValueError as exc:
                        raise typer.BadParameter(
                            f"{seq_id}: {exc}", param_hint="TARGET"
                        ) from exc
            return records
        return [("query", _validate_input_sequence(target, param_hint="TARGET"))]

    if not sys.stdin.isatty():
        stdin_text = sys.stdin.read()
        records = parse_input_text(stdin_text)
        if not records:
            raise typer.BadParameter(
                "stdin is empty. Example: cat seq.fasta | abcat analyze"
            )
        if validate_all:
            for seq_id, seq in records:
                try:
                    validate_sequence(seq)
                except ValueError as exc:
                    raise typer.BadParameter(f"{seq_id}: {exc}") from exc
        return records

    raise typer.BadParameter(
        "provide a file path, sequence, --sequence, --input, or piped stdin. "
        "Example: abcat analyze EVQLVES..."
    )


def _failed_result(sequence_id: str, sequence: str, exc: Exception) -> FullChainAnalysis:
    return FullChainAnalysis(
        sequence_id=sequence_id,
        full_sequence=sequence,
        success=False,
        warnings=[str(exc)],
    )


@app.command("analyze")
def analyze_command(
    target: Annotated[
        str | None,
        typer.Argument(help="FASTA file path or amino acid sequence"),
    ] = None,
    sequence: Annotated[
        str | None,
        typer.Option("--sequence", "-s", help="Single amino acid sequence"),
    ] = None,
    input_file: Annotated[
        Path | None,
        typer.Option("--input", "-i", help="Path to input FASTA file"),
    ] = None,
    output: Annotated[
        Path | None,
        typer.Option("--output", "-o", help="Output file path"),
    ] = None,
    output_format: Annotated[
        str,
        typer.Option("--format", "-f", help="Output format: json or csv"),
    ] = "json",
    scheme: Annotated[
        str,
        typer.Option(
            "--scheme",
            help="Numbering scheme: imgt, kabat, martin, chothia, aho (default: imgt)",
        ),
    ] = "imgt",
    verbose: Annotated[bool, typer.Option("--verbose", help="Show detailed CDR and marker data")] = False,
    sequence_id: Annotated[str | None, typer.Option("--sequence-id", help="Show one result by sequence ID")] = None,
):
    """Analyzes antibody chain sequence(s) for V-domain CDRs and Constant region Allotypes."""
    _validate_options(output_format, scheme)
    records = _resolve_records(target, sequence, input_file, validate_all=True)

    results = []
    for seq_id, seq_str in records:
        try:
            results.append(analyze_chain(seq_str, sequence_id=seq_id, scheme=scheme))
        except Exception as exc:
            results.append(_failed_result(seq_id, seq_str, exc))

    batch_res = BatchAnalysisResult(
        total_sequences=len(results),
        successful_analyses=sum(r.success for r in results),
        results=results,
    )

    formatted_output = (
        export_json(batch_res)
        if output_format.lower() == "json"
        else export_csv(batch_res)
    )

    if sequence_id and not any(r.sequence_id == sequence_id for r in results):
        raise typer.BadParameter(f"sequence ID not found: {sequence_id}", param_hint="--sequence-id")

    if output:
        output.write_text(formatted_output, encoding="utf-8")
        console.print(f"[green]Saved analysis results to {output}[/green]")
    else:
        selected = [r for r in results if not sequence_id or r.sequence_id == sequence_id]
        _render_rich_table(selected, verbose=verbose)


@app.command("batch")
def batch_command(
    target: Annotated[
        str | None,
        typer.Argument(help="FASTA file path or amino acid sequence"),
    ] = None,
    input_file: Annotated[
        Path | None,
        typer.Option("--input", "-i", help="Path to input FASTA file"),
    ] = None,
    output: Annotated[
        Path,
        typer.Option("--output", "-o", help="Output file path"),
    ] = ...,
    output_format: Annotated[
        str,
        typer.Option("--format", "-f", help="Output format: csv or json"),
    ] = "csv",
    scheme: Annotated[
        str,
        typer.Option(
            "--scheme",
            help="Numbering scheme: imgt, kabat, martin, chothia, aho (default: imgt)",
        ),
    ] = "imgt",
):
    """Batch processes a FASTA file of antibody sequences."""
    _validate_options(output_format, scheme)
    records = _resolve_records(target, None, input_file, validate_all=False)

    results = []
    for seq_id, seq_str in track(records, description="Analyzing"):
        try:
            validate_sequence(seq_str)
            results.append(analyze_chain(seq_str, sequence_id=seq_id, scheme=scheme))
        except Exception as exc:
            results.append(_failed_result(seq_id, seq_str, exc))

    batch_res = BatchAnalysisResult(
        total_sequences=len(results),
        successful_analyses=sum(r.success for r in results),
        results=results,
    )

    formatted_output = (
        export_json(batch_res)
        if output_format.lower() == "json"
        else export_csv(batch_res)
    )
    output.write_text(formatted_output, encoding="utf-8")
    failed = len(results) - batch_res.successful_analyses
    console.print(f"[bold green]Completed:[/bold green] {batch_res.successful_analyses}")
    console.print(f"[bold red]Failed:[/bold red] {failed}")
    if failed:
        for result in results:
            if not result.success:
                console.print(f"- {result.sequence_id}: {result.warnings[0]}")
    console.print(f"Wrote {len(results)} records to [cyan]{output}[/cyan]")


@app.command("vdomain")
def vdomain_command(
    target: Annotated[
        str | None,
        typer.Argument(help="FASTA file path or amino acid sequence"),
    ] = None,
    sequence: Annotated[
        str | None,
        typer.Option("--sequence", "-s"),
    ] = None,
    input_file: Annotated[
        Path | None,
        typer.Option("--input", "-i"),
    ] = None,
    scheme: Annotated[
        str,
        typer.Option(
            "--scheme",
            help="Numbering scheme: imgt, kabat, martin, chothia, aho (default: imgt)",
        ),
    ] = "imgt",
):
    """Runs ANARCII V-domain numbering and CDR extraction only."""
    records = _resolve_records(target, sequence, input_file, validate_all=True)
    seq_str = records[0][1]

    res = analyze_vdomain(seq_str, scheme=scheme)
    console.print(f"[bold cyan]Chain Type:[/bold cyan] {res.chain_type.value}")
    console.print(f"[bold cyan]Scheme:[/bold cyan] {res.scheme.upper()}")
    console.print(
        f"[bold cyan]V-Domain Length:[/bold cyan] {len(res.v_domain_sequence)}"
    )

    for cdr_name, cdr in res.cdrs.items():
        console.print(
            f"  [yellow]{cdr_name}:[/yellow] {cdr.sequence} (Len: {cdr.length})"
        )


@app.command("cdomain")
def cdomain_command(
    target: Annotated[
        str | None,
        typer.Argument(help="FASTA file path or amino acid sequence"),
    ] = None,
    sequence: Annotated[
        str | None,
        typer.Option("--sequence", "-s", help="Constant region or full chain sequence"),
    ] = None,
    input_file: Annotated[
        Path | None,
        typer.Option("--input", "-i", help="Path to input FASTA file"),
    ] = None,
):
    """Runs Constant Region Isotype, Subclass, and Allotype analysis only."""
    records = _resolve_records(target, sequence, input_file, validate_all=True)
    res = analyze_cdomain(records[0][1])
    console.print(f"[bold green]Isotype:[/bold green] {res.isotype}")
    console.print(f"[bold green]Subclass:[/bold green] {res.subclass}")
    console.print(f"[bold green]Matched Gene:[/bold green] {res.matched_c_gene}")
    if res.imgt_allele:
        console.print(f"[bold green]IMGT Allele:[/bold green] {res.imgt_allele}")

    if res.allotype_summary != "None":
        console.print(
            f"[bold yellow]Allotype Summary:[/bold yellow] {res.allotype_summary}"
        )
    if res.allotypes:
        console.print("[bold yellow]Allotype Markers:[/bold yellow]")
        for a in res.allotypes:
            status_color = "green" if a.status == "present" else "dim"
            console.print(
                f"  [{status_color}]• {a.allotype}[/{status_color}] ({a.domain}): {a.status}"
            )


def _render_rich_table(results, verbose: bool = False):
    table = Table(title="Antibody Sequence Analysis Summary")
    table.add_column("Seq ID", style="cyan", no_wrap=True)
    table.add_column("Chain", style="magenta")
    table.add_column("Scheme", style="yellow")
    table.add_column("Isotype", style="green")
    table.add_column("Subclass", style="bold green")
    table.add_column("IMGT Allele", style="cyan")
    table.add_column("Status", style="green")
    if verbose:
        table.add_column("Allotypes", style="yellow")
        table.add_column("CDR1", style="blue")
        table.add_column("CDR2", style="blue")
        table.add_column("CDR3", style="bold blue")

    for r in results:
        chain = r.v_analysis.chain_type.value if r.v_analysis else "-"
        scheme_str = r.v_analysis.scheme.upper() if r.v_analysis else "IMGT"
        iso = r.c_analysis.isotype if r.c_analysis else "-"
        sub = r.c_analysis.subclass if r.c_analysis else "-"
        allele = (
            r.c_analysis.imgt_allele
            if (r.c_analysis and r.c_analysis.imgt_allele)
            else "-"
        )
        allos = (
            r.c_analysis.allotype_summary
            if (r.c_analysis and r.c_analysis.allotype_summary)
            else "None"
        )
        cdr1 = (
            r.v_analysis.cdrs["CDR1"].sequence
            if (r.v_analysis and "CDR1" in r.v_analysis.cdrs)
            else "-"
        )
        cdr2 = (
            r.v_analysis.cdrs["CDR2"].sequence
            if (r.v_analysis and "CDR2" in r.v_analysis.cdrs)
            else "-"
        )
        cdr3 = (
            r.v_analysis.cdrs["CDR3"].sequence
            if (r.v_analysis and "CDR3" in r.v_analysis.cdrs)
            else "-"
        )

        row = [
            r.sequence_id,
            chain,
            scheme_str,
            iso,
            sub,
            allele,
            "OK" if r.success else "FAILED",
        ]
        if verbose:
            row.extend([allos, cdr1, cdr2, cdr3])
        table.add_row(*row)

    console.print(table)


if __name__ == "__main__":
    app()
