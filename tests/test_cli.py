import re

from typer.testing import CliRunner

from abcat.cli import app

runner = CliRunner()
ANSI_RE = re.compile(r"\x1b\[[0-9;]*[A-Za-z]")


def _plain(text: str) -> str:
    return " ".join(ANSI_RE.sub("", text).replace("│", " ").split())

TRASTUZUMAB_VH = (
    "EVQLVESGGGLVQPGGSLRLSCAASGFTFTDYTMDWVRQAPGKGLEWVADVNPNSGGSIYNQRFKGRFTLS"
    "VDRSKNTLYLQMNSLRAEDTAVYYCARNLGPSFYFDYWGQGTLVTVSS"
)


def test_cli_analyze():
    result = runner.invoke(app, ["analyze", "--sequence", TRASTUZUMAB_VH])
    assert result.exit_code == 0
    assert "Heavy" in result.stdout or "Seq ID" in result.stdout


def test_cli_rejects_invalid_sequence():
    result = runner.invoke(app, ["analyze", "--sequence", "EVQLX*"])
    assert result.exit_code != 0
    normalized = _plain(result.stderr)
    assert "invalid characters" in normalized
    assert "'X' at pos 5" in normalized
    assert "Hint:" in normalized


def test_cli_analyze_positional_sequence():
    result = runner.invoke(app, ["analyze", TRASTUZUMAB_VH])
    assert result.exit_code == 0
    assert "Heavy" in result.stdout or "Seq ID" in result.stdout


def test_cli_analyze_positional_fasta():
    from pathlib import Path

    fasta_path = Path(__file__).parent.parent / "examples" / "full_antibodies.fasta"
    result = runner.invoke(app, ["analyze", str(fasta_path)])
    assert result.exit_code == 0
    assert "trastuzumab_heavy" in result.stdout


def test_cli_analyze_stdin_raw():
    result = runner.invoke(app, ["analyze"], input=TRASTUZUMAB_VH + "\n")
    assert result.exit_code == 0
    assert "Heavy" in result.stdout or "Seq ID" in result.stdout


def test_cli_analyze_stdin_fasta():
    fasta_text = f">my_vh\n{TRASTUZUMAB_VH}\n"
    result = runner.invoke(app, ["analyze"], input=fasta_text)
    assert result.exit_code == 0
    assert "my_vh" in result.stdout


def test_cli_completion_enabled():
    result = runner.invoke(app, ["--help"])
    assert result.exit_code == 0
    assert "--install-completion" in _plain(result.stdout)


def test_cli_rejects_invalid_format():
    result = runner.invoke(app, ["analyze", "--sequence", TRASTUZUMAB_VH, "--format", "xml"])
    assert result.exit_code != 0
    assert "json, csv" in result.stderr


def test_cli_vdomain():
    result = runner.invoke(app, ["vdomain", "--sequence", TRASTUZUMAB_VH])
    assert result.exit_code == 0
    assert "Chain Type" in result.stdout


def test_cli_cdomain():
    result = runner.invoke(
        app,
        [
            "cdomain",
            "--sequence",
            "ASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKVEPKSCDK",
        ],
    )
    assert result.exit_code == 0
    assert "Isotype" in result.stdout


def test_export_csv():
    from abcat import analyze_chain
    from abcat.utils import export_csv

    res = analyze_chain(TRASTUZUMAB_VH, sequence_id="test1")
    csv_out = export_csv(res)
    assert "Sequence_ID,Chain_Type,Isotype" in csv_out
    assert "test1,Heavy" in csv_out


def test_cli_analyze_fasta(tmp_path):
    import json
    from pathlib import Path

    fasta_path = Path(__file__).parent.parent / "examples" / "full_antibodies.fasta"
    out_file = tmp_path / "result.json"
    result = runner.invoke(
        app,
        [
            "analyze",
            "--input",
            str(fasta_path),
            "--output",
            str(out_file),
            "--format",
            "json",
        ],
    )
    assert result.exit_code == 0
    assert out_file.exists()

    data = json.loads(out_file.read_text(encoding="utf-8"))
    results_map = {r["sequence_id"]: r for r in data["results"]}
    assert "IGG1_human(P0DOX5)" in results_map

    igg1_res = results_map["IGG1_human(P0DOX5)"]["c_analysis"]
    assert igg1_res["isotype"] == "IgG"
    assert igg1_res["subclass"] == "IgG1"
    assert igg1_res["allotype_summary"] == "G1m17,1"
    assert "IGHG1*01" in igg1_res["imgt_allele"]
