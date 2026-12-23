# Project Instructions (for AI Agents)

## Language Rule — Always Use ASD-STE100
- Always write all agent-facing text in ASD-STE100 Simplified Technical English.
- Use short sentences. Use approved words. Avoid ambiguity.
- Do not use idioms. Do not use long nouns. Do not use passive voice unless needed.
- Apply this rule to: comments, commit messages, pull request descriptions, documentation, and chat replies.

## Documentation Rules
- `README.md` is the default English README.
- `README.ko.md` is the secondary Korean README.
- Keep `![abcat demo](docs/demo.gif)` directly under the `# abcat` title in both README files.
- Keep language switcher links pointing to `README.md` and `README.ko.md`.

## CLI and UX Conventions
- The CLI uses Typer with shell completion enabled (`add_completion=True`).
- Commands (`analyze`, `batch`, `vdomain`, `cdomain`) accept a positional `TARGET` (file path or raw sequence), `--sequence`/`-s`, `--input`/`-i`, or piped `stdin`.
- Keep `--sequence` and `--input` optional for backward compatibility.
- Use `parse_input_text` in `src/abcat/utils.py` to auto-detect FASTA headers vs raw sequence lines.
- Check `Path.is_file()` inside `try ... except OSError` before treating a positional argument as a raw sequence.
- `validate_sequence` reports 1-based invalid character positions and a short fix hint.

## Development Commands
- Run tests: `uv run pytest`
- Run linter: `uv run ruff check`
- Run CLI: `uv run abcat --help`
