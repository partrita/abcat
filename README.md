# abcat

![abcat demo](docs/demo.gif)

[English](https://github.com/partrita/abcat/blob/main/README.md) | [한국어](https://github.com/partrita/abcat/blob/main/README.ko.md)

[![PyPI](https://img.shields.io/pypi/v/abcat?label=PyPI)](https://pypi.org/project/abcat/)
[![Python 3.14+](https://img.shields.io/badge/python-3.14%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/downloads/)
[![CI](https://github.com/partrita/abcat/actions/workflows/ci.yml/badge.svg)](https://github.com/partrita/abcat/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/github/license/partrita/abcat.svg)](https://github.com/partrita/abcat/blob/main/LICENSE)

`abcat` is a Python CLI and library that analyzes antibody heavy and light chain amino acid sequences.
It numbers variable domains (VH, VL) with [ANARCII](https://github.com/oxpig/ANARCII) to extract CDR1–3 and FR1–4. It aligns constant domains (CH1–CH3, CL) to human C gene references to determine isotype, subclass, IMGT allele, and allotype/isoallotype.

Use `abcat analyze` for a full chain (V+C) sequence. Use `abcat vdomain` for a variable-domain-only sequence.

## Features

### Variable domain (VH / VL)

- ANARCII numbering: `imgt`, `kabat`, `chothia`, `martin`, `aho`
- Extraction of CDR1, CDR2, CDR3, and FR1–FR4 sequences and lengths
- Automatic heavy chain (VH) and light chain (Kappa/Lambda) classification with a confidence score
- Built-in consensus alignment fallback when ANARCII cannot load (lower accuracy)

### Constant domain (CH1–CH3 / CL)

- Detection of the constant region start and alignment to human C gene references
- Isotype: `IgG`, `IgA`, `IgM`, `IgE`, `IgD` / `Kappa`, `Lambda`
- Subclass: `IgG1`–`IgG4`, `IgA1`, `IgA2`, `IGKC`, `IGLC1`, `IGLC2`, `IGLC3`, `IGLC7`
- IMGT allele: major alleles of `IGHG1`–`IGHG4`, `IGKC`, and `IGHE` (see [supported alleles](#supported-imgt-alleles))
- Allotype/Isoallotype: `G1m`, `G2m`, `G3m`, `G4m`, and `Km` markers, including isoallotypes such as `nG1m1` and `nG3m5`

### CLI and Python API

- Single-sequence analysis and FASTA batch analysis
- Smart positional input (file path or raw sequence) and piped `stdin` support
- Backward-compatible `--sequence` and `--input` flags
- Sequence validation errors with exact character positions and fix hints
- Shell autocompletion (`--install-completion`, `--show-completion`)
- JSON, CSV, and console table output

## Installation

### From PyPI

```bash
uv pip install abcat
# or
pip install abcat
```

### Development setup from source

```bash
git clone https://github.com/partrita/abcat.git
cd abcat

# Install dependencies and development tools
uv sync --all-extras

# Run tests
uv run pytest

# Check the CLI
uv run abcat --help
```

`abcat` requires Python 3.14 or newer. `uv` prepares a Python 3.14 interpreter that matches `.python-version`.

## Usage

### 1. Analyze a full chain

```bash
SEQ="EVQLVESGGGLVQPGGSLRLSCAASGFTFSDHYMDWVRQAPGKGLEWVGRIRSKANSYAT
AYAASVKGRFTISRDDSKNTLYLQMNSLRAEDTAVYYCARFDAYWGQGTLVTVSSASTKG
PSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSL
SSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKVEPKSCDKTHTCPPCPAPELLGGPSVFL
FPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYNSTYRV
VSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSRDELTKNQ
VSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNV
FSCSVMHEALHNHYTQKSLSLSPGK"

abcat analyze "$SEQ"
# Or with explicit flags (kept for backward compatibility)
abcat analyze --sequence "$SEQ"
# Or from a file path or piped stdin
abcat analyze examples/full_antibodies.fasta
cat examples/full_antibodies.fasta | abcat analyze
```

`analyze` prints a summary table to the console. Add `--verbose` to show allotypes and CDR sequences.

```bash
abcat analyze "$SEQ" --verbose
```

If a sequence contains non-standard characters, `abcat` shows the exact 1-based position and a fix hint.

### Shell autocompletion

```bash
abcat --install-completion
# Or print the completion script
abcat --show-completion
```

### 2. Select a numbering scheme

```bash
abcat analyze --sequence "$SEQ" --scheme kabat
abcat vdomain --sequence "$SEQ" --scheme martin
```

Supported schemes are `imgt` (default), `kabat`, `chothia`, `martin`, and `aho`.

### 3. Analyze a variable domain only

```bash
abcat vdomain "$SEQ"
abcat vdomain examples/full_antibodies.fasta --scheme kabat
# Backward-compatible flags also work
abcat vdomain --input examples/full_antibodies.fasta --scheme kabat
```

File input uses the first record in the FASTA file.

### 4. Analyze a constant domain only

```bash
abcat cdomain "$SEQ"
cat examples/full_antibodies.fasta | abcat cdomain
```

### 5. Batch analysis from FASTA

```bash
abcat batch examples/full_antibodies.fasta --output results.csv --format csv
abcat batch --input examples/full_antibodies.fasta --output results.csv --format csv
abcat analyze examples/full_antibodies.fasta --output results.json --format json
```

`batch` analyzes all records and reports the number of successes and failures. A failed record stays in the result with `Status=FAILED` and a warning. The other records continue to run.

### 6. Python API

```python
from abcat import analyze_cdomain, analyze_chain, analyze_vdomain

seq = "<AMINO_ACID_SEQUENCE>"  # Full chain sequence from the example above

result = analyze_chain(seq, sequence_id="my_antibody", scheme="martin")
print(result.v_analysis.chain_type.value)  # Heavy / Kappa / Lambda
print(result.v_analysis.cdrs["CDR1"].sequence)
print(result.c_analysis.subclass, result.c_analysis.imgt_allele)
print(result.c_analysis.allotype_summary)

v = analyze_vdomain(seq, scheme="kabat")
c = analyze_cdomain(seq)
```

`analyze_chain` returns a `FullChainAnalysis`. `analyze_vdomain` and `analyze_cdomain` return the result model for each domain.

## Output

The default `analyze` table shows Seq ID, Chain, Scheme, Isotype, Subclass, IMGT Allele, and Status. `--verbose` adds Allotypes and CDR1–3 columns.

```bash
abcat analyze examples/full_antibodies.fasta
```

```text
                       Antibody Sequence Analysis Summary                       
┏━━━━━━━━━━━━━━━━━━━━━┳━━━━━━━┳━━━━━━━━┳━━━━━━━━━┳━━━━━━━━━━┳━━━━━━━━━┳━━━━━━━━┓
┃                     ┃       ┃        ┃         ┃          ┃ IMGT    ┃        ┃
┃ Seq ID              ┃ Chain ┃ Scheme ┃ Isotype ┃ Subclass ┃ Allele  ┃ Status ┃
┡━━━━━━━━━━━━━━━━━━━━━╇━━━━━━━╇━━━━━━━━╇━━━━━━━━━╇━━━━━━━━━━╇━━━━━━━━━╇━━━━━━━━┩
│ trastuzumab_heavy   │ Heavy │ IMGT   │ IgG     │ IgG1     │ IGHG1*… │ OK     │
│                     │       │        │         │          │ IGHG1*… │        │
│ trastuzumab_light   │ Kappa │ IMGT   │ Kappa   │ IGKC     │ IGKC*0… │ OK     │
│                     │       │        │         │          │ IGKC*04 │        │
│ pembrolizumab_heavy │ Heavy │ IMGT   │ IgG     │ IgG4     │ IGHG4*… │ OK     │
│ IGG1_human(P0DOX5)  │ Heavy │ IMGT   │ IgG     │ IgG1     │ IGHG1*… │ OK     │
│                     │       │        │         │          │ IGHG1*… │        │
└─────────────────────┴───────┴────────┴─────────┴──────────┴─────────┴────────┘
```

With `--output`, `--format json` writes the full result, including numbering, CDRs, and allotypes. `--format csv` writes the summary columns. Alleles that share the same key residues can appear together, for example `IGHG1*01, IGHG1*02`.

## How it works

```text
[Input Amino Acid Sequence (Full Chain or V+C)]
                     │
                     ▼
       ┌──────────────────────────┐
       │     ANARCII Numbering    │
       └─────────────┬────────────┘
                     │
         ┌───────────┴───────────┐
         ▼                       ▼
┌──────────────────┐    ┌───────────────────────────────────┐
│ V-Domain Engine  │    │      Constant Domain Engine       │
│                  │    │                                   │
│ - VH / VL Check  │    │ - Constant Region Extraction      │
│ - Numbering      │    │ - C-Gene Profile Alignment        │
│ - CDR1/2/3 Bounds│    │ - Isotype & Subclass Matching     │
│ - FR1/2/3/4      │    │ - IMGT Allele Classification      │
│                  │    │ - Allotype/Isoallotype Fingerprint│
└────────┬─────────┘    └─────────────────┬─────────────────┘
         │                                │
         └────────────────┬───────────────┘
                          ▼
            ┌──────────────────────────┐
            │ Unified Result (JSON/CSV)│
            └──────────────────────────┘
```

## Supported IMGT alleles

The tables below list every allele in `data/imgt_alleles.json`. Alleles that share the same key residues can be reported together.

### IGHG1 (IgG1)

| IMGT Allele | Subclass | Allotype Association | Key EU Positions and Residues                        |
| :---------- | :------- | :------------------- | :--------------------------------------------------- |
| `IGHG1*01`  | IgG1     | G1m17,1              | 214K, 309L, 356D, 358L, 384N                         |
| `IGHG1*02`  | IgG1     | G1m17,1              | 214K, 309L, 356D, 358L, 384N (silent variant of `*01`) |
| `IGHG1*03`  | IgG1     | G1m3, nG1m1          | 199I, 214R, 309L, 356E, 358M, 384N                   |
| `IGHG1*04`  | IgG1     | G1m17,1,27           | 214K, 309L, 356D, 358L, 384N, 422I                   |
| `IGHG1*05`  | IgG1     | G1m17,1,28           | 214K, 309L, 356D, 358L, 384N, 435R, 436Y             |
| `IGHG1*07`  | IgG1     | G1m17,1,2            | 214K, 309L, 356D, 358L, 384N, 431G                   |
| `IGHG1*08`  | IgG1     | G1m3,1               | 199I, 214R, 309L, 356D, 358L, 384N                   |
| `IGHG1*11`  | IgG1     | G1m17,1 (309V)       | 214K, 309V, 356D, 358L, 384N                         |
| `IGHG1*13`  | IgG1     | G1m17,1 (296F)       | 214K, 296F, 309L, 356D, 358L, 384N                   |

### IGHG2–4, IGKC, and IGHE

| Subclass | IMGT Allele       | Allotype / Marker | Key Residues (EU numbering)  |
| :------- | :---------------- | :---------------- | :--------------------------- |
| **IgG2** | `IGHG2*01`        | G2m.. (G2m-)      | 192S, 193L, 282V, 309V       |
|          | `IGHG2*02`        | G2m23             | 282M                         |
|          | `IGHG2*04`        | G2m(ny)           | 192N, 193F, 282V             |
|          | `IGHG2*06`        | —                 | 282V                         |
| **IgG3** | `IGHG3*01`        | G3m5,26           | 291P, 384S, 435R, 436F       |
|          | `IGHG3*04`        | G3m21             | 291L, 384S, 435H, 436Y       |
|          | `IGHG3*11`        | G3m5,13,14        | 397V, 419Q, 435R, 436F       |
|          | `IGHG3*12`        | G3m15,16          | 292W, 378M, 384N, 435H, 436Y |
|          | `IGHG3*13`        | G3m6,24           | 384S, 419E, 435H, 436Y       |
|          | `IGHG3*14`        | G3m10,27,28       | 384S, 422I, 435R, 436Y       |
|          | `IGHG3*17`        | G3m11             | 384S, 435H, 436Y             |
|          | `IGHG3*18`        | nG3m11            | 384N, 435H, 436Y             |
|          | `IGHG3*19`        | G3m16,5           | 292W, 384S, 435R, 436F       |
| **IgG4** | `IGHG4*01`        | nG4m(a)           | 309L                         |
|          | `IGHG4*02`        | nG4m(b)           | 309V                         |
|          | `IGHG4*03`        | —                 | 309L, 409K                   |
|          | `IGHG4*04`        | —                 | 309L, 445P                   |
| **IGKC** | `IGKC*01` / `*04` | Km3               | 153A, 191V                   |
|          | `IGKC*02`         | Km1,2             | 153A, 191L                   |
|          | `IGKC*03`         | Km1               | 153V, 191L                   |
| **IgE**  | `IGHE*01`         | —                 | 141C, 246W                   |
|          | `IGHE*02`         | —                 | 141W, 247W                   |
|          | `IGHE*03`         | —                 | 141C, 247L                   |
|          | `IGHE*04`         | —                 | 141W, 247W                   |

## Key allotype fingerprints

| Subclass / Chain | Marker / Allotype         | IMGT / EU Position              | Key Polymorphisms                                   |
| :--------------- | :------------------------ | :------------------------------ | :-------------------------------------------------- |
| IgG1 (CH1)       | `G1m17` vs `G1m3`         | CH1 IMGT 103, 120 (EU 199, 214) | K214 = G1m17, I199/R214 = G1m3, R214 = nG1m17       |
| IgG1 (CH3)       | `G1m1` vs `nG1m1`         | CH3 IMGT 12, 14 (EU 356, 358)   | D356/L358 = G1m1, E356/M358 = nG1m1                 |
| IgG1 (CH3)       | `G1m2`                    | CH3 IMGT 110 (EU 431)           | G431 = G1m2                                         |
| IgG1 (CH3)       | `G1m27`                   | CH3 IMGT 101 (EU 422)           | I422 = G1m27                                        |
| IgG1 (CH3)       | `G1m28`                   | CH3 IMGT 115, 116 (EU 435, 436) | R435/Y436 = G1m28                                   |
| IgG2 (CH2)       | `G2m23` vs `G2m..`        | CH2 EU 282                      | M282 = G2m23, V282 = G2m..                          |
| IgG3 (CH3)       | `G3m5` vs `nG3m5`         | CH3 EU 435, 436                 | R435/F436 = G3m5, H435/Y436 = nG3m5                 |
| IgG3 (CH3)       | `G3m26`                   | CH3 EU 436                      | R436 = G3m26                                        |
| IgG4 (CH2)       | `nG4m(a)` vs `nG4m(b)`    | CH2 EU 309                      | L309 = nG4m(a), V309 = nG4m(b)                      |
| IgE (CH1, CH2)   | `IGHE*01`–`IGHE*04`       | EU 141, 246/247                 | C141/W246 (*01), W141/W247 (*02), C141/L247 (*03), W141/W247 (*04) |
| Kappa (CL)       | `Km1` vs `Km1,2` vs `Km3` | CL IMGT 45, 83 (EU 153, 191)    | V153/L191 = Km1, A153/L191 = Km1,2, A153/V191 = Km3 |

> **Note on Fc engineering:** When positions 356 and 358 in CH3 differ from the natural G1m1 form (`D356/L358`), for example with `E356/M358`, the G1m1 epitope is absent. The analyzer identifies only `G1m17` and classifies the region as the `nG1m1` isoallotype.

## Limitations

- Input must be amino acid sequences. Nucleotide sequences are not supported.
- The constant-domain allele and allotype reference data cover human heavy and light chains.
- `analyze` expects a full chain (V+C) sequence. Use `vdomain` to analyze a variable domain only.
- Allele calls use key EU-numbered residues. Alleles with the same combination are not separated and can appear together.

## Publishing

When you push a `v*` tag or publish a GitHub Release, `.github/workflows/publish.yml` builds the sdist and wheel with `uv build` and publishes them to PyPI with Trusted Publishing (OIDC).

## Related projects

- [`antibody-mcp`](https://github.com/partrita/antibody-mcp) — MCP server for antibody and biologics research that uses `abcat` as the numbering engine behind `annotate_antibody` (PubMed, ClinicalTrials.gov, RCSB PDB, and antibody numbering).

## License

[MIT](https://github.com/partrita/abcat/blob/main/LICENSE)

## References

- GM Allotypes Reference:
  Currently testable (serologically) GM allotypes and amino acid substitutions.
  *J Immunol.* 2025 Dec 1;214(12):3181–3187. doi: [10.1093/jimmun/vkaf190](https://doi.org/10.1093/jimmun/vkaf190).
- Allelic Diversity & Isoallotypes Reference:
  Warrender AK, Kelton W. Beyond Allotypes: The Influence of Allelic Diversity in Antibody Constant Domains. *Front Immunol.* 2020 Aug 18;11:2016. doi: [10.3389/fimmu.2020.02016](https://doi.org/10.3389/fimmu.2020.02016). PMID: 32973808; PMCID: PMC7461860.
- Lefranc MP, Lefranc G. Using IMGT unique numbering for IG allotypes and Fc-engineered variants of effector properties and half-life of therapeutic antibodies. Immunol Rev. 2024 Nov;328(1):473-506. doi: 10.1111/imr.13399. Epub 2024 Oct 4. PMID: 39367563; PMCID: PMC11659927.
