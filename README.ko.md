# abcat

![abcat demo](docs/demo.gif)

[English](https://github.com/partrita/abcat/blob/main/README.md) | [한국어](https://github.com/partrita/abcat/blob/main/README.ko.md)

[![PyPI](https://img.shields.io/pypi/v/abcat?label=PyPI)](https://pypi.org/project/abcat/)
[![Python 3.14+](https://img.shields.io/badge/python-3.14%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/downloads/)
[![CI](https://github.com/partrita/abcat/actions/workflows/ci.yml/badge.svg)](https://github.com/partrita/abcat/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/github/license/partrita/abcat.svg)](https://github.com/partrita/abcat/blob/main/LICENSE)

`abcat`은 항체 중쇄와 경쇄의 아미노산 서열을 분석하는 Python CLI/라이브러리입니다.
가변영역(VH, VL)은 [ANARCII](https://github.com/oxpig/ANARCII)로 넘버링해 CDR1–3과 FR1–4를 추출하고, 불변영역(CH1–CH3, CL)은 인간 C 유전자 참조서열과 정렬해 isotype, subclass, IMGT allele, allotype/isoallotype을 판정합니다.

전체 사슬(V+C) 서열은 `abcat analyze`로 한 번에 분석하고, 가변영역만 있는 서열은 `abcat vdomain`으로 분석합니다.

## 주요 기능

### 가변영역 (VH / VL)

- ANARCII 기반 넘버링: `imgt`, `kabat`, `chothia`, `martin`, `aho`
- CDR1·CDR2·CDR3와 FR1–FR4의 서열과 길이 추출
- 중쇄(VH)와 경쇄(Kappa/Lambda) 자동 분류, confidence score 제공
- ANARCII를 불러오지 못하는 환경에서는 내장 consensus 정렬로 폴백(정확도는 낮을 수 있음)

### 불변영역 (CH1–CH3 / CL)

- 불변영역 시작 위치 인식과 인간 C 유전자 참조서열 정렬
- Isotype: `IgG`, `IgA`, `IgM`, `IgE`, `IgD` / `Kappa`, `Lambda`
- Subclass: `IgG1`–`IgG4`, `IgA1`, `IgA2`, `IGKC`, `IGLC1`, `IGLC2`, `IGLC3`, `IGLC7`
- IMGT allele: `IGHG1`–`IGHG4`, `IGKC`, `IGHE`의 주요 allele ([지원 allele](#지원-imgt-allele))
- Allotype/Isoallotype: `G1m`, `G2m`, `G3m`, `G4m`, `Km` 계열 마커와 `nG1m1`, `nG3m5` 같은 isoallotype

### CLI와 Python API

- 단일 서열 분석과 FASTA 배치 분석
- JSON, CSV, 콘솔 테이블 출력

## 설치

### PyPI

```bash
uv pip install abcat
# 또는
pip install abcat
```

### 소스에서 개발 환경 구성

```bash
git clone https://github.com/partrita/abcat.git
cd abcat

# 의존성과 개발 도구 설치
uv sync --all-extras

# 테스트
uv run pytest

# CLI 확인
uv run abcat --help
```

`abcat`은 Python 3.14 이상이 필요합니다. `uv`는 `.python-version`에 맞춰 3.14 인터프리터를 자동으로 준비합니다.

## 사용법

### 1. 전체 사슬 분석

```bash
SEQ="EVQLVESGGGLVQPGGSLRLSCAASGFTFSDHYMDWVRQAPGKGLEWVGRIRSKANSYAT
AYAASVKGRFTISRDDSKNTLYLQMNSLRAEDTAVYYCARFDAYWGQGTLVTVSSASTKG
PSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSL
SSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKVEPKSCDKTHTCPPCPAPELLGGPSVFL
FPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYNSTYRV
VSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSRDELTKNQ
VSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNV
FSCSVMHEALHNHYTQKSLSLSPGK"

abcat analyze --sequence "$SEQ"
```

`analyze`는 콘솔에 요약 표를 출력합니다. `--verbose`를 붙이면 allotype과 CDR 서열까지 표시합니다.

```bash
abcat analyze --sequence "$SEQ" --verbose
```

### 2. 넘버링 체계 지정

```bash
abcat analyze --sequence "$SEQ" --scheme kabat
abcat vdomain --sequence "$SEQ" --scheme martin
```

지원 체계는 `imgt`(기본), `kabat`, `chothia`, `martin`, `aho`입니다.

### 3. 가변영역만 분석

```bash
abcat vdomain --sequence "$SEQ"
abcat vdomain --input examples/full_antibodies.fasta --scheme kabat
```

`--input`은 FASTA 파일의 첫 레코드를 사용합니다.

### 4. 불변영역만 분석

```bash
abcat cdomain --sequence "$SEQ"
```

### 5. FASTA 배치 분석

```bash
abcat batch --input examples/full_antibodies.fasta --output results.csv --format csv
abcat analyze --input examples/full_antibodies.fasta --output results.json --format json
```

`batch`는 모든 레코드를 분석하고 성공·실패 수를 요약합니다. 실패한 레코드는 `Status=FAILED`와 경고 메시지로 결과에 남으며, 나머지 레코드 분석은 계속됩니다.

### 6. Python API

```python
from abcat import analyze_cdomain, analyze_chain, analyze_vdomain

seq = "<AMINO_ACID_SEQUENCE>"  # 위 예시의 전체 사슬 서열

result = analyze_chain(seq, sequence_id="my_antibody", scheme="martin")
print(result.v_analysis.chain_type.value)  # Heavy / Kappa / Lambda
print(result.v_analysis.cdrs["CDR1"].sequence)
print(result.c_analysis.subclass, result.c_analysis.imgt_allele)
print(result.c_analysis.allotype_summary)

v = analyze_vdomain(seq, scheme="kabat")
c = analyze_cdomain(seq)
```

`analyze_chain`은 `FullChainAnalysis`를, `analyze_vdomain`과 `analyze_cdomain`은 각 영역의 결과 모델을 반환합니다.

## 출력

`analyze`의 기본 콘솔 표에는 Seq ID, Chain, Scheme, Isotype, Subclass, IMGT Allele, Status가 표시됩니다. `--verbose`는 Allotypes와 CDR1–3 열을 추가합니다.

`--output`으로 저장할 때 `--format json`은 넘버링·CDR·allotype을 포함한 전체 결과를, `--format csv`는 요약 열을 기록합니다. 같은 핵심 잔기 조합을 공유하는 allele은 `IGHG1*01, IGHG1*02`처럼 함께 표시될 수 있습니다.

## 동작 방식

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

## 지원 IMGT allele

아래 표는 `data/imgt_alleles.json`에 등록된 allele 전체입니다. 같은 핵심 잔기 조합을 공유하는 allele은 함께 보고될 수 있습니다.

### IGHG1 (IgG1)

| IMGT Allele | Subclass | 연관 Allotype        | 주요 EU 위치와 잔기                                  |
| :---------- | :------- | :------------------- | :--------------------------------------------------- |
| `IGHG1*01`  | IgG1     | G1m17,1              | 214K, 309L, 356D, 358L, 384N                         |
| `IGHG1*02`  | IgG1     | G1m17,1              | 214K, 309L, 356D, 358L, 384N (`*01`의 silent 변이)   |
| `IGHG1*03`  | IgG1     | G1m3, nG1m1          | 199I, 214R, 309L, 356E, 358M, 384N                   |
| `IGHG1*04`  | IgG1     | G1m17,1,27           | 214K, 309L, 356D, 358L, 384N, 422I                   |
| `IGHG1*05`  | IgG1     | G1m17,1,28           | 214K, 309L, 356D, 358L, 384N, 435R, 436Y             |
| `IGHG1*07`  | IgG1     | G1m17,1,2            | 214K, 309L, 356D, 358L, 384N, 431G                   |
| `IGHG1*08`  | IgG1     | G1m3,1               | 199I, 214R, 309L, 356D, 358L, 384N                   |
| `IGHG1*11`  | IgG1     | G1m17,1 (309V)       | 214K, 309V, 356D, 358L, 384N                         |
| `IGHG1*13`  | IgG1     | G1m17,1 (296F)       | 214K, 296F, 309L, 356D, 358L, 384N                   |

### IGHG2–4, IGKC, IGHE

| Subclass | IMGT Allele       | Allotype / Marker | 주요 잔기 (EU numbering)     |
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

## 주요 allotype fingerprint

| Subclass / Chain | Marker / Allotype         | IMGT / EU 위치                  | 주요 다형성 위치                                     |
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

> **Fc 엔지니어링 참고:** CH3의 356·358 위치가 자연형 G1m1(`D356/L358`)과 다르면(`E356/M358`) G1m1 에피토프가 없어 `G1m17`만 검출되고, 해당 구간은 `nG1m1` isoallotype으로 분류됩니다.

## 제한 사항

- 아미노산 서열만 입력할 수 있습니다. 뉴클레오타이드 서열은 지원하지 않습니다.
- 불변영역 allele·allotype 참조 데이터는 인간 중쇄·경쇄를 대상으로 합니다.
- `analyze`는 전체 사슬(V+C) 서열을 전제로 합니다. 가변영역만 분석하려면 `vdomain`을 사용하세요.
- allele 판정은 EU 넘버링의 핵심 잔기 조합을 사용하므로, 조합이 같은 allele은 하나로 구분되지 않고 함께 표시됩니다.

## 배포

`v*` 태그를 푸시하거나 GitHub Release를 게시하면 `.github/workflows/publish.yml`이 `uv build`로 sdist·wheel을 만들고 PyPI Trusted Publishing(OIDC)으로 배포합니다.

## 관련 프로젝트

- [`antibody-mcp`](https://github.com/partrita/antibody-mcp) — PubMed, ClinicalTrials.gov, RCSB PDB 검색과 함께 `abcat`을 `annotate_antibody` 넘버링 엔진으로 사용하는 항체 연구용 MCP 서버입니다.

## License

[MIT](https://github.com/partrita/abcat/blob/main/LICENSE)

## References

- GM Allotypes Reference:
  Currently testable (serologically) GM allotypes and amino acid substitutions.
  *J Immunol.* 2025 Dec 1;214(12):3181–3187. doi: [10.1093/jimmun/vkaf190](https://doi.org/10.1093/jimmun/vkaf190).
- Allelic Diversity & Isoallotypes Reference:
  Warrender AK, Kelton W. Beyond Allotypes: The Influence of Allelic Diversity in Antibody Constant Domains. *Front Immunol.* 2020 Aug 18;11:2016. doi: [10.3389/fimmu.2020.02016](https://doi.org/10.3389/fimmu.2020.02016). PMID: 32973808; PMCID: PMC7461860.
- Lefranc MP, Lefranc G. Using IMGT unique numbering for IG allotypes and Fc-engineered variants of effector properties and half-life of therapeutic antibodies. Immunol Rev. 2024 Nov;328(1):473-506. doi: 10.1111/imr.13399. Epub 2024 Oct 4. PMID: 39367563; PMCID: PMC11659927.
