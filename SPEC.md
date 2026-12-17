# SPEC — 목표 · 데이터 · 규칙 · 검증 기준

작성 2026-12-06. **사후 정리 문서.** 파이프라인을 완주한 뒤, 실제로 적용한 기준값과 규칙을
`config/config.yaml`·Snakefile·README 에서 모아 한 곳에 적은 것. 실행 전에 미리 써 둔 문서가
아닙니다. 판단의 근거는 [`DECISIONS.md`](DECISIONS.md) 참고.

## 1. 목표

- G1. FASTQ 에서 주석된 VCF 까지 germline 변이검출 파이프라인을 **한 번의 명령으로 완주**(Snakemake rule 22개).
- G2. 결과를 **공개 정답 세트(GIAB v4.2.1)와 자동 대조**해 precision·recall 을 내고, 틀린 건의 원인을 짚습니다.
- G3. 약물유전체(PGx) 핵심 자리의 genotype 을 정답과 대조하고, **변이가 없다는 것도 결과로** 보고(depth 가 충분할 때만).
- 학습·연습 목적. 임상 보고용 파이프라인이 아니며 star allele 확정(PharmCAT 등)은 범위 밖.

## 2. 데이터

| 항목 | 값 |
|---|---|
| 샘플 | GIAB HG001(NA12878) — 정답 변이 세트가 공개된 벤치마크 샘플 |
| 원본 | GIAB Illumina HiSeq 300x WGS 정렬 BAM. **인덱스로 패널 영역만 원격 슬라이싱** |
| 다운샘플 | `samtools view -s 42.2` — seed 42, read pair 20%(약 60x) |
| 레퍼런스 | GRCh38 중 **chr10 한 개** |
| 패널 | PTEN · RET · BMPR1A(유전성 암) + CYP2C19 · CYP2C9(PGx), 각 ±2 kb, 총 504 kb |
| 정답 | GIAB v4.2.1 benchmark VCF + 고신뢰 영역 BED |
| 주석 | SnpEff(MANE Select) + ClinVar |
| 저장소 포함 여부 | 원본·레퍼런스·BAM 미포함. `docs/example_output/` 의 작은 결과물만 커밋 |

## 3. 기준값

| 항목 | 값 | 비고 |
|---|---|---|
| padding | 유전자 양옆 2 kb | 프로모터 변이 포함 목적(CYP2C19 `*17` c.-806C>T) |
| threads | 8 | |
| 변이검출 | GATK HaplotypeCaller | 샘플 1개 |
| 필터 | GATK Best Practices hard filter (`MQ < 40` 등) | 샘플 1개·작은 영역에서는 VQSR 학습 불가 |
| ref 판정 최소 depth | `report.min_depth_for_ref_call` | 이 값 미만이면 "정상"이라고 말하지 않음 |
| 도구 버전 | `workflow/envs/environment.lock.yaml` 에 고정 | |

## 4. 규칙

- **R1 평가 데이터에 맞춰 필터를 고치지 않습니다.** 놓친 변이 5개에 맞춰 `MQ < 40` 을 손대면 정확도 수치의 의미가 없어집니다. 기준은 그대로 두고 **왜 탈락했는지**를 기록.
- **R2 "변이 없음"도 결과로 보고.** 단 VCF 에 없는 자리는 BAM 에서 depth 를 직접 확인하고, 충분할 때만 ref 로 판정.
- **R3 주석을 그대로 믿지 않습니다.** impact·ClinVar 분류만으로 걸러내지 않고, PGx 변이는 따로 확인(아래 V4).
- **R4 코드와 설정을 분리.** 샘플·유전자·파라미터는 `config/config.yaml` 에만 두어 다른 패널에 그대로 재사용 가능.
- **R5 환경 없이도 수치를 확인할 수 있게.** 저장소의 예시 출력만으로 문서 숫자를 대조하는 검사를 표준 라이브러리로 제공.
- **R6 한계를 결과와 같은 자리에 적습니다.** 특히 "이미 정렬된 BAM 에서 타깃 구간만 가져왔다"는 조건.

## 5. 검증 기준

| ID | 기준 | 확인 방법 | 결과 |
|---|---|---|---|
| V1 | 공개 정답과 대비한 정확도 | GIAB v4.2.1 대비 precision·recall | SNP 1.000 / 0.990 (TP 492, FP 0, FN 5), Indel 1.000 / 1.000 |
| V2 | genotype 까지 일치 | 일치한 변이의 het/hom 대조 | 566개 전부 일치(100%) |
| V3 | 틀린 건의 원인 규명 | FN 5개의 QD·MQ·read 수를 표로 | 5개 모두 MQ < 40 탈락, 유사 유전자 구간 |
| V4 | PGx 자리의 genotype 이 정답과 같음 | 다섯 자리를 GIAB truth 와 자동 대조 | 일치. CYP2C19 `*2` het, CYP2C9 `*2` het |
| V5 | 눈으로도 확인 | IGV 스크린샷 4장(탈락 변이·PGx 변이) | `docs/igv/` |
| V6 | 문서 수치가 출력물과 일치 | `scripts/check_numbers.py` (2,154개 항목) | CI 에서 매 커밋 실행 |
| V7 | 그 대조가 실제로 어긋남을 잡아냄 | `scripts/numbers_selftest.py` (28가지) | 26가지 탐지, 2가지는 근거를 스크립트에 기록 |
| V8 | 같은 입력에 같은 결과 | `scripts/repro_rerun.sh` 로 파이프라인 전체 2회 실행 | 표·리포트 7개 바이트 일치, VCF 4개·BAM read 본문 일치, **커밋된 예시 출력과도 일치.** [`docs/repro_report.md`](docs/repro_report.md) |

## 6. 범위 밖

- **read 를 이미 정렬된 BAM 의 타깃 구간에서 가져왔습니다.** 원래 다른 곳(유사 유전자 등)에 정렬됐던 read 는 포함되지 않아 실제 WGS·캡처 데이터보다 정렬이 쉬운 조건. 정확도 수치는 그만큼 낙관적일 수 있습니다.
- 레퍼런스가 chr10 하나뿐이라 다른 염색체의 유사 서열에서 온 read 를 걸러내는 효과가 없습니다.
- 정확도 비교는 위치·REF·ALT 일치(allele 단위)로, 표준 도구 hap.py 의 haplotype 기반 비교보다 단순합니다.
- 평가 대상이 504 kb(변이 약 570개)로 작아 수치의 통계적 불확실성이 큽니다.
- 샘플 1개라 joint genotyping, VQSR, CNV·SV 검출은 다루지 않습니다.
- star allele 확정(`*1/*2`)은 전용 도구(PharmCAT 등)의 영역. 이 저장소는 정의 변이의 genotype 까지만.
- 원본 데이터 확보(다운로드·원격 슬라이싱)는 외부 서버에 의존하므로 재실행 일치의 대상이 아닙니다.
