# 재실행 일치 확인 결과

확인 날짜 2026-12-06. 생성 도구 `scripts/repro_check.py` (두 번 실행은 `scripts/repro_rerun.sh`).

같은 입력으로 파이프라인 전체를 두 번 돌려 결과를 비교한 기록. 두 번째 실행은 조건을 바꿈 - 작업 폴더 경로와 `PYTHONHASHSEED` 를 다르게 둡니다.

## 비교 결과

- check_numbers.py 를 두 조건(PYTHONHASHSEED 0/12345, 서로 다른 작업 폴더)으로 돌려 종료 코드 0 와 출력 일치
- numbers_selftest.py 를 두 조건(PYTHONHASHSEED 0/12345, 서로 다른 작업 폴더)으로 돌려 종료 코드 0 와 출력 일치
- 두 실행 사이: 12개 항목이 일치 (표·리포트 7개는 바이트 단위, VCF·BAM 은 헤더를 뺀 본문)
- 커밋된 예시 출력과: 8개 항목이 일치 (표·리포트 7개는 바이트 단위, VCF·BAM 은 헤더를 뺀 본문)

## 비교 방법

- 표·리포트(TSV, Markdown, flagstat, mosdepth summary)는 **바이트 단위**로 비교.
- VCF 은 `##` 헤더를 뺀 본문을 비교. 헤더에는 실행 시각과 명령줄 경로가 들어가므로 바이트가 달라지는 것이 정상이고, 그것이 결과가 달라진 것은 아닙니다.
- BAM 은 `samtools view` 로 read 본문만 해시 비교(헤더의 `@PG` 명령줄 제외).

## 덮지 못한 범위

- 원본 데이터 확보(레퍼런스·GTF·ClinVar·GIAB truth 다운로드, 300x BAM 원격 슬라이싱)는 외부 서버에 의존하는 단계라 비교 대상이 아닙니다. 두 실행은 같은 `resources/` 를 하드링크로 공유합니다.
- MultiQC HTML 은 생성 시각과 임시 경로가 본문에 들어가 비교하지 않습니다.
- IGV 스크린샷은 수동 확인 결과물이라 비교 대상이 아닙니다.
- 도구 버전이 바뀌면 결과가 달라질 수 있습니다. 버전은 `workflow/envs/environment.lock.yaml` 에 고정.
