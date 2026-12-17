#!/usr/bin/env bash
# 파이프라인 전체를 두 번 돌려 결과가 같은지 확인합니다 (WSL 안에서 실행).
#
# 두 번째 실행은 조건을 바꿉니다 - 작업 폴더 경로와 PYTHONHASHSEED 를 다르게 둡니다.
# 정렬·중복표시·변이검출이 모두 멀티스레드로 돌기 때문에, 스레드 간 처리 순서나 임시 폴더
# 경로가 결과에 섞이면 여기서 드러납니다.
#
# 원본 데이터(resources/)는 두 실행이 하드링크로 공유합니다. 다운로드는 외부 서버에 의존하는
# 단계라 재실행 일치의 대상이 아니고, 1 GB 를 두 번 받을 이유도 없습니다.
#
# 사용 (WSL 안에서, micromamba 환경 ngs 가 준비된 상태):
#     bash /mnt/c/.../scripts/repro_rerun.sh [기존_resources_경로]
#
# 기본값은 $HOME/ngs/resources. 그 폴더가 없으면 한 번은 파이프라인을 끝까지 돌려
# resources 를 만들어 둬야 합니다(README 의 실행 방법 참고).
set -euo pipefail

SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RES="${1:-$HOME/ngs/resources}"
CORES="${CORES:-8}"

[ -d "$RES" ] || { echo "원본 데이터 폴더가 없음: $RES"; exit 1; }

for N in A B; do
    D="$HOME/ngs_repro$N"
    rm -rf "$D"
    mkdir -p "$D"
    bash "$SRC/scripts/sync_to_wsl.sh" "$D" >/dev/null
    cp -al "$RES" "$D/resources"       # 하드링크 - 용량을 두 배로 쓰지 않습니다
done

for N in A B; do
    D="$HOME/ngs_repro$N"
    cd "$D"
    echo "[repro] run$N 실행 중 ($D)"
    if [ "$N" = B ]; then export PYTHONHASHSEED=12345; else unset PYTHONHASHSEED; fi
    micromamba run -n ngs snakemake --cores "$CORES" > "run$N.log" 2>&1 \
        || { echo "run$N 실패 - $D/run$N.log 확인"; exit 1; }
done

echo "[repro] 두 실행 완료. 비교 시작"
micromamba run -n ngs python "$SRC/scripts/repro_check.py" \
    --pair "$HOME/ngs_reproA/results" "$HOME/ngs_reproB/results" \
    --example "$HOME/ngs_reproA/results" \
    --write-report
