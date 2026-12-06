"""재실행 일치 확인 - 같은 입력으로 파이프라인을 두 번 돌려 같은 결과가 나오는지 본다.

실행
    python scripts/repro_check.py                         # 데이터 없이 되는 범위 (표준 라이브러리)
    python scripts/repro_check.py --pair DIR_A DIR_B      # 두 실행 결과 트리를 비교
    python scripts/repro_check.py --example DIR           # 결과 트리를 docs/example_output 과 대조
    python scripts/repro_check.py --pair A B --example A --write-report

두 번 돌리는 방법은 scripts/repro_rerun.sh 가 WSL 안에서 처리한다. 이 스크립트는 비교만 한다.

왜 두 번 돌리는지
    seed 를 박는 것이 목적이 아니라 "같은 입력에 같은 결과"가 목적이다. 정렬·중복표시·변이검출은
    모두 멀티스레드로 돌고, 스레드 간 처리 순서나 임시 폴더 경로가 결과에 섞이면 재실행에서
    변이 목록이 흔들린다. 그래서 두 번째 실행은 조건을 바꾼다 - 작업 폴더 경로와
    PYTHONHASHSEED 를 다르게 둔다.

비교 방법
    표·리포트(TSV, Markdown, flagstat, mosdepth summary)는 바이트 단위로 비교한다.
    VCF 은 헤더(##)를 뺀 본문을 비교한다. 헤더에는 실행 시각과 명령줄 경로가 들어가므로
    바이트가 달라지는 것이 정상이고, 그것이 결과가 달라진 것은 아니다.
    BAM 은 samtools 가 있을 때만 read 본문(헤더 제외)의 해시를 비교한다.
"""
import argparse
import gzip
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "docs" / "example_output"

# (결과 트리 안의 경로, docs/example_output 안의 이름)
PLAIN = [
    ("benchmark/HG001.benchmark.tsv", "HG001.benchmark.tsv"),
    ("benchmark/HG001.discordant.tsv", "HG001.discordant.tsv"),
    ("report/HG001.variants.tsv", "HG001.variants.tsv"),
    ("report/HG001.pgx_sites.tsv", "HG001.pgx_sites.tsv"),
    ("report/HG001.report.md", "HG001.report.md"),
    ("qc/HG001.flagstat.txt", "HG001.flagstat.txt"),
    ("qc/HG001.mosdepth.summary.txt", "HG001.mosdepth.summary.txt"),
]
VCFS = ["final", "annotated", "filtered", "raw"]
BAM = "bam/HG001.markdup.bam"


def norm_bytes(path):
    """줄바꿈만 맞춘 바이트. Windows 레포와 WSL 결과를 비교할 때 CRLF 차이로 어긋나지 않게."""
    return Path(path).read_bytes().replace(b"\r\n", b"\n")


def vcf_body_hash(path):
    """VCF 의 ## 헤더를 뺀 본문 해시. 헤더에는 실행 시각과 명령줄 경로가 들어간다."""
    h = hashlib.sha256()
    with gzip.open(path, "rb") as fh:
        for line in fh:
            if not line.startswith(b"##"):
                h.update(line.replace(b"\r\n", b"\n"))
    return h.hexdigest()


def bam_body_hash(path):
    """samtools 가 있으면 read 본문 해시, 없으면 None."""
    if not shutil.which("samtools"):
        return None
    p = subprocess.Popen(["samtools", "view", str(path)], stdout=subprocess.PIPE)
    h = hashlib.sha256()
    for block in iter(lambda: p.stdout.read(1 << 20), b""):
        h.update(block)
    p.stdout.close()
    return h.hexdigest() if p.wait() == 0 else None


def compare_trees(a, b, bad, report, label):
    a, b = Path(a), Path(b)
    same, diff, missing = [], [], []
    for rel, _ in PLAIN:
        fa, fb = a / rel, b / rel
        if not (fa.is_file() and fb.is_file()):
            missing.append(rel)
        elif norm_bytes(fa) == norm_bytes(fb):
            same.append(rel)
        else:
            diff.append(rel)
    for name in VCFS:
        fa = a / f"vcf/HG001.{name}.vcf.gz"
        fb = b / f"vcf/HG001.{name}.vcf.gz"
        if not (fa.is_file() and fb.is_file()):
            continue
        (same if vcf_body_hash(fa) == vcf_body_hash(fb) else diff).append(f"{name}.vcf 본문")
    ha, hb = bam_body_hash(a / BAM), bam_body_hash(b / BAM)
    if ha and hb:
        (same if ha == hb else diff).append("markdup.bam read 본문")

    if diff:
        bad.append(f"{label}: {len(diff)}개가 다름 - {diff}")
    if missing:
        bad.append(f"{label}: 비교할 파일이 없음 - {missing}")
    if same and not diff and not missing:
        report.append(f"{label}: {len(same)}개 항목이 일치 "
                      f"(표·리포트 {len([x for x in same if not x.endswith('본문')])}개는 바이트 "
                      f"단위, VCF·BAM 은 헤더를 뺀 본문)")
    return same, diff


def without_data(bad, report):
    """데이터 없이 되는 범위 - 대조 도구가 조건을 바꿔도 같은 판정을 내는지."""
    for script in ("check_numbers.py", "numbers_selftest.py"):
        outs = []
        for hashseed in ("0", "12345"):
            d = Path(tempfile.mkdtemp(prefix="repro_nodata_"))
            try:
                env = dict(os.environ)
                env["PYTHONHASHSEED"] = hashseed
                env["PYTHONIOENCODING"] = "utf-8"
                p = subprocess.run([sys.executable, str(ROOT / "scripts" / script)],
                                   cwd=str(d), env=env, capture_output=True, text=True,
                                   encoding="utf-8", errors="replace")
                outs.append((p.returncode, p.stdout.strip()))
            finally:
                shutil.rmtree(d, ignore_errors=True)
        if outs[0] != outs[1]:
            bad.append(f"{script} 의 판정이나 출력이 조건에 따라 달라짐")
        elif outs[0][0] != 0:
            # 두 실행이 서로 같아도 검사 자체가 실패(0 아님)했다면 통과로 적으면 안 된다.
            bad.append(f"{script} 가 두 조건에서 똑같이 실패함(종료 코드 {outs[0][0]}) "
                       "- 문서 수치와 커밋된 결과가 어긋난 상태다")
        else:
            report.append(f"{script} 를 두 조건(PYTHONHASHSEED 0/12345, 서로 다른 작업 폴더)으로 "
                          "돌려 종료 코드 0 와 출력 일치")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pair", nargs=2, metavar=("DIR_A", "DIR_B"),
                    help="두 실행의 results 폴더")
    ap.add_argument("--example", metavar="DIR", help="docs/example_output 과 대조할 results 폴더")
    ap.add_argument("--write-report", action="store_true")
    args = ap.parse_args()

    bad, report = [], []
    print("=== 재실행 일치 확인 ===")
    print(f"환경: python {sys.version.split()[0]} · samtools "
          f"{'있음' if shutil.which('samtools') else '없음(BAM 비교 생략)'}")

    print("\n[데이터 없이 되는 범위]")
    without_data(bad, report)

    if args.pair:
        print("\n[두 실행 비교]")
        compare_trees(args.pair[0], args.pair[1], bad, report, "두 실행 사이")
    if args.example:
        print("\n[커밋된 예시 출력과 대조]")
        tmp = Path(tempfile.mkdtemp(prefix="repro_example_"))
        try:
            for rel, name in PLAIN:
                src = EXAMPLE / name
                if src.is_file():
                    (tmp / rel).parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(src, tmp / rel)
            src = EXAMPLE / "HG001.final.vcf.gz"
            if src.is_file():
                (tmp / "vcf").mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, tmp / "vcf" / "HG001.final.vcf.gz")
            compare_trees(args.example, tmp, bad, report, "커밋된 예시 출력과")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    if not args.pair and not args.example:
        report.append("--pair / --example 를 주지 않아 파이프라인 결과 비교는 건너뜀 "
                      "(두 번 실행은 scripts/repro_rerun.sh 가 WSL 안에서 처리)")

    print("\n=== 결과 ===")
    for line in report:
        print("  " + line)
    if bad:
        print("\n=== 어긋난 항목 ===")
        for line in bad:
            print("  " + line)
        print(f"\n재실행 일치 실패 - {len(bad)}건")
    else:
        print("\n재실행 일치 확인됨")

    if args.write_report and (args.pair or args.example):
        from datetime import date
        out = ROOT / "docs" / "repro_report.md"
        lines = [
            "# 재실행 일치 확인 결과", "",
            f"확인 날짜 {date.today().isoformat()}. 생성 도구 `scripts/repro_check.py` "
            "(두 번 실행은 `scripts/repro_rerun.sh`).", "",
            "같은 입력으로 파이프라인 전체를 두 번 돌려 결과를 비교한 기록. 두 번째 실행은 조건을 "
            "바꿈 - 작업 폴더 경로와 `PYTHONHASHSEED` 를 다르게 둠.", "",
            "## 비교 결과", "", *[f"- {line}" for line in report], "",
        ]
        if bad:
            lines += ["## 어긋난 항목", "", *[f"- {line}" for line in bad], ""]
        lines += [
            "## 비교 방법", "",
            "- 표·리포트(TSV, Markdown, flagstat, mosdepth summary)는 **바이트 단위**로 비교.",
            "- VCF 은 `##` 헤더를 뺀 본문을 비교. 헤더에는 실행 시각과 명령줄 경로가 들어가므로 "
            "바이트가 달라지는 것이 정상이고, 그것이 결과가 달라진 것은 아님.",
            "- BAM 은 `samtools view` 로 read 본문만 해시 비교(헤더의 `@PG` 명령줄 제외).",
            "", "## 덮지 못한 범위", "",
            "- 원본 데이터 확보(레퍼런스·GTF·ClinVar·GIAB truth 다운로드, 300x BAM 원격 슬라이싱)는 "
            "외부 서버에 의존하는 단계라 비교 대상이 아님. 두 실행은 같은 `resources/` 를 하드링크로 "
            "공유함.",
            "- MultiQC HTML 은 생성 시각과 임시 경로가 본문에 들어가 비교하지 않음.",
            "- IGV 스크린샷은 수동 확인 결과물이라 비교 대상이 아님.",
            "- 도구 버전이 바뀌면 결과가 달라질 수 있음. 버전은 "
            "`workflow/envs/environment.lock.yaml` 에 고정.",
            "", ]
        out.write_text("\n".join(lines), encoding="utf-8")
        print(f"\n기록: {out}")

    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
