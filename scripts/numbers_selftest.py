#!/usr/bin/env python3
"""`scripts/check_numbers.py` 의 역방향 시험.

실행:  python scripts/numbers_selftest.py      (WSL·도구 설치·데이터 불필요)

대조 도구가 "전부 일치"를 출력한다는 사실만으로는 그 도구가 무엇을 막고 있는지 알 수
없습니다. 이 스크립트는 저장소 파일을 임시 폴더로 복사해 한 곳씩 일부러 어긋나게 바꾸고,
대조 도구를 그대로 돌려 어긋남이 보고되는지 확인합니다.

보고되지 않는 변경은 대조가 덮지 못하는 범위이므로 근거와 함께 아래 표에 남깁니다.
원본 파일은 바꾸지 않습니다.
"""
from pathlib import Path
import os
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
OUT = "docs/example_output"


def patch(tmp, rel, old, new, count=1):
    path = Path(tmp) / rel
    src = path.read_text(encoding="utf-8")
    assert src.count(old) == count, f"{rel}: 바꿀 대상이 {count}개가 아닙니다 ({src.count(old)}개)"
    path.write_text(src.replace(old, new), encoding="utf-8", newline="")


def drop_line(tmp, rel, needle):
    path = Path(tmp) / rel
    lines = path.read_text(encoding="utf-8").splitlines(keepends=True)
    kept = [ln for ln in lines if needle not in ln]
    assert len(kept) == len(lines) - 1, f"{rel}: '{needle}' 줄이 1개가 아닙니다"
    path.write_text("".join(kept), encoding="utf-8", newline="")


# 결과 파일을 바꾸는 사례
def m_precision(tmp):
    """벤치마크의 precision 을 TP·FP 와 어긋나게 바꿉니다."""
    patch(tmp, f"{OUT}/HG001.benchmark.tsv",
          "SNP\t492\t0\t5\t1.0000", "SNP\t492\t0\t5\t0.9500")


def m_tp(tmp):
    """SNP TP 를 바꿔 ALL 행과 어긋나게 만듭니다."""
    patch(tmp, f"{OUT}/HG001.benchmark.tsv", "SNP\t492\t", "SNP\t480\t")


def m_fn_row(tmp):
    """불일치 목록에서 FN 한 줄을 지웁니다(벤치마크 FN 5개와 어긋남)."""
    drop_line(tmp, f"{OUT}/HG001.discordant.tsv", "94813990")


def m_fn_class(tmp):
    """불일치 목록의 class 를 FN 에서 FP 로 바꿉니다."""
    patch(tmp, f"{OUT}/HG001.discordant.tsv", "FN\tchr10\t94813990", "FP\tchr10\t94813990")


def m_variant_row(tmp):
    """변이 목록에서 한 줄을 지웁니다(PASS 661개와 어긋남)."""
    drop_line(tmp, f"{OUT}/HG001.variants.tsv", "43076540")


def m_variant_impact(tmp):
    """변이 한 줄의 impact 를 바꿔 보고서의 집계와 어긋나게 합니다."""
    patch(tmp, f"{OUT}/HG001.variants.tsv",
          "43075477\tA\tG\tRET\tupstream_gene_variant\tMODIFIER",
          "43075477\tA\tG\tRET\tupstream_gene_variant\tHIGH")


def m_variant_vaf(tmp):
    """보고서에 실린 변이의 VAF 를 변이 목록에서만 바꿉니다."""
    patch(tmp, f"{OUT}/HG001.variants.tsv", "\thet\t56\t0.57\t", "\thet\t56\t0.70\t")


def m_pgx_truth(tmp):
    """PGx 자리의 결과와 GIAB truth 를 어긋나게 만듭니다."""
    patch(tmp, f"{OUT}/HG001.pgx_sites.tsv",
          "0/1 (het, AD=38,34)\t0/1 (het)", "0/1 (het, AD=38,34)\t0/0 (변이 없음)")


def m_pgx_depth(tmp):
    """PGx 자리의 depth 를 보고서와 어긋나게 바꿉니다."""
    patch(tmp, f"{OUT}/HG001.pgx_sites.tsv", "기능 없음\t72\t", "기능 없음\t80\t")


def m_bed(tmp):
    """패널 BED 의 영역 끝 좌표를 바꿉니다(영역 크기·합 모두 어긋남)."""
    patch(tmp, f"{OUT}/panel.bed", "43075063\t43132351", "43075063\t43135000")


def m_depth_mean(tmp):
    """mosdepth 의 영역 평균 depth 를 바꿉니다."""
    patch(tmp, f"{OUT}/HG001.mosdepth.summary.txt", "503922\t29546746\t58.63", "503922\t29546746\t70.00",
          count=2)


def m_flagstat_pct(tmp):
    """flagstat 의 properly paired 비율을 원수치와 어긋나게 바꿉니다."""
    patch(tmp, f"{OUT}/HG001.flagstat.txt", "properly paired (99.79%", "properly paired (95.00%")


def m_flagstat_dups(tmp):
    """flagstat 의 중복 read 수를 바꿉니다(중복률 0.09% 와 어긋남)."""
    patch(tmp, f"{OUT}/HG001.flagstat.txt", "178 + 0 duplicates", "20000 + 0 duplicates")


# 자동 생성 보고서를 바꾸는 사례
def m_report_bench(tmp):
    """보고서 정확도 표의 recall 을 TSV 와 어긋나게 바꿉니다."""
    patch(tmp, f"{OUT}/HG001.report.md", "| SNP | 492 | 0 | 5 | 1.0000 | 0.9899",
          "| SNP | 492 | 0 | 5 | 1.0000 | 0.9700")


def m_report_counts(tmp):
    """보고서의 '검출 → 통과 → 탈락' 숫자를 서로 안 맞게 바꿉니다."""
    patch(tmp, f"{OUT}/HG001.report.md", "검출 667개 → hard filter 통과(PASS) 661개, 탈락 6개",
          "검출 667개 → hard filter 통과(PASS) 661개, 탈락 10개")


def m_report_size(tmp):
    """보고서 coverage 표의 영역 크기를 BED 와 어긋나게 바꿉니다."""
    patch(tmp, f"{OUT}/HG001.report.md", "| RET | 57,288 |", "| RET | 57,000 |")


def m_report_cov_pct(tmp):
    """보고서 coverage 표의 ≥20x 비율을 바꿉니다."""
    patch(tmp, f"{OUT}/HG001.report.md", "| RET | 57,288 | 99.8% |", "| RET | 57,288 | 80.0% |")


# README 를 바꾸는 사례
def m_readme_headline(tmp):
    """README 핵심 결과의 SNP recall 을 바꿉니다."""
    patch(tmp, "README.md", "SNP precision 1.000 / recall 0.990, Indel",
          "SNP precision 1.000 / recall 0.998, Indel")


def m_readme_variants(tmp):
    """README 요약 표의 PASS 변이 수를 바꿉니다."""
    patch(tmp, "README.md", "667개 → hard filter 통과 661개", "667개 → hard filter 통과 650개")


def m_readme_depth(tmp):
    """README 의 타깃 평균 depth 를 바꿉니다."""
    patch(tmp, "README.md", "| 타깃 평균 depth | 58.6x", "| 타깃 평균 depth | 62.0x")


def m_readme_fn(tmp):
    """README 본문의 놓친 변이 수를 바꿉니다."""
    patch(tmp, "README.md", "놓친 변이(FN)는 SNP 5개", "놓친 변이(FN)는 SNP 3개")


def m_multiqc(tmp):
    """MultiQC 보고서(HTML)의 Q30 수치를 바꿉니다."""
    path = Path(tmp) / f"{OUT}/multiqc_report.html"
    src = path.read_text(encoding="utf-8", errors="replace")
    path.write_text(src.replace("90.3", "70.3", 1), encoding="utf-8", newline="")


# (ID, 바꾼 내용, 적용 함수, 기대)
def m_viz_depth(tmp):
    """시각화 보고서의 평균 depth 를 58.6 -> 59.6 으로 바꿉니다."""
    patch(tmp, "docs/시각화보고서.md", "평균 58.6x", "평균 59.6x")


def m_viz_recall(tmp):
    """시각화 보고서의 SNP recall 을 0.990 -> 0.900 으로 바꿉니다."""
    patch(tmp, "docs/시각화보고서.md", "recall 0.990", "recall 0.900")


def m_viz_figure_dropped(tmp):
    """화면 한 장을 보고서에서 뺍니다. 장수 대조가 잡아야 합니다."""
    patch(tmp, "docs/시각화보고서.md", "![CYP2C9 star2](igv/CYP2C9_star2_rs1799853.png)", "")


def _shift(tmp, rel, pattern, delta):
    """문서에서 pattern 이 잡은 수에 delta 를 더합니다. 숫자를 적어 두지 않으므로
    시험 수가 늘어도 이 사례가 낡지 않습니다."""
    path = Path(tmp) / rel
    text = path.read_text(encoding="utf-8")
    # 잡은 자리에서 바꿉니다. text.replace(숫자) 로 하면 문서 앞쪽의 같은 숫자를
    # 바꿔 버려 정작 시험 수는 그대로 남습니다(실제로 그랬습니다).
    hits = list(re.finditer(pattern, text))
    assert len(hits) == 1, f"{rel}: {pattern} 이 {len(hits)}군데 걸립니다"
    s, e = hits[0].span(1)
    path.write_text(text[:s] + str(int(hits[0].group(1)) + delta) + text[e:],
                    encoding="utf-8", newline="")


def m_doc_case_total(tmp):
    """문서가 적은 역방향 시험 수를 늘립니다. 사례를 더하고 문서를 안 고치는 상황입니다."""
    _shift(tmp, "README.md", r"(\d+)가지로 일부러", 7)


def m_doc_case_caught(tmp):
    """문서가 적은 탐지 수를 줄입니다."""
    _shift(tmp, "SPEC.md", r"(\d+)가지 탐지", -5)


def m_doc_case_sentence_gone(tmp):
    """시험 수를 적는 문장에서 숫자를 지웁니다. 대조가 아무것도 보지 못한 채
    통과하면 안 됩니다 - 검사가 0개 돌고 통과하는 구멍입니다."""
    for rel in ["README.md", "SPEC.md"]:
        path = Path(tmp) / rel
        text = path.read_text(encoding="utf-8")
        path.write_text(re.sub(r"\d+가지", "여러 가지", text),
                        encoding="utf-8", newline="")


CASES = [
    ("N01", "벤치마크의 precision", m_precision, "잡힘"),
    ("N02", "벤치마크 SNP TP(ALL 행과 어긋남)", m_tp, "잡힘"),
    ("N03", "불일치 목록의 FN 한 줄 삭제", m_fn_row, "잡힘"),
    ("N04", "불일치 목록의 class FN → FP", m_fn_class, "잡힘"),
    ("N05", "변이 목록의 한 줄 삭제", m_variant_row, "잡힘"),
    ("N06", "변이 한 줄의 impact", m_variant_impact, "잡힘"),
    ("N07", "보고서에 실린 변이의 VAF", m_variant_vaf, "잡힘"),
    ("N08", "PGx 결과와 GIAB truth 불일치", m_pgx_truth, "잡힘"),
    ("N09", "PGx 자리의 depth", m_pgx_depth, "잡힘"),
    ("N10", "패널 BED 의 영역 좌표", m_bed, "잡힘"),
    ("N11", "mosdepth 평균 depth", m_depth_mean, "잡힘"),
    ("N12", "flagstat 의 properly paired 비율", m_flagstat_pct, "잡힘"),
    ("N13", "flagstat 의 중복 read 수", m_flagstat_dups, "잡힘"),
    ("N14", "보고서 정확도 표의 recall", m_report_bench, "잡힘"),
    ("N15", "보고서의 탈락 변이 수", m_report_counts, "잡힘"),
    ("N16", "보고서 coverage 표의 영역 크기", m_report_size, "잡힘"),
    ("N17", "보고서 coverage 표의 ≥20x 비율", m_report_cov_pct, "덮이지 않음"),
    ("N18", "README 핵심 결과의 SNP recall", m_readme_headline, "잡힘"),
    ("N19", "README 요약 표의 변이 수", m_readme_variants, "잡힘"),
    ("N20", "README 의 타깃 평균 depth", m_readme_depth, "잡힘"),
    ("N21", "README 본문의 놓친 변이 수", m_readme_fn, "잡힘"),
    ("N22", "MultiQC HTML 의 Q30 수치", m_multiqc, "덮이지 않음"),
    ("N23", "시각화 보고서의 평균 depth", m_viz_depth, "잡힘"),
    ("N24", "시각화 보고서의 SNP recall", m_viz_recall, "잡힘"),
    ("N25", "시각화 보고서에서 화면 한 장 삭제", m_viz_figure_dropped, "잡힘"),
    ("N26", "문서가 적은 역방향 시험 수", m_doc_case_total, "잡힘"),
    ("N27", "문서가 적은 탐지 수", m_doc_case_caught, "잡힘"),
    ("N28", "시험 수를 적는 문장이 사라짐", m_doc_case_sentence_gone, "잡힘"),
]

# 기대를 "덮이지 않음" 으로 둔 두 사례의 근거.
#
# N17 (유전자별 ≥20x·≥30x·≥50x 비율) - 대조할 상대가 저장소에 없습니다.
#   이 비율은 mosdepth 의 thresholds 출력(`*.thresholds.bed.gz`)에서 나오는데, 저장소에는
#   요약 파일(`HG001.mosdepth.summary.txt`)만 넣었습니다. 요약에는 영역 평균·최소·최대만 있어
#   임계값별 비율을 다시 만들 수 없습니다. 같은 표의 영역 크기 열은 패널 BED 로 대조합니다(N16).
#   README 의 "≥20x 비율 99.7~100%" 문장도 같은 이유로 범위만 적혀 있고 검사하지 않습니다.
#
# N22 (MultiQC HTML) - 기계가 읽을 형태가 아닙니다.
#   Q30 비율·트리밍 전후 수치는 MultiQC 보고서 안에 그려진 값이고, HTML 에 끼워 넣은
#   JSON 을 파싱해 비교하는 검사는 MultiQC 판 올라갈 때마다 깨집니다. flagstat·mosdepth 처럼
#   원수치가 텍스트로 남은 항목만 대조합니다(N11~N13).


def repo_files():
    # core.quotepath=off 가 없으면 git 이 한글 파일 이름을 따옴표로 감싸 돌려주고,
    # 그 이름은 실제 파일과 맞지 않아 복사에서 조용히 빠집니다.
    r = subprocess.run(["git", "-C", str(ROOT), "-c", "core.quotepath=off",
                        "ls-files", "--cached", "--others",
                        "--exclude-standard"], capture_output=True, text=True, encoding="utf-8")
    if r.returncode == 0 and r.stdout.strip():
        return [f for f in r.stdout.splitlines() if f.strip()]
    skip = {".git", "__pycache__", ".venv", "data", "results"}
    out = []
    for base, dirs, files in os.walk(ROOT):
        dirs[:] = [d for d in dirs if d not in skip]
        for f in files:
            out.append(os.path.relpath(os.path.join(base, f), ROOT).replace("\\", "/"))
    return out


def make_copy(files):
    tmp = tempfile.mkdtemp(prefix="ngs_selftest_")
    for rel in files:
        src = ROOT / rel
        if not src.is_file():
            continue
        dst = Path(tmp) / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
    return tmp


def run_check(tmp):
    env = dict(os.environ)
    env["PYTHONIOENCODING"] = "utf-8"
    r = subprocess.run([sys.executable, str(Path(tmp) / "scripts" / "check_numbers.py")],
                       cwd=tmp, env=env, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", timeout=600)
    return r.returncode, r.stdout + r.stderr


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    files = repo_files()
    base = make_copy(files)
    try:
        rc, out = run_check(base)
        if rc != 0:
            print("바꾸지 않은 상태에서 이미 어긋남이 보고된다:")
            print(out[-1500:])
            return 1
    finally:
        shutil.rmtree(base, ignore_errors=True)

    rows = []
    for cid, desc, mutate, expect in CASES:
        tmp = make_copy(files)
        try:
            mutate(tmp)
            rc, out = run_check(tmp)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        first = next((ln.strip(" -") for ln in out.splitlines() if ln.startswith("  - ")), "")
        rows.append((cid, desc, expect, "잡힘" if rc else "덮이지 않음", first[:52] or "-"))

    width = max(len(d) for _, d, *_ in rows)
    print("대조 도구 역방향 시험: 일부러 어긋나게 바꿨을 때의 결과\n")
    print(f"{'ID':4s} {'바꾼 내용':{width}s} {'기대':10s} {'관측':10s} 첫 보고 내용")
    for cid, desc, expect, got, first in rows:
        print(f"{cid:4s} {desc:{width}s} {expect:10s} {got:10s} {first}")

    wrong = [r for r in rows if r[2] != r[3]]
    caught = sum(1 for r in rows if r[3] == "잡힘")
    print(f"\n{len(rows)}개 중 {caught}개를 대조가 잡아냈습니다. 기대와 다른 사례 {len(wrong)}개.")
    for cid, desc, expect, got, _ in wrong:
        print(f"  - {cid} {desc}: 기대 {expect}, 관측 {got}")
    return 1 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
