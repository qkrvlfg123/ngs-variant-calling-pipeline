#!/usr/bin/env python3
"""문서에 적힌 숫자가 예시 출력 파일과 맞는지 대조.

실행:  python scripts/check_numbers.py      (WSL·도구 설치·데이터 불필요)

파이프라인 전체를 다시 돌리려면 WSL2, conda 환경, 레퍼런스와 GIAB 원본이 필요합니다.
이 스크립트는 저장소에 들어 있는 `docs/example_output/` 만으로 돌아가므로, 환경을
갖추지 않은 사람도 문서 숫자가 결과와 어긋났는지 바로 확인할 수 있습니다.
표준 라이브러리만 씁니다.

검사 묶음
1. 내부 재계산   precision·recall·F1 을 TP·FP·FN 에서 다시 계산, ALL 행 = SNP + INDEL,
                 불일치 목록의 FN·FP 줄 수 = 벤치마크의 FN·FP, 변이 수 = impact 별 합,
                 매핑률·properly paired·중복률을 flagstat 원수치에서 다시 계산,
                 패널 BED 의 유전자 영역 크기와 합 = mosdepth 의 영역 길이
2. 파일 간 교차   자동 생성 보고서(HG001.report.md)의 표가 TSV 와 같은지
                 (벤치마크, 변이 수, PGx 자리, 눈여겨볼 변이, 영역 크기)
3. 문서 대조     README 의 핵심 결과와 요약 표 숫자

종료 코드 0 이면 전부 일치, 1 이면 어긋난 항목을 출력합니다.
"""
from pathlib import Path
import csv
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "example_output"

bad = []
checks = 0


def ok(cond, msg):
    global checks
    checks += 1
    if not cond:
        bad.append(msg)


def num(text):
    s = str(text)
    try:
        return float(s)
    except ValueError:
        return float(re.sub(r"[^0-9.\-]", "", s.replace(",", "")))


def near(a, b, tol):
    return abs(num(a) - num(b)) <= tol


def tsv(name):
    with open(OUT / name, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    report = (OUT / "HG001.report.md").read_text(encoding="utf-8")
    flagstat = (OUT / "HG001.flagstat.txt").read_text(encoding="utf-8")

    bench = {r["type"]: r for r in tsv("HG001.benchmark.tsv")}
    disc = tsv("HG001.discordant.tsv")
    variants = tsv("HG001.variants.tsv")
    pgx = tsv("HG001.pgx_sites.tsv")
    depth = {r["chrom"]: r for r in tsv("HG001.mosdepth.summary.txt")}

    # ── 1. 내부 재계산 ───────────────────────────────────────────────
    for kind, row in bench.items():
        tp, fp, fn = int(row["TP"]), int(row["FP"]), int(row["FN"])
        prec = tp / (tp + fp) if tp + fp else 1.0
        rec = tp / (tp + fn) if tp + fn else 1.0
        f1 = 2 * prec * rec / (prec + rec) if prec + rec else 0.0
        ok(near(row["precision"], prec, 0.0002), f"{kind}: precision {row['precision']} != {tp}/{tp + fp}")
        ok(near(row["recall"], rec, 0.0002), f"{kind}: recall {row['recall']} != {tp}/{tp + fn}")
        ok(near(row["F1"], f1, 0.0002), f"{kind}: F1 {row['F1']} != 재계산 {f1:.4f}")

    # 벤치마크 TSV 에는 SNP·INDEL 과 그 합인 ALL 행이 함께 있습니다. 합을 낼 때는 ALL 을 뺍니다.
    parts = {k: v for k, v in bench.items() if k != "ALL"}
    n_fn = sum(1 for r in disc if r["class"] == "FN")
    n_fp = sum(1 for r in disc if r["class"] == "FP")
    total_fn = sum(int(r["FN"]) for r in parts.values())
    total_fp = sum(int(r["FP"]) for r in parts.values())
    total_tp = sum(int(r["TP"]) for r in parts.values())
    if "ALL" in bench:
        a = bench["ALL"]
        ok((int(a["TP"]), int(a["FP"]), int(a["FN"])) == (total_tp, total_fp, total_fn),
           f"벤치마크 ALL 행 {a['TP']}·{a['FP']}·{a['FN']} != SNP + INDEL 합 "
           f"{total_tp}·{total_fp}·{total_fn}")
    ok(n_fn == total_fn, f"불일치 목록의 FN {n_fn}줄 != 벤치마크 FN 합 {total_fn}")
    ok(n_fp == total_fp, f"불일치 목록의 FP {n_fp}줄 != 벤치마크 FP 합 {total_fp}")
    ok(all(r["class"] in ("FN", "FP", "GT") for r in disc),
       "불일치 목록에 FN·FP·GT 가 아닌 class 가 있습니다")

    impacts = {}
    for r in variants:
        impacts[r["impact"]] = impacts.get(r["impact"], 0) + 1
    ok(sum(impacts.values()) == len(variants), "변이 목록 집계가 어긋납니다")
    for r in variants:
        ok(0.0 <= num(r["VAF"]) <= 1.0, f"{r['chrom']}:{r['pos']}: VAF {r['VAF']} 가 0~1 밖이다")
        ok(num(r["depth"]) > 0, f"{r['chrom']}:{r['pos']}: depth 가 0 이하다")
        ok(r["zygosity"] in ("het", "hom"), f"{r['chrom']}:{r['pos']}: 접합성 표기 {r['zygosity']}")

    def fs(pattern):
        m = re.search(pattern, flagstat, re.M)       # flagstat 은 여러 줄이므로 MULTILINE
        ok(m is not None, f"flagstat 에서 '{pattern}' 줄을 찾지 못했습니다")
        return m.groups() if m else ("0", "0")

    total_primary = int(fs(r"^(\d+) \+ \d+ primary$")[0])
    mapped = fs(r"^(\d+) \+ \d+ mapped \(([\d.]+)%")
    paired = fs(r"^(\d+) \+ \d+ properly paired \(([\d.]+)%")
    dups = int(fs(r"^(\d+) \+ \d+ duplicates$")[0])
    in_total = int(fs(r"^(\d+) \+ \d+ in total")[0])
    ok(near(mapped[1], int(mapped[0]) / in_total * 100, 0.02),
       f"매핑률 {mapped[1]}% != {mapped[0]}/{in_total}")
    ok(near(paired[1], int(paired[0]) / total_primary * 100, 0.02),
       f"properly paired {paired[1]}% != {paired[0]}/{total_primary}")
    dup_rate = dups / total_primary * 100
    ok(0 <= dup_rate < 1, f"중복률 {dup_rate:.2f}% 가 예상 범위를 벗어납니다")

    bed = [line.split("\t") for line in
           (OUT / "panel.bed").read_text(encoding="utf-8").strip().splitlines()]
    sizes = {c[3].strip(): int(c[2]) - int(c[1]) for c in bed}
    ok(sum(sizes.values()) == int(depth["chr10_region"]["length"]),
       f"패널 영역 합 {sum(sizes.values())} != mosdepth 영역 길이 {depth['chr10_region']['length']}")
    ok(depth["chr10_region"]["mean"] == depth["total_region"]["mean"],
       "mosdepth 의 영역 평균 depth 가 total_region 과 다릅니다")

    # ── 2. 파일 간 교차 (자동 생성 보고서 ↔ TSV) ────────────────────
    rep_bench = re.findall(r"^\| (SNP|INDEL|ALL) \| (\d+) \| (\d+) \| (\d+) \| ([\d.]+) \| "
                           r"([\d.]+) \| ([\d.]+) \| ([\d.]+) \|", report, re.M)
    ok(len(rep_bench) == 3, f"보고서의 정확도 표에서 3줄을 찾지 못했습니다 ({len(rep_bench)}줄)")
    rep_by_type = {r[0]: r for r in rep_bench}
    for kind in ("SNP", "INDEL"):
        r, b = rep_by_type.get(kind), bench[kind]
        ok(r is not None, f"보고서에 {kind} 줄이 없습니다")
        if r is None:
            continue
        ok((int(r[1]), int(r[2]), int(r[3])) == (int(b["TP"]), int(b["FP"]), int(b["FN"])),
           f"보고서 {kind}: TP·FP·FN 이 TSV 와 다릅니다")
        ok(near(r[4], b["precision"], 0.0002) and near(r[5], b["recall"], 0.0002)
           and near(r[6], b["F1"], 0.0002) and near(r[7], b["genotype_concordance"], 0.0002),
           f"보고서 {kind}: precision·recall·F1·genotype 일치율이 TSV 와 다릅니다")
    if "ALL" in rep_by_type:
        a = rep_by_type["ALL"]
        ok(int(a[1]) == total_tp and int(a[2]) == total_fp and int(a[3]) == total_fn,
           "보고서 ALL 행이 SNP + INDEL 합과 다릅니다")

    rep_counts = re.search(r"검출 (\d+)개 → hard filter 통과\(PASS\) (\d+)개, 탈락 (\d+)개", report)
    ok(rep_counts is not None, "보고서에서 변이 수 문장을 찾지 못했습니다")
    if rep_counts:
        called, passed, dropped = (int(x) for x in rep_counts.groups())
        ok(passed == len(variants), f"보고서 PASS {passed}개 != 변이 목록 {len(variants)}줄")
        ok(called - passed == dropped, f"검출 {called} - 통과 {passed} != 탈락 {dropped}")
    rep_impact = re.search(r"LOW (\d+), MODERATE (\d+), MODIFIER (\d+)", report)
    ok(rep_impact is not None, "보고서에서 impact 별 집계를 찾지 못했습니다")
    if rep_impact:
        low, mod, modifier = (int(x) for x in rep_impact.groups())
        ok((low, mod, modifier) == (impacts.get("LOW", 0), impacts.get("MODERATE", 0),
                                    impacts.get("MODIFIER", 0)),
           f"보고서 impact 집계 {low}·{mod}·{modifier} != 변이 목록 재집계 "
           f"{impacts.get('LOW', 0)}·{impacts.get('MODERATE', 0)}·{impacts.get('MODIFIER', 0)}")
        ok(low + mod + modifier == len(variants), "보고서 impact 합이 PASS 변이 수와 다릅니다")

    rep_pgx = re.findall(r"^\| (CYP2C19|CYP2C9) \| (\*\d+) \| (rs\d+) \| (chr10:\d+) \| "
                         r"([ACGT]>[ACGT]) \| [^|]+ \| (\d+) \| ([^|]+) \| ([^|]+) \|", report, re.M)
    ok(len(rep_pgx) == len(pgx), f"보고서 PGx 표 {len(rep_pgx)}줄 != TSV {len(pgx)}줄")
    pgx_by_rs = {r["rsID"]: r for r in pgx}
    for gene, star, rs, posn, change, dep, result, truth in rep_pgx:
        src = pgx_by_rs.get(rs)
        ok(src is not None, f"보고서 PGx 의 {rs} 가 TSV 에 없습니다")
        if src is None:
            continue
        ok((gene, star, posn, change) == (src["gene"], src["star_allele"], src["position"],
                                          src["change"]),
           f"PGx {rs}: 유전자·대립유전자·위치·변화가 TSV 와 다릅니다")
        ok(int(dep) == int(src["depth"]), f"PGx {rs}: depth {dep} != {src['depth']}")
        ok(result.strip() == src["result"].strip() and truth.strip() == src["GIAB_truth"].strip(),
           f"PGx {rs}: 결과·GIAB truth 가 TSV 와 다릅니다")
        ok(src["result"].split()[0] == src["GIAB_truth"].split()[0],
           f"PGx {rs}: 결과 genotype {src['result']} 과 GIAB truth {src['GIAB_truth']} 가 다릅니다")

    # 보고서 '눈여겨볼 변이' 표의 각 줄이 변이 목록에 같은 값으로 있는지
    by_key = {(r["chrom"], r["pos"], r["ref"], r["alt"]): r for r in variants}
    rep_notable = re.findall(r"^\| (RET|BMPR1A|PTEN|CYP2C19|CYP2C9) \| chr10:(\d+) ([ACGT]+)>([ACGT]+) \| "
                             r"([^|]+) \| ([^|]+) \| ([^|]+) \| (het|hom) \| ([\d.]+) \| (rs\d+|\.) \|",
                             report, re.M)
    ok(len(rep_notable) >= 8,
       f"보고서 '눈여겨볼 변이' 표에서 8줄 이상을 찾지 못했습니다 ({len(rep_notable)}줄)")
    for gene, pos, ref, alt, hgvs_c, _hgvs_p, effect, zyg, vaf, rs in rep_notable:
        src = by_key.get(("chr10", pos, ref, alt))
        ok(src is not None, f"보고서 변이 chr10:{pos} {ref}>{alt} 가 변이 목록에 없습니다")
        if src is None:
            continue
        ok(src["gene"] == gene, f"chr10:{pos}: 유전자 {gene} != {src['gene']}")
        ok(src["zygosity"] == zyg, f"chr10:{pos}: 접합성 {zyg} != {src['zygosity']}")
        ok(near(vaf, src["VAF"], 0.006), f"chr10:{pos}: VAF {vaf} != {src['VAF']}")
        ok(src["effect"] == effect.strip(), f"chr10:{pos}: 영향 {effect.strip()} != {src['effect']}")
        ok(src["HGVS_c"] == hgvs_c.strip(), f"chr10:{pos}: HGVS c. 가 변이 목록과 다릅니다")
        ok(src["rsID"] == rs, f"chr10:{pos}: rsID {rs} != {src['rsID']}")

    rep_cov = re.findall(r"^\| (RET|BMPR1A|PTEN|CYP2C19|CYP2C9) \| ([\d,]+) \|", report, re.M)
    ok(len(rep_cov) == len(sizes), f"보고서 coverage 표 {len(rep_cov)}줄 != 패널 유전자 {len(sizes)}개")
    for gene, size in rep_cov:
        ok(near(size, sizes.get(gene, -1), 0.001),
           f"coverage 표 {gene}: 영역 크기 {size} != BED 재계산 {sizes.get(gene)}")
    every_report = re.findall(r"타깃 평균 depth ([\d.]+)x", report)
    ok(len(every_report) == 1, "보고서에서 타깃 평균 depth 문장을 찾지 못했습니다")
    for v in every_report:
        ok(near(v, depth["chr10_region"]["mean"], 0.005),
           f"보고서 평균 depth {v} != mosdepth {depth['chr10_region']['mean']}")

    # ── 3. 문서 대조 ────────────────────────────────────────────────
    def every(pattern, wants, tol, label):
        hits = re.findall(pattern, readme)
        ok(bool(hits), f"README 에서 {label} 문장을 찾지 못했습니다")
        for hit in hits:
            got = hit if isinstance(hit, tuple) else (hit,)
            for g, w in zip(got, wants):
                if w is None:
                    continue
                ok(near(g, w, tol), f"README {label}: {g} != 결과 {w}")

    snp, indel = bench["SNP"], bench["INDEL"]
    every(r"SNP precision ([\d.]+) / recall ([\d.]+), Indel precision ([\d.]+) / recall ([\d.]+)",
          [snp["precision"], snp["recall"], indel["precision"], indel["recall"]], 0.0006,
          "핵심 결과의 정확도")
    # 표 칸("| 타깃 평균 depth | 58.6x |")과 본문 문장 양쪽을 모두 봅니다. 한쪽만 보면 다른 쪽이
    # 어긋나도 지나갑니다(역방향 시험 N20 에서 드러난 빈틈).
    every(r"타깃 평균 depth \|? ?([\d.]+)x", [depth["chr10_region"]["mean"]], 0.05, "타깃 평균 depth")
    every(r"타깃 평균 ([\d.]+)x", [depth["chr10_region"]["mean"]], 0.05, "타깃 평균 depth(본문)")
    # "놓친 변이 5개의 원인" 표. 위치·유전자는 불일치 목록으로 확인할 수 있습니다.
    # MQ·QD·ALT/REF 열은 hard filter 전의 VCF 에서 온 값이고 그 파일은 results/ 아래라
    # 저장소에 없습니다. 재계산으로 확인할 수 없으므로 대조하지 않습니다(README 에 적어 뒀습니다).
    panel = []
    for ln in (OUT / "panel.bed").read_text(encoding="utf-8").splitlines():
        f = ln.split("	")
        if len(f) >= 4:
            panel.append((f[0], int(f[1]), int(f[2]), f[3].strip()))
    fn_pos = sorted(r["pos"] for r in disc if r["class"] == "FN")
    fn_rows = re.findall(r"\| chr(\d+):(\d+) ([ACGT])>([ACGT]) \| ([A-Z0-9]+) \|", readme)
    ok(len(fn_rows) == len(fn_pos),
       f"놓친 변이 표의 줄 수 {len(fn_rows)} != 불일치 목록의 FN {len(fn_pos)}개")
    by_pos = {r["pos"]: r for r in disc if r["class"] == "FN"}
    for chrom, pos, ref, alt, gene in fn_rows:
        ok(pos in by_pos, f"놓친 변이 표의 {pos} 가 불일치 목록에 FN 으로 없습니다")
        if pos in by_pos:
            d = by_pos[pos]
            ok(d["chrom"] == f"chr{chrom}", f"{pos}: 염색체 chr{chrom} != {d['chrom']}")
            ok(d["ref"] == ref and d["alt"] == alt,
               f"{pos}: 염기 {ref}>{alt} != {d['ref']}>{d['alt']}")
            # 탈락 변이는 variants.tsv 에 없습니다. panel.bed 의 구간으로 유전자를 정합니다.
            hit = [g for c, a, b, g in panel
                   if c == f"chr{chrom}" and a <= int(pos) <= b]
            ok(len(hit) == 1, f"{pos}: 패널에서 유전자 구간을 하나로 특정하지 못했습니다 {hit}")
            if len(hit) == 1:
                ok(hit[0] == gene, f"{pos}: 유전자 {gene} != 패널의 {hit[0]}")

    every(r"검출 변이 \| (\d+)개 → hard filter 통과 (\d+)개",
          [None, len(variants)], 0.001, "변이 수")
    every(r"precision ([\d.]+) / recall ([\d.]+) \(TP (\d+), FP (\d+), FN (\d+)\)",
          [None, None, None, None, None], 0.001, "정확도 표 형식")
    for kind, row in (("SNP", snp), ("Indel", indel)):
        every(rf"\*\*{kind} 정확도\*\*[^|]*\| precision ([\d.]+) / recall ([\d.]+) "
              rf"\(TP (\d+), FP (\d+), FN (\d+)\)",
              [row["precision"], row["recall"], row["TP"], row["FP"], row["FN"]], 0.0006,
              f"{kind} 정확도 표")
    every(r"genotype 일치율 \| 100% \(일치한 (\d+)개", [total_tp], 0.001, "genotype 일치 변이 수")
    every(r"놓친 변이\(FN\)는 SNP (\d+)개", [snp["FN"]], 0.001, "놓친 변이 수")
    every(r"매핑률 ([\d.]+)%", [num(mapped[1])], 0.05, "매핑률")
    every(r"properly paired ([\d.]+)%", [num(paired[1])], 0.05, "properly paired")
    every(r"중복률 ([\d.]+)%", [dup_rate], 0.006, "중복률")

    # ── 4. 시각화 보고서 (docs/시각화보고서.md) ────────────────────
    # 그림 설명은 수치를 사람이 옮겨 적는 자리입니다. README 와 같은 값만 쓰기로 했으므로
    # 결과 파일로 바로 대조하고, 화면이 빠지지 않았는지 장수도 셉니다.
    viz = (ROOT / "docs" / "시각화보고서.md").read_text(encoding="utf-8")

    def every_viz(pattern, wants, tol, label):
        hits = re.findall(pattern, viz)
        ok(bool(hits), f"시각화보고서에서 {label} 문장을 찾지 못했습니다")
        for hit in hits:
            got = hit if isinstance(hit, tuple) else (hit,)
            for g, w in zip(got, wants):
                ok(near(g, w, tol), f"시각화보고서 {label}: {g} != 결과 {w}")

    every_viz(r"평균 (\d+\.\d)x", [depth["chr10_region"]["mean"]], 0.05,
              "타깃 평균 depth")
    every_viz(r"SNP precision (\d+\.\d+) / recall (\d+\.\d+), indel (\d+\.\d+) / (\d+\.\d+)",
              [snp["precision"], snp["recall"], indel["precision"], indel["recall"]], 0.0006,
              "정확도")

    # 화면에서 다룬 변이 좌표가 실제 결과에 있는 자리인지
    for pos in ("94781859", "94942290"):
        ok(pos in viz, f"시각화보고서에 PGx 변이 좌표 {pos} 가 없습니다")
    n_png = len(list((ROOT / "docs" / "igv").glob("*.png")))
    ok(viz.count("![") == n_png,
       f"보고서가 넣은 화면 {viz.count(chr(33) + chr(91))}장이 저장소의 {n_png}장과 다릅니다")

    # ── 시험 수가 문서와 맞는지 ──────────────────────────────────────
    # 사례를 더하면서 문서의 숫자를 같이 고치지 않으면 문서가 조용히 낡습니다.
    # 줄 모양으로 세면 들여쓰기가 다른 파일에서 빗나가므로 구문으로 셉니다.
    #
    # 숫자가 문서 어딘가에 있기만 하면 통과하게 두지 않습니다 - 다른 문장의 "3가지"
    # 같은 수에 우연히 걸려 넘어갑니다. 시험 수를 적는 문장만 골라 그 자리의 수를 봅니다.
    import ast as _ast
    _src = (ROOT / "scripts/numbers_selftest.py").read_text(encoding="utf-8")
    _cases = None
    for _node in _ast.parse(_src).body:
        if (isinstance(_node, _ast.Assign)
                and any(getattr(t, "id", "") == "CASES" for t in _node.targets)
                and isinstance(_node.value, (_ast.List, _ast.Tuple))):
            _cases = _node.value.elts
    ok(_cases is not None, "scripts/numbers_selftest.py 에서 CASES 를 찾지 못했습니다")
    _n_all = len(_cases or [])
    # 네 번째 칸이 기대값("잡힘" / "덮이지 않음")입니다
    _n_caught = sum(1 for _c in (_cases or [])
                    if len(getattr(_c, "elts", [])) >= 4
                    and getattr(_c.elts[3], "value", None) == "잡힘")
    _TOTAL_PAT = [r"역방향 시험 \((\d+)가지\)", r"(\d+)가지로 일부러",
                  r"`\s*\((\d+)가지\)"]
    _CAUGHT_PAT = [r"(\d+)가지가 보고", r"(\d+)가지 탐지"]
    _seen = 0
    for _rel in ["README.md", "SPEC.md"]:
        _doc = (ROOT / _rel).read_text(encoding="utf-8")
        for _pats, _want, _what in ((_TOTAL_PAT, _n_all, "시험 수"),
                                    (_CAUGHT_PAT, _n_caught, "탐지 수")):
            for _p in _pats:
                for _hit in re.findall(_p, _doc):
                    _seen += 1
                    ok(int(_hit) == _want,
                       f"{_rel} 의 {_what} {_hit} != 실제 {_want}")
    # 한 자리도 못 찾았다면 문장이 바뀐 것입니다. 그때는 이 검사가 아무것도 보지 않은
    # 셈이므로, 통과시키지 않고 멈춥니다.
    ok(_seen >= 2, f"문서에서 역방향 시험 수를 적은 문장을 {_seen}군데밖에 찾지 못했습니다")

    if bad:
        print(f"어긋난 항목 {len(bad)}건 (검사 {checks}개)")
        for b in bad:
            print("  -", b)
        return 1
    print(f"검사 {checks}개 전부 일치 (내부 재계산, 자동 생성 보고서 ↔ TSV, README 대조)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
