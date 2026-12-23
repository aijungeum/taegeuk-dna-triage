#!/usr/bin/env python3
"""fullscan_report.py — 전수 스코어링 밀도 리포트 (염색체별)"""
import bisect
import glob
import json
from pathlib import Path

OUT = Path("output/dna_fullscan")

ppos = {}
for l in open("data/dna_poc/clinvar_snv_windows_full.jsonl"):
    r = json.loads(l)
    if r["label"] == "PATHOGENIC":
        ppos.setdefault(r["chrom"], []).append(r["pos"])
for c in ppos:
    ppos[c].sort()

rows = []
tot_n = tot_k = tot_near = 0
for sf in sorted(glob.glob(str(OUT / "scores_chr*.jsonl"))):
    c = Path(sf).stem.replace("scores_", "")   # "chr1"
    key = c[3:]
    lst = []
    for line in open(sf):
        p = line.rstrip("\n").split("\t")
        lst.append((int(p[2]), int(p[1])))
    lst.sort(reverse=True)
    k = max(1, len(lst) // 100)
    top = sorted(pos for _, pos in lst[:k])
    arr = ppos.get(key, [])
    near = sum(1 for p in top
               if bisect.bisect_right(arr, p + 10000) > bisect.bisect_left(arr, p - 10000))
    dens = near / k * 100
    rows.append({"chrom": c, "windows": len(lst), "top1pct": k,
                 "near_patho_10kb": near, "density_pct": round(dens, 1)})
    tot_n += len(lst); tot_k += k; tot_near += near

big = [r["density_pct"] for r in rows if r["windows"] > 50000]
report = {
    "total_windows": tot_n, "total_top1pct": tot_k,
    "total_near": tot_near, "density_overall": round(tot_near / tot_k * 100, 1),
    "density_bigchrom_mean": round(sum(big) / len(big), 1),
    "density_bigchrom_range": [min(big), max(big)],
    "per_chrom": rows,
}
(OUT / "density_report.json").write_text(json.dumps(report, indent=1))
for r in rows:
    print(f"  {r['chrom']}: {r['windows']:,} 창 · 상위1% {r['top1pct']:,} · "
          f"밀도 {r['density_pct']}%")
print(f"\n전체 밀도 {report['density_overall']}% · 대형 염색체 평균 "
      f"{report['density_bigchrom_mean']}% ({report['density_bigchrom_range']})")
