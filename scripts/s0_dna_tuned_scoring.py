#!/usr/bin/env python3
"""s0_dna_tuned_scoring.py — A: ClinVar 학습 가중치 → gnomAD 98만 창 스코어링

구조:
  1. 학습: ClinVar 34만(이진 라벨)·전 풀 릿지(λ=0.1)·402d 풀 — 가중치 w 학습
     (OOF CV로 검증 — 신기준 0.5518 재현 확인)
  2. 스캔: gnomAD chr1 97만 창(t4_full 동일 특징)에 w 적용 → 병원성 랭킹
"""

import json
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data/dna_poc"
CACHE = DATA / "track_cache"
CFG = ROOT / "config/pipeline_dna.toml"
OUT = ROOT / "output/dna_smoke"
LAM = 0.1


def toml_input(key, default):
    """pipeline_dna.toml [input] 경로"""
    for line in open(CFG):
        s = line.strip()
        if s.startswith(key + " ="):
            a = s.find('"')
            if a >= 0:
                b = s.find('"', a + 1)
                if b > a and s[a + 1:b]:
                    return s[a + 1:b]
            break
    return default


FASTA = str(ROOT / toml_input("fasta", "data/input/sample_hg38.fa"))
PHYLOP = toml_input("phylop", "data/tracks/hg38.phyloP100way.bw")
PHASTCONS = toml_input("phastcons", "data/tracks/hg38.phastCons100way.bw")
HITS_TMP = ROOT / (toml_input("gnomad_hits_tmp", "") or "data/dna_poc/gnomad_hits_tmp.jsonl")


def build_train_pool():
    """ClinVar 34만·402d 풀 """
    rows = [json.loads(l) for l in open(DATA / "clinvar_snv_windows_full.jsonl")]
    rows = [r for r in rows if r["label"] in ("PATHOGENIC", "BENIGN")
            and "N" not in r["window"]]
    y = np.array([1.0 if r["label"] == "PATHOGENIC" else 0.0 for r in rows])
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "p19", str(Path(__file__).resolve().parent / "s0_clinvar_windows.py"))
    p19 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(p19)
    X_base = p19.build_pool_numba(rows)

    import pyBigWig
    chrom_pos = {}
    for i, r in enumerate(rows):
        key = r["chrom"] if r["chrom"].startswith("chr") else "chr" + r["chrom"]
        chrom_pos.setdefault(key, []).append((i, r["pos"]))
    cons = np.zeros((len(rows), 2))
    for col, path in [(0, PHYLOP), (1, PHASTCONS)]:
        bw = pyBigWig.open(str(ROOT / path))
        for key, plist in chrom_pos.items():
            if key not in bw.chroms():
                continue
            dense = np.asarray(bw.values(key, 0, bw.chroms()[key], numpy=True))
            idxs = np.array([i for i, _ in plist])
            ps = np.array([p for _, p in plist])
            cons[idxs, col] = dense[ps - 1]
        bw.close()
    cons = np.nan_to_num(cons)
    c = (cons - cons.mean(axis=0)) / np.maximum(cons.std(axis=0), 1e-9)
    X = np.hstack([X_base, c])
    return X, y, rows


def ridge_fit_predict(Xtr, ytr, Xsc, lam=LAM):
    A = Xtr.T @ Xtr + lam * np.eye(Xtr.shape[1])
    w = np.linalg.solve(A, Xtr.T @ ytr)
    return w, Xsc @ w


def metrics(y, preds):
    ra = np.argsort(np.argsort(preds)).astype(float)
    rb = np.argsort(np.argsort(y)).astype(float)
    ra -= ra.mean(); rb -= rb.mean()
    den = np.sqrt((ra**2).sum() * (rb**2).sum())
    cv = float((ra*rb).sum()/den) if den else 0.0
    order = np.argsort(-preds)
    r1 = y[order[:len(y)//100]].mean() / y.mean()
    r10 = y[order[:len(y)//10]].mean() / y.mean()
    return cv, r1, r10


def build_scan_windows():
    """gnomAD chr1 97만 창 — t4_full_scale CP1~2 동일(dedupe·ClinVar 배제)."""
    import gzip
    hits = [json.loads(l) for l in open(str(HITS_TMP))]
    seen = set()
    uniq = []
    for h in hits:
        if h["pos"] in seen:
            continue
        seen.add(h["pos"])
        uniq.append(h)
    clin_keys = set()
    for l in open(DATA / "clinvar_snv_windows_full.jsonl"):
        r = json.loads(l)
        if r["label"] in ("PATHOGENIC", "BENIGN") and r["chrom"] in ("1", "chr1"):
            clin_keys.add(r["pos"])
    targets = [h for h in uniq if h["pos"] not in clin_keys]
    parts, in1 = [], False
    # FASTA 포맷 판정 — gzip/bgz(마법 1f 8b)면 gzip.open, 평문이면 open
    with open(FASTA, "rb") as probe:
        magic = probe.read(2)
    fopen = gzip.open(FASTA, "rt") if magic == b"\x1f\x8b" else open(FASTA, "rt")
    with fopen as f:
        for line in f:
            if line[0] == ">":
                if in1:
                    break
                in1 = line.startswith(">1")
                continue
            if in1:
                parts.append(line.strip())
    seq = "".join(parts).upper()
    W = 50
    windows = []
    hit_map = {h["pos"]: (h["ref"], h["alt"], h["af"]) for h in targets}
    for p, (ref, alt, af) in hit_map.items():
        if p - W < 1 or p + W > len(seq):
            continue
        w = seq[p - 1 - W:p] + seq[p:p + W]
        if "N" in w:
            continue
        windows.append({"pos": p, "ref": ref, "alt": alt, "af": af, "window": w})
    return windows


def build_scan_pool(windows, mu, sd):
    """스캔 풀 402d — 학습과 동일 구조·학습 통계(mu·sd)로 표준화."""
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "p19", str(Path(__file__).resolve().parent / "s0_clinvar_windows.py"))
    p19 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(p19)
    X_base = p19.build_pool_numba(windows)

    import pyBigWig
    pos_arr = np.array([w["pos"] for w in windows], dtype=np.int64)
    cons = np.zeros((len(windows), 2))
    for col, path in [(0, PHYLOP), (1, PHASTCONS)]:
        bw = pyBigWig.open(str(ROOT / path))
        dense = np.asarray(bw.values("chr1", 0, bw.chroms()["chr1"], numpy=True))
        bw.close()
        cons[:, col] = dense[pos_arr - 1]
    cons = np.nan_to_num(cons)
    cons_z = (cons - mu) / np.maximum(sd, 1e-9)
    return np.hstack([X_base, cons_z]), pos_arr


def main():
    t_all = time.perf_counter()
    log = {}

    # 1. 학습
    t0 = time.perf_counter()
    X, y, rows = build_train_pool()
    # cons 2열만 선 표준화(평균 0)·서열 394열 RAW → mu 전부 0.
    # 스캔은 학습 cons 통계(mu_c·sd_c)로 동일 표준화(223행).
    mu = np.zeros(X.shape[1])
    # OOF 5-fold CV로 품질 측정
    rng = np.random.default_rng(0)
    idx = rng.permutation(len(y))
    gs = np.array_split(idx, 5)
    preds = np.zeros(len(y))
    for f in gs:
        tr = np.setdiff1d(idx, f)
        w_f, p_f = ridge_fit_predict(X[tr], y[tr], X[f])
        preds[f] = p_f
    cv, r1, r10 = metrics(y, preds)
    log["train"] = {"n": len(y), "dims": X.shape[1], "cv": round(cv, 4),
                    "recall1": round(r1, 3), "recall10": round(r10, 3),
                    "s": round(time.perf_counter() - t0, 1)}
    print(f"[train] CV {cv:.4f}·recall {r1:.2f}/{r10:.2f}")

    # 전체 데이터로 최종 재학습 — 서빙용 계수 저장
    w_full, _ = ridge_fit_predict(X, y, X[:1])
    np.save(OUT / "p31_weights.npy", w_full)
    log["weights_saved"] = str(OUT / "p31_weights.npy")

    # 스캔풀 탐색 섹션은 FASTA+hits_tmp 필요 — 평가데이터 단계 산출이라 [B] 시점
    # 부재가 정상 → 없으면 생략(가중치 저장은 완료·정상 종료).
    if not (Path(FASTA).exists() and HITS_TMP.exists()):
        log["scan_pool"] = {"skipped": "FASTA/hits_tmp 없음 — 평가데이터 단계에서 생성"}
        log["total_s"] = round(time.perf_counter() - t_all, 1)
        json.dump(log, open(OUT / "p31_result.json", "w"), indent=1, ensure_ascii=False)
        print("[scan_pool] 생략 — FASTA/hits_tmp 없음 (가중치 저장 완료)")
        return

    # 2. 스캔 풀 구축
    t0 = time.perf_counter()
    windows = build_scan_windows()
    # 보존도 표준화 통계 — 학습 cons 기준
    # (build_train_pool의 cons 재계산 비용 절감: 재학습 시점 평균/표준편차 저장 필요)
    # 간단화: 스캔 cons를 학습 cons와 동일 표준화 — cons 통계 재계산
    import pyBigWig
    chrom_pos = {}
    for i, r in enumerate(rows):
        key = r["chrom"] if r["chrom"].startswith("chr") else "chr" + r["chrom"]
        chrom_pos.setdefault(key, []).append((i, r["pos"]))
    cons_tr = np.zeros((len(rows), 2))
    for col, path in [(0, PHYLOP), (1, PHASTCONS)]:
        bw = pyBigWig.open(str(ROOT / path))
        for key, plist in chrom_pos.items():
            if key not in bw.chroms():
                continue
            dense = np.asarray(bw.values(key, 0, bw.chroms()[key], numpy=True))
            idxs = np.array([i for i, _ in plist])
            ps = np.array([p for _, p in plist])
            cons_tr[idxs, col] = dense[ps - 1]
        bw.close()
    cons_tr = np.nan_to_num(cons_tr)
    mu_c = cons_tr.mean(axis=0)
    sd_c = cons_tr.std(axis=0)
    Xsc, pos_arr = build_scan_pool(windows, mu_c, sd_c)
    log["scan_pool"] = {"n": len(windows), "dims": Xsc.shape[1],
                        "s": round(time.perf_counter() - t0, 1)}
    print(f"[scan_pool] {len(windows)}·{Xsc.shape[1]}d — {log['scan_pool']['s']}s")

    # 3. 스코어링
    t0 = time.perf_counter()
    scores = Xsc @ w_full
    finite = int(np.isfinite(scores).sum())
    order = np.argsort(-scores)
    top = order[:len(order) // 100]
    # 탐색적 보고 — 상위 1%의 ClinVar 병원성 10kb 근접
    clin_patho = {(r["chrom"] if r["chrom"].startswith("chr") else "chr" + r["chrom"],
                   r["pos"]) for r in rows if r["label"] == "PATHOGENIC"}
    patho_chr1 = sorted([p for c, p in clin_patho if c == "chr1"])
    import bisect
    near = 0
    for i in top:
        p = pos_arr[i]
        j = bisect.bisect_left(patho_chr1, p)
        best = 10**9
        for jj in (j - 1, j):
            if 0 <= jj < len(patho_chr1):
                best = min(best, abs(patho_chr1[jj] - p))
        if best <= 10_000:
            near += 1
    log["score"] = {"finite": finite, "nan": len(scores) - finite,
                    "score_max": round(float(np.nanmax(scores)), 3),
                    "top1pct": len(top), "near_clinvar_patho_10kb": near,
                    "near_pct": round(near / max(1, len(top)) * 100, 1),
                    "s": round(time.perf_counter() - t0, 1)}
    log["total_s"] = round(time.perf_counter() - t_all, 1)
    log["preregistered"] = {
        "(a) 학습 CV ≥ 0.5418": "PASS" if cv >= 0.5418 else "FAIL",
        "(b) 스코어 유한·상위 출력": "PASS" if finite == len(scores) else "FAIL",
        "(c) 스캔 ≤ 5분": "PASS" if log["total_s"] <= 300 else "FAIL",
    }
    json.dump(log, open(OUT / "p31_result.json", "w"), indent=1, ensure_ascii=False)
    # 상위 100좌표 저장
    json.dump({"top100": [{"pos": int(pos_arr[i]),
                           "score": round(float(scores[i]), 3),
                           "af": windows[i]["af"]} for i in top[:100]]},
              open(OUT / "p31_top100.json", "w"), indent=1)
    print(json.dumps(log, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()

    