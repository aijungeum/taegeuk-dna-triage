#!/usr/bin/env bash
# run.sh — 태극 DNA 스크리닝 파이프라인 (엔트리포인트)
#
# 사용:
#   ./run.sh              # 전수 스캔 — gnomAD 24염색체 
#   ./run.sh smoke        # smoke — 샘플 데이터 4단계·전 단계 10초 이내 (검증 게이트)
#   ./run.sh <config>     # 유저 파이프라인 — 임의 VCF.bgz를 지정 config로 스코어링
#   ./run.sh clean        # 중간산출물 제거 — 다음 테스트가 6단계 전체 재실행 (~695초)
#
# 파이프라인 전체 지도 (최초 구축 시 실행 순서):
#   pipeline_dna.toml — 파이프라인 설정
#   [전제] 보존도 트랙 bigWig 2종 — data/tracks/ (toml [input] 참조·[B]에서 소비)
#   [A] 학습재료 생성: 서열 윈도우 파싱
#       scripts/s0_clinvar_windows.py
#       in : ClinVar
#            data/dna_poc/variant_summary.txt.bgz (492M)
#            Homo_sapiens.GRCh38.dna.primary_assembly.fa.bgz
#       out: data/dna_poc/clinvar_snv_windows_full.jsonl (113.3M·34만 윈도우)
#   [B] 태극 가중치 생성:
#       scripts/s0_dna_tuned_scoring.py
#       in : data/dna_poc/clinvar_snv_windows_full.jsonl + 보존도 트랙 2종
#       out: config/weights/{on_off.npy·flag4} — dna 채널은 기존 dna_gain.npy 또는 엔진 내장
#       스코어: fitness = (on−off) + dna + 4d
#   [입력] 평가(분석 대상) 데이터:
#       user data : toml [input].fasta/vcf 지정
#       샘플 데이터: 비어 있으면 scripts/s1_gen_sample_data.py 자동 생성 (시드 고정 결정론)
#   [확보] gnomAD hits 확인 — toml [data].gnomad_hits 존재만 판정
#       부재 시: 알림+확보 스크립트 안내 (helper·사용자 수동 실행·수 시간)
#   [빌드] 엔진빌드 3종: dna_scan·window_extract(엔진) + vcf_extract(tool)
#   [스코어링] 전 염색체 스코어링 (엔진)
#       [2] 파싱(VCF→hits) → [2.5] 서열 윈도우 추출(101bp)
#       → [3] 인코딩+스코어링(72슬롯 3채널+4d·엔진 dna_scan) → [4] 선별(상위 1%)
#       전 염색체: 24종 분할 → 병렬 스코어링 → 병합
#
# 결과:
#   전수      : 중간 산출 output/dna_fullscan/{hits_chr·windows_chr·scores_chr·pool_chr·fullscan_report}
#               최종 스코어 output/dna_run/scores.jsonl · 상위 1% output/dna_run/top1pct.bed
#   유저     : output/dna_run/{hits·pool·scores·top1pct} + 콘솔 요약
#   smoke    : /tmp/taegeuk-dna-smoke (임시 — 프로젝트 미저장) + 콘솔 요약
#   ※ dna_run/{scores.jsonl·top1pct.bed}은 최신 스코어링 산출(모드 무관·최신 실행이 기록)
#
# 순서:
#   - [1] 환경 점검 → [2] 파싱(Rust) → [2.5] 서열 윈도우 추출 → [3] 인코딩+스코어링 → [4] 선별
#     (전수: [2] 파싱 생략(hits_all 확보)·[2.5]+[3]을 염색체별 병렬 처리)
#
# 유저 입력 프로토콜: config/README.md §pipeline_dna.toml 참조.

set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

log() { printf '\n[%s] %s\n' "$(date +%H:%M:%S)" "$*"; }
fail() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
timer() { # timer <label> <cmd...> — 단계 시간 측정·10초 초과 경고
    local label="$1"; shift
    local t0=$(date +%s.%N)
    "$@"
    local rc=$?
    local el=$(echo "$(date +%s.%N) - $t0" | bc)
    local flag="OK"; awk "BEGIN{exit !($el > 10)}" && flag="OVER"
    printf '[%s] %.2fs %s\n' "$label" "$el" "$flag"
    return $rc
}
toml_get() { # toml_get <key> — 값 추출 (인라인 주석 제거 → 따옴표 값 또는 원값)
    local key="$1"
    awk -v key="$key" '$0 ~ "^"key"[ ]*=" {
        sub(/[ ]*#.*/, ""); sub(/^[^=]*= */, ""); sub(/[ ]*$/, "");
        if (match($0, /"[^"]*"/)) print substr($0, RSTART+1, RLENGTH-2);
        else print $0;
        exit
    }' "$CFG"
}

# ══ 경로 정의 — pipeline_dna.toml에 없는 경로만 상수 ═══════════
# toml에 있는 경로([input]·[data]·[output]·[weights])는 상수화하지 않는다 — toml_get으로 읽는다.
# (공통) toml 자체 경로
CFG_DEF="$ROOT/config/pipeline_dna.toml"
# [B] 가중치 생성 — 학습본 임시 디렉토리 (toml 미정의)
LEARN_OUT="$ROOT/output/dna_smoke"
# [평가데이터] 샘플 기본 경로 — toml [input] 빈 값 폴백 (toml 미정의)
SAMPLE_FASTA="data/input/sample_hg38.fa"
SAMPLE_VCF="data/input/sample.vcf.bgz"
# [빌드] 바이너리 3종 — toml 미정의
ENGINE="$ROOT/taegeuk-bio-engine/target/release/dna_scan"
WINDOW_EXTRACT="$ROOT/taegeuk-bio-engine/target/release/window_extract"
READER="$ROOT/tool/track-reader/target/release/vcf_extract"
# [스코어링] 전 염색체 — 중간 산출 (toml 미정의·정본 입력은 toml [data] 참조)
OUT_FULLSCAN="$ROOT/output/dna_fullscan"

# ── 모드 판정 ─────────────────────────────────────────────────
#   (인자 없음)=전수 · smoke=검증 게이트 · 그 외=유저 config 경로
MODE="${1:-full}"
case "$MODE" in
    full|smoke|clean) CFG="$CFG_DEF" ;;
    *)
        # config 경로 — 절대/상대 모두 허용(상대는 루트 기준)
        if [[ "$MODE" == /* ]]; then CFG="$MODE"; else CFG="$ROOT/$MODE"; fi
        [ -f "$CFG" ] || fail "config 없음: $CFG (smoke·full 또는 config 경로 지정)"
        MODE=user
        ;;
esac

# ── [clean] 다음 테스트가 6단계 전체를 처음부터 실행하도록 중간산출물 제거 ──
#   목적: 다음 테스트가 가능하게 중간산출물 제거 (사용자 확정)
#   삭제 = 스코어링 산출 + 학습재료 + 재학습 가능 가중치(on_off) + 샘플
#          — 재실행 소요: [A]607+[B]63.7+샘플 0.146+빌드확인 9.1+스코어링 24 ≈ 695초
#          · 유지: 보존 가중치(dna_gain·flag4·flag4_meta — 재학습 불가)·
#            외부 불변(트랙·gnomAD 원본·hits 정본·참조 유전체)·바이너리
#   gnomAD hits도 지우려면 확보 스크립트 재실행 후 수동 삭제(데이터 부재 알림 참조)
if [ "$MODE" = "clean" ]; then
    log "[clean] 중간산출물 제거 — 다음 테스트가 6단계 전체 재실행"
    rm -rf "$OUT_FULLSCAN" /tmp/taegeuk-dna-smoke
    rm -rf "$ROOT/$(dirname "$(toml_get scores)")"
    rm -f "$ROOT/$(toml_get clinvar_windows)" "$ROOT/$SAMPLE_FASTA" "$ROOT/$SAMPLE_VCF"
    rm -f "$ROOT/$(toml_get on_off)"
    log "  삭제: 스코어링 산출(dna_fullscan·dna_run)·학습재료·on_off 가중치·샘플·smoke tmp"
    log "  유지: dna_gain·flag4·flag4_meta(보존 가중치)·외부 불변·바이너리"
    log "  완료 — ./run.sh 재실행 시 6단계 전체 재생성 (~695초)"
    exit 0
fi

# ── [전제] 보존도 트랙 bigWig 2종 — toml [input] 참조 ──────────
log "[전제] 보존도 트랙 확인"
PHYLOP=$(toml_get phylop)
PHASTCONS=$(toml_get phastcons)
for t in "$PHYLOP" "$PHASTCONS"; do
    if [ -n "$t" ] && [ ! -f "$ROOT/$t" ]; then
        log "  트랙 없음: $t — [B] 재학습 시에만 필요·현재는 엔진 내장 가중치로 동작"
    fi
done
log "  phylop=$PHYLOP · phastcons=$PHASTCONS"

# ── [A] 학습재료 생성 — 산출물 없으면 최초 1회 ─────────────────
# [A] 학습재료 생성: 서열 윈도우 파싱 (ClinVar → 창 JSONL)
# 입출력 경로 — toml [data] 참조
WIN_FULL=$(toml_get clinvar_windows)
CLINVAR_SUMMARY=$(toml_get clinvar_summary)
GRCH38_FA=$(toml_get grch38_fa)
if [ ! -s "$ROOT/$WIN_FULL" ]; then
    log "[A] 학습재료 생성 — 서열 윈도우 파싱 (scripts/s0_clinvar_windows.py)"
    log "    in : ClinVar $CLINVAR_SUMMARY (492M) + $GRCH38_FA"
    env -u PYTHONPATH uv run --with numpy --with numba python3 \
        "$ROOT/scripts/s0_clinvar_windows.py"
    [ -s "$ROOT/$WIN_FULL" ] || fail "학습재료 생성 실패: $WIN_FULL"
    log "    out: $ROOT/$WIN_FULL ($(du -h "$ROOT/$WIN_FULL" | cut -f1))"
fi

# ── [B] 가중치 생성 — 산출물 없으면 최초 1회 ───────────────────
# [B] 가중치 생성: ClinVar 서열 윈도우 34만개 학습한 가중치
# gate·복사 대상 경로는 toml [weights].on_off 참조
W_ONOFF=$(toml_get on_off)
if [ ! -s "$ROOT/$W_ONOFF" ]; then
    log "[B] 가중치 생성 — ClinVar 서열 윈도우 34만 학습"
    log "    in : $WIN_FULL + 보존도 트랙 2종"
    env -u PYTHONPATH uv run --with numpy --with numba --with pyBigWig python3 \
        "$ROOT/scripts/s0_dna_tuned_scoring.py"
    # 학습본(output/dna_smoke/p31) → config/weights 복사 (항목 220 절차)
    # dna 채널(s3_gbm_to_taegeuk·항목 300 사용자 삭제)은 재학습 제외 —
    # 기존 dna_gain.npy 유지 또는 엔진 내장 DNA_SLOTS 폴백
    mkdir -p "$ROOT/config/weights"
    cp "$LEARN_OUT/p31_weights.npy" "$ROOT/$W_ONOFF"
    # flag4·meta — 학습본에 없으면 엔진 내장 기본값 사용 (파일 유무 판정은 아래 단계)
    [ -f "$LEARN_OUT/p61_flag4.npy" ] && cp "$LEARN_OUT/p61_flag4.npy" "$ROOT/config/weights/flag4.npy" || true
    [ -f "$LEARN_OUT/p61_4d_meta.json" ] && cp "$LEARN_OUT/p61_4d_meta.json" "$ROOT/config/weights/flag4_meta.json" || true
    [ -s "$ROOT/$W_ONOFF" ] || fail "가중치 생성 실패: config/weights/ 확인"
    log "    out: config/weights/*"
fi

# ── [평가데이터] user data / 샘플 데이터 ──────────────────────
# full 모드는 data/dna_poc 정본 입력 사용·smoke/user는 toml [input] 해석
log "[평가데이터] 입력 결정"
VCF=""; FASTA=""
if [ "$MODE" != "full" ]; then
    FASTA=$(toml_get fasta); VCF=$(toml_get vcf)
    # 빈 값 = 유저 데이터 미지정 — 샘플 기본 경로 사용 (아래에서 자동 생성)
    [ -z "$FASTA" ] && FASTA="$SAMPLE_FASTA"
    [ -z "$VCF" ] && VCF="$SAMPLE_VCF"
    if [ ! -f "$ROOT/$FASTA" ] || [ ! -f "$ROOT/$VCF" ]; then
        log "  샘플 데이터 없음 — 자동 생성 (scripts/s1_gen_sample_data.py·시드 고정 결정론)"
        env -u PYTHONPATH uv run python3 "$ROOT/scripts/s1_gen_sample_data.py" || fail "샘플 생성 실패"
    fi
    [ -f "$ROOT/$FASTA" ] || fail "FASTA 없음: $FASTA (config [input].fasta 확인)"
    [ -f "$ROOT/$VCF" ] || fail "VCF 없음: $VCF (config [input].vcf 확인)"
    log "  FASTA=$FASTA · VCF=$VCF"
else
    log "  full 모드 — data/dna_poc 정본 입력 사용"
fi

# ── [확보] gnomAD hits — full 모드 입력·데이터 부재 시 알림(수동 확보) ──
# 확보 스크립트는 helper(사전 준비) — run.sh는 데이터 존재만 판정·자동 다운로드 안 함
GNOMAD_GENOMES=$(toml_get gnomad_genomes)
GNOMAD_HITS=$(toml_get gnomad_hits)
if [ "$MODE" = "full" ] && [ ! -s "$ROOT/$GNOMAD_HITS" ]; then
    fail "DNA 데이터 없음: $GNOMAD_HITS
    확보 스크립트 실행(수 시간 소요·524GB):
      env -u PYTHONPATH uv run --with requests python3 $ROOT/$(toml_get fetch_script)"
fi

# ── [빌드] 엔진빌드 3종 — 바이너리 없으면 cargo 빌드 ───────────
log "[빌드] 엔진빌드 확인"
[ -x "$ENGINE" ] || (log "  dna_scan 빌드..." && cargo build --release --manifest-path "$ROOT/taegeuk-bio-engine/Cargo.toml" -q)
[ -x "$WINDOW_EXTRACT" ] || (log "  window_extract 빌드..." && cargo build --release --manifest-path "$ROOT/taegeuk-bio-engine/Cargo.toml" -q)
[ -x "$READER" ] || (log "  vcf_extract 빌드..." && cargo build --release --manifest-path "$ROOT/tool/track-reader/Cargo.toml" -q)

# ── [스코어링] 전 염색체 스코어링 (엔진) ───────────────────────
if [ "$MODE" = "full" ]; then
    # ════════════════════════════════════════════════════════════
    # 전수 스캔 — 24염색체 전수 스코어링 실증 (항목 274·사전 등록)
    # 사전 등록:
    #   (a) 전체 파이프라인 ≤ 60분 (다운로드 제외 — 이미 완료)
    #   (b) 스코어 유한 (NaN 0)·상위 1% 좌표 출력
    #   (c) 염색체별 밀도 6~7% 일반화 확인 (chr1 6.6% 앵커 대비 ±30% 이내)
    #   (d) 처리량 기록 — "수개월→24분" 주장의 전수 실측
    # ════════════════════════════════════════════════════════════
    FASTA="$ROOT/$(toml_get ref_fa_plain)"
    HITS_ALL="$ROOT/$(toml_get gnomad_hits)"
    OUT="$OUT_FULLSCAN"        # 중간 산출 (염색체별 분할 파일) — toml 미정의
    # 최종 산출 경로 — toml [output].scores·top1pct 참조
    FINAL_SCORES="$ROOT/$(toml_get scores)"
    FINAL_TOP="$ROOT/$(toml_get top1pct)"
    # 스코어링 가중치 — toml [weights] 참조
    W_ONOFF=$(toml_get on_off); W_DNA=$(toml_get dna); W_FLAG4_META=$(toml_get flag4_meta)
    mkdir -p "$OUT" "$(dirname "$FINAL_SCORES")" "$(dirname "$FINAL_TOP")"
    CHROMS=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y)
    START=$(date +%s)

    # ── [1] 염색체별 분할 ──────────────────────────────────────
    log "[1] hits 염색체 분할 (13.03M)"
    python3 - "$HITS_ALL" "$OUT" <<'PYEOF'
import json, sys
from collections import defaultdict
parts = defaultdict(list)
with open(sys.argv[1]) as f:
    for line in f:
        r = json.loads(line)
        parts[r["chrom"]].append(line)
for c, lines in parts.items():
    with open(f"{sys.argv[2]}/hits_{c}.jsonl", "w") as out:
        out.writelines(lines)
print(f"  분할 완료: {len(parts)} 염색체")
PYEOF

    # ── [2] 염색체별 서열 윈도우 추출+스코어링 (병렬·6동시) ───────────────
    # macOS bash 3.2 호환 — wait 배리어 방식 (wait -n 없음)
    log "[2] 염색체별 스코어링 (병렬)"
    N=0
    for c in "${CHROMS[@]}"; do
        (
          H="$OUT/hits_chr$c.jsonl"
          W="$OUT/windows_chr$c.jsonl"
          S="$OUT/scores_chr$c.jsonl"
          T0=$(date +%s)
          "$WINDOW_EXTRACT" --hits "$H" --fasta "$FASTA" --out "$W" 2>/dev/null
          "$ENGINE" scan --hits "$W" --fasta "$FASTA" \
              --pool "$OUT/pool_$c.npy" --scores "$S" \
              --weights "$ROOT/$W_ONOFF" \
              --dna "$ROOT/$W_DNA" \
              --flag4 "$ROOT/$W_FLAG4_META" 2>/dev/null
          T1=$(date +%s)
          printf '[chr%s] %ds · %s 창\n' "$c" "$((T1-T0))" "$(wc -l < "$S" | tr -d ' ')"
        ) &
        N=$((N+1))
        if [ "$N" -ge 6 ]; then
          wait
          N=0
        fi
    done
    wait
    log "  전 염색체 스코어링 완료"

    # ── [3] 병합·선별·밀도 리포트 — 최종 산출은 dna_run ─────────
    log "[3] 병합·선별·밀도"
    cat "$OUT"/scores_chr*.jsonl > "$FINAL_SCORES"
    "$ENGINE" select --scores "$FINAL_SCORES" --top-pct 1.0 \
        --out "$FINAL_TOP"
    python3 - "$OUT" <<'PYEOF'
import json, sys, glob
from pathlib import Path
out = Path(sys.argv[1])
# 밀도: 염색체별 전체 창 수·상위 1% 수 (근접 프록시는 ClinVar 좌표로 별도 계산)
report = {"per_chrom": {}, "total_s": None}
tot = 0
for sf in sorted(glob.glob(str(out / "scores_chr*.jsonl"))):
    c = Path(sf).stem.replace("scores_", "")
    n = sum(1 for _ in open(sf))
    tot += n
    report["per_chrom"][c] = n
report["total_windows"] = tot
(out / "fullscan_report.json").write_text(json.dumps(report, indent=1))
print(f"  총 {tot:,} 창 스코어링 — 리포트 저장")
PYEOF

    END=$(date +%s)
    log "──────────────────────────────"
    log "총 소요 $(( (END-START)/60 ))분 $(( (END-START)%60 ))초"
    log "최종 스코어: $FINAL_SCORES ($(wc -l < "$FINAL_SCORES" | tr -d ' ') 창)"
    log "상위 1% 선별: $FINAL_TOP ($(wc -l < "$FINAL_TOP" | tr -d ' ') 좌표)"
    exit 0
fi

# ══════════════════════════════════════════════════════════════
# smoke·유저 스코어링 — config 4단계 (각 단계 10초 이내)
# ══════════════════════════════════════════════════════════════

# smoke 산출은 임시 데이터 — 프로젝트 밖 /tmp 저장 (유저 모드는 toml [output] 경로)
if [ "$MODE" = "smoke" ]; then
    OUT_BASE="/tmp/taegeuk-dna-smoke"
else
    OUT_BASE="$ROOT"
fi

HITS=$(toml_get hits); POOL=$(toml_get pool); SCORES=$(toml_get scores)
TOP=$(toml_get top1pct); MIN_AF=$(toml_get min_af); TOP_PCT=$(toml_get top_pct)
W_ONOFF=$(toml_get on_off); W_DNA=$(toml_get dna); W_FLAG4=$(toml_get flag4)

# smoke: 산출 파일명 고정 — OUT_BASE에 평면 저장 (toml [output] 무시·임시)
if [ "$MODE" = "smoke" ]; then
    HITS="hits.jsonl"; POOL="pool.npy"; SCORES="scores.jsonl"; TOP="top1pct.bed"
    mkdir -p "$OUT_BASE"
fi
mkdir -p "$(dirname "$OUT_BASE/$HITS")" "$(dirname "$OUT_BASE/$SCORES")"

# 가중치 존재 여부 판정 — 있으면 엔진에 경로 전달, 없으면 엔진 내부값
W_ARGS=()
if [ -f "$ROOT/$W_ONOFF" ] && [ -f "$ROOT/$W_DNA" ]; then
    log "  가중치: config/weights 사용 (${W_ONOFF}·${W_DNA})"
    W_ARGS=(--weights "$ROOT/$W_ONOFF" --dna "$ROOT/$W_DNA")
else
    log "  가중치: config에 없음 — 엔진 내부 기본값 사용"
fi
if [ -f "$ROOT/$W_FLAG4" ]; then
    W_ARGS+=(--flag4 "$ROOT/$W_FLAG4")
    log "  4d 플래그: $W_FLAG4 사용"
else
    log "  4d 플래그: 없음 — 엔진 내부 기본 계수 사용"
fi

log "  VCF=$VCF · min_af=$MIN_AF · top=$TOP_PCT%"

# ── [2] 파싱 (Rust) ────────────────────────────────────────────
log "[2] 파싱 — VCF.bgz → hits.jsonl"
timer "S2 파싱" "$READER" "$ROOT/$VCF" "$OUT_BASE/$HITS" --min-af "$MIN_AF"
NHITS=$(wc -l < "$OUT_BASE/$HITS" | tr -d ' ')
log "  hits: $NHITS 변이"

# ── [2.5] 서열 윈도우 추출 — FASTA에서 101bp 창 부착 ──────────────────────
log "[2.5] 서열 윈도우 추출 — FASTA → 101bp window"
timer "S2.5 서열 윈도우 추출" "$WINDOW_EXTRACT" --hits "$OUT_BASE/$HITS" --fasta "$ROOT/$FASTA" --out "$OUT_BASE/$HITS.win"

# ── [3] 인코딩+스코어링 ────────────────────────────────────────
log "[3] 인코딩+스코어링 — 72슬롯 3채널+4d 내적"
timer "S3 스코어링" "$ENGINE" scan \
    --hits "$OUT_BASE/$HITS.win" --fasta "$ROOT/$FASTA" \
    --pool "$OUT_BASE/$POOL" --scores "$OUT_BASE/$SCORES" \
    "${W_ARGS[@]+"${W_ARGS[@]}"}"

# ── [4] 선별·리포트 ────────────────────────────────────────────
log "[4] 선별·리포트 — 상위 $TOP_PCT%"
timer "S4 선별" "$ENGINE" select \
    --scores "$OUT_BASE/$SCORES" --top-pct "$TOP_PCT" --out "$OUT_BASE/$TOP"

NSCORES=$(wc -l < "$OUT_BASE/$SCORES" | tr -d ' ')
NTOP=$(wc -l < "$OUT_BASE/$TOP" | tr -d ' ')
log "──────────────────────────────────────────────"
log "최종 결과"
log "  입력 변이:   $NHITS"
log "  스코어링:    $NSCORES 창"
log "  선별 대상:   $NTOP (상위 $TOP_PCT%) — $TOP"
[ "$MODE" = "smoke" ] && log "  smoke 산출:  $OUT_BASE (임시 — 프로젝트 미저장)"
log "  유저 후속 진행: 습식 검증 또는 CADD 2단계 정밀 판정"
log "──────────────────────────────────────────────"
