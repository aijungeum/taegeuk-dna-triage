# 🧬 Taegeuk DNA Triage (`taegeuk-dna-triage`)

> **From Lookup to Compute: Deterministic Whole-Genome Variant Pre-Screening at 1% Budget**  
> **룩업에서 계산으로: 외부 주석 조회 0건 · 전 염색체 24초 · 비트 수준 재현성을 갖춘 1차 변이 스크리닝 엔진**

[Deterministic — MD5 byte-identical]
[Runtime Lookup — 0 external queries]
[Throughput — 24s for 13.03M windows]
[Hardware — single workstation]


* **Author:** KYG (https://aijungeum.com) <aijungeum@gmail.com> 
* **Date:** 2026.12.23
* **License:** MIT
* **Papers:** [한국어 논문](./paper/PAPER_DNA_SCREENING.md) | [English Paper](./paper/PAPER_DNA_SCREENING_EN.md)

---

## 💡 왜 태극 결정론 엔진인가? (Why Taegeuk?)

유전체 변이 해석의 표준 도구(VEP, CADD 등)와 실무의 I/O 완화 전략(사전 계산된 컴팩트 테이블: CADD 81GB, VarNote 6GB, allelix 5.8GB, gnomAD sites ~104GB)은 모두 **외부 주석 DB 및 인덱스 파일 조회(Lookup)**에 의존합니다.

`taegeuk-dna-triage`는 **"무거운 원본을 가벼운 인덱스로 줄여 빠르게 조회하자"**는 기존 방식을 넘어, **1차 선별 자체를 서열 기반의 순수 정수 연산(Compute)으로 전환**했습니다.

* **🚫 주석·룩업 0건 (Zero Lookup):** 런타임 입력은 오직 `101bp 서열 창`뿐입니다. 수십~100GB의 외부 DB 유지보수가 필요 없으며, 테이블에 없는 신규(Unindexed) 좌표도 즉시 스코어링합니다.
* **⚡ 전수 처리 24초 (Interactive Speed):** gnomAD v4.1 24개 염색체 전수(1,303만 서열 윈도우) 스코어링을 단일 워크스테이션에서 **24초** 만에 완료합니다 (원본 524GB VCF 파싱 포함 약 5분 내외).
* **🎯 필터와 스코어러의 통합 (1-Pass Triage):** 단순 Pass/Fail 필터링이 아닌, ClinVar 34만 라벨 및 GBM 비선형 교차항이 증류된 학습 스코어로 전수를 랭킹하여 **상위 1%(130,352 좌표)**를 단일 패스로 추출합니다.
* **💰 후속 분석 예산 ~92% 절감:** 상위 1% 선별 좌표의 병원성 근접 밀도 **평균 7.6% (기준선 2.0% 대비 3.8배)**를 전수 실측으로 보증하여, 고비용 2차 정밀 해석(VEP, CADD, 습식 검증) 비용을 극적으로 줄입니다.
* **🔒 비트 수준 결정론 재현 (MD5 Identical):** GPU나 부동소수점 오차 없이 `i8 × i8 → i32` 정수 내적만으로 동작하여, 환경이 바뀌어도 **바이트 단위로 동일한 결과**를 보장합니다.

---

## 📊 실무 컴팩트 테이블 전략과의 구조 비교

| 비교 항목 | 실무 컴팩트 테이블 (CADD · VarNote · allelix · gnomAD sites) | 태극 결정론 엔진 (`taegeuk-dna-triage`) |
| :--- | :--- | :--- |
| **1차 선별 메커니즘** | **외부 룩업 (Lookup)**: 사전 계산 DB·캐시 조회 | **직접 계산 (Compute)**: 101bp 서열 창 → 72슬롯 i8 정수 내적 |
| **병목 처리 방식** | 디스크 I/O 완화 (수 GB~100GB급 인덱스 유지·갱신 필요) | **병목 원천 제거** (외부 조회 0건 · 커널 3.17억 창/s) |
| **1차 출력 형태** | 규칙 기반 Pass/Fail 필터 (순위 없음 · 후속 스코어러 필수) | 학습 기반 **연속 스코어 랭킹** (상위 1% 즉시 추출) |
| **미지·신규 좌표** | 테이블 미인덱스(Unindexed) 시 스코어 산출 불가 | 서열만 있으면 **즉시 스코어 산출** |
| **재현성 & 감사** | 모델 버전·부동소수점 환경에 따라 변동 가능 | **MD5 바이트 동일 재현** · 변이(행) 단위 4d 지문 감사 |

---

## 🏗️ 아키텍처 및 결합 파이프라인

태극 엔진은 VEP의 풍부한 주석이나 습식 실험을 대체하지 않으며, **병목 지점에서 상보적으로 결합하는 초고속 1차 선별 계층**으로 작동합니다.

```text
[전수 서열 10⁷ 변이] 
        │
        ▼  Taegeuk 1차 선별 (24초 · 룩업 0건 · 단일 워크스테이션)
        ├──▶ [상위 1% 선별 좌표] (밀도 7.6% 보증) ──▶ VEP 주석 · CADD · 습식 검증 (후속 예산 ~92% 절감)
        └──▶ [4d 라벨 없는 탐색 축] (d1~d4 지문)   ──▶ 구조적 신종·특이 변이 후보 별도 표시 (리프트 1.405)
```

### 스코어링 커널 (`fitness = (on − off) + dna + 4d`)
1. **396d 서열 인코딩:** 101bp 창에서 3-mer(64), 2-mer(16), 중심 ±10bp 위치가중 3-mer(64), 변이 유형(12), 코돈 프레임별 3-mer(192), 중심 7-mer 해시(32), 구조 피처(29)를 추출합니다.
2. **72슬롯 i8 3채널 정수 내적:**
   * `on / off`: ClinVar 34만 라벨로 학습된 릿지(Ridge) 계수의 i8 양자화 매핑
   * `dna`: GBM gain 중요도(비선형 교차항) 증류 채널
   * `4d`: 8비트 유전체 체크리스트 조합을 4축(깊이·희소성·전환·프로파일)으로 압축한 **라벨 없는 특이점 탐지 및 감사 지문**

---

## 🚀 빠른 시작 (Quick Start)

모든 실행은 단일 엔트리포인트 `run.sh`와 단일 설정 파일 `config/pipeline_dna.toml`을 통해 제어됩니다.

### 1. 파이프라인 실행
```bash
# 0. 데이터 준비 (1회·사전) — gnomAD v4.1 genomes 원본(524GB) 스트리밍 다운로드+파싱 → hits
#    (수 시간 소요·state.json 이어받기 지원·상세는 config/README.md)
uv run python info/script_helper/s0_gnomad24_fetch.py

# 1. 스모크 테스트 (빠른 동작 및 환경 검증)
./run.sh smoke

# 2. 전 염색체(24개) 전수 스크리닝 실행 (hits 확보 후 약 24초 소요)
./run.sh

# 3. 사용자 정의 설정 파일로 실행 (위치 인자 — 절대·상대 경로 모두 허용)
./run.sh path/to/custom_pipeline.toml

# 4. 산출물 초기화 후 전체 재구축 (학습재료 생성 및 가중치 재학습 포함 ~695초)
./run.sh clean && ./run.sh
```

### 2. 주요 디렉토리 및 도구 구조
```text
taegeuk-dna-triage/
├── run.sh                      # 단일 파이프라인 엔트리포인트 (전수·smoke·clean·<config>)
├── config/
│   ├── pipeline_dna.toml       # 데이터·스캔·가중치·리포트 경로 설정 (Single Source of Truth)
│   ├── README.md               # gnomAD v4.1, ClinVar, UCSC 100way 데이터 준비 가이드
│   └── weights/                # 보존 가중치 (dna_gain·flag4·flag4_meta — 재학습 불가·교체 규약)
├── scripts/                    # 파이프라인 단계 스크립트 (run.sh가 호출)
│   ├── s0_clinvar_windows.py   # [A] 학습재료 생성 (ClinVar 서열 윈도우 풀)
│   ├── s0_dna_tuned_scoring.py # [B] 가중치 학습 (릿지·GBM 증류·i8 매핑)
│   ├── s1_gen_sample_data.py   # [평가데이터] 샘플 FASTA·VCF 자동 생성 (.bgz)
│   └── fullscan_report.py      # 병원성 ±10kb 밀도 리포트 (차트 데이터 원천)
├── taegeuk-bio-engine/         # Rust 코어 — 72슬롯 i8 정수 내적 스코어링 커널
│   └── core/src/{dna_channel,dna_default_weights}.rs + bin/{dna_scan,window_extract}
├── tool/track-reader/          # Rust I/O 도구 (bin 2종)
│   ├── src/bin/vcf_extract.rs  # 원본 VCF 스트리밍 파서 — gnomAD hits 확보·triage [2] 파싱
│   │                           # 524GB 원본 0.815GB/s 실측 — 데이터 취득 단계 파서
│   └── src/bin/annotate.rs     # 구간 파일 기반 구조 특징 계산기 — 4d 체크리스트 비트 원천
│                               #   (exon·repeat·CpG·스플라이스 — 학습 풀 재생성·코호트 확장 도구)
├── data/                       # 외부 데이터 (gnomad_genomes·tracks·input)
└── output/                     # 산출물 (dna_run/scores.jsonl·top1pct.bed·dna_fullscan)
```

---

## 📈 핵심 벤치마크 실측 (Benchmarks)

24개 염색체 `gnomAD v4.1 genomes` 전수 데이터(13,035,230 서열 윈도우) 대상 실측 결과입니다.

| 지표 | 실측 수치 | 비고 |
| :--- | :--- | :--- |
| **전 염색체 스코어링 시간** | **24초** | 분할(8s) + 병렬 스코어링(13s) + 병합·선별(3s) |
| **원본 VCF 파싱 포함 시간** | **약 5분 내외** | 524GB 원본 스트리밍 파싱 환산 (0.815GB/s) |
| **커널 단독 처리량** | **3.17억 창/s** | Activation 인코더 선행 실측 기준 |
| **상위 1% 병원성 근접 밀도** | **평균 7.6%** | 범위 5.0~12.5% (무작위 기준선 2.0% 대비 **3.8배**) |
| **Recall@1%** | **3.215** | 무작위 선별의 recall 대비 재현율 (밀도 농축 3.8배와 별개 지표) |
| **정본 산출물 MD5** | `bd8888069f0752d8e551dc96151a56cd` | `top1pct.bed` clean→재실행 **3회 바이트 동일** |
| **재학습 계수 MD5** | `b490dbde...` | 3회 재학습 동일 (CV Spearman `0.5518`) |


 