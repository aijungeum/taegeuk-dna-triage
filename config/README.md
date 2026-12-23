# config/ — DNA 스크리닝 파이프라인 설정


## pipeline_dna.toml — 파이프라인 설정 

**자신의 데이터 경로를 설정 .** 
run.sh 가 이 파일을 참조.


### 모드 3종

```bash
./run.sh              # 전수 스캔 — gnomAD 24염색체
./run.sh smoke        # smoke — 샘플 데이터 4단계·전 단계 10초 이내 (검증 게이트)
./run.sh <config>     # 유저 파이프라인 — 임의 VCF.bgz를 지정 config로 스코어링
./run.sh clean        # 중간산출물 제거 — 다음 테스트가 6단계 전체 재실행 (~695초)
```

### 파이프라인 6단계

```
[전제]      보존도 트랙 확인          — toml [input] 참조
[A]        학습재료 생성             — s0_clinvar_windows (최초 10분 내외)
[B]        가중치 생성               — s0_dna_tuned_scoring (최초 1분 내외)
[평가데이터] 입력 결정               — user data(toml) / 샘플 자동 생성  
[데이터]    gnomAD hits 확인       - gnomad_genomes 524G 다운로드 후 파싱 
[빌드]     엔진빌드 확인             — dna_scan·window_extract + vcf_extract
[스코어링]  전 염색체 스코어링 (엔진) — 24초 → output/dna_run/{scores.jsonl·top1pct.bed}
```

### 입력 프로토콜 (유저가 준비할 것)

| 항목 | 형식 | 필수 | 설명 |
|---|---|---|---|
| `[input].vcf` | VCF.bgz (bgzip 압축) | 빈 값=샘플 자동 생성 | 분석 대상 변이 (개인 WGS 호출본·gnomAD 분할 파일 등) |
| `[input].fasta` | FASTA (GRCh38 권장) | 빈 값=샘플 자동 생성 | 참조 유전체 — 변이 ±50bp 서열 윈도우 추출의 참조 서열 |
| `[input].phylop` | bigWig | 선택 | phyloP 보존도 트랙 — [B] 가중치 재학습 시에만 소비 |
| `[input].phastcons` | bigWig | 선택 | phastCons 보존도 트랙 — 같음 |

빈 값 계약: `[input].fasta/vcf`가 비어 있으면 `s1_gen_sample_data.py`가 샘플을
자동 생성

### [data] — 사전 준비 데이터 (dna_poc)

| 항목 | 용도 |
|---|---|
| `clinvar_summary` | [A] 입력 — ClinVar 원본 |
| `grch38_fa` | [A] 입력 — 참조 유전체 (압축) |
| `clinvar_windows` | [A] 출력·[B] 입력 — 학습재료 |
| `phylop` | [전제]·[B] 입력 — UCSC 보존도 트랙 bigWig (9.9GB·재학습 시에만 소비) |
| `phastcons` | [전제]·[B] 입력 — UCSC 보존도 트랙 bigWig (5.9GB·같음) |
| `gnomad_genomes` | [확보] — gnomAD 원본 VCF 저장소 (데이터 부재 시 확보 스크립트 사용자 수동 실행) |
| `fetch_script` | [확보] 알림 시 안내되는 확보 스크립트 경로 (helper·사전 준비) |
| `ref_fa_plain` | [스코어링] full 입력 — 참조 유전체 평문 |
| `gnomad_hits` | [스코어링] full 입력 — gnomAD 파싱 hits |
| `gnomad_hits_tmp` | [B] 스캔풀 탐색 입력 — gnomAD chr1 서브셋 (helper make_hits_tmp로 재구성) |

### 가중치  (존재하면 로드, 없으면 엔진 내부값)

| 파일 | 내용 | 없을 때 | 재생성 |
|---|---|---|---|
| `[weights].on_off` | on/off 채널 릿지 계수 (.npy) | 엔진 내부 기본값 | [B] 게이트 재학습 |
| `[weights].dna` | dna 채널 gain 가중치 (.npy) | 엔진 내부 기본값 | **보존 가중치 — 재학습 불가(dna_gain)** |
| `[weights].flag4` | 4d 플래그 보정 계수 (.json) | 엔진 내부 기본 계수 | **보존 가중치** |
| `[weights].flag4_meta` | 4d 정규화 경계 (.json) | 고정 경계 사용 | **보존 가중치** |


### 결과 위치

- **전수**: 중간 산출 `output/dna_fullscan/`(hits_chr·windows_chr·scores_chr·
  pool_chr·fullscan_report·density_report) — 최종 스코어·상위 1%는
  `output/dna_run/{scores.jsonl·top1pct.bed}`
- **유저**: toml `[output]` 경로 (`output/dna_run/{hits·pool·scores·top1pct}`)
- `dna_run/{scores.jsonl·top1pct.bed}`은 최신 스코어링 산출(모드 무관·최신 실행이 기록)
- 상위 1% 결과 비교 보관: 다음 실행이 덮어쓰므로 유저가 결과 데이터 관리.

