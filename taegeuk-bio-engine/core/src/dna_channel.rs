// dna_channel.rs — DNA 파이프라인 가중치를 태극엔진 채널 체계로 적용
//
// 구조 (GT 확정 방식 준수):
//   - p31 릿지 가중치(382d·float64) → 태극 채널 3종(on·off·admet 슬롯 72×3)
//     로 매핑 — DNA 채널 1종 추가는 기존 3채널 구조 유지·DNA를 4번째 채널로.
//   - 매핑: 382d를 72 슬롯에 분배 — 슬롯별 합산 가중치(특징 그룹별 절대값 합)
//   - 외부 가중치 업데이트: p31_weights.npy가 갱신되면 이 모듈이 다시 로드 —
//     "외부 가중치 업데이트는 계속 진행" = 파일 기반 핫 리로드 구조.
//   - 4d 플래그 채널: 창 인코더가 산출하는 4d 값에 내적하는 i8 계수 4개 —
//     별도 72슬롯이 아니라 플래그 보정항(flag_adjust)으로 스코어에 가산.
//
// 실행: dna_channel import <weights.npy> <chroms.json 등 메타> → 태극 채널 출력

use anyhow::Result;
use ndarray::Array1;

/// DNA 특징 그룹 — 382d를 슬롯 그룹으로 분배
pub const DNA_FEATURE_GROUPS: &[(&str, usize)] = &[
    ("3mer_frame", 64),   // 프레임 가중 3-mer
    ("2mer", 16),         // 2-mer
    ("struct", 8),        // 구조 (GC 등)
    ("pos3mer", 64),      // 위치 가중 3-mer
    ("vartype", 12),      // 변이 유형
    ("kmer_hi", 200),     // k-mer 확장 (p19 380d 구성)
    ("conservation", 2),  // phyloP·phastCons
    ("binary_tracks", 4), // exon·splice·repeat·cpg
];

/// 4d 플래그 축 이름 (항목 209 확정 구성)
pub const FLAG4_AXES: [&str; 4] = [
    "lead1_count",
    "combo_rarity",
    "bit_transitions",
    "last1_pos",
];

/// 4d 플래그 보정 계수 — i8 (릿지 계수를 max→127 스케일로 양자화)
/// 기본값: p61_4d_weights.npy 실측 (d1=-0.0086·d2=-0.0135·d3=+0.0213·d4=-0.0241)
#[derive(Debug, Clone, Copy)]
pub struct Flag4Coeffs {
    pub c: [i8; 4],
}

impl Default for Flag4Coeffs {
    fn default() -> Self {
        // p61 계수를 max |coef|=0.0241(d4) → 127 스케일로 양자화
        // d1: -0.0086 → -45 · d2: -0.0135 → -71 · d3: +0.0213 → +112 · d4: -0.0241 → -127
        Self {
            c: [-45, -71, 112, -127],
        }
    }
}

/// 4d 값(float) → i8 양자화(각 축 독립 min-max 0..127 정규화 후 내적)
/// 인코더 정규화 규약: d1 0..8 · d2 0..~9(log2·값 범위) · d3 0..7 · d4 -1..7
/// 정규화 경계는 meta(p61_4d_meta.json)의 mean·std를 쓰는 것이 정확하나,
/// 엔진 내 오버헤드 최소화를 위해 고정 경계 사용 — CV 정합은 dna_flag4_test로 검증.
/// (실측 flag4_norm_bench 2026-12-23: meta z-score가 오히려 6.6배 빠름(963M vs 145M 회/s)
///  · 상관 0.9694·상위1% 겹침 82.4% )
pub fn flag4_score(v: &[f64; 4], coeffs: &Flag4Coeffs) -> i32 {
    // 축별 고정 정규화 경계 (이론 범위)
    const BOUNDS: [(f64, f64); 4] = [(0.0, 8.0), (0.0, 9.0), (0.0, 7.0), (-1.0, 7.0)];
    let mut acc = 0i32;
    for i in 0..4 {
        let (lo, hi) = BOUNDS[i];
        let norm = ((v[i] - lo) / (hi - lo)).clamp(0.0, 1.0);
        // i8 계수 × 정규화 값(0..1) — 0..127 기여
        acc += coeffs.c[i] as i32 * (norm * 127.0).round() as i32;
    }
    acc
}

/// meta z-score(학습과 동일 변환)
/// 스캔 통합은 --flag4-norm meta로 선택.
pub fn flag4_score_meta(v: &[f64; 4], mean: &[f64; 4], std: &[f64; 4], coefs: &[f64; 4]) -> f64 {
    (0..4).map(|i| coefs[i] * (v[i] - mean[i]) / std[i]).sum()
}

/// 릿지 가중치 → 태극 DNA 채널(72 슬롯) 매핑
/// 각 슬롯 = 특징 그룹 구간의 가중치 절대값 합 × 부호(다수결)
/// scale 파라미터: 슬롯 합을 i8 범위로 변환하는 배율 — 최대 슬롯 합 기준 자동 계산 권장
pub fn map_weights_to_channel(w: &Array1<f64>, scale: f64) -> [i8; 72] {
    let mut channel = [0i8; 72];
    let total: usize = DNA_FEATURE_GROUPS.iter().map(|g| g.1).sum();
    let per_slot = total / 72;

    // 특징 전체를 72 슬롯에 균등 분배 — 슬롯별 절대값 합·부호 다수결
    for slot in 0..72 {
        let lo = slot * per_slot;
        let hi = ((slot + 1) * per_slot).min(total);
        let mut pos_sum = 0.0f64;
        let mut neg_sum = 0.0f64;
        for i in lo..hi {
            if i < w.len() {
                if w[i] >= 0.0 {
                    pos_sum += w[i];
                } else {
                    neg_sum += -w[i];
                }
            }
        }
        let signed_raw = pos_sum - neg_sum;
        // 스케일 적용 후 i8 클램핑 — scale은 최대 |signed_raw|가 ±127에 오도록
        let v = (signed_raw * scale).round();
        channel[slot] = v.clamp(-128.0, 127.0) as i8;
    }
    channel
}

/// 최적 스케일 자동 계산 — 최대 슬롯 합이 127에 오도록
pub fn auto_scale(w: &Array1<f64>) -> f64 {
    let total: usize = DNA_FEATURE_GROUPS.iter().map(|g| g.1).sum();
    let per_slot = total / 72;
    let mut max_abs = 0.0f64;
    for slot in 0..72 {
        let lo = slot * per_slot;
        let hi = ((slot + 1) * per_slot).min(total);
        let signed: f64 = w.slice(ndarray::s![lo..hi]).sum();
        max_abs = max_abs.max(signed.abs());
    }
    if max_abs < 1e-12 {
        1.0
    } else {
        127.0 / max_abs
    }
}

/// 외부 가중치 파일 로드 — .npy (npy 형식·f64 1D)
pub fn load_weights_npy(path: &str) -> Result<Array1<f64>> {
    let bytes = std::fs::read(path)?;
    // npy 헤더 파싱: \x93NUMPY + ver + header_len + dict
    if &bytes[0..6] != b"\x93NUMPY" {
        anyhow::bail!("not an npy file");
    }
    let header_len = u16::from_le_bytes([bytes[8], bytes[9]]) as usize;
    let header = std::str::from_utf8(&bytes[10..10 + header_len])?;
    // dtype·shape 추출
    let f64LE = header.contains("'<f8'") || header.contains("'<f8'") || header.contains("float64");
    if !f64LE {
        anyhow::bail!("expected float64 little-endian");
    }
    let data_start = 10 + header_len;
    let n = (bytes.len() - data_start) / 8;
    let mut arr = Array1::<f64>::zeros(n);
    for i in 0..n {
        let off = data_start + i * 8;
        arr[i] = f64::from_le_bytes(bytes[off..off + 8].try_into()?);
    }
    Ok(arr)
}

/// 태극 엔진 DNA 채널 빌드 — on·off·admet 3채널 유지·DNA는 off 채널 대체안
/// (GT 구조: fitness = on − off + admet — DNA는 admet 자리에 DNA 채널 장착)
pub fn build_dna_engine_weights(weights_path: &str) -> Result<([i8; 72], [i8; 72], [i8; 72])> {
    let w = load_weights_npy(weights_path)?;
    anyhow::ensure!(w.len() >= 382, "weights dim {} < 382", w.len());

    // on 채널: 양의 가중치 강조 (병원성 신호)
    let mut on_w = w.mapv(|v| if v > 0.0 { v } else { 0.0 });
    // off 채널: 음의 가중치 절대값 (양성 신호)
    let mut off_w = w.mapv(|v| if v < 0.0 { -v } else { 0.0 });
    // DNA 채널: 전체 가중치 부호 유지

    let scale = |v: &Array1<f64>| -> f64 { v.iter().fold(0.0f64, |m, x| m.max(x.abs())).max(1e-9) };
    let s_on = scale(&on_w);
    let s_off = scale(&off_w);
    for v in on_w.iter_mut() {
        *v = (*v / s_on * 127.0).round().clamp(-127.0, 127.0) as f64;
    }
    for v in off_w.iter_mut() {
        *v = (*v / s_off * 127.0).round().clamp(-127.0, 127.0) as f64;
    }

    let on_arr = on_w.into_raw_vec();
    let off_arr = off_w.into_raw_vec();
    let scale_dna = auto_scale(&w);
    let on_channel = map_weights_to_channel(&ndarray::Array1::from(on_arr), 127.0 / s_on);
    let off_channel = map_weights_to_channel(&ndarray::Array1::from(off_arr), 127.0 / s_off);
    let dna_channel = map_weights_to_channel(&w, scale_dna);

    Ok((on_channel, off_channel, dna_channel))
}
