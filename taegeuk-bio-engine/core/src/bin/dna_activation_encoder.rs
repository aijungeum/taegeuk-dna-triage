// dna_activation_encoder.rs — DNA 창 → 태극 72 슬롯 activation 인코더
// DNA 창 특징(382d)을 72 슬롯 i8 activation으로 양자화 → zero_mul_dot_product 산출
// 실행: dna_activation_encoder <weights.npy> <windows_382d.npy>
//   windows_382d.npy: 스캔 풀 (n×382 f64·p31 build_scan_pool 출력과 동일 구조)
use taegeuk_bio_core::dna_channel::{DNA_FEATURE_GROUPS, build_dna_engine_weights};

/// 382d 특징 벡터 → 72 슬롯 i8 activation (양자화)
/// 각 슬롯 = 특징 구간 합·스케일 자동(전체 창의 최대 슬롯 합 → 127)
pub fn encode_windows(windows: &ndarray::Array2<f64>) -> Vec<[i8; 72]> {
    let total: usize = DNA_FEATURE_GROUPS.iter().map(|g| g.1).sum();
    let per_slot = total / 72;
    let n = windows.nrows();

    // 1. 창별 슬롯 합 계산
    let mut slot_sums = vec![0.0f64; n * 72];
    for i in 0..n {
        for slot in 0..72 {
            let lo = slot * per_slot;
            let hi = ((slot + 1) * per_slot).min(total);
            let s: f64 = windows.slice(ndarray::s![i, lo..hi]).sum();
            slot_sums[i * 72 + slot] = s;
        }
    }

    // 2. 전체 최대 절대값 → 스케일 (i8 범위)
    let max_abs = slot_sums
        .iter()
        .fold(0.0f64, |m, v| m.max(v.abs()))
        .max(1e-12);
    let scale = 127.0 / max_abs;

    // 3. 양자화
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let mut act = [0i8; 72];
        for slot in 0..72 {
            let v = (slot_sums[i * 72 + slot] * scale).round();
            act[slot] = v.clamp(-128.0, 127.0) as i8;
        }
        out.push(act);
    }
    out
}

fn main() -> anyhow::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let weights_path = args
        .get(1)
        .map(|s| s.as_str())
        .unwrap_or("config/weights/on_off.npy");
    let windows_path = args
        .get(2)
        .map(|s| s.as_str())
        .unwrap_or("data/dna_poc/p31_scan_pool.npy");

    // 가중치 채널 로드
    let (on_ch, off_ch, dna_ch) = build_dna_engine_weights(weights_path)?;

    // 스캔 창 로드 — .npy 2D
    let bytes = std::fs::read(windows_path)?;
    if &bytes[0..6] != b"\x93NUMPY" {
        anyhow::bail!("not npy");
    }
    let header_len = u16::from_le_bytes([bytes[8], bytes[9]]) as usize;
    let header = std::str::from_utf8(&bytes[10..10 + header_len])?;
    // shape 파싱
    let shape_start = header
        .find("'shape'")
        .ok_or_else(|| anyhow::anyhow!("no shape"))?;
    let paren = &header[shape_start..];
    let n: usize = paren
        .split('(')
        .nth(1)
        .unwrap()
        .split(',')
        .next()
        .unwrap()
        .trim()
        .parse()?;
    let data_start = 10 + header_len;
    let d = (bytes.len() - data_start) / 8 / n;
    eprintln!("windows: {n}×{d}");
    let mut windows = ndarray::Array2::<f64>::zeros((n, d));
    for i in 0..n {
        for j in 0..d {
            let off = data_start + (i * d + j) * 8;
            windows[[i, j]] = f64::from_le_bytes(bytes[off..off + 8].try_into()?);
        }
    }

    // 인코딩
    let t0 = std::time::Instant::now();
    let activations = encode_windows(&windows);
    eprintln!("encode: {} windows · {:.2}s", n, t0.elapsed().as_secs_f64());

    // 태극 스코어 — activation × 채널 내적 (스코어 = on − off + dna)
    let t1 = std::time::Instant::now();
    let mut scores = Vec::with_capacity(n);
    let mut sum_score = 0i64;
    let mut max_score = i32::MIN;
    for act in &activations {
        // 채널 직접 내적
        let on_s: i32 = act
            .iter()
            .zip(on_ch.iter())
            .map(|(a, w)| *a as i32 * *w as i32)
            .sum();
        let off_s: i32 = act
            .iter()
            .zip(off_ch.iter())
            .map(|(a, w)| *a as i32 * *w as i32)
            .sum();
        let dna_s: i32 = act
            .iter()
            .zip(dna_ch.iter())
            .map(|(a, w)| *a as i32 * *w as i32)
            .sum();
        let score = on_s - off_s + dna_s;
        scores.push(score);
        sum_score += score as i64;
        max_score = max_score.max(score);
    }
    let elapsed = t1.elapsed().as_secs_f64();
    let mean = sum_score as f64 / n as f64;
    eprintln!(
        "score: {n} · {:.2}s · mean {mean:.1} · max {max_score} · {:.0} windows/s",
        elapsed,
        n as f64 / elapsed
    );
    println!(
        "{{\"rows\":{},\"mean\":{:.2},\"max\":{},\"wps\":{:.0}}}",
        n,
        mean,
        max_score,
        n as f64 / elapsed
    );
    Ok(())
}
