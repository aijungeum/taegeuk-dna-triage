// flag4_norm_bench.rs — 4d 정규화 방식 비교: 고정 경계(현행) vs meta mean·std
// 정확도: Pearson 상관·상위 1% 선별 겹침 · 속도: 1,000만 회 평가 소요
// 실행: cargo build --release --bin flag4_norm_bench && \
//       target/release/flag4_norm_bench [flag4_meta.json]

use std::time::Instant;
use taegeuk_bio_core::dna_channel::{Flag4Coeffs, flag4_score};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let meta_path = args
        .get(1)
        .cloned()
        .unwrap_or_else(|| "config/weights/flag4_meta.json".into());
    let meta: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&meta_path)?)?;
    let mean: [f64; 4] = meta["mean"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_f64().unwrap())
        .collect::<Vec<_>>()
        .try_into()
        .unwrap();
    let std: [f64; 4] = meta["std"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_f64().unwrap())
        .collect::<Vec<_>>()
        .try_into()
        .unwrap();
    // 학습 원계수 — z-score 스코어 = Σ coefs[i]·(v[i]-mean[i])/std[i]
    let coefs: [f64; 4] = meta["coefs"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_f64().unwrap())
        .collect::<Vec<_>>()
        .try_into()
        .unwrap();
    let coeffs = Flag4Coeffs::default();

    println!("=== 4d 정규화 방식 비교 (고정 경계 vs meta mean·std) ===");
    println!("meta mean: {mean:?} · std: {std:?}");
    println!("meta coefs(학습 원계수): {coefs:?}");

    // 결정론 의사난수 (LCG) — 학습 관측 범위의 4d 값 생성
    let n = 10_000_000usize;
    let mut s: u64 = 20261223;
    let mut next = move || {
        s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (s >> 33) as f64 / (u32::MAX as f64) // 0..1
    };
    let gen_axis = |u: f64, i: usize| -> f64 {
        // 축별 이론 범위 안의 값: d1 0..8 · d2 0..9 · d3 0..7 · d4 -1..7
        let (lo, hi) = [(0.0, 8.0), (0.0, 9.0), (0.0, 7.0), (-1.0, 7.0)][i];
        lo + u * (hi - lo)
    };

    // ── 속도 측정 ──
    let t0 = Instant::now();
    let mut acc_fixed = 0i64;
    for k in 0..n {
        let v = [
            gen_axis(next(), 0),
            gen_axis(next(), 1),
            gen_axis(next(), 2),
            gen_axis(next(), 3),
        ];
        acc_fixed += flag4_score(&v, &coeffs) as i64;
        let _ = k;
    }
    let t_fixed = t0.elapsed();

    let t1 = Instant::now();
    let mut acc_meta = 0f64;
    for k in 0..n {
        let v = [
            gen_axis(next(), 0),
            gen_axis(next(), 1),
            gen_axis(next(), 2),
            gen_axis(next(), 3),
        ];
        acc_meta += (0..4)
            .map(|i| coefs[i] * (v[i] - mean[i]) / std[i])
            .sum::<f64>();
        let _ = k;
    }
    let t_meta = t1.elapsed();
    println!(
        "속도: 고정 경계 {:?} ({:.0}만 회/s) · meta z-score {:?} ({:.0}만 회/s) · 배수 {:.2}x",
        t_fixed,
        n as f64 / t_fixed.as_secs_f64() / 1e4,
        t_meta,
        n as f64 / t_meta.as_secs_f64() / 1e4,
        t_meta.as_secs_f64() / t_fixed.as_secs_f64()
    );
    let _ = (acc_fixed, acc_meta); // 최적화 방지 소비

    // ── 정확도 측정 (10만 표본) ──
    let m = 100_000usize;
    let mut sv = Vec::with_capacity(m);
    let mut sm = Vec::with_capacity(m);
    for _ in 0..m {
        let v = [
            gen_axis(next(), 0),
            gen_axis(next(), 1),
            gen_axis(next(), 2),
            gen_axis(next(), 3),
        ];
        sv.push(flag4_score(&v, &coeffs) as f64);
        sm.push(
            (0..4)
                .map(|i| coefs[i] * (v[i] - mean[i]) / std[i])
                .sum::<f64>(),
        );
    }
    // Pearson 상관
    let (ms, ss) = (
        sv.iter().sum::<f64>() / m as f64,
        sm.iter().sum::<f64>() / m as f64,
    );
    let cov: f64 = sv.iter().zip(&sm).map(|(a, b)| (a - ms) * (b - ss)).sum();
    let va: f64 = sv.iter().map(|a| (a - ms) * (a - ms)).sum();
    let vb: f64 = sm.iter().map(|b| (b - ss) * (b - ss)).sum();
    let pearson = cov / (va.sqrt() * vb.sqrt());
    // 상위 1% 선별 겹침 — 각 방식의 top 1,000 인덱스 집합 교집합
    let mut ia: Vec<usize> = (0..m).collect();
    ia.sort_by(|&a, &b| sm[b].partial_cmp(&sm[a]).unwrap());
    let mut ib: Vec<usize> = (0..m).collect();
    ib.sort_by(|&a, &b| sv[b].partial_cmp(&sv[a]).unwrap());
    let top_a: std::collections::HashSet<usize> = ia[..m / 100].iter().copied().collect();
    let overlap = ib[..m / 100].iter().filter(|i| top_a.contains(i)).count();
    println!(
        "정확도: Pearson 상관 {:.4} · 상위 1% 선별 겹침 {}/{} ({:.1}%)",
        pearson,
        overlap,
        m / 100,
        overlap as f64 / (m / 100) as f64 * 100.0
    );
    Ok(())
}
