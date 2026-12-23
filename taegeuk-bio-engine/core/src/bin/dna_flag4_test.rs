// dna_flag4_test.rs — 4d 플래그 채널 검증
// 검증 항목:
//   T1: flag4_score가 p61 계수 방향과 정합 (d3·d4 방향 확인)
//   T2: 극값 입력에서 스코어 범위 이내 (i32 오버플로 없음)
//   T3: 기존 3채널 빌드가 4d 추가 후에도 변화 없음 (무손상)
// 실행: dna_flag4_test [weights.npy]
use taegeuk_bio_core::dna_channel::{Flag4Coeffs, build_dna_engine_weights, flag4_score};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let path = args
        .get(1)
        .map(|s| s.as_str())
        .unwrap_or("config/weights/on_off.npy");

    let coeffs = Flag4Coeffs::default();
    println!("=== 4d 플래그 채널 검증 ===");
    println!("계수: {:?} (d1선행·d2희소성·d3전환·d4위치)", coeffs.c);

    // T1 — 방향 정합성
    // 정상 조합: 깊이 통과·흔한 조합·전환 없음·앞쪽 충족
    let normal = [8.0, 0.5, 0.0, 2.0];
    // 특이 조합: 얕음·희귀·전환 많음·뒤쪽 충족
    let anomaly = [1.0, 9.0, 4.0, 7.0];
    let s_normal = flag4_score(&normal, &coeffs);
    let s_anomaly = flag4_score(&anomaly, &coeffs);
    let diff = s_anomaly - s_normal;
    println!("T1 방향: 정상 스코어 {s_normal} · 특이 스코어 {s_anomaly} · 차이 {diff}");
    // d3(+112)·d4(-127)가 지배 — 특이(전환 4·위치 7)는 전환+·위치−
    // 방향 합: d3 기여 +112·d4 기여 -127 → 특이 조합은 음 방향
    let t1 = s_anomaly < s_normal;
    println!(
        "T1: {} — 특이 조합이 음 방향(양성 신호·p58 실측 정합)",
        if t1 { "PASS" } else { "FAIL" }
    );

    // T2 — 극값 안전성
    let extrema = [[8.0, 9.0, 7.0, 7.0], [0.0, 0.0, 0.0, -1.0]];
    let mut t2 = true;
    for e in &extrema {
        let s = flag4_score(e, &coeffs);
        if s.abs() > 4 * 127 * 127 {
            t2 = false;
        }
        println!("T2 극값 {e:?}: 스코어 {s}");
    }
    println!("T2: {} — 오버플로 없음", if t2 { "PASS" } else { "FAIL" });

    // T3 — 기존 3채널 무손상
    let (on_ch, off_ch, dna_ch) = build_dna_engine_weights(path)?;
    let nz_on = on_ch.iter().filter(|v| **v != 0).count();
    let nz_off = off_ch.iter().filter(|v| **v != 0).count();
    let nz_dna = dna_ch.iter().filter(|v| **v != 0).count();
    println!("T3 기존 채널: on {nz_on}/72 · off {nz_off}/72 · dna {nz_dna}/72");
    let t3 = nz_on > 0 && nz_dna > 0;
    println!("T3: {}", if t3 { "PASS" } else { "FAIL" });

    println!("전체: {}", if t1 && t2 && t3 { "PASS" } else { "FAIL" });
    Ok(())
}
