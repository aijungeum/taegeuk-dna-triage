// dna_channel_test.rs — p31 가중치 → 태극 DNA 채널 매핑 검증
// 실행: dna_channel_test <p31_weights.npy>
use taegeuk_bio_core::dna_channel::build_dna_engine_weights;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let path = args.get(1).map(|s| s.as_str())
        .unwrap_or("config/weights/on_off.npy");
    let (on_ch, off_ch, dna_ch) = build_dna_engine_weights(path)?;
    let sum_nonzero_on = on_ch.iter().filter(|v| **v != 0).count();
    let sum_nonzero_off = off_ch.iter().filter(|v| **v != 0).count();
    let sum_nonzero_dna = dna_ch.iter().filter(|v| **v != 0).count();
    println!("on 채널:  비제로 {sum_nonzero_on}/72 · 합 {}", on_ch.iter().map(|v| *v as i32).sum::<i32>());
    println!("off 채널: 비제로 {sum_nonzero_off}/72 · 합 {}", off_ch.iter().map(|v| *v as i32).sum::<i32>());
    println!("dna 채널: 비제로 {sum_nonzero_dna}/72 · 합 {}", dna_ch.iter().map(|v| *v as i32).sum::<i32>());
    println!("on  처음 12 슬롯: {:?}", &on_ch[..12]);
    println!("dna 처음 12 슬롯: {:?}", &dna_ch[..12]);
    // 채널 정합성 — on·off가 서로 보완(양/음)인지
    let complement = on_ch.iter().zip(off_ch.iter())
        .filter(|(a, b)| **a != 0 && **b != 0).count();
    println!("on·off 동시 비제로(비정상): {complement}/72");
    println!("검증: {} — 채널 매핑 완료",
             if complement == 0 { "PASS" } else { "WARN" });
    Ok(())
}