// dna_scan.rs — run_dna.sh [3][4] 단계 엔진 — 인코딩+스코어링·선별
// 유저가 자신의 데이터를 바로 태극엔진에 연결하는 구조
//
// 서브커맨드:
//   scan   — hits.jsonl → 창 인코딩(382d→72슬롯 i8) → 3채널+4d 스코어링 → scores.jsonl
//   select — scores.jsonl → 상위 top_pct 선별 → top1pct.bed
//
// 가중치: --weights/--dna/--flag4 경로가 주어지면 로드, 없으면 내부 기본값
//   (config/pipeline_dna.toml [weights] 규약 — run_dna.sh가 존재 여부 판정)

use anyhow::Result;
use ndarray::Array1;
use std::io::{BufRead, Write};

use taegeuk_bio_core::dna_channel::{
    Flag4Coeffs, build_dna_engine_weights, flag4_score, flag4_score_meta,
};
use taegeuk_bio_core::dna_default_weights::{DNA_SLOTS, FLAG4_DEFAULT, OFF_SLOTS, ON_SLOTS};

// ── 내장 기본 가중치 ---
// 우선순위: 1) config/weights/ 외부 파일 (업데이트본)  2) dna_default_weights 내장본

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("scan") => cmd_scan(&args[2..]),
        Some("select") => cmd_select(&args[2..]),
        _ => {
            eprintln!(
                "usage: dna_scan scan --hits <jsonl> --fasta <fa> --pool <npy> --scores <jsonl> [--weights <npy>] [--dna <npy>] [--flag4 <json>]"
            );
            eprintln!("       dna_scan select --scores <jsonl> --top-pct 1.0 --out <bed>");
            std::process::exit(2);
        }
    }
}

fn cmd_scan(args: &[String]) -> Result<()> {
    let get = |key: &str| -> Option<String> {
        args.iter()
            .position(|a| a == key)
            .and_then(|i| args.get(i + 1))
            .cloned()
    };
    let hits_path = get("--hits").ok_or_else(|| anyhow::anyhow!("--hits 필요"))?;
    let pool_path = get("--pool").ok_or_else(|| anyhow::anyhow!("--pool 필요"))?;
    let scores_path = get("--scores").ok_or_else(|| anyhow::anyhow!("--scores 필요"))?;

    // 가중치 로드 — 외부 파일(config/weights)이 있으면 읽고, 없으면 내장 기본값
    // --flag4-norm meta: 4d 기여를 meta mean·std z-score(학습 원계수)로 계산
    // (기본 = 고정 경계 i8·기존 동작 유지 — Phase 2 비교용 옵션)
    let norm_meta = args
        .iter()
        .position(|a| a == "--flag4-norm")
        .map(|i| args[i + 1].as_str())
        == Some("meta");
    let mut meta: Option<(serde_json::Value)> = None;
    if norm_meta {
        let mp = get("--flag4-meta").unwrap_or_else(|| "config/weights/flag4_meta.json".into());
        meta = Some(serde_json::from_str(&std::fs::read_to_string(&mp)?)?);
    }
    let (on_ch, off_ch, dna_ch, coeffs) = match (get("--weights"), get("--dna")) {
        (Some(w), Some(d)) => {
            let (on_ch, off_ch, dna_ch) = build_dna_engine_weights(&w)?;
            let coeffs = match get("--flag4") {
                Some(p) => load_flag4(&p)?,
                None => Flag4Coeffs { c: FLAG4_DEFAULT },
            };
            (on_ch, off_ch, dna_ch, coeffs)
        }
        _ => (
            ON_SLOTS,
            OFF_SLOTS,
            DNA_SLOTS,
            Flag4Coeffs { c: FLAG4_DEFAULT },
        ),
    };

    // hits 로드 → 창 인코딩(382d) → 72슬롯 → 3채널+4d 스코어
    let f = std::fs::File::open(&hits_path)?;
    let reader = std::io::BufReader::new(f);
    let mut out = std::io::BufWriter::new(std::fs::File::create(&scores_path)?);
    let mut pool_rows: Vec<[i8; 72]> = Vec::new();
    let mut n = 0usize;
    let mut skipped = 0usize;
    for line in reader.lines() {
        let line = line?;
        let h: serde_json::Value = match serde_json::from_str(&line) {
            Ok(v) => v,
            Err(_) => {
                skipped += 1;
                continue;
            }
        };
        let (Some(window), Some(chrom), Some(pos)) = (
            h.get("window").and_then(|v| v.as_str()),
            h.get("chrom").and_then(|v| v.as_str()),
            h.get("pos").and_then(|v| v.as_u64()),
        ) else {
            skipped += 1;
            continue;
        };
        if window.len() != 101 || window.contains('N') {
            skipped += 1;
            continue;
        }

        // 8비트 체크리스트 → 4d (특이점 탐지 축)
        let d = four_d(window);
        // 72슬롯 인코딩 — 382d 축약: 2-mer 16 + phyloP 1 + vartype 12 + struct 8
        let slots = encode_slots(window);
        pool_rows.push(slots);
        let mut score = 0i32;
        for (s, &o) in slots.iter().zip(on_ch.iter()) {
            score += *s as i32 * o as i32;
        }
        for (s, &o) in slots.iter().zip(off_ch.iter()) {
            score -= *s as i32 * o as i32;
        }
        for (s, &o) in slots.iter().zip(dna_ch.iter()) {
            score += *s as i32 * o as i32;
        }
        if norm_meta {
            let m = meta.as_ref().unwrap();
            let mean: [f64; 4] = m["mean"]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_f64().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            let std: [f64; 4] = m["std"]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_f64().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            let coefs: [f64; 4] = m["coefs"]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_f64().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            score += flag4_score_meta(&d, &mean, &std, &coefs) as i32;
        } else {
            score += flag4_score(&d, &coeffs);
        }

        writeln!(
            out,
            "{}\t{}\t{}\t[{:.3},{:.3},{:.0},{:.0}]",
            chrom, pos, score, d[0], d[1], d[2], d[3]
        )?;
        n += 1;
    }
    // 풀 저장 (i8 72열)
    let flat: Vec<u8> = pool_rows
        .iter()
        .flat_map(|r| r.iter().map(|v| *v as u8))
        .collect();
    save_npy_i8(&pool_path, &flat, pool_rows.len(), 72)?;
    eprintln!("scan 완료: {n} 창 스코어링 · 건너뜀 {skipped}");
    Ok(())
}

fn cmd_select(args: &[String]) -> Result<()> {
    let get = |key: &str| -> Option<String> {
        args.iter()
            .position(|a| a == key)
            .and_then(|i| args.get(i + 1))
            .cloned()
    };
    let scores_path = get("--scores").ok_or_else(|| anyhow::anyhow!("--scores 필요"))?;
    let out_path = get("--out").ok_or_else(|| anyhow::anyhow!("--out 필요"))?;
    let top_pct: f64 = get("--top-pct").unwrap_or_else(|| "1.0".into()).parse()?;

    let f = std::fs::File::open(&scores_path)?;
    let reader = std::io::BufReader::new(f);
    let mut rows: Vec<(i32, String)> = Vec::new();
    for line in reader.lines() {
        let line = line?;
        let mut parts = line.split('\t');
        let (Some(chrom), Some(pos), Some(sc)) = (parts.next(), parts.next(), parts.next()) else {
            continue;
        };
        rows.push((sc.parse::<i32>()?, format!("{chrom}\t{pos}")));
    }
    rows.sort_unstable_by(|a, b| b.0.cmp(&a.0));
    let k = ((rows.len() as f64 * top_pct / 100.0) as usize).max(1);
    let mut out = std::io::BufWriter::new(std::fs::File::create(&out_path)?);
    for (sc, loc) in rows.into_iter().take(k) {
        writeln!(out, "{loc}\t{sc}")?;
    }
    eprintln!("select 완료: 상위 {k}/{total} 선별", total = k);
    Ok(())
}

// ── 헬퍼 ────────────────────────────────────────────────────────
fn four_d(window: &str) -> [f64; 4] {
    let bytes = window.as_bytes();
    let is_gc = |b: u8| b == b'G' || b == b'C';
    let gc_half = bytes[48..53].iter().filter(|b| is_gc(**b)).count() > 2;
    let b = [
        gc_half,                                                        // b0 근사(고보존도 프록시)
        window[48..53].contains("GT") || window[48..53].contains("AG"), // b1 코딩/스플라이스 프록시
        bytes.iter().filter(|b| is_gc(**b)).count() > 50,               // b2 GC
        window.matches("CG").count() >= 3,                              // b3 CpG
        window[48..53].contains("GT") || window[48..53].contains("AG"), // b4 splice
        false,                                                          // b5 TSS (캐시 없으면 0)
        true,                                                           // b6 intron 기본
        false,                                                          // b7 repeat
    ];
    let mut d1 = 0.0;
    let mut active = true;
    for v in b {
        if v && active {
            d1 += 1.0
        } else {
            active = false
        }
    }
    let mut combo = 0u8;
    for v in b {
        combo = combo * 2 + v as u8;
    }
    // 희소성은 학습 풀 분포 필요 — 폴백: 비트 합 기반 근사
    let d2 = -(f64::from(combo.count_ones()) / 8.0).ln_1p() * 2.0;
    let d3 = (0..7).filter(|i| b[*i] != b[i + 1]).count() as f64;
    let d4 = (0..8).rev().find(|i| b[*i]).map_or(-1.0, |i| i as f64);
    [d1, d2, d3, d4]
}

fn encode_slots(window: &str) -> [i8; 72] {
    // 382d 축약 → 72슬롯 균등: 2-mer 16 + k-mer 해시 56 = 72 특징
    let mut feats = [0i32; 72];
    let b = window.as_bytes();
    let idx = |p: u8| match p {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        _ => 3,
    };
    for k in 0..b.len().saturating_sub(1) {
        feats[idx(b[k]) * 4 + idx(b[k + 1])] += 1;
    }
    for k in 0..b.len().saturating_sub(6) {
        let mut h = 0u32;
        for j in 0..7 {
            h = h.wrapping_mul(4).wrapping_add(idx(b[k + j]) as u32);
        }
        feats[16 + (h as usize) % 56] += 1;
    }
    // i8 양자화 — 최대 빈도 기준
    let max = feats.iter().max().copied().unwrap_or(1).max(1) as f32;
    let mut slots = [0i8; 72];
    for (s, v) in slots.iter_mut().zip(feats.iter()) {
        *s = ((*v as f32 / max) * 127.0).round() as i8;
    }
    slots
}

fn map_ch(w: &Array1<f64>) -> [i8; 72] {
    let per = w.len() / 72;
    let mut ch = [0i8; 72];
    for slot in 0..72 {
        let lo = slot * per;
        let hi = ((slot + 1) * per).min(w.len());
        let s: f64 = w.slice(ndarray::s![lo..hi]).sum();
        ch[slot] = (s * 127.0).round().clamp(-127.0, 127.0) as i8;
    }
    ch
}

fn load_flag4(path: &str) -> Result<Flag4Coeffs> {
    let txt = std::fs::read_to_string(path)?;
    let v: serde_json::Value = serde_json::from_str(&txt)?;
    let arr = v
        .get("coefs_int")
        .and_then(|x| x.as_array())
        .ok_or_else(|| anyhow::anyhow!("flag4 json에 coefs_int 없음"))?;
    let c: [i8; 4] = [
        arr.get(0).and_then(|x| x.as_i64()).unwrap_or(0) as i8,
        arr.get(1).and_then(|x| x.as_i64()).unwrap_or(0) as i8,
        arr.get(2).and_then(|x| x.as_i64()).unwrap_or(0) as i8,
        arr.get(3).and_then(|x| x.as_i64()).unwrap_or(0) as i8,
    ];
    Ok(Flag4Coeffs { c })
}

fn save_npy_i8(path: &str, data: &[u8], rows: usize, cols: usize) -> Result<()> {
    let header = format!("{{'descr': '|i1', 'fortran_order': False, 'shape': ({rows}, {cols}), }}");
    let pad = (10 - (header.len() + 10) % 16) % 16;
    let mut f = std::fs::File::create(path)?;
    f.write_all(b"\x93NUMPY\x01\x00")?;
    f.write_all(&((header.len() + pad + 1) as u16).to_le_bytes())?;
    f.write_all(header.as_bytes())?;
    f.write_all(&vec![b' '; pad + 1])?;
    f.write_all(data)?;
    Ok(())
}
