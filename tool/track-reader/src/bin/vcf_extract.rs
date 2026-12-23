// vcf_extract.rs — gnomAD 스캔 + hits 상세 출력 (pos·af JSONL) hits를 JSONL로 출력
//
// 실행: vcf_extract <vcf.bgz> [output.jsonl] [--vep]
//   --vep 플래그: VEP 서브필드(Consequence|Gene|Protein_position|Amino_acids)

use memchr::memmem;
use noodles_bgzf::io::MultithreadedReader;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::num::NonZeroUsize;
use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: vcf_extract <vcf.bgz> [output.jsonl] [--vep]");
        std::process::exit(1);
    }
    let use_vep = args.iter().any(|a| a == "--vep");
    let path = &args[1];
    let out_path = args
        .get(2)
        .cloned()
        .unwrap_or_else(|| "/tmp/gnomad_hits.jsonl".into());
    let t0 = Instant::now();

    let file = File::open(path)?;
    let decoder = MultithreadedReader::with_worker_count(NonZeroUsize::new(4).unwrap(), file);
    let mut reader = BufReader::with_capacity(1024 * 1024, decoder);

    let mut line_buf = Vec::with_capacity(16 * 1024);
    let mut batch: Vec<Vec<u8>> = Vec::with_capacity(50_000);
    let mut total_lines = 0usize;
    let mut total_hits = 0usize;

    let out_file = File::create(&out_path)?;
    let mut writer = BufWriter::with_capacity(1 << 20, out_file);

    loop {
        line_buf.clear();
        let n = reader.read_until(b'\n', &mut line_buf)?;
        if n == 0 {
            break;
        }
        if line_buf.starts_with(b"#") {
            continue;
        }
        batch.push(line_buf.clone());
        total_lines += 1;
        if batch.len() >= 50_000 {
            let hits = if use_vep {
                extract_batch_vep(&batch)
            } else {
                extract_batch(&batch)
            };
            total_hits += hits.len();
            for h in hits {
                writeln!(writer, "{}", h)?;
            }
            batch.clear();
        }
    }
    if !batch.is_empty() {
        let hits = if use_vep {
            extract_batch_vep(&batch)
        } else {
            extract_batch(&batch)
        };
        total_hits += hits.len();
        for h in hits {
            writeln!(writer, "{}", h)?;
        }
    }
    writer.flush()?;
    let elapsed = t0.elapsed().as_secs_f64();
    eprintln!(
        "lines {} · hits {} · {:.2}s · {:.0} lines/s · vep {}",
        total_lines,
        total_hits,
        elapsed,
        total_lines as f64 / elapsed,
        if use_vep { "on" } else { "off" }
    );
    Ok(())
}

/// JSON escape — VEP 서브필드에 큰따옴표/백슬래시가 있을 수 있어 안전 출력
fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' | '\r' => {}
            other => out.push(other),
        }
    }
    out
}

/// VEP 서브필드 즉시 슬라이싱 — vep= 전체 복사 없이 필요 필드만 추출
/// 서브필드 순서(헤더 실측): 0 Allele|1 Consequence|2 IMPACT|3 SYMBOL|4 Gene|...
/// 필요: 1 Consequence·3 SYMBOL·15 Protein_position·16 Amino_acids
fn vep_first_entry_subfields<'a>(vep_val: &'a [u8]) -> Option<(String, String, String, String)> {
    // 첫 엔트리(첫 변이의 canonical 주석)만 — '|'로 split하여 필요 인덱스만
    let entry_end = vep_val
        .iter()
        .position(|&b| b == b',' || b == b';' || b == b'\n' || b == b'\r')
        .unwrap_or(vep_val.len());
    let entry = &vep_val[..entry_end];
    let mut idx = 0usize;
    let mut consequence = String::new();
    let mut symbol = String::new();
    let mut protein_pos = String::new();
    let mut amino = String::new();
    let mut start = 0usize;
    for i in 0..=entry.len() {
        if i == entry.len() || entry[i] == b'|' {
            let field = std::str::from_utf8(&entry[start..i]).ok()?;
            match idx {
                1 => consequence = field.to_string(),
                3 => symbol = field.to_string(),
                15 => protein_pos = field.to_string(),
                16 => amino = field.to_string(),
                _ => {}
            }
            idx += 1;
            start = i + 1;
            if idx > 16 {
                break;
            }
        }
    }
    Some((consequence, symbol, protein_pos, amino))
}

fn extract_batch_vep(lines: &[Vec<u8>]) -> Vec<String> {
    let af_finder = memmem::Finder::new(b"AF=");
    let vep_finder = memmem::Finder::new(b"vep=");
    lines
        .par_iter()
        .filter_map(|line| {
            let mut cols = line.split(|&b| b == b'\t');
            let chrom = cols.next()?;
            let pos_bytes = cols.next()?;
            let _id = cols.next()?;
            let ref_b = cols.next()?;
            let alt_b = cols.next()?;
            let _qual = cols.next()?;
            let filter = cols.next()?;
            if filter != b"PASS" {
                return None;
            }
            if ref_b.len() != 1 || alt_b.len() != 1 {
                return None;
            }
            if !ref_b[0].is_ascii_uppercase() || !alt_b[0].is_ascii_uppercase() {
                return None;
            }
            let info = cols.next()?;
            let af_idx = af_finder.find(info)?;
            let rest = &info[af_idx + 3..];
            let val_end = rest
                .iter()
                .position(|&b| b == b';' || b == b',' || b == b'\n' || b == b'\r')
                .unwrap_or(rest.len());
            let af_str = std::str::from_utf8(&rest[..val_end]).ok()?;
            let af: f64 = af_str.parse().ok()?;
            if af <= 0.01 {
                return None;
            }
            // VEP — vep= 위치 점프 후 서브필드만 슬라이싱
            let (consequence, symbol, protein_pos, amino) = match vep_finder.find(info) {
                Some(v_idx) => {
                    let vep_val = &info[v_idx + 4..];
                    vep_first_entry_subfields(vep_val)
                        .unwrap_or_default()
                }
                None => Default::default(),
            };
            let pos_str = std::str::from_utf8(pos_bytes).ok()?;
            let pos: u64 = pos_str.parse().ok()?;
            let chrom_str = std::str::from_utf8(chrom).ok()?;
            let ref_c = ref_b[0] as char;
            let alt_c = alt_b[0] as char;
            let chrom_key = if chrom_str.starts_with("chr") {
                chrom_str.to_string()
            } else {
                format!("chr{chrom_str}")
            };
            Some(format!(
                "{{\"chrom\":\"{chrom_key}\",\"pos\":{pos},\"af\":{af:.6},\"ref\":\"{ref_c}\",\"alt\":\"{alt_c}\",\"csq\":\"{}\",\"gene\":\"{}\",\"prot_pos\":\"{}\",\"aa\":\"{}\"}}",
                json_escape(&consequence),
                json_escape(&symbol),
                json_escape(&protein_pos),
                json_escape(&amino),
            ))
        })
        .collect()
}

fn extract_batch(lines: &[Vec<u8>]) -> Vec<String> {
    let af_finder = memmem::Finder::new(b"AF=");
    lines
        .par_iter()
        .filter_map(|line| {
            let mut cols = line.split(|&b| b == b'\t');
            let chrom = cols.next()?;
            let pos_bytes = cols.next()?;
            let _id = cols.next()?;
            let ref_b = cols.next()?;
            let alt_b = cols.next()?;
            let _qual = cols.next()?;
            let filter = cols.next()?;
            if filter != b"PASS" {
                return None;
            }
            // SNV만 — REF·ALT가 단일 염기 (태극 서열 윈도우 추출 규약)
            if ref_b.len() != 1 || alt_b.len() != 1 {
                return None;
            }
            if !ref_b[0].is_ascii_uppercase() || !alt_b[0].is_ascii_uppercase() {
                return None;
            }
            let info = cols.next()?;
            let af_idx = af_finder.find(info)?;
            let rest = &info[af_idx + 3..];
            let val_end = rest
                .iter()
                .position(|&b| b == b';' || b == b',' || b == b'\n' || b == b'\r')
                .unwrap_or(rest.len());
            let af_str = std::str::from_utf8(&rest[..val_end]).ok()?;
            let af: f64 = af_str.parse().ok()?;
            if af <= 0.01 {
                return None;
            }
            let pos_str = std::str::from_utf8(pos_bytes).ok()?;
            let pos: u64 = pos_str.parse().ok()?;
            let chrom_str = std::str::from_utf8(chrom).ok()?;
            let ref_c = ref_b[0] as char;
            let alt_c = alt_b[0] as char;
            // JSONL — chrom을 chr 접두 정규화
            let chrom_key = if chrom_str.starts_with("chr") {
                chrom_str.to_string()
            } else {
                format!("chr{chrom_str}")
            };
            Some(format!(
                "{{\"chrom\":\"{chrom_key}\",\"pos\":{pos},\"af\":{af:.6},\"ref\":\"{ref_c}\",\"alt\":\"{alt_c}\"}}"
            ))
        })
        .collect()
}
