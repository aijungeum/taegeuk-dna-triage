// window_extract.rs — hits.jsonl + FASTA → window 부착 (run_dna.sh)
//
// 실행: window_extract --hits <jsonl> --fasta <fa> --out <jsonl>
// 규약: 변이 ±50bp=101bp 창·N 포함 창 스킵·REF 불일치 스킵

use std::collections::HashMap;
use std::io::{BufRead, Write};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let get = |k: &str| {
        args.iter()
            .position(|a| a == k)
            .and_then(|i| args.get(i + 1))
            .cloned()
    };
    let hits = get("--hits").ok_or("--hits 필요")?;
    let fasta = get("--fasta").ok_or("--fasta 필요")?;
    let out = get("--out").ok_or("--out 필요")?;

    // FASTA 로드 — chrom → seq (메모리: hg38 전체 ~3GB. 대량이면 chrom별 부분 로드 필요)
    let mut seqs: HashMap<String, Vec<u8>> = HashMap::new();
    let mut cur = String::new();
    for line in std::fs::read_to_string(&fasta)?.lines() {
        if let Some(name) = line.strip_prefix('>') {
            cur = name.split_whitespace().next().unwrap_or("").to_string();
            seqs.entry(cur.clone()).or_default();
        } else if !cur.is_empty() {
            let seq = seqs.get_mut(&cur).unwrap();
            seq.extend(line.trim().bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    eprintln!("fasta: {} 염색체 로드", seqs.len());

    const W: usize = 50;
    let f = std::fs::File::open(&hits)?;
    let reader = std::io::BufReader::new(f);
    let mut out_f = std::io::BufWriter::new(std::fs::File::create(&out)?);
    let (mut n, mut skipped) = (0usize, 0usize);
    for line in reader.lines() {
        let line = line?;
        if line.is_empty() {
            continue;
        }
        // json 파싱은 최소 — chrom·pos·af만 추출 (기존 키 유지·window 추가)
        let chrom = get_json_str(&line, "chrom").unwrap_or_default();
        let pos = get_json_u64(&line, "pos").unwrap_or(0);
        // chrom 정규화 — "chr1"/"1" × FASTA 키(Ensembl "1"/UCSC "chr1") 모두 탐색
        let key = if seqs.contains_key(&chrom) {
            chrom.clone()
        } else {
            let bare = chrom.trim_start_matches("chr").to_string();
            if seqs.contains_key(&bare) {
                bare
            } else {
                format!("chr{}", bare)
            }
        };
        let Some(seq) = seqs.get(&key) else {
            skipped += 1;
            continue;
        };
        let i = (pos as usize).checked_sub(1).unwrap_or(usize::MAX);
        if i < W || i + W >= seq.len() {
            skipped += 1;
            continue;
        }
        let win = &seq[i - W..=i + W];
        if win.contains(&b'N') {
            skipped += 1;
            continue;
        }
        // REF 검증 — hits에 ref가 있으면 일치할 때만
        if let Some(r) = get_json_str(&line, "ref") {
            if !r.is_empty() && win[W] as char != r.chars().next().unwrap() {
                skipped += 1;
                continue;
            }
        }
        let wstr: String = win.iter().map(|b| *b as char).collect();
        // 원본 행에서 window 필드만 추가 — 나머지는 그대로 복사
        let patched = patch_window(&line, &wstr);
        writeln!(out_f, "{patched}")?;
        n += 1;
    }
    eprintln!("window_extract 완료: {n} 창 부착 · 스킵 {skipped}");
    Ok(())
}

fn get_json_str(s: &str, key: &str) -> Option<String> {
    // "key":"value"와 "key": "value" 모두 지원
    let pat = format!("\"{key}\":");
    let i = s.find(&pat)? + pat.len();
    let rest = s[i..].trim_start();
    let rest = rest.strip_prefix('"')?;
    let end = rest.find('"')?;
    Some(rest[..end].to_string())
}

fn get_json_u64(s: &str, key: &str) -> Option<u64> {
    let pat = format!("\"{key}\":");
    let i = s.find(&pat)? + pat.len();
    let rest = s[i..].trim_start();
    let end = rest.find(|c: char| !c.is_ascii_digit())?;
    rest[..end].parse().ok()
}

fn patch_window(line: &str, window: &str) -> String {
    // 기존 행에 "window": "..." 추가 — 마지막 } 앞에 삽입
    if let Some(i) = line.rfind('}') {
        format!("{}, \"window\": \"{}\"{}", &line[..i], window, &line[i..])
    } else {
        line.to_string()
    }
}
