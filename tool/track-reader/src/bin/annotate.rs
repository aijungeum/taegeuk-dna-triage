// annotate — 구간 파일 기반 구조 특징 계산기 (4d 체크리스트 비트의 외부 구간 원천)
//
// 역할 (taegeuk-dna-triage):
//   주석 DB 룩업 없이, 공개 구간 파일만으로 변이 좌표의 구조 특징을 계산한다 —
//   4d 8비트 체크리스트(고보존도·코딩·GC·CpG·스플라이스·TSS·인트론·반복요소) 중
//   구간 조회가 필요한 비트의 계산 원천:
//     in_exon / exon_dist → 코딩·스플라이스 비트
//     in_repeat           → 반복요소 비트
//     cpg_dist            → CpG 비트
//
//   파이프라인 런타임은 이 계산을 소비하지 않는다
//    (4d 비트는 [B] 학습 시 확정·스코어링은 서열만) — 학습 풀 재생성·신규 코호트 확장 시의 도구.
//
// 기능:
//   1. GTF 파싱 — 엑손 구간 수집·chrom별 정렬 (gzip)
//   2. RMSK/CpG 구간 파싱 — chrom별 정렬
//   3. 변이 좌표 일괄 조회 — 엑손 거리·반복요소 포함·CpG 거리 (rayon par_iter)
//   4. JSON 입출력 — 파이썬 subprocess 연동
//
// 실행: annotate variants <gtf> <rmsk> <cpg> <variants.jsonl> [repeat]
//   repeat: 쿼리 반복 횟수(선택·기본 1) — CPU 병렬 관측용
//   variants.jsonl: {"chrom": "1", "pos": 12345, ...} 1행씩
//   출력: {"idx": 0, "exon_dist_norm": 0.12, "in_exon": 0, "near_splice": 0,
//          "in_repeat": 0, "cpg_dist_norm": 0.05} 1행씩

use anyhow::Result;
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader, Write};
use std::str::FromStr;

/// chrom별 정렬된 구간 목록 + starts 배열 (이진 탐색용)
struct Intervals {
    starts: Vec<u64>,
    ends: Vec<u64>,
}

impl Intervals {
    fn new(mut iv: Vec<(u64, u64)>) -> Self {
        iv.sort_unstable();
        let starts = iv.iter().map(|x| x.0).collect();
        let ends = iv.iter().map(|x| x.1).collect();
        Intervals { starts, ends }
    }

    /// pos 포함 여부 — starts 이진 탐색 후 동일 start 블록 스캔
    #[inline]
    fn contains(&self, pos: u64) -> bool {
        let j = self.starts.partition_point(|&s| s <= pos);
        if j == 0 {
            return false;
        }
        let k = j - 1;
        let mut idx = k;
        while idx > 0 && self.starts[idx - 1] == self.starts[k] {
            idx -= 1;
        }
        self.starts[idx..j]
            .iter()
            .zip(&self.ends[idx..j])
            .any(|(&s, &e)| s <= pos && pos <= e)
    }

    /// pos와 구간 집합의 최소 거리 — 인접 구간 확인 (캡 10kb)
    #[inline]
    fn dist(&self, pos: u64) -> u64 {
        let j = self.starts.partition_point(|&s| s <= pos);
        let mut best: u64 = 10_000;
        if j > 0 {
            let k = j - 1;
            let mut idx = k;
            while idx > 0 && self.starts[idx - 1] == self.starts[k] {
                idx -= 1;
            }
            for i in idx..j {
                let (s, e) = (self.starts[i], self.ends[i]);
                let d = if s <= pos && pos <= e {
                    0
                } else {
                    pos.saturating_sub(e).min(s.saturating_sub(pos))
                };
                if d < best {
                    best = d;
                }
            }
        }
        if j < self.starts.len() {
            let (s, e) = (self.starts[j], self.ends[j]);
            let d = if s <= pos && pos <= e {
                0
            } else {
                pos.saturating_sub(e).min(s.saturating_sub(pos))
            };
            if d < best {
                best = d;
            }
        }
        best
    }
}

fn parse_gtf(path: &str) -> Result<HashMap<String, Vec<(u64, u64)>>> {
    let f = std::fs::File::open(path)?;
    let r = BufReader::new(MultiGzDecoder::new(f));
    let mut map: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
    for line in r.lines() {
        let line = line?;
        if line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 8 || f[2] != "exon" {
            continue;
        }
        let chrom = f[0].trim_start_matches("chr").to_string();
        let start = u64::from_str(f[3])?;
        let end = u64::from_str(f[4])?;
        map.entry(chrom).or_default().push((start, end));
    }
    Ok(map)
}

fn parse_ucsc_intervals(
    path: &str,
    chrom_col: usize,
    start_col: usize,
    end_col: usize,
) -> Result<HashMap<String, Vec<(u64, u64)>>> {
    let f = std::fs::File::open(path)?;
    let r = BufReader::new(MultiGzDecoder::new(f));
    let mut map: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
    for line in r.lines() {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() <= end_col {
            continue;
        }
        let chrom = f[chrom_col].trim_start_matches("chr").to_string();
        let start = match u64::from_str(f[start_col]) {
            Ok(v) => v,
            Err(_) => continue,
        };
        let end = match u64::from_str(f[end_col]) {
            Ok(v) => v,
            Err(_) => continue,
        };
        map.entry(chrom).or_default().push((start, end));
    }
    Ok(map)
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 6 || args[1] != "variants" {
        eprintln!("usage: track_reader variants <gtf.gz> <rmsk.gz> <cpg.gz> <variants.jsonl>");
        std::process::exit(1);
    }

    let t0 = std::time::Instant::now();
    let mut gtf = parse_gtf(&args[2])?;
    let mut rmsk = parse_ucsc_intervals(&args[3], 5, 6, 7)?;
    let mut cpg = parse_ucsc_intervals(&args[4], 1, 2, 3)?;
    eprintln!(
        "parse: exon {} · rmsk {} · cpg {} · {:.1}s",
        gtf.values().map(|v| v.len()).sum::<usize>(),
        rmsk.values().map(|v| v.len()).sum::<usize>(),
        cpg.values().map(|v| v.len()).sum::<usize>(),
        t0.elapsed().as_secs_f64()
    );

    let keys: HashSet<String> = gtf
        .keys()
        .chain(rmsk.keys())
        .chain(cpg.keys())
        .cloned()
        .collect();
    let build: HashMap<String, (Intervals, Intervals, Intervals)> = keys
        .into_iter()
        .map(|c| {
            (
                c.clone(),
                (
                    Intervals::new(gtf.remove(&c).unwrap_or_default()),
                    Intervals::new(rmsk.remove(&c).unwrap_or_default()),
                    Intervals::new(cpg.remove(&c).unwrap_or_default()),
                ),
            )
        })
        .collect();

    let vf = std::fs::File::open(&args[5])?;
    let reader = BufReader::new(vf);
    let mut variants: Vec<(usize, String, u64)> = Vec::new();
    for (i, line) in reader.lines().enumerate() {
        let line = line?;
        let v: serde_json::Value = serde_json::from_str(&line)?;
        let chrom = v["chrom"].as_str().unwrap_or("").to_string();
        let pos = v["pos"].as_u64().unwrap_or(0);
        variants.push((i, chrom, pos));
    }
    eprintln!(
        "variants read: {} · {:.1}s",
        variants.len(),
        t0.elapsed().as_secs_f64()
    );

    let t_query = std::time::Instant::now();
    let repeat: usize = args.get(6).and_then(|s| s.parse().ok()).unwrap_or(1);
    let mut last_results: Vec<String> = Vec::new();
    let mut total_query_s = 0.0;
    for _rep in 0..repeat {
        let results: Vec<String> = variants
        .par_iter()
        .map(|(i, chrom, pos)| {
            let Some((g, r, p)) = build.get(chrom) else {
                return format!(
                    "{{\"idx\":{i},\"exon_dist_norm\":0.0,\"in_exon\":0.0,\"near_splice\":0.0,\"in_repeat\":0.0,\"cpg_dist_norm\":0.0}}"
                );
            };
            let d_exon = g.dist(*pos);
            let in_exon = if d_exon == 0 { 1.0 } else { 0.0 };
            let near_splice = if d_exon <= 2 { 1.0 } else { 0.0 };
            let in_rep = if r.contains(*pos) { 1.0 } else { 0.0 };
            let d_cpg = p.dist(*pos);
            format!(
                "{{\"idx\":{i},\"exon_dist_norm\":{:.6},\"in_exon\":{in_exon},\"near_splice\":{near_splice},\"in_repeat\":{in_rep},\"cpg_dist_norm\":{:.6}}}",
                d_exon as f64 / 10000.0,
                d_cpg as f64 / 10000.0
            )
        })
        .collect();
        total_query_s += t_query.elapsed().as_secs_f64() - total_query_s;
        last_results = results;
    }
    let t_q = total_query_s / repeat as f64;

    let stdout = std::io::stdout();
    let mut w = stdout.lock();
    for line in last_results {
        writeln!(w, "{line}")?;
    }
    eprintln!(
        "query: {} rows · {:.2}s · total {:.1}s",
        variants.len(),
        t_q,
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}
