#!/usr/bin/env python3
"""s1_gen_sample_data.py — 유저용 초기 가상 데이터 생성기 (run.sh 보조)

생성물 (config/pipeline_dna.toml 경로 참고):
  data/input/sample.vcf.bgz — 가상 SNV 1,000개 VCF 4.x (bgzip 압축)
  data/input/sample_hg38.fa — 가상 참조 서열 (chr1~3·각 10Mb·4종 염기 랜덤)
  data/tracks/hg38.phyloP100way.bw / phastCons — 생략 (선택·없어도 동작)

원칙:
  · 결정론 — 시드 고정, 재실행 시 동일 파일
  · 기존 파일이 있으면 건드리지 않음 (유저 데이터 보호)
  · 가상 데이터는 테스트용 — 결과 수치는 의미 없음 (출력에 명시)
  · bgzip 없으면 압축 안 한 .vcf로 폴백 — pipeline_dna.toml 경로 갱신
"""

#
SEED = 20261223          # 결정론 시드 — 바꾸면 다른 가상 데이터
N_VARIANTS = 1_000       # 가상 변이 개수
CHR_LEN = 10_000_000     # 가상 염색체 길이 (bp)
CHROMS = ["1", "2", "3"] # 가상 염색체 목록
# ──────────────────────────────────────────────────────────────

import json
import os
import random
import subprocess
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CFG = f"{ROOT}/config/pipeline_dna.toml"


def toml_path(key):
    """pipeline_dna.toml """
    for line in open(CFG):
        s = line.strip()
        if s.startswith(key + " ="):
            a = s.find('"')
            if a >= 0:
                b = s.find('"', a + 1)
                if b > a and s[a + 1:b]:
                    return s[a + 1:b]
            break
    return None


def gen_fasta(path):
    if os.path.exists(path):
        return f"SKIP (기존 유지) {path}"
    os.makedirs(os.path.dirname(path), exist_ok=True)
    rng = random.Random(SEED)
    with open(path, "w") as f:
        for chrom in CHROMS:
            f.write(f">chr{chrom}\n")
            # 랜덤 서열 — 줄당 60bp
            buf = []
            for _ in range(CHR_LEN // 60):
                buf.append("".join(rng.choice("ACGT") for _ in range(60)))
            f.write("\n".join(buf) + "\n")
    return f"생성 {path} (chr{'·'.join(CHROMS)}·각 {CHR_LEN//1_000_000}Mb)"


def gen_vcf(path):
    bgz = path.endswith(".bgz") or path.endswith(".gz")
    plain = path[:-4] if bgz else path
    os.makedirs(os.path.dirname(plain), exist_ok=True)
    rng = random.Random(SEED + 1)
    # 참조 FASTA가 있으면 실제 서열에서 변이 추출, 없으면 랜덤 서열 기준
    seqs = {}
    fa_path = toml_path("fasta") or "data/input/sample_hg38.fa"
    if fa_path and os.path.exists(f"{ROOT}/{fa_path}"):
        cur = None
        for line in open(f"{ROOT}/{fa_path}"):
            if line.startswith(">"):
                cur = line[1:].strip()
                seqs[cur] = []
            else:
                seqs[cur].append(line.strip())
        seqs = {c: "".join(v) for c, v in seqs.items()}
    with open(plain, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("##contig=<ID=chr1,length=10000000>\n")
        f.write("##contig=<ID=chr2,length=10000000>\n")
        f.write("##contig=<ID=chr3,length=10000000>\n")
        f.write("##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency\">\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for i in range(N_VARIANTS):
            chrom = f"chr{CHROMS[i % len(CHROMS)]}"
            pos = rng.randint(101, CHR_LEN - 101)
            if chrom in seqs:
                ref = seqs[chrom][pos - 1]
                alt = rng.choice([b for b in "ACGT" if b != ref])
            else:
                # FASTA 없음 — 가상 서열 규약(같은 시드)으로 ref 생성
                vrng = random.Random(SEED + 2 + pos)
                ref = vrng.choice("ACGT")
                alt = vrng.choice([b for b in "ACGT" if b != ref])
            af = round(rng.uniform(0.001, 0.5), 6)
            f.write(f"{chrom}\t{pos}\tsample_{i}\t{ref}\t{alt}\t50\tPASS\tAF={af}\n")
    if bgz:
        try:
            subprocess.run(["bgzip", "-f", plain], check=True)  # → plain.gz 생성
            gz = plain + ".gz"
            if gz != path:
                os.rename(gz, path) 
            return f"생성 {path} ({N_VARIANTS} SNV·bgzip)"
        except FileNotFoundError:
            # bgzip 없음 — pipeline_dna.toml 경로를 .vcf로 갱신
            new_lines = []
            for line in open(CFG):
                if line.strip().startswith("vcf ="):
                    new_lines.append(f'vcf = "{os.path.relpath(plain, ROOT)}"\n')
                else:
                    new_lines.append(line)
            open(CFG, "w").writelines(new_lines)
            return f"bgzip 없음 → 미압축 {plain} 생성·toml 경로 갱신"
    return f"생성 {plain} ({N_VARIANTS} SNV)"


def main():
    t0 = time.perf_counter()
    print("=== 초기 가상 데이터 생성 (유저 체험용·시드 20261223) ===")
    log = []
    fa_path = toml_path("fasta") or "data/input/sample_hg38.fa"
    vcf_path = toml_path("vcf") or "data/input/sample.vcf.bgz"
    log.append(("FASTA", gen_fasta(f"{ROOT}/{fa_path}")))
    log.append(("VCF", gen_vcf(f"{ROOT}/{vcf_path}")))
    print()
    for name, msg in log:
        print(f"  [{name}] {msg}")
    print()
    print("  주의: 이 데이터는 파이프라인 동작 체험용 가상 데이터 —")
    print("        스코어 결과는 생물학적 의미가 없습니다.")
    print("        실제 분석 시 config/pipeline_dna.toml의 경로를")
    print("        실제 데이터로 교체하세요.")
    el = time.perf_counter() - t0
    print(f"  [{el:.2f}s {'OK' if el <= 10 else 'OVER'}]")


if __name__ == "__main__":
    main()

    