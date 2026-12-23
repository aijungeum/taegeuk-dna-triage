# Snakefile — Taegeuk DNA screening pipeline (Snakemake port of run.sh)
#
# Usage (from the project root):
#   snakemake clean --cores 1                                  # remove intermediates — next test reruns all 6 stages (~695 s)
#   SNAKE_MODE=smoke snakemake triage --cores 1                # smoke — 4-stage gate, flat outputs in /tmp (not stored in project)
#   snakemake triage --cores 1                                 # user pipeline — score the VCF.bgz given in config [input]
#   snakemake full   --cores 6                                 # whole-genome scan — gnomAD 24 chromosomes (~24 s scoring)
#
# Stage map (first-build execution order):
#   [premise]  conservation tracks bigWig x2 — data/tracks/ (consumed by [B] only)
#   [A]        training material: scripts/s0_clinvar_windows.py   (ClinVar -> sequence windows JSONL)
#   [B]        engine weights:    scripts/s0_dna_tuned_scoring.py (ridge + GBM distillation -> i8 mapping)
#              score: fitness = (on - off) + dna + 4d
#   [input]    user data (toml [input]) or auto-generated sample (seeded, deterministic)
#   [acquire]  gnomAD hits presence check only — acquisition script is a manual helper (no auto-download)
#   [build]    3 binaries: dna_scan, window_extract (engine) + vcf_extract (tool)
#   [scan]     full: split -> per-chromosome parallel scoring -> merge -> top-1% selection
#              triage: parse -> extract windows -> scan -> select
#
# Reproducibility contract (inherited from run.sh):
#   same input -> byte-identical output. top1pct.bed MD5 bd8888069f0752d8e551dc96151a56cd
#   reproduced 3x across clean -> rerun cycles.

import os
import tomllib

ROOT = os.path.abspath(workflow.basedir)

# Single source of truth — parse the toml directly (Snakemake 9 configfile does
# not accept TOML; tomllib keeps the run.sh contract intact).
with open(f"{ROOT}/config/pipeline_dna.toml", "rb") as _fh:
    config = tomllib.load(_fh)

# triage mode: "user" (default) writes toml [output] paths; "smoke" writes flat temp files
MODE = os.environ.get("SNAKE_MODE", "user")

# ── toml_get equivalent ──────────────────────────────────────────────────────
# run.sh reads keys section-agnostically; mirror that: search nested dicts by key name.
def toml_get(key):
    def _search(d):
        for k, v in d.items():
            if k == key:
                return v
            if isinstance(v, dict):
                r = _search(v)
                if r is not None:
                    return r
        return None
    v = _search(config)
    if v is None:
        raise WorkflowError(f"toml_get: key '{key}' not found in config/pipeline_dna.toml")
    return v

# ── constants — only paths NOT defined in the toml (run.sh contract) ─────────
LEARN_OUT      = f"{ROOT}/output/dna_smoke"                      # [B] training scratch dir
SAMPLE_FASTA   = "data/input/sample_hg38.fa"                     # [input] empty-value fallback
SAMPLE_VCF     = "data/input/sample.vcf.bgz"
ENGINE         = f"{ROOT}/taegeuk-bio-engine/target/release/dna_scan"
WINDOW_EXTRACT = f"{ROOT}/taegeuk-bio-engine/target/release/window_extract"
READER         = f"{ROOT}/tool/track-reader/target/release/vcf_extract"
OUT_FULLSCAN   = f"{ROOT}/output/dna_fullscan"                   # per-chrom intermediates
SMOKE_BASE     = "/tmp/taegeuk-dna-smoke"                        # smoke: flat temp storage (outside project)

CHROMS = [str(c) for c in range(1, 23)] + ["X", "Y"]

# ── helpers ──────────────────────────────────────────────────────────────────
UV = "env -u PYTHONPATH uv run"

def rel(p):  # toml paths are root-relative
    return f"{ROOT}/{p}"

def out_base(wc=None):
    """triage output base: flat /tmp for smoke; project root (toml paths) for user."""
    return SMOKE_BASE if MODE == "smoke" else ROOT

def out_name(key):
    """triage output file name: fixed flat names for smoke; toml [output] for user."""
    return key if MODE == "smoke" else toml_get(key)

def input_fasta(wc=None):
    return rel(toml_get("fasta") or SAMPLE_FASTA)

def input_vcf(wc=None):
    return rel(toml_get("vcf") or SAMPLE_VCF)

def weight_args():
    """Pass weight files to the engine only when they exist (engine falls back to built-ins)."""
    args = ""
    w_onoff, w_dna = rel(toml_get("on_off")), rel(toml_get("dna"))
    if os.path.isfile(w_onoff) and os.path.isfile(w_dna):
        args += f' --weights "{w_onoff}" --dna "{w_dna}"'
    w_flag4 = rel(toml_get("flag4"))
    if os.path.isfile(w_flag4):
        args += f' --flag4 "{w_flag4}"'
    return args

# ══ [clean] remove intermediates so the next test reruns all 6 stages ════════
# deletes: scoring outputs + training material + re-trainable weights (on_off) + samples
# keeps  : preserved weights (dna_gain, flag4, flag4_meta — not re-trainable),
#          external immutable data (tracks, gnomAD originals, canonical hits, reference), binaries
rule clean:
    run:
        import shutil
        targets = [
            (OUT_FULLSCAN, "scoring intermediates (dna_fullscan)"),
            (SMOKE_BASE,   "smoke temp dir"),
            (os.path.dirname(rel(toml_get("scores"))), "scoring outputs (dna_run)"),
            (rel(toml_get("clinvar_windows")), "training material [A]"),
            (rel(SAMPLE_FASTA), "sample FASTA"),
            (rel(SAMPLE_VCF),   "sample VCF"),
            (rel(toml_get("on_off")), "re-trainable weights (on_off)"),
        ]
        for p, what in targets:
            if os.path.isdir(p):
                shutil.rmtree(p)
                print(f"[clean] removed dir  {p}  ({what})")
            elif os.path.isfile(p):
                os.remove(p)
                print(f"[clean] removed file {p}  ({what})")
        print("[clean] done — `snakemake full` regenerates all 6 stages (~695 s)")

# ══ [build] engine binaries — cargo build when missing ═══════════════════════
rule build_engine:
    input: src=f"{ROOT}/taegeuk-bio-engine/core/src/lib.rs"
    output: dna_scan=ENGINE, window_extract=WINDOW_EXTRACT
    log: "logs/build_engine.log"
    shell: 'cargo build --release --manifest-path "{ROOT}/taegeuk-bio-engine/Cargo.toml" -q 2> "{log}"'

rule build_vcf_extract:
    input: src=f"{ROOT}/tool/track-reader/src/main.rs"
    output: READER
    log: "logs/build_vcf_extract.log"
    shell: 'cargo build --release --manifest-path "{ROOT}/tool/track-reader/Cargo.toml" -q 2> "{log}"'

# ══ [A] training material — ClinVar sequence-window pool (first build only) ══
rule clinvar_windows:
    input:
        script=f"{ROOT}/scripts/s0_clinvar_windows.py",
        summary=rel(toml_get("clinvar_summary")),   # ClinVar variant_summary (492 MB)
        fasta=rel(toml_get("grch38_fa")),           # GRCh38 reference (bgz)
    output: win=rel(toml_get("clinvar_windows"))    # -> data/dna_poc/clinvar_snv_windows_full.jsonl
    log: "logs/a_clinvar_windows.log"
    benchmark: "benchmarks/a_clinvar_windows.tsv"
    shell:
        f'{UV} --with numpy --with numba python3 "{{input.script}}" 2> "{{log}}"'

# ══ [B] engine weights — ridge on ClinVar windows (first build only) ═════════
# dna channel is NOT re-trained (preserved dna_gain.npy or engine built-in fallback).
rule engine_weights:
    input:
        script=f"{ROOT}/scripts/s0_dna_tuned_scoring.py",
        windows=rules.clinvar_windows.output.win,
        phylop=rel(toml_get("phylop")),             # conservation tracks — [B] only
        phastcons=rel(toml_get("phastcons")),
    output: on_off=rel(toml_get("on_off"))          # -> config/weights/on_off.npy
    log: "logs/b_engine_weights.log"
    benchmark: "benchmarks/b_engine_weights.tsv"
    run:
        shell(f'{UV} --with numpy --with numba --with pyBigWig python3 '
              f'"{input.script}" 2> "{log}"')
        # copy training artifacts from scratch dir to config/weights
        os.makedirs(f"{ROOT}/config/weights", exist_ok=True)
        shell(f'cp "{LEARN_OUT}/p31_weights.npy" "{output.on_off}"')
        for src, dst in [(f"{LEARN_OUT}/p61_flag4.npy",    f"{ROOT}/config/weights/flag4.npy"),
                         (f"{LEARN_OUT}/p61_4d_meta.json", f"{ROOT}/config/weights/flag4_meta.json")]:
            if os.path.isfile(src):
                shell(f'cp "{src}" "{dst}"')
        if not os.path.isfile(output.on_off) or os.path.getsize(output.on_off) == 0:
            raise WorkflowError("weight generation failed — check config/weights/")

# ══ [input] sample data — auto-generated when toml [input] is empty ══════════
rule gen_sample:
    """Generate sample FASTA + VCF.bgz (seeded, deterministic) for empty [input]."""
    input: script=f"{ROOT}/scripts/s1_gen_sample_data.py"
    output: fa=rel(SAMPLE_FASTA), vcf=rel(SAMPLE_VCF)
    log: "logs/s1_sample_data.log"
    shell: f'{UV} python3 "{{input.script}}" 2> "{{log}}"'

# ══ [acquire] gnomAD hits — presence check only (manual helper, no auto-download) ══
def require_gnomad_hits(wc):
    hits = rel(toml_get("gnomad_hits"))
    if not (os.path.isfile(hits) and os.path.getsize(hits) > 0):
        fetch = toml_get("fetch_script")
        raise WorkflowError(
            f"DNA data missing: {hits}\n"
            f"    Run the acquisition script (takes hours, 524 GB source):\n"
            f"      env -u PYTHONPATH uv run --with requests python3 {ROOT}/{fetch}"
        )
    return hits

# ══════════════════════════════════════════════════════════════════════════════
# FULL — whole-genome scan (24 chromosomes)
# ══════════════════════════════════════════════════════════════════════════════
# Preregistered (item 274):
#   (a) whole pipeline <= 60 min (download excluded — already done)
#   (b) finite scores (0 NaN), top-1% coordinates emitted
#   (c) per-chromosome density 6-7% generalization (within ±30% of chr1 anchor 6.6%)
#   (d) throughput recorded — whole-scale measurement of the "months -> minutes" claim

rule split_hits:
    """[1] Split 13.03M gnomAD hits into per-chromosome files."""
    input: hits=require_gnomad_hits
    output: expand(f"{OUT_FULLSCAN}/hits_chr{{c}}.jsonl", c=CHROMS)
    log: "logs/full_split.log"
    benchmark: "benchmarks/full_split.tsv"
    run:
        import json
        from collections import defaultdict
        parts = defaultdict(list)
        with open(input.hits) as f:
            for line in f:
                parts[json.loads(line)["chrom"]].append(line)
        for out in output:
            c = os.path.basename(out).replace("hits_chr", "").replace(".jsonl", "")
            with open(out, "w") as fh:
                fh.writelines(parts.get(c, []))
        print(f"  split done: {len(parts)} chromosomes")

rule score_chrom:
    """[2] Per-chromosome window extraction + scoring (parallel across chromosomes)."""
    input:
        hits=f"{OUT_FULLSCAN}/hits_chr{{c}}.jsonl",
        fasta=rel(toml_get("ref_fa_plain")),
        engine=rules.build_engine.output.dna_scan,
        window_extract=rules.build_engine.output.window_extract,
        weights=rules.engine_weights.output.on_off,
    output:
        windows=f"{OUT_FULLSCAN}/windows_chr{{c}}.jsonl",
        scores=f"{OUT_FULLSCAN}/scores_chr{{c}}.jsonl",
        pool=f"{OUT_FULLSCAN}/pool_{{c}}.npy",
    log: "logs/full_score_{c}.log"
    benchmark: "benchmarks/full_score_{c}.tsv"
    shell:
        '"{input.window_extract}" --hits "{input.hits}" --fasta "{input.fasta}" --out "{output.windows}" 2> "{log}" && '
        '"{input.engine}" scan --hits "{output.windows}" --fasta "{input.fasta}" '
        '--pool "{output.pool}" --scores "{output.scores}" '
        '--weights "{input.weights}" --dna "' + rel(toml_get("dna")) + '" '
        '--flag4 "' + rel(toml_get("flag4_meta")) + '" 2>> "{log}"'

rule merge_scores:
    """[3] Merge per-chromosome scores -> canonical scores.jsonl."""
    input: expand(f"{OUT_FULLSCAN}/scores_chr{{c}}.jsonl", c=CHROMS)
    output: scores=rel(toml_get("scores"))    # -> output/dna_run/scores.jsonl
    log: "logs/full_merge.log"
    shell: 'cat "{input}" > "{output.scores}"'

rule select_top1pct:
    """[3] Top-1% selection -> top1pct.bed."""
    input:
        scores=rules.merge_scores.output.scores,
        engine=rules.build_engine.output.dna_scan,
    output: top=rel(toml_get("top1pct"))      # -> output/dna_run/top1pct.bed
    log: "logs/full_select.log"
    shell: '"{input.engine}" select --scores "{input.scores}" --top-pct 1.0 --out "{output.top}" 2> "{log}"'

rule fullscan_report:
    """[3] Per-chromosome window counts -> fullscan_report.json (density-chart source)."""
    input: expand(f"{OUT_FULLSCAN}/scores_chr{{c}}.jsonl", c=CHROMS)
    output: f"{OUT_FULLSCAN}/fullscan_report.json"
    log: "logs/full_report.log"
    run:
        import json
        report = {"per_chrom": {}}
        tot = 0
        for sf in sorted(input):
            c = os.path.basename(sf).replace("scores_", "").replace(".jsonl", "")
            n = sum(1 for _ in open(sf))
            tot += n
            report["per_chrom"][c] = n
        report["total_windows"] = tot
        with open(output[0], "w") as fh:
            json.dump(report, fh, indent=1)
        print(f"  {tot:,} windows scored — report saved")

rule full:
    """Target: whole-genome scan — final scores, top-1% selection, density report."""
    input:
        top=rules.select_top1pct.output.top,
        scores=rules.merge_scores.output.scores,
        report=rules.fullscan_report.output,

# ══════════════════════════════════════════════════════════════════════════════
# TRIAGE — 4-stage config pipeline (smoke: each stage <= 10 s, /tmp flat outputs;
# user: toml [input] -> toml [output])
# ══════════════════════════════════════════════════════════════════════════════
# outputs resolved at parse time (SNAKE_MODE decides base + names)
T_HITS   = f"{SMOKE_BASE}/hits.jsonl"   if MODE == "smoke" else rel(toml_get("hits"))
T_WIN    = f"{SMOKE_BASE}/hits.jsonl.win" if MODE == "smoke" else rel(toml_get("hits")) + ".win"
T_SCORES = f"{SMOKE_BASE}/scores.jsonl" if MODE == "smoke" else rel(toml_get("scores"))
T_POOL   = f"{SMOKE_BASE}/pool.npy"     if MODE == "smoke" else rel(toml_get("pool"))
T_TOP    = f"{SMOKE_BASE}/top1pct.bed"  if MODE == "smoke" else rel(toml_get("top1pct"))

rule parse_hits:
    """[2] Parse VCF.bgz -> hits.jsonl (Rust streaming parser)."""
    input:
        vcf=input_vcf,
        reader=rules.build_vcf_extract.output[0],
    output: hits=T_HITS
    log: "logs/triage_parse.log"
    benchmark: "benchmarks/triage_parse.tsv"
    params: min_af=toml_get("min_af")
    shell: '"{input.reader}" "{input.vcf}" "{output.hits}" --min-af "{params.min_af}" 2> "{log}"'

rule extract_windows:
    """[2.5] Attach 101-bp sequence windows from FASTA."""
    input:
        hits=rules.parse_hits.output.hits,
        fasta=input_fasta,
        window_extract=rules.build_engine.output.window_extract,
    output: windows=T_WIN
    log: "logs/triage_windows.log"
    shell: '"{input.window_extract}" --hits "{input.hits}" --fasta "{input.fasta}" --out "{output.windows}" 2> "{log}"'

rule triage_scan:
    """[3] Encoding + scoring — 72-slot 3-channel + 4d integer dot product."""
    input:
        hits=rules.extract_windows.output.windows,
        fasta=input_fasta,
        engine=rules.build_engine.output.dna_scan,
    output:
        scores=T_SCORES,
        pool=T_POOL,
    log: "logs/triage_scan.log"
    benchmark: "benchmarks/triage_scan.tsv"
    run:
        shell(f'"{input.engine}" scan --hits "{input.hits}" --fasta "{input.fasta}" '
              f'--pool "{output.pool}" --scores "{output.scores}"{weight_args()} 2> "{log}"')

rule triage_select:
    """[4] Top-pct selection."""
    input:
        scores=rules.triage_scan.output.scores,
        engine=rules.build_engine.output.dna_scan,
    output: top=T_TOP
    log: "logs/triage_select.log"
    params: top_pct=toml_get("top_pct")
    shell: '"{input.engine}" select --scores "{input.scores}" --top-pct "{params.top_pct}" --out "{output.top}" 2> "{log}"'

rule triage:
    """Target: user/smoke 4-stage pipeline (mode selected via SNAKE_MODE=smoke|user)."""
    input: rules.triage_select.output.top
    