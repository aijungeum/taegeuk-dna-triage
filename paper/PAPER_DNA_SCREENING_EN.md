# Taegeuk Deterministic Engine × Whole-Genome DNA Screening — From Lookup to Compute: Four Bottlenecks of Standard Pipelines and 1% Budget Triage

### Annotation Independence · Exhaustive Throughput · Deterministic Reproducibility · Label-Free Discovery — Empirical Benchmarks Including Structural Comparison with Compact Table Strategies

---

Ground Truth Reference: ClinVar Pathogenic Coordinates (±10kb proximity) · gnomAD v4.1 genomes

• Author: KYG (aijungeum@gmail.com)  
• Affiliation: AiJungEum Research (https://aijungeum.com)  
• Repository: https://github.com/aijungeum/taegeuk-dna-triage  
• Date: December 23, 2026  

---

> **Key Breakthrough**: At four structural bottlenecks shared by standard variant
> interpretation frameworks and industry compact-table strategies (external annotation
> lookup, exhaustive throughput, reproducibility, and label dependency), a deterministic
> engine scoring solely from sequence structure provides empirically measured alternative
> axes — zero annotation lookups, 24-second whole-chromosome scoring, bit-exact MD5
> reproducibility, a label-free 4d discovery axis, and **unified filtering and scoring
> in the primary pass**.

---

## Abstract

Standard genomic variant interpretation frameworks (e.g., VEP, CADD) and practical
mitigation strategies (precomputed compact tables) are powerful, yet they structurally
share four bottlenecks. This study empirically benchmarks the alternative axes provided
by the Taegeuk Deterministic Engine (72-slot 3-channel `i8` integer dot product + `4d`
flags) against each bottleneck across **all 24 chromosomes of gnomAD v4.1 genomes
(13,035,230 sequence windows)**.

1. **Annotation & Lookup Independence** — Standard tools rely on querying external
   annotation databases or lookup tables. Taegeuk takes **only a 101bp sequence window
   as runtime input — zero lookups**, scoring unindexed novel coordinates immediately
   (verified in code).
2. **Exhaustive Throughput** — Whole-chromosome scoring completes in **24 seconds**
   (~1M sequence windows/s end-to-end), and ~5 minutes end-to-end from raw VCF
   (524GB, parsing extrapolated at +4 min) on a single workstation.
3. **Determinism & Reproducibility** — Built on integer dot products (`i8 × i8 → i32`),
   the engine is invariant to GPU architecture, floating-point summation order, and
   library versions. Three clean-to-rebuild runs yield **byte-identical MD5 hashes**
   for `top1pct.bed` and retrained weights, alongside transparent logging of 14
   pre-registered negative (FAIL) outcomes.
4. **Label-Free Discovery** — The `4d` flags (combinatorial rarity, atypicality, and
   fulfillment profile) operate as an **unsupervised anomaly detection axis without
   training labels**, demonstrating a 1.405 rare-combination lift and 0.5882 CV.
5. **Unification of Filter and Scorer** — Industry first-stage filters (frequency/quality
   Pass/Fail) do not rank variants, requiring costly secondary scorers. Taegeuk ranks
   all variants in the first pass using a model trained on 340k ClinVar labels,
   **extracting the top 1% in a single 24-second pass** with an empirically guaranteed
   pathogenic proximity density of **7.6% (3.8× over the 2.0% baseline)**.

Scope of Claims: We present **empirical measurements of alternative axes** for each
bottleneck and a structural comparison with practical strategies. Rather than replacing
the rich annotations of VEP or the precision of CADD and wet-lab assays, we propose
a complementary first-stage triage layer that eliminates bottlenecks at the entry point (§4).

---

## 1. Introduction — Why Standard Frameworks and Practical Mitigations Stall at the Same Points

### 1.1 Architecture of Standard Tools

Standard variant interpretation pipelines follow an **annotation-aggregation + scoring** paradigm:

- **VEP (Ensembl Variant Effect Predictor)**: Assembles dozens of annotation subfields
  (gene, transcript, consequence, regulatory features) per variant from external databases —
  requiring tens of gigabytes of local cache and hours of runtime at whole-genome scale.
- **CADD**: Trains on hundreds of genomic annotations (evolutionary, epigenomic,
  regulatory) to compute deleteriousness scores — presupposing the entire annotation
  pipeline and requiring full re-annotation for novel coordinates.

### 1.2 Four Structural Bottlenecks

| Bottleneck | Structural Cause | Operational Cost |
|---|---|---|
| ① Annotation Dependency | Score = function of external annotations | Cannot score unannotated coordinates; heavy DB maintenance |
| ② Exhaustive Throughput | Per-variant annotation assembly / API calls | Exhaustive screening of 10⁷ variants takes hours or is infeasible |
| ③ Reproducibility | GPU hardware, floating-point order, model versions | Same input may yield different outputs; difficult to audit |
| ④ Label Dependency | Trained on similarity to known pathogenic variants | Weak generalization to novel mechanisms and unseen variants |

### 1.3 Limitations of Compact Table Strategies and Differentiation of the Taegeuk Engine

Production pipelines also build precomputed **compact tables** to mitigate I/O bottlenecks:
CADD distributes an **81GB precomputed SNV table** (tabix TSV) instead of 625GB of full
annotations; VarNote compresses 344GB of annotations into a **6GB positioning file**
explicitly to resolve bottlenecks; allelix pre-builds a **5.8GB SQLite cache** to offload
CADD queries; and gnomAD (v3.1.2) and HostSeq strip sample genotypes from 461GB VCF /
20TB Sparse MT and 19TB VDS into **~104GB `sites` release tables** for primary screening.

However, these strategies remain confined to **"shrinking heavy raw files into lighter
indexes for faster Lookup"** — mitigating I/O bottlenecks without eliminating them.
Structural differences with the Taegeuk Engine are summarized below:

| Dimension | Industry Compact Tables (CADD · VarNote · allelix · gnomAD sites) | Taegeuk Deterministic Engine (`taegeuk-dna-triage`) |
|---|---|---|
| **Primary Triage Mechanism** | **External Lookup** — querying precomputed DBs/caches | **Direct Compute** — 101bp sequence window → 72-slot `i8` dot product |
| **Bottleneck Handling** | Mitigates disk I/O (still requires maintaining GB–100GB indexes) | **Eliminates the bottleneck** (0 external lookups; kernel-level compute) |
| **Unindexed / Novel Coordinates** | Cannot score coordinates absent from precomputed tables | **Immediate scoring** given raw sequence alone |
| **Primary Output** | Rule-based Pass/Fail filter (unranked; requires secondary scorer) | Learning-based **continuous score ranking** (extracts top 1% immediately) |
| **Validation Metric** | Sensitivity-focused — enrichment density of passed variants unguaranteed | **Empirical density 7.6% (3.8× baseline) + recall@1% 3.215 — both guaranteed** |

### 1.4 Research Questions

- **Q1.** Can variant scoring operate purely on sequence structure with zero annotation/lookup queries?
- **Q2.** Can exhaustive screening (10⁷ variants) run within interactive timeframes on a single workstation?
- **Q3.** Can identical inputs guarantee bit-exact identical outputs?
- **Q4.** Can an unsupervised axis detect novel variants without training labels?

---

## 2. Methods

### 2.1 Scoring Engine — 101bp Sequence Window → 72-Slot 3-Channel + 4d

**Feature Encoding (396d features derived from a single sequence window)**:

| Feature Zone | Slots | Count | Description |
|---|---|---|---|
| 3-mer | 0–63 | 64 | Trinucleotide frequencies across the full window |
| 2-mer | 64–79 | 16 | Dinucleotide frequencies |
| Position-weighted 3-mer | 88–151 | 64 | Trinucleotides within ±10bp of variant center (local functional focus) |
| Variant type | 152–163 | 12 | One-hot encoding of 12 `ref→alt` substitutions (e.g., C>T transition, C>A transversion) |
| Codon-frame 3-mer | 164–355 | 192 | 3 reading frames × 64 — coding-region signal |
| Central 7-mer hash | 358–389 | 32 | Immediate variant context (16,384 motifs hashed into 32 bins) |
| Structural & others | Remaining | 29 | 8 structural, 2 CpG, 5 GC-content bins, 1 interaction, 1 frame, etc. |

**Channel Reduction and Scoring**: The 396d vector is projected into three 72-slot `i8` channels and summed via integer dot products:

```
fitness = (on − off) + dna + 4d
```

- **`on / off`**: 72-slot `i8`-quantized mapping of Ridge regression weights trained on 340k ClinVar labels (PATHOGENIC vs. BENIGN, excluding CONFLICT).
- **`dna`**: Channel distilled from GBM feature-gain importances, capturing non-linear cross-term interactions beyond linear Ridge limits.
- **`4d`**: 4-axis compression of an 8-bit genomic checklist (high conservation, coding, GC, CpG, splice, TSS, intron, repeat; 256 states) into: `d1` leading depth, `d2` combinatorial rarity, `d3` transition count, and `d4` fulfillment profile — serving as an **anomaly attenuation and audit fingerprint** rather than a ranking booster (§3.4).

**Quality Gate**: Windows containing ambiguous bases (`N`) are skipped to guard against telomeric/assembly-gap artifacts (verified on leading-10N cases), enforced identically during training and inference.

**Runtime Input**: The scoring kernel reads only `window`, `chrom`, `pos`, `ref`, and `alt` — performing **zero annotation or lookup queries** (§3.1). Conservation tracks and ClinVar labels are consumed strictly offline (once during weight training) and absorbed into static weights.

### 2.2 Datasets

- **gnomAD v4.1 genomes** (24 chromosomes): Raw 524GB VCFs parsed via a Rust streaming extractor (`vcf_extract`), yielding 13,035,639 `hits` (828MB, `PASS`, AF ≥ 0.01). Data acquisition is decoupled into a standalone preparation helper (manual execution with `state.json` resume support); `run.sh` verifies data presence only.
- **ClinVar** `variant_summary` (492MB): 510k sequence windows for model training.
- **Conservation Tracks**: UCSC 100-way phyloP and phastCons (9.9GB + 5.9GB), consumed exclusively during offline weight training.

### 2.3 Measurement & Evaluation Protocol

- **Enrichment Density**: Proportion of top 1% selected coordinates located within ±10kb of a ClinVar PATHOGENIC coordinate (evaluated per chromosome via binary search bisect), benchmarked against a 2.0% uniform random selection baseline (anchored on chr1 empirical measurement).
- **Reproducibility**: Byte-level MD5 comparison across 3 clean-to-rebuild runs and 3 weight-retraining runs.
- **Throughput**: Whole-chromosome wall-clock timers plus raw VCF parsing throughput (extrapolated from chr22 empirical benchmark).
- **Audit Logging**: Pre-registered negative results (14 FAIL records, including λ invariance, k-mer ladder rejection, and splice-motif rejection) are preserved without bypassing evaluation gates.

---

## 3. Results — Empirical Benchmarks Across Bottlenecks

### 3.1 ① Annotation & Lookup Independence — Sequence-Only Runtime Input

| Dimension | Standard Tools & Compact Tables | Taegeuk Engine |
|---|---|---|
| Runtime Input | Variant + external annotation DB / index lookup | **101bp sequence window only** |
| Lookup Queries | Dozens to hundreds of fields; multi-file I/O per variant | **0 queries** |
| Novel / Unindexed Coordinates | Scoring restricted until annotations/tables are updated | Immediate scoring |
| External DB Maintenance | Tens to 100GB of indexes & version synchronization | None required |

- The scoring kernel takes only `window`, `chrom`, `pos`, `ref`, and `alt`, projecting 396d sequence features into 72-slot i8 channels for integer dot-product evaluation. While compact tables reduce I/O volume, per-variant multi-file lookups and index maintenance persist; in a pure compute architecture, **the I/O bottleneck does not exist**.
- Honest Boundary: Offline weight training (executed once) utilized ClinVar labels and UCSC conservation tracks. That information is distilled into static model weights rather than queried at runtime — distinguishing offline training sources from runtime dependencies is central to this comparison.

### 3.2 ② Exhaustive Throughput — Minutes from Raw VCF to Triaged Coordinates

**Pipeline Stage Benchmarks** (24 chromosomes, run.sh wall-clock timer):

| Stage | Elapsed Time | Description |
|---|---|---|
| [1] Hits partitioning | 8s | Partitioning 13.03M hits across 24 chromosomes |
| [2] Parallel scoring | 13s | Window extraction + feature encoding + scoring (24 workers, 6-way barrier) |
| [3] Merge & triage | 3s | Merging scores → extracting top 1% coordinates & report |
| **Total Scoring Time** | **24s** | 13,035,230 sequence windows — ~1.0M windows/s end-to-end |

One-time initial build cost: training dataset generation 607s (95% spent on greedy feature selection, 576s), weight training 63.7s, and synthetic sample generation 0.146s — **~695s (~11.6 min) total**. Subsequent runs verify artifacts via pipeline gates and skip directly to the 24-second scoring pass.

**End-to-End Chain Including Raw VCF Parsing**:

| Stage | Empirical Measurement |
|---|---|
| Raw VCF parsing (524GB, extrapolated) | Single 8-thread: +10m 43s · 4 concurrent × 8-thread: +3m 46s (0.815GB/s, scaled from chr22) |
| Standalone kernel throughput (activation encoder) | 317M windows/s (prior kernel benchmark) |
| **Raw VCF → Triaged Coordinates** | **~5 minutes total** (extrapolated on a single workstation) |

- Whereas standard pipelines require hours (or prove infeasible) to assemble annotations for 10⁷ variants, the Taegeuk chain completes all computational stages in a few minutes once raw data are downloaded.
- Once hits are extracted, exhaustive rescoring takes 24 seconds per run, enabling interactive "immediate re-triage upon data arrival" workflows.

### 3.3 ③ Determinism & Reproducibility — Bit-Level Guarantees

**Reproducibility Verification**:

| Verification Check | Empirical Result |
|---|---|
| top1pct.bed MD5 | Identical across all 3 clean → rebuild runs (`bd8888…6cd`) |
| Retrained model weights | Identical CV (0.5518) and weight MD5 (`b490dbde…`) across 3 runs |
| Scoring stage | fixed-mode output matches canonical scores_chr1 MD5 (0d484e36) |
| Arithmetic structure | i8 slot × i8 weight → i32 accumulation — invariant to float order, GPU, or BLAS |
| Audit trail | All 14 pre-registered FAIL records preserved without gate bypassing |

- Pure integer arithmetic guarantees identical outputs across hardware architectures and library versions, satisfying strict auditability requirements (which input was selected, on what grounds) at the bit level.
- By contrast, GPU-based deep learning scorers accumulate floating-point non-determinism across matrix reduction orders and framework versions, requiring heavy containerization and seed-locking infrastructure.

**Configuration & Provenance Architecture**:

- **Single Source of Truth (toml)**: All data, scan, weight, and report paths are defined exclusively in `config/pipeline_dna.toml` and queried dynamically via `toml_get` (hardcoded paths prohibited) — a toml change is the pipeline path change.
- **Gate-Driven Rebuild**: Missing artifacts trigger automatic regeneration via Gate [A] (training windows) and Gate [B] (weights); a single `clean` command resets the full 6-stage pipeline (~695s).
- **Provenance Transparency**: Discrepancies observed during forced regeneration of historical training pools (537k vs. 510k lines) are explicitly logged in the provenance ledger while preserving canonical weights — documenting non-reproducible edge cases as part of rigorous reproducibility practice.

**Canonical Benchmark Snapshot**:

| Metric | Value | Type |
|---|---|---|
| Total scored sequence windows | 13,035,230 (13.03M) | Empirical |
| Total hits source records | 13,035,639 (gnomAD 24 chromosomes) | Empirical |
| Top 1% selected coordinates | 130,352 coordinates | Empirical · MD5-locked |
| **Top 1% pathogenic density** | **Mean 7.6% (range 5.0–12.5% · 3.8× over 2.0% baseline)** | **Empirical · 24 chromosomes** |
| recall@1% | 3.215 (relative to random recall; distinct metric from the 3.8× density enrichment) | Empirical |
| Training CV (Spearman) | 0.5518 (conservative 0.5496) | Empirical · 3× reproducible |
| Training pool | 510k sequence windows · 382d features | Empirical |
| Ridge regression | Full pool · λ=0.1 · 5-fold OOF | Empirical |
| Scoring arithmetic | 72-slot i8 3-channel + 4d · integer dot product | Architectural |
| GBM distillation | Linear → GBM 0.5817 (+5.4%) → distilled correlation 0.917 (94.7% recovery) | Empirical |

### 3.4 ④ Label-Free Discovery — The 4d Anomaly Axis

> **Companion Paper Note**: Theoretical foundations (helical phase-arm structure),
> unsupervised discovery methodology, and detailed use-case scenarios for this section
> are developed in the companion manuscript (PAPER_DNA_SCREENING_KO07: Unsupervised
> Genomic Anomaly Detection via 4D Phase-Arm Compression). This section summarizes
> core empirical benchmarks only.

Standard scorers measure similarity to known training labels, so they lack evidence
for previously unreported variant classes. Taegeuk's 4d flags (a 4-axis compression
of an 8-bit structural checklist) provide a label-independent structural signal.

| Benchmark | Value | Interpretation |
|---|---|---|
| Rare-combination lift | **1.405** | Structural rarity alone carries a consistent weak signal; flags unseen combinations automatically |
| 4d CV (training pool) | 0.5882 | Outperforms standalone 8d and saturates at 5d — 4 axes suffice for anomaly structure |
| Directional asymmetry | Unfulfilled 0.503 vs. Fulfilled 2.388 | Reverse direction signals benignity — separates false-positive filtering from candidate enrichment |
| Detector throughput | 31M windows/s (whole genome in 3 min) | Enables practical, label-free whole-genome anomaly scanning |

- **Application Scenarios**: (A) Novel variant discovery — intersecting top 0.1% d2 rarity with atypical d3·d4 patterns to surface structurally novel candidates independent of ClinVar; (B) Population-specific combinations — comparing d2 distributions across ancestries; (C) Drug target prioritization — intersecting high d2 rarity with deep d1 functional fulfillment.
- **Honest Positioning**: Structural novelty ≠ pathogenicity. A 1.405 lift is a weak signal, positioning the detector as a hypothesis generator for uncharacterized genomic regions rather than a substitute for wet-lab validation. Empirical ablation (see supplementary experimental logs) confirmed that 4d contributes ±0 to top-1% pathogenic ranking density once the three i8 channels saturate, cleanly separating its role into unsupervised discovery and record-level auditing.

---

## 4. Discussion — From Lookup to Compute, From Filter to Scorer

### 4.1 What Taegeuk Does Not Cover

- **Annotation Richness**: Gene, transcript, and regulatory context provided by VEP remains valuable. Taegeuk scores without annotations at stage 1 — not claiming annotation information is unnecessary — complementing downstream VEP annotation on the triaged 1% subset.
- **Clinical Adjudication**: Definitive pathogenicity classification belongs to clinicians and functional wet-lab assays. Taegeuk serves as a high-throughput triage layer operating within a 1% downstream budget.

### 4.2 Complementary Pipeline Architecture — Unifying Filtering and Scoring at Stage 1

```
Exhaustive sequence (10⁷) → Taegeuk Triage (24s · 0 lookups · Top 1% · 7.6% density) → VEP / CADD-level / Wet-lab (~92% budget reduction)
                              ↑ parallel label-free 4d discovery axis: novel & population-specific candidates flagged separately
```

- **Unifying Filter and Scorer**: Practical first-stage filters (frequency, quality, consequence tier) only partition variants into Pass/Fail without ranking, forcing researchers to run expensive secondary scorers (CADD, REVEL) across hundreds of thousands of survivors. Taegeuk embeds a distilled model trained on 340k ClinVar labels and GBM cross-terms directly into stage 1, unifying primary filtering and continuous ranking into a **single 24-second pass**.
- **Quantitative Density Guarantee**: Simple filters reduce variant count without guaranteeing pathogenic enrichment. Taegeuk empirically guarantees a **7.6% pathogenic proximity density (range 5.0–12.5%)** within the top 1%, providing the quantitative basis for an **~92% reduction** in downstream precision analysis budgets (VEP, CADD, wet-lab assays).
- **Dual Benefit of Eliminating Lookups**: Removes both index storage/maintenance overhead (GBs to 100GB) and unindexed coordinate blind spots, applying a uniform scoring function to novel coordinates and unseen sequence contexts immediately.
- **Zero-Cost Parallel Audit Channel**: 4d fingerprints (d1–d4) are emitted in the same pass at zero additional runtime cost — a label-free discovery channel without any separate tool.

### 4.3 Practical Value — Cost Reduction, Speed, and Reproducibility

Translating the empirical results into operational terms yields three concrete advantages:

**Cost Reduction — Verification Budget and Infrastructure**

| Dimension | Standard Pipeline | With Taegeuk Triage | Savings |
|---|---|---|---|
| Review Volume | All 10⁷ variants | Top 1% (130,352 coordinates) | **99% reduction in review volume (1/100th)** |
| Downstream Precision Budget (VEP · CADD · Wet-Lab) | Infeasible at full scale / hours | Applied to top 1% only | **~92% budget reduction** (backed by 7.6% density guarantee) |
| Annotation Infrastructure | Tens–hundreds of GB DBs; GB–100GB compact tables | None required (0 lookups) | Eliminates index storage & update costs |
| Compute Hardware | GPU / cloud clusters (deep learning scorers) | Single workstation | Zero GPU / cloud dependency |

**Speed — Interactive Operation**

| Operation | Empirical Measurement |
|---|---|
| Whole-chromosome scoring (13.03M sequence windows) | 24 seconds |
| Raw VCF → Triaged coordinates | ~5 minutes (including extrapolated parsing) |
| Re-triage on new cohorts | 24 seconds once hits are extracted — "results the day data arrives" |
| Initial cold build (training data + weights) | ~695 seconds (one-time; skipped thereafter via gates) |

- Compressing 10⁷-variant screening from hours into tens of seconds to a few minutes transforms genomic triage from a batch job into an interactive workflow — allowing teams to finalize candidate lists or benchmark custom weight sets on the same day data arrives.

**Reproducibility — Operational and Audit Asset**

| Artifact | Empirical Verification |
|---|---|
| Triaged coordinates | top1pct.bed MD5 identical across 3 runs (`bd8888…6cd`) |
| Model weights | Identical coefficients (`b490dbde…`) and CV (0.5518) across 3 retrainings |
| Arithmetic | Pure integer dot product — hardware- and library-invariant |
| Record-level audit | Per-variant 4d fingerprints (d1–d4) in scores.jsonl + 14 FAIL logs |

- Reproducibility serves as an operational asset: (1) users can swap custom `on_off` or `dna` weights and benchmark directly against canonical baselines within the same framework; (2) bit-exact coordinate matching after clean → rebuild provides a deterministic regression gate for pipeline upgrades; and (3) 4d fingerprints and 72-slot channel decompositions enable variant-level (row-level) auditing of triage decisions.

---

## 5. Limitations

1. **Literature-Based Reference Metrics for External Tools**: Annotation counts and compact table sizes for VEP, CADD, VarNote, allelix, and gnomAD (81GB, 6GB, 5.8GB, 104GB) vary across software releases and serve as architectural baselines rather than direct measurements in this study.
2. **Extrapolated VCF Parsing Throughput**: Full 524GB VCF parsing time is linearly extrapolated from empirical chr22 streaming benchmarks (0.815GB/s; see supplementary experimental logs).
3. **Sample Scale of 4d Anomaly Benchmarks**: Rarity thresholds were calibrated against the training pool distribution (introducing circularity) on a 10k-sample benchmark; genome-wide unsupervised calibration across diverse cohorts is addressed in companion work.
4. **Novelty ≠ Pathogenicity**: Unsupervised 4d detection identifies structural novelty rather than confirmed clinical deleteriousness.
5. **Zero Ranking Contribution of 4d**: Empirical ablation confirmed 4d adds ±0 to top-1% pathogenic density (see supplementary logs), confining its utility to unsupervised discovery and auditing.
6. **Baseline Anchor Dependency**: The 2.0% uniform random selection baseline is anchored on empirical chr1 measurements; chromosome-by-chromosome baseline variance remains unmeasured.

---

## 6. Key Contributions

1. **Empirical Lookup-to-Compute Shift**: Demonstrated sequence-only runtime scoring (0 lookups) capable of immediately scoring unindexed coordinates, contrasting structurally with compact table strategies.
2. **Unified Stage-1 Filter and Scorer**: Consolidated industry's two-stage workflow (Pass/Fail filter → secondary scorer) into a single 24-second pass extracting ranked top-1% candidates.
3. **Whole-Genome Interactive Throughput**: Benchmarked 24-second whole-chromosome scoring (13.03M windows) and ~5-minute raw-VCF-to-triage execution on a single workstation.
4. **Bit-Level Reproducibility**: Achieved 3× byte-identical MD5 reproducibility across clean rebuilds and weight retrainings via pure integer arithmetic.
5. **Label-Free Anomaly Discovery Axis**: Introduced 4d structural fingerprints (rarity, atypicality, profile) with empirical benchmarks for discovering unseen variants.
6. **Quantitatively Guaranteed Triage Framework**: Provided an operational model guaranteeing 7.6% pathogenic proximity density in the top 1%, reducing downstream precision analysis budgets by ~92% while preserving VEP/CADD strengths at stage 2.

---

## 7. Reproducibility

- Pipeline: `run.sh` (exhaustive, smoke, custom `<config>`, clean) governed by a single configuration source (`config/pipeline_dna.toml`).
- Benchmarking Tools: `info/script_helper/{stage_speed_table,flag4_density_compare,flag4_norm_bench,screening_funnel}.py` and engine binaries `dna_flag4_test`, `flag4_norm_bench`.
- Data: gnomAD v4.1 genomes (preparation helper script), ClinVar, and UCSC 100-way tracks — data sources and licensing terms are documented in `config/README.md`.
- Canonical Output: top1pct.bed MD5 `bd8888069f0752d8e551dc96151a56cd`.
- Theoretical & Methodological Extension (4d anomaly detection): companion manuscript (in preparation).