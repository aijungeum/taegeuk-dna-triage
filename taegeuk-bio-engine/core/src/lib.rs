//! taegeuk-bio-core — 태극 DNA 스크리닝 엔진 코어 (DNA 전용).
//!
//! DNA 파이프라인(dna_scan·window_extract)이 필요한 모듈만 남긴 최소 구성:
//!   dna_channel         — 72슬롯 3채널+4d 스코어링·가중치 매핑
//!   dna_default_weights — 내장 기본 가중치

pub mod dna_channel;
pub mod dna_default_weights;
