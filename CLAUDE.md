# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

**hammer_fastx** is a high-performance CLI toolkit for FASTA/FASTQ sequence processing, written in Rust. It provides 13 subcommands for common bioinformatics tasks: QC wrapping, demultiplexing, merging, filtering, statistics, translation, mutation counting, and motif search.

## Build & Run Commands

```bash
cargo build --release          # Build optimized binary
cargo build                    # Debug build
cargo run -- <subcommand>      # Run a subcommand (e.g., cargo run -- stats --inputfile a.fasta)
cargo test                     # Run all tests (unit + integration)
cargo test --test integration  # Run only integration tests
cargo test test_stats          # Run a specific test by name pattern
cargo test -- --nocapture      # Run tests with stdout visible
```

CI runs `cargo build --verbose && cargo test --verbose` on push/PR to master.

## Architecture

### Monolithic main.rs (Active Code)

The active entry point is **`src/main.rs`** (~2570 lines). All 13 subcommand modules and a shared `common` utility module are defined as **inline `mod` blocks** within this single file — not as separate files. `main()` parses CLI args via `clap` derive and dispatches through a `match` on the `Commands` enum.

### Subcommands

| CLI Name | Inline Module | Purpose |
|---|---|---|
| `demux_all` | `pipeline` | 3-step pipeline: fastp → flash2 → demux_only |
| `mergePE` | `merge_pe` | 2-step: fastp QC → flash2 merge |
| `fastp` | `fastp` | Wrapper for external `fastp` binary |
| `flash2` | `flash2` | Wrapper for external `flash2` binary |
| `demux_only` | `demux` | Multi-threaded barcode demultiplexing (crossbeam + rayon) |
| `stats` | `stats` | Sequence statistics (count, bases, length stats, optional CSV export) |
| `filter` | `filter` | Length-based filtering (batch or concatenation mode) |
| `merge_file` | `merge_file` | Merge multiple FASTA/FASTQ files (shuffle, gz, FASTQ→FASTA) |
| `Ns_count` | `ns_count` | Anchor-based N-block alignment counting (crossbeam + rayon) |
| `DNA2AA` | `dna2aa` | Batch DNA-to-protein translation (custom codon table) |
| `count_AA` | `count_aa` | AA mutation counting vs reference (DashMap concurrent hashmap) |
| `find_seq` | `find_seq` | Motif search with flanking region extraction |

### Concurrency Patterns

Several commands use the same producer-consumer architecture: **crossbeam channels** for I/O threads → **rayon** for parallel compute → single writer thread. This pattern appears in `demux`, `ns_count`, and `count_aa`.

### Refactoring State (src/commands/ and src/utils/)

A modularization effort is **in progress but incomplete**. `src/commands/stats.rs` and `src/utils/common.rs` have been extracted but are **not yet wired into the active build** — `src/main.rs` still contains duplicate inline copies. `src/main_new.rs` is a partial refactor that would not compile as-is. Do not assume `src/commands/` is the active code path.

## External Dependencies

`fastp` and `flash2` must be installed and on PATH. The `fastp`, `flash2`, `merge_pe`, and `demux_all` subcommands invoke these as external processes via `std::process::Command`.

## Key Libraries

- **`bio`** — FASTA/FASTQ readers, writers, reverse complement
- **`clap`** (derive) — CLI argument parsing with `--verbose/-v` global flag
- **`rayon`** — data parallelism
- **`crossbeam-channel`** — multi-producer multi-consumer channels for pipeline parallelism
- **`dashmap`** — concurrent hashmap (used in `count_aa`)
- **`flate2`** — gzip I/O
- **`tracing`** — structured logging (controlled by `-v` flag)

## Testing

Integration tests in `tests/integration_tests.rs` invoke the compiled binary via `std::process::Command` with temp files. Unit tests exist in the refactored modules (`src/commands/stats.rs`, `src/utils/common.rs`) but not in the monolithic `main.rs`.

## Input Formats

Supports `.fasta`, `.fa`, `.fna`, `.fastq`, `.fq`, and all corresponding `.gz` compressed variants. Format auto-detection reads the first byte (`>` = FASTA, `@` = FASTQ).
