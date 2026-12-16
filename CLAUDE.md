# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

VCFExpress is a high-performance Rust library and command-line tool for filtering and processing VCF/BCF files using JavaScript expressions powered by JavaScriptCore.

## Key Architecture

### Workspace & Core Components
- **crates/jsc**: Thin, zero-dependency Rust bindings to the JavaScriptCore C API (`JavaScriptCore` framework on macOS, `javascriptcoregtk-4.1` via `pkg-config` on Linux — no GTK GUI libs required)
- **src/lib.rs**: Public crate re-exports (`Engine`, `EngineBuilder`, `CompiledExpr`, `EvalOutput`, `Error`, `JsError`, `VCFExpress`, `EitherWriter`, `rust_htslib`); internal modules are private
- **src/engine.rs**: Decoupled, record-oriented `Engine` and `EngineBuilder` API for drop-in embedding
- **src/variant.rs**: `Variant` JS class bindings and `HeaderMap` tag cache
- **src/buffers.rs**: Zero-copy shared `TypedArray` buffers and JS bindings for FORMAT fields, `Genotypes`/`Genotype`/`GTAllele`, and lazy `sample()`/`samples()` views
- **src/header.rs**: `HeaderView` JS class bindings (mutable in preludes, read-only during record eval)
- **src/prelude.rs**: Built-in JS helpers (`print`, `console`, `pprint`, `map`, `filter`, `all`, `any`)
- **src/vcfexpress.rs**: High-level file/stream runner wrapping `Engine` with `bcf::Reader` and `EitherWriter`
- **src/main.rs**: CLI entry point using clap

### Design Patterns
- **Decoupled Engine**: `Engine` borrows `&mut bcf::Record` directly without owning readers/writers
- **Zero-Allocation Evaluation Scope**: Reusable protected JS `variant` and `header` objects whose private pointers are bound per evaluation and unconditionally cleared via an RAII drop guard
- **Implicit Return & Template Literals**: Expressions try implicit return first and fall back to function bodies; templates auto-wrap in backticks if needed

## Common Commands

```bash
# Build
cargo build --workspace
cargo build --release

# Lint
cargo clippy --workspace --all-targets

# Test
cargo test --workspace

# Run CLI
vcfexpress filter -e 'variant.info("AN") > 3000' -o output.bcf input.vcf
vcfexpress filter -p prelude.js -e 'variant.qual > 30' -t '${variant.chrom}:${variant.pos}' input.vcf
```

## Important Files
- `js-api.md`: Complete JavaScript and Rust library API documentation
- `tests/integration.rs`: Integration tests for `Engine` and `VCFExpress`
