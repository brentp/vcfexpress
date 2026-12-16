//! `vcfexpress`: a fast library and CLI for evaluating JavaScript expressions on VCF/BCF records
//! using JavaScriptCore.
//!
//! For embedding in Rust applications, start with [`Engine`] and [`EngineBuilder`].
//! For file-to-file or stdin-to-stdout streaming, see [`VCFExpress`].
//!
//! When depending on `vcfexpress` as a library, disable default features to avoid pulling in
//! CLI-only dependencies (`clap`, `env_logger`, `mimalloc`):
//!
//! ```toml
//! [dependencies]
//! vcfexpress = { version = "0.4", default-features = false }
//! ```
//!
//! # Filtering and Templates
//!
//! ```no_run
//! use vcfexpress::rust_htslib::bcf::{self, Read};
//! use vcfexpress::{Engine, EvalOutput};
//!
//! let mut reader = bcf::Reader::from_path("input.vcf")?;
//! let mut engine = Engine::builder(reader.header())
//!     .prelude_code("function hiQual(v) { return v.qual > 30; }")
//!     .filter("hiQual(variant) && variant.info('DP') > 10")
//!     .template("${variant.chrom}:${variant.pos}")
//!     .build()?;
//!
//! for record in reader.records() {
//!     let mut record = record?;
//!     if let EvalOutput::Template(line) = engine.eval(&mut record)? {
//!         println!("{}", line);
//!     }
//! }
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Modifying Headers and Setting INFO Fields
//!
//! ```no_run
//! use vcfexpress::rust_htslib::bcf::{self, Read};
//! use vcfexpress::{Engine, EvalOutput};
//!
//! let mut reader = bcf::Reader::from_path("input.vcf")?;
//! let mut engine = Engine::builder(reader.header())
//!     .prelude_code(r#"
//!         header.add_info({ ID: "DP2", Number: "1", Type: "Integer", Description: "Double DP" });
//!     "#)
//!     .set_info("DP2", "variant.info('DP') * 2")
//!     .build()?;
//!
//! let mut writer = bcf::Writer::from_path(
//!     "output.bcf",
//!     &engine.output_header(),
//!     false,
//!     bcf::Format::Bcf,
//! )?;
//!
//! for record in reader.records() {
//!     let mut record = record?;
//!     if matches!(engine.eval(&mut record)?, EvalOutput::Passed) {
//!         writer.translate(&mut record);
//!         writer.write(&record)?;
//!     }
//! }
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Ad-hoc Compiled Expressions
//!
//! ```no_run
//! use vcfexpress::rust_htslib::bcf::{self, Read};
//! use vcfexpress::Engine;
//!
//! let mut reader = bcf::Reader::from_path("input.vcf")?;
//! let mut engine = Engine::builder(reader.header()).build()?;
//!
//! let is_snp = engine.compile("variant.REF.length === 1 && variant.ALT[0].length === 1")?;
//! let qual_ratio = engine.compile("variant.qual / variant.info('DP')")?;
//!
//! for record in reader.records() {
//!     let mut record = record?;
//!     if engine.eval_bool(&is_snp, &mut record)? {
//!         let qd = engine.eval_f64(&qual_ratio, &mut record)?;
//!         println!("QD = {qd:.2}");
//!     }
//! }
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod buffers;
mod engine;
mod header;
mod prelude;
mod variant;
mod vcfexpress;

pub use engine::{CompiledExpr, Engine, EngineBuilder, Error, EvalOutput};
pub use jsc::JsError;
pub use rust_htslib;
pub use vcfexpress::{EitherWriter, VCFExpress};
