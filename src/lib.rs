//! `vcfexpress`: a fast library and CLI for evaluating JavaScript expressions on VCF/BCF records
//! using JavaScriptCore.
//!
//! For embedding in Rust applications, start with [`Engine`] and [`EngineBuilder`].
//! For file-to-file or stdin-to-stdout streaming, see [`vcfexpress::VCFExpress`].

pub mod engine;
pub mod genotypes;
pub mod header;
pub mod prelude;
pub mod variant;
pub mod vcfexpress;

pub use engine::{CompiledExpr, Engine, EngineBuilder, Error, EvalOutput};
pub use vcfexpress::{EitherWriter, VCFExpress};
