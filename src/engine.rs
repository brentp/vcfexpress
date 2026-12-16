//! Decoupled, record-oriented JavaScript evaluation engine for VCF/BCF records.
//!
//! # Example
//!
//! ```no_run
//! use rust_htslib::bcf::{self, Read};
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

use rust_htslib::bcf::{
    self,
    header::{Header, HeaderView, TagLength, TagType},
};
use std::cell::RefCell;
use std::fmt;
use std::path::{Path, PathBuf};
use std::ptr;

use crate::header::{create_header_object, HeaderRef};
use crate::js::{
    call0, clear_internal_ptr, compile_expression, ensure_v8_initialized, eval_script, v8_str,
    value_to_bool, value_to_number, value_to_string, value_to_string_into, JsError,
};
use crate::prelude::install_prelude;
use crate::variant::{
    create_variant_object, HeaderMap, OwnedVariants, OwnedVariantsSlot, VariantRef,
};

/// Errors returned by [`EngineBuilder`] and [`Engine`].
#[derive(Debug)]
pub enum Error {
    Js(JsError),
    Htslib(rust_htslib::errors::Error),
    Io(std::io::Error),
    InvalidExpression(String),
    MissingInfoField(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Js(e) => write!(f, "JavaScript error: {}", e),
            Error::Htslib(e) => write!(f, "htslib error: {}", e),
            Error::Io(e) => write!(f, "I/O error: {}", e),
            Error::InvalidExpression(msg) => write!(f, "invalid expression: {}", msg),
            Error::MissingInfoField(tag) => write!(
                f,
                "INFO field '{}' not found in header (add it in a prelude with header.add_info if new)",
                tag
            ),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Error::Js(e) => Some(e),
            Error::Htslib(e) => Some(e),
            Error::Io(e) => Some(e),
            Error::InvalidExpression(_) | Error::MissingInfoField(_) => None,
        }
    }
}

impl From<JsError> for Error {
    fn from(e: JsError) -> Self {
        Error::Js(e)
    }
}

impl From<rust_htslib::errors::Error> for Error {
    fn from(e: rust_htslib::errors::Error) -> Self {
        Error::Htslib(e)
    }
}

impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Self {
        Error::Io(e)
    }
}

/// A compiled, GC-protected JavaScript expression for ad-hoc evaluation on [`Engine`].
pub struct CompiledExpr {
    func: v8::Global<v8::Function>,
}

/// Result of evaluating a single VCF/BCF record with [`Engine::eval`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum EvalOutput {
    /// The record did not pass any filter expression.
    Filtered,
    /// The record passed and no template was configured.
    Passed,
    /// The record passed and the configured template rendered this string.
    Template(String),
}

enum PreludeSource {
    Code { name: String, code: String },
    File(PathBuf),
}

struct SetInfoSpec {
    tag: String,
    expr: String,
}

struct CompiledSetInfo {
    tag: String,
    tag_type: TagType,
    _tag_len: TagLength,
    func: v8::Global<v8::Function>,
}

enum InfoValue {
    Flag(bool),
    Float(f32),
    Integer(i32),
    String(String),
    /// The expression returned `null`, `undefined` or `NaN`: remove the tag from the record.
    Missing(TagType),
}

/// Convert the result of a `set_info` expression to a value for an INFO tag of type `typ`.
///
/// `null`, `undefined` and `NaN` (e.g. `AC/AN` with `AN == 0`) mean "no value". For Integer and
/// Float tags anything other than a JS number is an error rather than being coerced, so a typo
/// or a wrong field does not silently write `0` or `NaN` for every record.
fn js_to_info_value(
    scope: &mut v8::PinScope<'_, '_>,
    val: v8::Local<'_, v8::Value>,
    tag: &str,
    typ: &TagType,
) -> Result<InfoValue, Error> {
    if matches!(typ, TagType::Flag) {
        return Ok(InfoValue::Flag(value_to_bool(scope, val)));
    }
    if val.is_null_or_undefined() {
        return Ok(InfoValue::Missing(*typ));
    }
    if matches!(typ, TagType::String) {
        return Ok(InfoValue::String(value_to_string(scope, val)?));
    }
    if !val.is_number() {
        let got = value_to_string(scope, val).unwrap_or_default();
        return Err(Error::InvalidExpression(format!(
            "set-expression for {typ:?} INFO tag '{tag}' must return a number, null or undefined; got '{got}'"
        )));
    }
    let n = value_to_number(scope, val)?;
    if n.is_nan() {
        return Ok(InfoValue::Missing(*typ));
    }
    Ok(match typ {
        TagType::Integer => {
            if !n.is_finite() || n < i32::MIN as f64 || n > i32::MAX as f64 {
                return Err(Error::InvalidExpression(format!(
                    "set-expression for Integer INFO tag '{tag}' returned {n}, which does not fit in an Integer"
                )));
            }
            InfoValue::Integer(n as i32)
        }
        _ => InfoValue::Float(n as f32),
    })
}

/// Builder for constructing a configured [`Engine`].
pub struct EngineBuilder {
    header: HeaderView,
    preludes: Vec<PreludeSource>,
    filters: Vec<String>,
    set_infos: Vec<SetInfoSpec>,
    template: Option<String>,
}

impl EngineBuilder {
    /// Start building an [`Engine`] from a VCF/BCF header.
    ///
    /// The header is duplicated internally so preludes can safely modify it
    /// (e.g. via `header.add_info(...)`) without mutating the reader's header.
    pub fn new(header: &HeaderView) -> Self {
        let dup = unsafe { rust_htslib::htslib::bcf_hdr_dup(header.as_ptr()) };
        Self {
            header: unsafe { HeaderView::from_ptr(dup) },
            preludes: Vec::new(),
            filters: Vec::new(),
            set_infos: Vec::new(),
            template: None,
        }
    }

    /// Add inline JavaScript prelude code to run once before variant evaluation.
    /// `header` is mutable during prelude execution.
    pub fn prelude_code(mut self, code: impl Into<String>) -> Self {
        let idx = self.preludes.len();
        self.preludes.push(PreludeSource::Code {
            name: format!("prelude_{}.js", idx),
            code: code.into(),
        });
        self
    }

    /// Add named inline JavaScript prelude code (the name appears in JS stack traces).
    pub fn prelude_code_named(mut self, name: impl Into<String>, code: impl Into<String>) -> Self {
        self.preludes.push(PreludeSource::Code {
            name: name.into(),
            code: code.into(),
        });
        self
    }

    /// Add a JavaScript prelude file to run once before variant evaluation.
    pub fn prelude_file(mut self, path: impl AsRef<Path>) -> Self {
        self.preludes
            .push(PreludeSource::File(path.as_ref().to_path_buf()));
        self
    }

    /// Add a boolean filter expression.
    ///
    /// Multiple filters use OR semantics (evaluation stops on the first passing expression).
    /// If no filters are added, all records pass.
    pub fn filter(mut self, expr: impl Into<String>) -> Self {
        self.filters.push(expr.into());
        self
    }

    /// Add multiple boolean filter expressions.
    pub fn filters<I, S>(mut self, exprs: I) -> Self
    where
        I: IntoIterator<Item = S>,
        S: Into<String>,
    {
        self.filters.extend(exprs.into_iter().map(Into::into));
        self
    }

    /// Add an INFO field assignment expression (`tag` must exist in the header or be added in a prelude).
    pub fn set_info(mut self, tag: impl Into<String>, expr: impl Into<String>) -> Self {
        self.set_infos.push(SetInfoSpec {
            tag: tag.into(),
            expr: expr.into(),
        });
        self
    }

    /// Add a `TAG=expr` INFO assignment specification (matching the CLI `--set-expression` syntax).
    pub fn set_expression(mut self, spec: impl Into<String>) -> Self {
        let spec = spec.into();
        if let Some((tag, expr)) = spec.split_once('=') {
            self.set_infos.push(SetInfoSpec {
                tag: tag.trim().to_string(),
                expr: expr.to_string(),
            });
        } else {
            // Defer error reporting to `build()` so builder methods stay infallible.
            self.set_infos.push(SetInfoSpec {
                tag: String::new(),
                expr: spec,
            });
        }
        self
    }

    /// Add multiple `TAG=expr` INFO assignment specifications.
    pub fn set_expressions<I, S>(mut self, specs: I) -> Self
    where
        I: IntoIterator<Item = S>,
        S: Into<String>,
    {
        for s in specs {
            self = self.set_expression(s);
        }
        self
    }

    /// Set a JavaScript template literal for text output (e.g. `"${variant.chrom}:${variant.pos}"`).
    pub fn template(mut self, tmpl: impl Into<String>) -> Self {
        self.template = Some(tmpl.into());
        self
    }

    /// Compile all preludes, filters, INFO expressions, and template into an [`Engine`].
    pub fn build(self) -> Result<Engine, Error> {
        ensure_v8_initialized();
        let owned_variants = Box::new(OwnedVariants::new());
        let mut isolate = v8::Isolate::new(Default::default());
        isolate.set_slot(OwnedVariantsSlot(
            owned_variants.as_ref() as *const OwnedVariants
        ));

        let mut state = Box::new(EvalState {
            variant: VariantRef {
                record: ptr::null_mut(),
                header_map: ptr::null(),
                owned: false,
            },
            header: HeaderRef {
                ptr: ptr::null_mut(),
                mutable: false,
                cached_samples: None,
            },
        });
        let mut header_box = Box::new(self.header);

        let build_result: Result<_, Error> = (|| {
            let scope = std::pin::pin!(v8::HandleScope::new(&mut isolate));
            let mut scope = scope.init();
            let context_local = v8::Context::new(&scope, Default::default());
            let context = v8::Global::new(&scope, context_local);
            let scope = &mut v8::ContextScope::new(&mut scope, context_local);

            install_prelude(scope)?;

            let header_map = Box::new(HeaderMap::new(scope)?);
            let global = context_local.global(scope);

            let variant_local =
                create_variant_object(scope, &mut state.variant as *mut VariantRef);
            let k_variant = v8_str(scope, "variant");
            global.set(scope, k_variant.into(), variant_local.into());
            let variant_obj = v8::Global::new(scope, variant_local);

            let header_local = create_header_object(scope, &mut state.header as *mut HeaderRef);
            let k_header = v8_str(scope, "header");
            global.set(scope, k_header.into(), header_local.into());
            let header_obj = v8::Global::new(scope, header_local);

            // Run preludes with mutable `header` bound.
            {
                state.header.ptr = header_box.as_mut() as *mut HeaderView;
                state.header.mutable = true;
                struct HeaderGuard(*mut HeaderRef);
                impl Drop for HeaderGuard {
                    fn drop(&mut self) {
                        unsafe {
                            (*self.0).ptr = ptr::null_mut();
                            (*self.0).mutable = false;
                        }
                    }
                }
                let _guard = HeaderGuard(&mut state.header as *mut HeaderRef);

                for prelude in &self.preludes {
                    match prelude {
                        PreludeSource::Code { name, code } => {
                            eval_script(scope, code, Some(name))?;
                        }
                        PreludeSource::File(path) => {
                            let code = std::fs::read_to_string(path).map_err(|e| {
                                std::io::Error::new(
                                    e.kind(),
                                    format!("Error reading prelude file {}: {}", path.display(), e),
                                )
                            })?;
                            let name = path.to_string_lossy();
                            eval_script(scope, &code, Some(&name))?;
                        }
                    }
                }
            }

            // Compile filter expressions
            let mut filters = Vec::with_capacity(self.filters.len());
            for (i, exp) in self.filters.iter().enumerate() {
                let name = format!("filter_{}", i);
                filters.push(compile_expression(scope, exp, Some(&name))?);
            }

            // Compile set_info expressions
            let mut set_infos = Vec::with_capacity(self.set_infos.len());
            for spec in &self.set_infos {
                if spec.tag.is_empty() {
                    return Err(Error::InvalidExpression(format!(
                        "set-expression must have the form NAME=EXPR, got '{}'",
                        spec.expr
                    )));
                }
                let (tag_type, tag_len) = header_box
                    .info_type(spec.tag.as_bytes())
                    .map_err(|_| Error::MissingInfoField(spec.tag.clone()))?;
                let name = format!("set_info_{}", spec.tag);
                let func = compile_expression(scope, &spec.expr, Some(&name))?;
                set_infos.push(CompiledSetInfo {
                    tag: spec.tag.clone(),
                    tag_type,
                    _tag_len: tag_len,
                    func,
                });
            }

            // Compile optional template
            let template = match &self.template {
                Some(t) => Some(compile_template_fn(scope, t)?),
                None => None,
            };

            Ok((
                context,
                variant_obj,
                header_obj,
                header_map,
                filters,
                set_infos,
                template,
            ))
        })();

        let (context, variant_obj, header_obj, header_map, filters, set_infos, template) =
            match build_result {
                Ok(v) => v,
                Err(e) => {
                    // Ensure cached_samples Global is dropped before `isolate` drops.
                    state.header.cached_samples = None;
                    return Err(e);
                }
            };

        // Pre-populate header_map pointer once; never changes for the lifetime of Engine.
        state.variant.header_map = header_map.as_ref() as *const HeaderMap;
        let translator = Translator::new(&header_box)?;

        Ok(Engine {
            context,
            variant_obj,
            header_obj,
            filters,
            set_infos,
            template,
            state,
            _header_map: header_map,
            header: header_box,
            translator,
            variants_evaluated: 0,
            variants_passing: 0,
            isolate: RefCell::new(isolate),
            _owned_variants: owned_variants,
        })
    }
}

fn compile_template_fn(
    scope: &mut v8::PinScope<'_, '_>,
    template: &str,
) -> Result<v8::Global<v8::Function>, Error> {
    let trimmed = template.trim();
    if !trimmed.contains('`') && !trimmed.contains("return ") {
        let wrapped = format!("`{}`", template);
        return Ok(compile_expression(scope, &wrapped, Some("template"))?);
    }
    Ok(compile_expression(scope, template, Some("template"))?)
}

/// Re-points records at a header that includes tags added by prelude scripts.
///
/// rust-htslib only exposes `Record::set_header` through `bcf::Writer::translate`, so this holds
/// a writer to the null device whose header matches the engine's. Nothing is written to it after
/// the header.
struct Translator {
    writer: bcf::Writer,
}

impl Translator {
    fn new(header: &HeaderView) -> Result<Self, Error> {
        let null = if cfg!(windows) { "NUL" } else { "/dev/null" };
        let writer =
            bcf::Writer::from_path(null, &Header::from_template(header), true, bcf::Format::Bcf)?;
        Ok(Self { writer })
    }

    #[inline]
    fn translate(&mut self, record: &mut bcf::Record) {
        if !std::ptr::eq(unsafe { record.header().as_ptr() }, unsafe {
            self.writer.header().as_ptr()
        }) {
            self.writer.translate(record);
        }
    }
}

struct EvalState {
    variant: VariantRef,
    header: HeaderRef,
}

/// Record-oriented JavaScript evaluation engine for VCF/BCF records.
///
/// Construct via [`Engine::builder`]. Callers keep ownership of their own
/// `bcf::Reader` / `bcf::Writer` and pass `&mut bcf::Record` directly to
/// [`Engine::eval`], [`Engine::passes`], or ad-hoc `eval_*` methods.
pub struct Engine {
    // Field order is load-bearing: all `v8::Global` handles must drop BEFORE `isolate`,
    // and `_owned_variants` (`Vec<v8::Weak>`) must drop AFTER `isolate` so V8 runs
    // guaranteed finalizers during `OwnedIsolate::drop`.
    context: v8::Global<v8::Context>,
    variant_obj: v8::Global<v8::Object>,
    header_obj: v8::Global<v8::Object>,
    filters: Vec<v8::Global<v8::Function>>,
    set_infos: Vec<CompiledSetInfo>,
    template: Option<v8::Global<v8::Function>>,
    state: Box<EvalState>,
    _header_map: Box<HeaderMap>,
    header: Box<HeaderView>,
    translator: Translator,
    variants_evaluated: usize,
    variants_passing: usize,
    isolate: RefCell<v8::OwnedIsolate>,
    _owned_variants: Box<OwnedVariants>,
}

impl Drop for Engine {
    fn drop(&mut self) {
        let isolate = self.isolate.get_mut();
        let scope = std::pin::pin!(v8::HandleScope::new(isolate));
        let mut scope = scope.init();
        let ctx = v8::Local::new(&scope, &self.context);
        let scope = &mut v8::ContextScope::new(&mut scope, ctx);
        let v_obj = v8::Local::new(scope, &self.variant_obj);
        let h_obj = v8::Local::new(scope, &self.header_obj);
        clear_internal_ptr(scope, v_obj);
        clear_internal_ptr(scope, h_obj);
        self.state.header.cached_samples = None;
    }
}

struct ScopeGuard {
    state: *mut EvalState,
    header_map: *const HeaderMap,
}

impl Drop for ScopeGuard {
    #[inline]
    fn drop(&mut self) {
        unsafe {
            (*self.state).variant.record = ptr::null_mut();
            (*self.state).header.ptr = ptr::null_mut();
            (*self.header_map).end_record();
        }
    }
}

impl Engine {
    /// Create an [`EngineBuilder`] initialized from a VCF/BCF header.
    pub fn builder(header: &HeaderView) -> EngineBuilder {
        EngineBuilder::new(header)
    }

    /// Return the VCF header (including any modifications made by prelude scripts).
    pub fn header(&self) -> &HeaderView {
        &self.header
    }

    /// Create an owned `bcf::Header` cloned from this engine's header, ready to pass to `bcf::Writer`.
    pub fn output_header(&self) -> Header {
        Header::from_template(&self.header)
    }

    /// Whether a template expression is configured on this engine.
    pub fn has_template(&self) -> bool {
        self.template.is_some()
    }

    /// Number of records evaluated via [`Engine::eval`].
    pub fn variants_evaluated(&self) -> usize {
        self.variants_evaluated
    }

    /// Number of records that passed filters via [`Engine::eval`].
    pub fn variants_passing(&self) -> usize {
        self.variants_passing
    }

    /// Execute arbitrary JavaScript code in the engine's global context (e.g. helper functions).
    pub fn exec(&mut self, code: &str) -> Result<(), Error> {
        let isolate = self.isolate.get_mut();
        let scope = std::pin::pin!(v8::HandleScope::new(isolate));
        let mut scope = scope.init();
        let ctx = v8::Local::new(&scope, &self.context);
        let scope = &mut v8::ContextScope::new(&mut scope, ctx);
        eval_script(scope, code, Some("exec"))?;
        Ok(())
    }

    /// Execute a JavaScript file in the engine's global context.
    pub fn exec_file(&mut self, path: impl AsRef<Path>) -> Result<(), Error> {
        let path = path.as_ref();
        let code = std::fs::read_to_string(path).map_err(|e| {
            std::io::Error::new(
                e.kind(),
                format!("Error reading JS file {}: {}", path.display(), e),
            )
        })?;
        let name = path.to_string_lossy();
        let isolate = self.isolate.get_mut();
        let scope = std::pin::pin!(v8::HandleScope::new(isolate));
        let mut scope = scope.init();
        let ctx = v8::Local::new(&scope, &self.context);
        let scope = &mut v8::ContextScope::new(&mut scope, ctx);
        eval_script(scope, &code, Some(&name))?;
        Ok(())
    }

    /// Compile an ad-hoc JavaScript expression (implicit return or function body).
    pub fn compile(&self, expr: &str) -> Result<CompiledExpr, Error> {
        let mut isolate = self.isolate.borrow_mut();
        let scope = std::pin::pin!(v8::HandleScope::new(&mut *isolate));
        let mut scope = scope.init();
        let ctx = v8::Local::new(&scope, &self.context);
        let scope = &mut v8::ContextScope::new(&mut scope, ctx);
        let func = compile_expression(scope, expr, Some("expr"))?;
        Ok(CompiledExpr { func })
    }

    /// Compile an ad-hoc JavaScript template expression.
    pub fn compile_template(&self, template: &str) -> Result<CompiledExpr, Error> {
        let mut isolate = self.isolate.borrow_mut();
        let scope = std::pin::pin!(v8::HandleScope::new(&mut *isolate));
        let mut scope = scope.init();
        let ctx = v8::Local::new(&scope, &self.context);
        let scope = &mut v8::ContextScope::new(&mut scope, ctx);
        let func = compile_template_fn(scope, template)?;
        Ok(CompiledExpr { func })
    }

    /// Point `record` at this engine's header, remapping its tag IDs if needed.
    ///
    /// Records read from a `bcf::Reader` carry the reader's header, which does not know about
    /// tags added by prelude scripts (`header.add_info(...)`). Every evaluation method calls this,
    /// so `set_info` and `variant.info()` work on those tags without the caller translating first.
    /// Calling it again on an already-translated record is a cheap pointer comparison.
    pub fn translate(&mut self, record: &mut bcf::Record) {
        self.translator.translate(record);
    }

    #[inline]
    fn bind_record(&mut self, record: &mut bcf::Record) -> ScopeGuard {
        self.translate(record);
        self._header_map.begin_record(record);
        self.state.variant.record = record as *mut bcf::Record;
        self.state.header.ptr = self.header.as_mut() as *mut HeaderView;
        self.state.header.mutable = false;
        ScopeGuard {
            state: self.state.as_mut() as *mut EvalState,
            header_map: self._header_map.as_ref() as *const HeaderMap,
        }
    }

    /// Apply configured `set_info` expressions to `record`.
    pub fn apply_set_info(&mut self, record: &mut bcf::Record) -> Result<(), Error> {
        if self.set_infos.is_empty() {
            return Ok(());
        }

        let mut results: Vec<(String, InfoValue)> = Vec::with_capacity(self.set_infos.len());
        {
            let _guard = self.bind_record(record);
            let isolate = self.isolate.get_mut();
            let scope = std::pin::pin!(v8::HandleScope::new(isolate));
            let mut scope = scope.init();
            let ctx = v8::Local::new(&scope, &self.context);
            let scope = &mut v8::ContextScope::new(&mut scope, ctx);
            for item in &self.set_infos {
                let val = call0(scope, &item.func)?;
                let iv = js_to_info_value(scope, val, &item.tag, &item.tag_type)?;
                results.push((item.tag.clone(), iv));
            }
        }

        for (tag, val) in results {
            let btag = tag.as_bytes();
            match val {
                InfoValue::Flag(true) => record.push_info_flag(btag)?,
                InfoValue::Flag(false) => record.clear_info_flag(btag)?,
                InfoValue::Float(f) => record.push_info_float(btag, &[f])?,
                InfoValue::Integer(i) => record.push_info_integer(btag, &[i])?,
                InfoValue::String(s) => record.push_info_string(btag, &[s.as_bytes()])?,
                InfoValue::Missing(TagType::Integer) => record.clear_info_integer(btag)?,
                InfoValue::Missing(TagType::Float) => record.clear_info_float(btag)?,
                InfoValue::Missing(TagType::String) => record.clear_info_string(btag)?,
                InfoValue::Missing(TagType::Flag) => record.clear_info_flag(btag)?,
            }
        }
        Ok(())
    }

    /// Evaluate configured `set_info` expressions, filter expressions, and optional template
    /// on a single VCF/BCF record, writing any template result into `buf` to avoid per-record
    /// `String` allocations. Returns `Ok(true)` if the record passed, `Ok(false)` if filtered.
    pub fn eval_into(&mut self, record: &mut bcf::Record, buf: &mut String) -> Result<bool, Error> {
        self.variants_evaluated += 1;

        if !self.set_infos.is_empty() {
            self.apply_set_info(record)?;
        }

        let _guard = self.bind_record(record);
        let isolate = self.isolate.get_mut();
        let scope = std::pin::pin!(v8::HandleScope::new(isolate));
        let mut scope = scope.init();
        let ctx = v8::Local::new(&scope, &self.context);
        let scope = &mut v8::ContextScope::new(&mut scope, ctx);

        let passed = if self.filters.is_empty() {
            true
        } else {
            let mut any_pass = false;
            for exp in &self.filters {
                let val = call0(scope, exp)?;
                if value_to_bool(scope, val) {
                    any_pass = true;
                    break;
                }
            }
            any_pass
        };

        if !passed {
            return Ok(false);
        }

        self.variants_passing += 1;
        if let Some(ref tmpl) = self.template {
            let val = call0(scope, tmpl)?;
            value_to_string_into(scope, val, buf)?;
        }
        Ok(true)
    }

    /// Evaluate configured `set_info` expressions, filter expressions, and optional template
    /// on a single VCF/BCF record.
    pub fn eval(&mut self, record: &mut bcf::Record) -> Result<EvalOutput, Error> {
        let mut buf = String::new();
        let passed = self.eval_into(record, &mut buf)?;
        if !passed {
            Ok(EvalOutput::Filtered)
        } else if self.template.is_some() {
            Ok(EvalOutput::Template(buf))
        } else {
            Ok(EvalOutput::Passed)
        }
    }

    /// Evaluate only the configured filter expressions on `record`.
    pub fn passes(&mut self, record: &mut bcf::Record) -> Result<bool, Error> {
        if self.filters.is_empty() {
            return Ok(true);
        }
        let _guard = self.bind_record(record);
        let isolate = self.isolate.get_mut();
        let scope = std::pin::pin!(v8::HandleScope::new(isolate));
        let mut scope = scope.init();
        let ctx = v8::Local::new(&scope, &self.context);
        let scope = &mut v8::ContextScope::new(&mut scope, ctx);
        for exp in &self.filters {
            let val = call0(scope, exp)?;
            if value_to_bool(scope, val) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Render the configured template (if any) for `record`, regardless of filters.
    pub fn render_template(&mut self, record: &mut bcf::Record) -> Result<Option<String>, Error> {
        if self.template.is_none() {
            return Ok(None);
        }
        let _guard = self.bind_record(record);
        let isolate = self.isolate.get_mut();
        let scope = std::pin::pin!(v8::HandleScope::new(isolate));
        let mut scope = scope.init();
        let ctx = v8::Local::new(&scope, &self.context);
        let scope = &mut v8::ContextScope::new(&mut scope, ctx);
        let val = call0(scope, self.template.as_ref().unwrap())?;
        let s = value_to_string(scope, val)?;
        Ok(Some(s))
    }

    /// Evaluate a compiled ad-hoc expression on `record` as a `bool`.
    pub fn eval_bool(
        &mut self,
        expr: &CompiledExpr,
        record: &mut bcf::Record,
    ) -> Result<bool, Error> {
        let _guard = self.bind_record(record);
        let isolate = self.isolate.get_mut();
        let scope = std::pin::pin!(v8::HandleScope::new(isolate));
        let mut scope = scope.init();
        let ctx = v8::Local::new(&scope, &self.context);
        let scope = &mut v8::ContextScope::new(&mut scope, ctx);
        let val = call0(scope, &expr.func)?;
        Ok(value_to_bool(scope, val))
    }

    /// Evaluate a compiled ad-hoc expression on `record` as a `String`.
    pub fn eval_string(
        &mut self,
        expr: &CompiledExpr,
        record: &mut bcf::Record,
    ) -> Result<String, Error> {
        let _guard = self.bind_record(record);
        let isolate = self.isolate.get_mut();
        let scope = std::pin::pin!(v8::HandleScope::new(isolate));
        let mut scope = scope.init();
        let ctx = v8::Local::new(&scope, &self.context);
        let scope = &mut v8::ContextScope::new(&mut scope, ctx);
        let val = call0(scope, &expr.func)?;
        Ok(value_to_string(scope, val)?)
    }

    /// Evaluate a compiled ad-hoc expression on `record` as an `f64`.
    pub fn eval_f64(
        &mut self,
        expr: &CompiledExpr,
        record: &mut bcf::Record,
    ) -> Result<f64, Error> {
        let _guard = self.bind_record(record);
        let isolate = self.isolate.get_mut();
        let scope = std::pin::pin!(v8::HandleScope::new(isolate));
        let mut scope = scope.init();
        let ctx = v8::Local::new(&scope, &self.context);
        let scope = &mut v8::ContextScope::new(&mut scope, ctx);
        let val = call0(scope, &expr.func)?;
        Ok(value_to_number(scope, val)?)
    }

    /// Evaluate a compiled ad-hoc expression on `record` as an `i64`.
    pub fn eval_i64(
        &mut self,
        expr: &CompiledExpr,
        record: &mut bcf::Record,
    ) -> Result<i64, Error> {
        Ok(self.eval_f64(expr, record)? as i64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_test_vcf(path: &str) -> (bcf::Writer, bcf::Record) {
        let mut header = Header::new();
        header.push_record(r#"##contig=<ID=chr1,length=10000>"#.as_bytes());
        header
            .push_record(r#"##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">"#.as_bytes());
        header.push_record(
            r#"##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Freq">"#.as_bytes(),
        );
        header.push_sample(b"S1");
        let wtr = bcf::Writer::from_path(path, &header, true, bcf::Format::Vcf).unwrap();
        let mut rec = wtr.empty_record();
        rec.set_rid(Some(wtr.header().name2rid(b"chr1").unwrap()));
        rec.set_pos(99);
        rec.set_qual(45.5);
        rec.set_alleles(&[b"A", b"G"]).unwrap();
        rec.push_info_integer(b"DP", &[25]).unwrap();
        rec.push_info_float(b"AF", &[0.25]).unwrap();
        (wtr, rec)
    }

    #[test]
    fn test_engine_builder_filter_and_template() {
        let path = "_test_engine_basic.vcf";
        let (wtr, mut rec) = make_test_vcf(path);

        let mut engine = Engine::builder(wtr.header())
            .prelude_code("function isDeep(v) { return v.info('DP') >= 20; }")
            .filter("isDeep(variant) && variant.qual > 30")
            .template("${variant.chrom}:${variant.pos}:${variant.REF}>${variant.ALT[0]}")
            .build()
            .unwrap();

        assert!(engine.passes(&mut rec).unwrap());
        let out = engine.eval(&mut rec).unwrap();
        assert_eq!(out, EvalOutput::Template("chr1:99:A>G".to_string()));
        assert_eq!(engine.variants_evaluated(), 1);
        assert_eq!(engine.variants_passing(), 1);

        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn test_engine_set_info_with_prelude_header_mod() {
        let path = "_test_engine_set_info.vcf";
        let (wtr, mut rec) = make_test_vcf(path);

        let mut engine = Engine::builder(wtr.header())
            .prelude_code(
                r#"
                header.add_info({ID: "DP2", Number: "1", Type: "Integer", Description: "Double DP"});
                "#,
            )
            .set_info("DP2", "variant.info('DP') * 2")
            .template("DP2=${variant.info('DP2')}")
            .build()
            .unwrap();

        // The record still carries the original header; the engine translates it to its own
        // header (which has DP2) without the caller doing anything.
        let out = engine.eval(&mut rec).unwrap();
        assert_eq!(out, EvalOutput::Template("DP2=50".to_string()));

        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn test_stashed_variant_throws_safely() {
        let path = "_test_engine_stash.vcf";
        let (wtr, mut rec) = make_test_vcf(path);

        let mut engine = Engine::builder(wtr.header()).build().unwrap();
        let stash = engine
            .compile("globalThis.leaked = variant; return true;")
            .unwrap();
        assert!(engine.eval_bool(&stash, &mut rec).unwrap());

        // Accessing leaked variant outside an evaluation scope must error cleanly, not UB.
        let err = engine.exec("globalThis.leaked.pos").unwrap_err();
        assert!(
            err.to_string()
                .contains("only valid during expression evaluation"),
            "unexpected error: {}",
            err
        );

        let _ = std::fs::remove_file(path);
    }
}
