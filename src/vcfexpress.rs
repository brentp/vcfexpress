//! High-level file/stream runner wrapping [`crate::Engine`] with `bcf::Reader` and [`EitherWriter`].

use rust_htslib::bcf::{self, Read};
use std::io::Write;
use std::path::Path;

use crate::engine::{Engine, Error, EvalOutput};

/// Encapsulates the output destination: VCF/BCF writer when no template is set,
/// or buffered text writer (`File` / `Stdout`) when a template is set.
pub enum EitherWriter {
    Vcf(bcf::Writer),
    File(std::io::BufWriter<std::fs::File>),
    Stdout(std::io::BufWriter<std::io::Stdout>),
}

impl EitherWriter {
    pub fn translate(&mut self, record: &mut bcf::Record) {
        if let EitherWriter::Vcf(ref mut w) = self {
            w.translate(record);
        }
    }

    pub fn write_str(&mut self, s: &str) -> std::io::Result<u32> {
        match self {
            EitherWriter::Vcf(_) => Err(std::io::Error::other(
                "did not expect VCF writer with template",
            )),
            EitherWriter::File(ref mut f) => writeln!(f, "{}", s).map(|_| 1),
            EitherWriter::Stdout(ref mut f) => writeln!(f, "{}", s).map(|_| 1),
        }
    }

    pub fn write_record(&mut self, record: &bcf::Record) -> std::io::Result<u32> {
        match self {
            EitherWriter::Vcf(ref mut wtr) => {
                wtr.write(record).map(|_| 1).map_err(std::io::Error::other)
            }
            _ => Err(std::io::Error::other(
                "expected VCF writer without template",
            )),
        }
    }

    pub fn write_output(
        &mut self,
        output: &EvalOutput,
        record: &bcf::Record,
    ) -> std::io::Result<u32> {
        match output {
            EvalOutput::Filtered => Ok(0),
            EvalOutput::Passed => self.write_record(record),
            EvalOutput::Template(s) => self.write_str(s),
        }
    }
}

fn get_vcf_format(path: &str) -> bcf::Format {
    if path.ends_with(".bcf") || path.ends_with(".bcf.gz") {
        bcf::Format::Bcf
    } else {
        bcf::Format::Vcf
    }
}

/// High-level streaming processor that opens a VCF/BCF reader, runs an [`Engine`],
/// and writes matching records or rendered templates to an [`EitherWriter`].
///
/// For embedding in custom Rust pipelines where you manage your own reader/writer,
/// use [`Engine`] directly.
pub struct VCFExpress {
    engine: Engine,
    reader: Option<bcf::Reader>,
    writer: Option<EitherWriter>,
}

impl VCFExpress {
    pub fn new(
        vcf_path: &str,
        expressions: Vec<String>,
        set_expressions: Vec<String>,
        template: Option<String>,
        js_preludes: Vec<String>,
        output: Option<String>,
    ) -> Result<Self, Error> {
        let mut reader = match vcf_path {
            "-" | "stdin" => bcf::Reader::from_stdin()?,
            _ => bcf::Reader::from_path(vcf_path)?,
        };
        let _ = reader.set_threads(2);

        let mut builder = Engine::builder(reader.header());
        for path in js_preludes {
            builder = builder.prelude_file(path);
        }
        builder = builder
            .filters(expressions)
            .set_expressions(set_expressions);
        if let Some(tmpl) = template {
            builder = builder.template(tmpl);
        }
        let engine = builder.build()?;

        let header = engine.output_header();
        let writer = if !engine.has_template() {
            EitherWriter::Vcf(if let Some(output) = output {
                let format = get_vcf_format(&output);
                let mut wtr =
                    bcf::Writer::from_path(&output, &header, !output.ends_with(".gz"), format)?;
                let _ = wtr.set_threads(2);
                wtr
            } else {
                bcf::Writer::from_stdout(&header, true, bcf::Format::Vcf)?
            })
        } else if output.is_none() || output.as_deref() == Some("-") {
            EitherWriter::Stdout(std::io::BufWriter::new(std::io::stdout()))
        } else {
            let file = std::fs::File::create(output.unwrap())?;
            EitherWriter::File(std::io::BufWriter::new(file))
        };

        Ok(Self {
            engine,
            reader: Some(reader),
            writer: Some(writer),
        })
    }

    /// Borrow the underlying [`Engine`].
    pub fn engine(&self) -> &Engine {
        &self.engine
    }

    /// Mutably borrow the underlying [`Engine`].
    pub fn engine_mut(&mut self) -> &mut Engine {
        &mut self.engine
    }

    /// Load additional JavaScript code from a file into the engine.
    pub fn add_js_code(&mut self, path: impl AsRef<Path>) -> Result<(), Error> {
        self.engine.exec_file(path)
    }

    /// Take ownership of the `bcf::Reader`.
    pub fn reader(&mut self) -> bcf::Reader {
        self.reader.take().expect("reader already taken")
    }

    /// Take ownership of the `EitherWriter`.
    pub fn writer(&mut self) -> EitherWriter {
        self.writer.take().expect("writer already taken")
    }

    /// Stream all records from input to output, returning `(written, total)`.
    pub fn run(&mut self) -> Result<(u64, u64), Error> {
        let mut reader = self.reader();
        let mut writer = self.writer();
        let mut written = 0u64;
        let mut total = 0u64;
        let has_template = self.engine.has_template();
        let mut line_buf = String::with_capacity(256);

        for record in reader.records() {
            let mut record = record?;
            writer.translate(&mut record);
            if self.engine.eval_into(&mut record, &mut line_buf)? {
                written += if has_template {
                    writer.write_str(&line_buf)? as u64
                } else {
                    writer.write_record(&record)? as u64
                };
            }
            total += 1;
        }
        Ok((written, total))
    }
}
