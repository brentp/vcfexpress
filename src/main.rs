#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

use clap::{Parser, Subcommand};
use vcfexpress::VCFExpress;

/// Filter and transform VCF/BCF files using JavaScript expressions.
#[derive(Parser)]
#[command(version, about, author)]
#[command(arg_required_else_help(true))]
#[command(propagate_version = true)]
#[command(help_template = "
{name} {version}
{author-with-newline}{about-with-newline}
{usage-heading} {usage}

{all-args}{after-help}
")]
struct Cli {
    #[command(subcommand)]
    command: Option<Commands>,
}

#[derive(Subcommand)]
pub enum Commands {
    /// Filter a VCF/BCF and optionally print by JavaScript template expression.
    /// If no template is given the output will be VCF/BCF.
    #[command(arg_required_else_help(true))]
    #[command(help_template = "
{name} {version}
{about-with-newline}
{usage-heading} {usage}

{all-args}{after-help}
")]
    Filter {
        /// Path to input VCF or BCF file (use '-' for stdin)
        path: String,

        /// Boolean JavaScript expression(s) to filter the VCF or BCF file
        #[arg(short, long)]
        expression: Vec<String>,

        /// Expression(s) to set existing INFO field(s) (new ones can be added in prelude),
        /// e.g. --set-expression "AFmax=Math.max(variant.info('AF'), variant.info('AFx'))"
        #[arg(short = 's', long)]
        set_expression: Vec<String>,

        /// JavaScript template expression, e.g. '${variant.chrom}:${variant.pos}'
        #[arg(short, long)]
        template: Option<String>,

        /// File(s) containing JavaScript code to run once before any variants are processed.
        /// `header` is available here to access or modify the header.
        #[arg(short = 'p', long, alias = "prelude")]
        js_prelude: Vec<String>,

        /// Optional output file. Default is stdout.
        #[arg(short, long)]
        output: Option<String>,
    },
}

fn filter_main(
    path: String,
    expressions: Vec<String>,
    set_expression: Vec<String>,
    template: Option<String>,
    js_prelude: Vec<String>,
    output: Option<String>,
) -> Result<(), Box<dyn std::error::Error>> {
    env_logger::init();
    let start_time = std::time::Instant::now();

    let mut vcfexpr = VCFExpress::new(
        &path,
        expressions,
        set_expression,
        template,
        js_prelude,
        output,
    )?;

    let (written, total) = vcfexpr.run()?;
    let elapsed_ms = start_time.elapsed().as_millis().max(1) as f64;
    let pct = if total > 0 {
        written as f64 / total as f64 * 100.0
    } else {
        0.0
    };
    log::info!(
        "{} of {} records written ({:.2}%) in {:.1}s. evaluated {:.0} variants/second",
        written,
        total,
        pct,
        elapsed_ms / 1000.0,
        1000.0 * (total as f64 / elapsed_ms)
    );
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = Cli::parse();
    match args.command {
        Some(Commands::Filter {
            path,
            expression,
            set_expression,
            template,
            js_prelude,
            output,
        }) => {
            filter_main(
                path,
                expression,
                set_expression,
                template,
                js_prelude,
                output,
            )?;
        }
        None => {
            println!("No command provided");
        }
    }
    Ok(())
}
