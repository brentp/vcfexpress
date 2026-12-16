# vcfexpress

> [!CAUTION]
> While the output of vcfexpress is tested and reliable, the error messages might be lacking. Please [report](https://github.com/brentp/vcfexpress/issues).

[![Rust](https://github.com/brentp/vcfexpress/actions/workflows/rust.yml/badge.svg)](https://github.com/brentp/vcfexpress/actions/workflows/rust.yml) [![DOI](https://zenodo.org/badge/786874644.svg)](https://doi.org/10.5281/zenodo.14756837)

`vcfexpress` is a Rust library and CLI tool for evaluating user-defined **JavaScript** expressions (powered by **V8**) to filter, modify, and format VCF/BCF files.

- **Drop-in Rust library**: Use `Engine` and `EngineBuilder` to evaluate JS expressions directly on your own `rust_htslib::bcf::Record` stream.
- **CLI**: Filter VCF/BCF files, set INFO fields, run prelude scripts, and output custom text formats with JavaScript template literals.
- **Self-contained static JS runtime**: Statically links **V8** via the `v8` crate (no system JS/GTK/WebKit dependencies required).

See [js-api.md](js-api.md) for the full JavaScript and Rust library API reference, and
[examples/README.md](examples/README.md) for worked examples (HWE, genotype probabilities, sample groups,
VEP/SnpEff annotation parsing, and more).

# Rust Library Usage

Add `vcfexpress` with `default-features = false` to avoid pulling in CLI-only dependencies (`clap`, `env_logger`, `mimalloc`):

```toml
[dependencies]
vcfexpress = { version = "0.4", default-features = false }
```

Filter and format records with a template:

```rust
use vcfexpress::rust_htslib::bcf::{self, Read};
use vcfexpress::{Engine, EvalOutput};

let mut reader = bcf::Reader::from_path("input.vcf")?;
let mut engine = Engine::builder(reader.header())
    .prelude_code("function hiQual(v) { return v.qual > 30; }")
    .filter("hiQual(variant) && variant.info('DP') > 10")
    .template("${variant.chrom}:${variant.pos}")
    .build()?;

for record in reader.records() {
    let mut record = record?;
    if let EvalOutput::Template(line) = engine.eval(&mut record)? {
        println!("{}", line);
    }
}
```

Or filter, modify headers/INFO fields, and write matching variants to BCF:

```rust
use vcfexpress::rust_htslib::bcf::{self, Read};
use vcfexpress::{Engine, EvalOutput};

let mut reader = bcf::Reader::from_path("input.vcf")?;
let mut engine = Engine::builder(reader.header())
    .prelude_code(r#"
        header.add_info({ ID: "DP2", Number: "1", Type: "Integer", Description: "Double DP" });
    "#)
    .filter("variant.qual > 30 && variant.info('DP') > 10")
    .set_info("DP2", "variant.info('DP') * 2")
    .build()?;

let mut writer = bcf::Writer::from_path(
    "output.bcf",
    &engine.output_header(),
    false,
    bcf::Format::Bcf,
)?;

for record in reader.records() {
    let mut record = record?;
    if matches!(engine.eval(&mut record)?, EvalOutput::Passed) {
        writer.translate(&mut record);
        writer.write(&record)?;
    }
}
```

# CLI Examples

```bash
# Extract a single variant and output BED
vcfexpress filter -e "variant.id === 'rs2124717267'" \
    --template '${variant.chrom}\t${variant.start}\t${variant.stop}' -o var.bed input.vcf

# Filter based on INFO and write BCF
vcfexpress filter -e "variant.info('AN') > 3000" -o high_an.bcf input.vcf

# Check that all samples have DP > 10
vcfexpress filter -e 'all(dp => dp > 10, variant.format("DP"))' -o all-high-dp.bcf input.vcf

# Inspect a single sample's FORMAT fields
vcfexpress filter \
    -e 'const s = variant.sample("NA12878"); return s.DP > 10 && s.GQ > 20 && s.GT[0] === 1 && s.GT[1] === 1;' \
    -o output.bcf input.vcf

# Add a new INFO field in a prelude and populate it
# prelude.js:
#   header.add_info({ID: "af_copy", Number: "1", Description: "copy of AF[0]", Type: "Float"});
vcfexpress filter -p prelude.js -e 'variant.format("AD")[0][1] > 0' \
    -s 'af_copy=variant.info("AF", 0)' input.vcf > output.vcf
```

## VEP / SnpEff annotations

[`scripts/csq.js`](scripts/csq.js) parses VEP (`CSQ`/`vep`) and SnpEff (`ANN`/`EFF`) INFO fields into objects
whose properties are named by the header's `Format:` description.

```bash
# prelude.js:
#   var desc = parse_description(header.info_get("vep").Description);
vcfexpress filter -p scripts/csq.js -p prelude.js \
    -e "new CSQS(variant.info('vep'), desc).any(c => c.IMPACT === 'HIGH' && c.gnomADe_AF < 0.001)" \
    -o rare-high-impact.bcf input.vcf.gz
```

See [examples/README.md](examples/README.md#parse-vep--snpeff-annotations) for the full API.

```js
// Variant properties & methods
variant.chrom           // string (readonly)
variant.REF             // string (get/set)
variant.ALT             // string[] (get/set)
variant.id              // string (get/set)
variant.start           // number (readonly, 0-based)
variant.stop            // number (readonly)
variant.pos             // number (get/set, 0-based)
variant.qual            // number (get/set)
variant.filters         // string[] (get/set)
variant.FILTER          // string | null (get/set, first filter)
variant.genotypes       // Genotypes (array-like, 0-based)
variant.format("DP")    // Int32Array | Float32Array | TypedArray[] | string[] | null
variant.info("AF", 0)   // number | string | boolean | array | null (optional 0-based index)
variant.sample("S1")    // lazy object of FORMAT fields for one sample (with GT, phase, alts)
variant.samples()       // { [sampleName]: { ... } } for all samples (optional field subset)
variant.copy()          // owned, independent copy safe to retain across variants
String(variant)         // tab-delimited VCF line

// Genotypes (0-based)
const gt = variant.genotypes[0]; // Genotype for sample 0
String(gt);                      // e.g. "0/1", "0|1", "./."
gt.alts;                         // count of non-ref, non-missing alleles
gt.length;                       // ploidy
gt[0].phased;                    // boolean
gt[0].allele;                    // number | null (0 = ref, 1 = first alt, null = missing)

// Header (mutable in prelude, read-only during variant evaluation)
header.samples;                  // string[] (get/set; setting subsets samples)
header.info_get("DP");           // { ID, Number, Type, Description, ... } | null
header.format_get("AD");         // { ID, Number, Type, Description, ... } | null
header.add_info({ ID: "NEW", Number: "1", Type: "Integer", Description: "..." });
header.add_format({ ID: "NEW", Number: "1", Type: "Integer", Description: "..." });
header.add_filter({ ID: "LowQual", Description: "Qual less than 50" });

// Built-in helpers: print, console.{log,warn,error}, pprint, map, filter, all, any
const s = variant.sample("NA12878");
pprint(s);
```

# Usage

```
Filter a VCF/BCF and optionally print by JavaScript template expression. If no template is given the output will be VCF/BCF

Usage: vcfexpress filter [OPTIONS] <PATH>

Arguments:
  <PATH>  Path to input VCF or BCF file (use '-' for stdin)

Options:
  -e, --expression <EXPRESSION>
          Boolean JavaScript expression(s) to filter the VCF or BCF file
  -s, --set-expression <SET_EXPRESSION>
          Expression(s) to set existing INFO field(s) (new ones can be added in prelude), e.g. --set-expression "AFmax=Math.max(variant.info('AF'), variant.info('AFx'))"
  -t, --template <TEMPLATE>
          JavaScript template expression, e.g. '${variant.chrom}:${variant.pos}'
  -p, --js-prelude <JS_PRELUDE>
          File(s) containing JavaScript code to run once before any variants are processed. `header` is available here to access or modify the header
  -o, --output <OUTPUT>
          Optional output file. Default is stdout
  -h, --help
          Print help
  -V, --version
          Print version
```
