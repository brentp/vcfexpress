# VCFExpress JavaScript & Rust Library API

VCFExpress uses **JavaScriptCore** (via the lightweight [`jsc`](crates/jsc) C-API sub-crate) to evaluate user-defined JavaScript expressions on VCF/BCF records.

## Expression Syntax

- **Implicit return**: Single expressions work directly without `return`:
  - `variant.qual > 30 && variant.info("AN") > 3000`
- **Multi-statement blocks**: Statements with `const`/`let`/semicolons and explicit `return` also work:
  - `const s = variant.sample("NA12878"); return s.DP > 10 && s.GQ > 20;`
- **Templates (`--template`)**: Standard JavaScript template literals. If you omit backticks, VCFExpress wraps the template in backticks automatically:
  - `${variant.chrom}\t${variant.start}\t${variant.stop}`

## Built-in Globals

- `print(...args)` / `console.log(...args)`: Print to stderr (stdout is reserved for VCF/template output)
- `console.warn(...args)` / `console.error(...args)`: Print to stderr
- `pprint(value)`: Pretty-print an object/array as JSON
- `map(fn, iterable, [skipNull])`, `filter(fn, iterable, [skipNull])`, `all(fn, iterable, [skipNull])`, `any(fn, iterable, [skipNull])`: Convenience helpers working on Arrays, array-likes such as `variant.genotypes`, and plain Objects (standard JS `Array.prototype.map/filter/every/some` are also available).

## `variant` Object

Available during filter, `--set-expression`, and `--template` evaluation.

### Properties

- `variant.chrom` (string, readonly): Chromosome name
- `variant.pos` (number, get/set): 0-based position
- `variant.start` (number, readonly): Start position (same as `pos`)
- `variant.stop` (number, readonly): End position
- `variant.qual` (number, get/set): Variant quality score
- `variant.id` (string, get/set): Variant ID
- `variant.REF` (string, get/set): Reference allele
- `variant.ALT` (`string[]`, get/set): Array of alternate alleles (0-based; `["."]` if none)
- `variant.FILTER` (`string | null`, get/set): First filter value
- `variant.filters` (`string[]`, get/set): Array of all filter values (setter accepts `string` or `string[]`)
- `variant.genotypes` (`Genotypes`, readonly): Array-like collection of `Genotype` objects (0-based)

### Methods

- `variant.info(field_name, [index])`:
  - Returns number / string / boolean / array / `null` depending on INFO header definition
  - Optional 0-based `index` for multi-value fields
- `variant.format(field_name)`:
  - Returns per-sample values (or `null` if missing on the current record)
  - Numeric `Number=1` fields return a zero-copy `Int32Array` or `Float32Array` view; multi-value numeric fields return an array of per-sample `Int32Array`/`Float32Array` views. String fields return `string[]`.
  - **Lifetime:** Returned numeric views reuse internal buffers across variants — call `variant.format("DP").slice()` (or `variant.format("AD").map(a => a.slice())` for multi-value fields) if you need to retain values across records.
- `variant.sample(sample_name)`:
  - Returns a lazy, zero-copy view of all FORMAT fields for that sample (valid for the current variant)
  - `GT`: 0-based array of allele integers (`null` for missing `.`)
  - `phase`: `boolean[]` indicating phasing per allele
  - `alts`: number of non-reference, non-missing alleles
  - **Lifetime:** Multi-value numeric fields on a sample (e.g. `s.AD`, `s.PL`) are `TypedArray` views into reused buffers — call `s.AD.slice()` to retain across variants. Scalar fields (`s.DP`, `s.GQ`, `s.alts`) and `s.GT`/`s.phase` are safe to retain once read.
- `variant.samples([fields])`:
  - Returns `{ [sampleName]: { ... } }` for all samples (lazy, zero-copy views valid for the current variant)
  - Optional `fields`: `string[]` (e.g. `["DP", "GQ"]`) or `{ DP: true, GQ: true }`. `GT` (with `phase` and `alts`) is always included.
- `variant.copy()`:
  - Returns an owned, independent copy of the current `variant` (cloning the underlying BCF record) that remains valid across subsequent variants and outside evaluation.
  - Supports the full `variant` API (`chrom`, `pos`, `info`, `format`, `sample`, `samples`, `genotypes`, `toString`, setters, and `copy`) without sharing or clobbering the live `variant`'s reusable buffers.
- `variant.toString()` / `String(variant)`: Formatted VCF record line

### Lifetimes & Persistent Copies (`.slice()` / `variant.copy()`)

To avoid per-record allocations and copies, `variant` and its numeric FORMAT/genotype views reuse internal buffers across records. If your prelude or expression stores values in a variable that outlives the current record (e.g. comparing adjacent variants), copy them as shown below:

| Expression | Reused across variants? | How to keep a persistent copy |
|---|---|---|
| `variant` | Yes (bound per record) | `const prev = variant.copy()` |
| `variant.format("DP")` (`Number=1` numeric) | Yes (`Int32Array` / `Float32Array` view) | `variant.format("DP").slice()` |
| `variant.format("AD")` (multi-value numeric) | Yes (outer array + inner `TypedArray` views) | `variant.format("AD").map(a => a.slice())` |
| `variant.genotypes` / `variant.genotypes[i]` | Yes (backed by shared GT buffer) | `Array.from(variant.genotypes, g => g.alts)` or `variant.copy()` |
| `variant.sample(name)` / `variant.samples()` | Yes (lazy `Proxy` views) | Extract fields or use `variant.copy()` |
| `sample.AD` / `sample.PL` (multi-value numeric) | Yes (`TypedArray.subarray` view) | `sample.AD.slice()` |
| `chrom`, `pos`, `qual`, `REF`, `ALT`, `filters`, `info(...)`, `format(str)`, `sample.DP`, `sample.GT`, `sample.phase`, `sample.alts`, `gt[j]` | No (primitives or fresh arrays) | Already persistent |

Note on `TypedArray`s: `Array.isArray(variant.format("DP"))` is `false` (`ArrayBuffer.isView(...)` is `true`). `TypedArray.prototype.map()` coerces return values to the typed array's numeric type (e.g. `Int32Array`), whereas the built-in `map(fn, variant.format("DP"))` helper returns a standard JS `Array`.

## `Genotypes` / `Genotype` / `GTAllele`

Accessed via `variant.genotypes` (0-based):

- `variant.genotypes.length`: Number of samples
- `variant.genotypes[i]`: `Genotype` for sample `i` (supports `Array.from(variant.genotypes, ...)`)
- `gt.length`: Ploidy
- `gt.alts`: Count of alternate alleles (non-reference, non-missing)
- `gt[j]`: `GTAllele` at allele index `j`
  - `allele.phased`: `boolean`
  - `allele.allele`: `number | null` (`0` = ref, `1` = first alt, `null` = missing)
  - `String(allele)`: `"0"`, `"1"`, `"."`
- `String(gt)`: e.g. `"0|1"`, `"1/1"`, `"./."`

## `header` Object

Mutable during prelude execution (`-p` / `EngineBuilder::prelude_*`); read-only during variant evaluation.

- `header.samples` (`string[]`, get/set): Sample names (setting subsets the header)
- `header.info_get(field_name)`: Returns `{ ID, Number, Type, Description, ... }` or `null`
- `header.format_get(field_name)`: Returns `{ ID, Number, Type, Description, ... }` or `null`
- `header.add_info({ ID, Number, Type, Description })`
- `header.add_format({ ID, Number, Type, Description })`
- `header.add_filter({ ID, Description })`
- `header.toString()` / `String(header)`: Formatted VCF header

## Rust Library Embedding API

Drop `vcfexpress` into any Rust project that uses `rust-htslib` (also re-exported as `vcfexpress::rust_htslib`).

### Filtering and Template Output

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

### Filtering, Modifying INFO Fields, and Writing BCF

Omit `.template(...)` to get `EvalOutput::Passed` for passing records, use `engine.output_header()` to initialize the `bcf::Writer` with any prelude header changes, and call `writer.translate(&mut record)` before writing:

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

### Ad-hoc Compiled Expressions

```rust
let expr = engine.compile("variant.info('DP') >= 20")?;
let keep: bool = engine.eval_bool(&expr, &mut record)?;
```
