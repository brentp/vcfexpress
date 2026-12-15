use rust_htslib::bcf::{self, Read};
use vcfexpress::{Engine, EvalOutput, VCFExpress};

#[test]
fn test_drop_in_engine_on_trio_vcf() {
    let mut reader = bcf::Reader::from_path("examples/trio.vcf.gz").unwrap();
    let mut engine = Engine::builder(reader.header())
        .prelude_code(
            r#"
            function hasAlt(v) {
                const gts = v.genotypes;
                for (let i = 0; i < gts.length; i++) {
                    if (gts[i].alts > 0) return true;
                }
                return false;
            }
            "#,
        )
        .filter("hasAlt(variant)")
        .template("${variant.chrom}:${variant.pos}:${variant.REF}>${variant.ALT.join(',')}")
        .build()
        .unwrap();

    let mut lines = Vec::new();
    for rec in reader.records() {
        let mut rec = rec.unwrap();
        if let EvalOutput::Template(line) = engine.eval(&mut rec).unwrap() {
            lines.push(line);
        }
    }

    assert!(engine.variants_evaluated() > 0);
    assert_eq!(lines.len(), engine.variants_passing());
    assert!(!lines.is_empty());
    assert!(lines[0].contains(':'));
}

#[test]
fn test_multiple_or_filters_and_adhoc_compile() {
    let mut reader = bcf::Reader::from_path("examples/trio.vcf.gz").unwrap();
    let mut engine = Engine::builder(reader.header())
        .filter("false")
        .filter("variant.pos >= 0")
        .build()
        .unwrap();

    let chrom_expr = engine.compile("variant.chrom").unwrap();
    let pos_expr = engine.compile("variant.pos").unwrap();
    let fmt_expr = engine
        .compile("all(dp => dp >= 0, variant.format('DP'))")
        .unwrap();

    let mut rec = reader.records().next().unwrap().unwrap();
    assert!(engine.passes(&mut rec).unwrap());
    assert!(!engine
        .eval_string(&chrom_expr, &mut rec)
        .unwrap()
        .is_empty());
    assert!(engine.eval_i64(&pos_expr, &mut rec).unwrap() >= 0);
    // Just ensure format() + all() prelude helper works without error
    let _ = engine.eval_bool(&fmt_expr, &mut rec).unwrap();
}

#[test]
fn test_header_readonly_during_variant_eval() {
    let mut reader = bcf::Reader::from_path("examples/trio.vcf.gz").unwrap();
    let mut engine = Engine::builder(reader.header())
        .filter(
            r#"
            header.add_info({ID: "BAD", Number: "1", Type: "Integer", Description: "fail"});
            return true;
            "#,
        )
        .build()
        .unwrap();

    let mut rec = reader.records().next().unwrap().unwrap();
    let err = engine.eval(&mut rec).unwrap_err();
    assert!(
        err.to_string().contains("read-only"),
        "expected read-only error, got: {}",
        err
    );
}

#[test]
fn test_streaming_runner_to_temp_file() {
    let out_path = std::env::temp_dir().join("vcfexpress_test_streaming.txt");
    let out_str = out_path.to_string_lossy().into_owned();

    let mut runner = VCFExpress::new(
        "examples/trio.vcf.gz",
        vec!["variant.pos >= 0".to_string()],
        vec![],
        Some("${variant.chrom}\t${variant.start}\t${variant.stop}".to_string()),
        vec![],
        Some(out_str.clone()),
    )
    .unwrap();

    let (written, total) = runner.run().unwrap();
    assert!(total > 0);
    assert_eq!(written, total);

    let contents = std::fs::read_to_string(&out_path).unwrap();
    assert_eq!(contents.lines().count() as u64, written);
    let _ = std::fs::remove_file(&out_path);
}

#[test]
fn test_native_methods_reject_wrong_receiver() {
    let mut reader = bcf::Reader::from_path("examples/trio.vcf.gz").unwrap();
    let mut engine = Engine::builder(reader.header()).build().unwrap();
    let mut rec = reader.records().next().unwrap().unwrap();

    for code in [
        // detached method: `this` is the global object
        "const f = variant.genotypes[0].toString; return f();",
        "const f = variant.genotypes[0][0].toString; return f();",
        // another host class as `this`
        "return variant.info.call(header, 'DP');",
        "return header.info_get.call(variant, 'DP');",
        "return variant.genotypes[0].toString.call(variant.genotypes[0][0]);",
    ] {
        let expr = engine.compile(code).unwrap();
        let err = engine.eval_string(&expr, &mut rec).unwrap_err();
        assert!(
            err.to_string().contains("not a"),
            "{code}: expected receiver error, got: {err}"
        );
    }

    // Normal calls still work after the errors.
    let ok = engine.compile("String(variant.genotypes[0])").unwrap();
    assert!(engine.eval_string(&ok, &mut rec).unwrap().contains('/'));
}

#[test]
fn test_set_info_missing_values_and_type_errors() {
    let mut reader = bcf::Reader::from_path("examples/trio.vcf.gz").unwrap();
    let mut engine = Engine::builder(reader.header())
        .set_info("DP", "null")
        .set_info("DPB", "0 / 0")
        .set_info("NS", "7;")
        .template("${variant.info('DP')} ${variant.info('DPB')} ${variant.info('NS')}")
        .build()
        .unwrap();
    let mut rec = reader.records().next().unwrap().unwrap();
    // null and NaN remove the tag instead of writing 0 / NaN.
    assert_eq!(
        engine.eval(&mut rec).unwrap(),
        EvalOutput::Template("null null 7".to_string())
    );

    for expr in ["'abc'", "[1, 2]", "true"] {
        let mut engine = Engine::builder(reader.header())
            .set_info("NS", expr)
            .build()
            .unwrap();
        let err = engine.eval(&mut rec).unwrap_err();
        assert!(
            err.to_string().contains("must return a number"),
            "{expr}: got {err}"
        );
    }
}

#[test]
fn test_prelude_helpers_on_genotypes() {
    let mut reader = bcf::Reader::from_path("examples/trio.vcf.gz").unwrap();
    let mut engine = Engine::builder(reader.header()).build().unwrap();
    let helper = engine
        .compile("map(g => g.alts, variant.genotypes).join(',')")
        .unwrap();
    let builtin = engine
        .compile("Array.from(variant.genotypes, g => g.alts).join(',')")
        .unwrap();
    let any_alt = engine
        .compile("any(g => g.alts > 0, variant.genotypes)")
        .unwrap();
    let n_alt = engine
        .compile("filter(g => g.alts > 0, variant.genotypes).length")
        .unwrap();

    let mut checked = 0;
    for rec in reader.records().take(50) {
        let mut rec = rec.unwrap();
        let expected = engine.eval_string(&builtin, &mut rec).unwrap();
        assert_eq!(engine.eval_string(&helper, &mut rec).unwrap(), expected);
        let alts: Vec<i64> = expected.split(',').map(|s| s.parse().unwrap()).collect();
        assert_eq!(
            engine.eval_bool(&any_alt, &mut rec).unwrap(),
            alts.iter().any(|&a| a > 0)
        );
        assert_eq!(
            engine.eval_i64(&n_alt, &mut rec).unwrap(),
            alts.iter().filter(|&&a| a > 0).count() as i64
        );
        checked += 1;
    }
    assert!(checked > 0);
}

#[test]
fn test_set_info_on_prelude_tag_without_manual_translate() {
    let dir = std::env::temp_dir();
    let prelude = dir.join("vcfexpress_test_prelude_dp2.js");
    std::fs::write(
        &prelude,
        r#"header.add_info({ID: "DP2", Number: "1", Type: "Integer", Description: "2*DP"});"#,
    )
    .unwrap();

    // Embedding: records straight from a reader.
    let mut reader = bcf::Reader::from_path("examples/trio.vcf.gz").unwrap();
    let mut engine = Engine::builder(reader.header())
        .prelude_file(&prelude)
        .set_expression("DP2=variant.info('DP') * 2")
        .template("${variant.info('DP')} ${variant.info('DP2')}")
        .build()
        .unwrap();
    for rec in reader.records().take(5) {
        let mut rec = rec.unwrap();
        let EvalOutput::Template(line) = engine.eval(&mut rec).unwrap() else {
            panic!("expected template output");
        };
        let (dp, dp2) = line.split_once(' ').unwrap();
        assert_eq!(dp2.parse::<i64>().unwrap(), 2 * dp.parse::<i64>().unwrap());
    }

    // CLI runner in template mode (writes text, so its writer never translated).
    let out_path = dir.join("vcfexpress_test_prelude_dp2.txt");
    let mut runner = VCFExpress::new(
        "examples/trio.vcf.gz",
        vec![],
        vec!["DP2=variant.info('DP') * 2".to_string()],
        Some("${variant.info('DP2')}".to_string()),
        vec![prelude.to_string_lossy().into_owned()],
        Some(out_path.to_string_lossy().into_owned()),
    )
    .unwrap();
    let (written, total) = runner.run().unwrap();
    assert_eq!(written, total);
    let contents = std::fs::read_to_string(&out_path).unwrap();
    assert!(
        contents.lines().all(|l| l.parse::<i64>().is_ok()),
        "{contents}"
    );

    let _ = std::fs::remove_file(&prelude);
    let _ = std::fs::remove_file(&out_path);
}
