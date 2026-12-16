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

#[test]
fn test_scripts_csq_js() {
    let reader = bcf::Reader::from_path("examples/trio.vcf.gz").unwrap();
    Engine::builder(reader.header())
        .prelude_file("scripts/csq.js")
        .prelude_code(
            r#"
            const assert = (cond, msg) => {
                if (!cond) throw new Error(msg || "assertion failed");
            };

            const input1 =
                '#INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence type as predicted by VEP. Format: Consequence|Codons|Amino_acids|Gene|SYMBOL|Feature|EXON|PolyPhen|SIFT|Protein_position|BIOTYPE">';
            const input2 =
                '##INFO=<ID=EFF,Number=.,Type=String,Description="Predicted effects for this variant.Format: \'Effect ( Effect_Impact | Functional_Class | Codon_Change | Amino_Acid_change| Amino_Acid_length | Gene_Name | Gene_BioType | Coding | Transcript | Exon [ | ERRORS | WARNINGS ] )\'">';
            const input3 =
                '##INFO=<ID=ANN,Number=.,Type=String,Description="Functional annotations: \'Allele | Annotation | Annotation_Impact | Gene_Name | Gene_ID | Feature_Type | Feature_ID | Transcript_BioType | Rank | HGVS.c | HGVS.p | cDNA.pos / cDNA.length | CDS.pos / CDS.length | AA.pos / AA.length | Distance | ERRORS / WARNINGS / INFO\'">';

            const p1 = parse_description(input1);
            assert(p1.Consequence === 0 && p1.SYMBOL === 4 && p1.BIOTYPE === 10, "p1 failed");

            const p2 = parse_description(input2);
            assert(p2.Effect_Impact === 0 && p2.Exon === 9 && p2.WARNINGS === 11, "p2 failed");

            const p3 = parse_description(input3);
            assert(p3.Allele === 0 && p3.Annotation_Impact === 2 && p3.Distance === 14, "p3 failed");

            assert(parse_description("no format here") === null, "expected null for bad description");
            const p_empty_tok = parse_description("Format: A|]|B");
            assert(p_empty_tok.A === 0 && p_empty_tok.B === 2, "stripped token should preserve index");

            const hdr = { Allele: 0, Consequence: 1, IMPACT: 2, cDNA_position: 3, AF: 4 };
            const vals = "A|missense_variant|MODERATE|c.1A>G|1.1e-05";

            // Lazy parsing: parsed_fields is null before first field access
            const csq = new CSQ(vals, hdr);
            assert(csq instanceof CSQ, "csq should be instanceof CSQ");
            assert(csq.parsed_fields === null, "parsed_fields should be null before access");
            assert(csq.Consequence === "missense_variant", "Consequence mismatch");
            // Field reads scan the raw string; it is never split
            assert(csq.IMPACT === "MODERATE", "IMPACT mismatch");
            assert(csq.parsed_fields === null, "field reads should not split");

            // Resumable scan: forward, backward (restart), repeated and past-the-end reads
            const scan = new CSQ("a|b||d|e", { f0: 0, f1: 1, f2: 2, f3: 3, f4: 4, f5: 5 });
            assert(scan.f1 === "b", "forward f1");
            assert(scan.f3 === "d", "forward f3 resumes from f1");
            assert(scan.f4 === "e", "last field");
            assert(scan.f0 === "a", "backward read restarts");
            assert(scan.f2 === "", "empty middle field");
            assert(scan.f2 === "", "repeated read");
            assert(scan.f5 === undefined, "past the end");
            assert(scan.f4 === "e", "read after past-the-end");
            assert(scan.toString() === "{f0: a, f1: b, f2: null, f3: d, f4: e, f5: null}", `scan toString: ${scan}`);

            // parse_fields() still works, and reads then use the split array
            scan.parse_fields();
            assert(scan.parsed_fields.length === 5 && scan.f3 === "d", "parse_fields path");

            // First access to a numeric field goes through the scan path
            const csq_num = new CSQ(vals, hdr);
            assert(csq_num.AF === 1.1e-5, `first-access AF: ${csq_num.AF}`);
            assert(new CSQ("A|x|HIGH|c.1|", hdr).AF === null, "first-access empty numeric should be null");
            assert(new CSQ("A|x", hdr).AF === null, "first-access missing numeric should be null");

            // Pre-split array input still works
            assert(new CSQ(["A", "x", "HIGH", "c", "0.5"], hdr).AF === 0.5, "array input");

            // Numeric conversion for NUMBER_FIELDS
            assert(csq.AF === 1.1e-5, `expected 1.1e-5, got ${csq.AF}`);
            assert(NUMBER_FIELDS.has("gnomADe_AF") && NUMBER_FIELDS.has("gnomADg_AF"), "gnomAD prefixes missing");

            // toString()
            const s = csq.toString();
            assert(s.includes("Allele: A") && s.includes("IMPACT: MODERATE"), `bad toString: ${s}`);

            // CSQS container
            const csqs = new CSQS(
                "A|missense_variant|MODERATE|c.1A>G|1.1e-05,A|stop_gained|HIGH|c.2A>T|",
                hdr
            );
            assert(csqs.any(c => c.IMPACT === "HIGH"), "expected HIGH impact");
            assert(!csqs.all(c => c.IMPACT === "HIGH"), "not all are HIGH");
            assert(csqs.csqs[1].AF === null, "empty numeric field should be null");
            assert(csqs.csqs[1].toString().includes("AF: null"), `expected AF: null in ${csqs.csqs[1]}`);

            header.add_info({
                ID: "vep",
                Number: ".",
                Type: "String",
                Description: "Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT",
            });
            "#,
        )
        .prelude_file("scripts/pre.js")
        .prelude_file("scripts/high_impact_header.js")
        .prelude_code(
            r#"
            if (desc.IMPACT !== 2) throw new Error("expected desc.IMPACT === 2");
            "#,
        )
        .build()
        .unwrap();
}

#[test]
fn test_js_examples() {
    let mut reader = bcf::Reader::from_path("examples/trio.vcf.gz").unwrap();
    let mut engine = Engine::builder(reader.header())
        .prelude_file("examples/hwe.js")
        .prelude_file("examples/gl_prob.js")
        .prelude_file("examples/set-id-to-chrom-start-ref-alt.js")
        .prelude_code(
            r#"
            test_hwe_alts();

            const GL = [-6.3, -2.1, 0];
            if (Math.abs(genotype_prob(GL, 0) - 4.97237e-7) > 1e-10) {
                throw new Error("unexpected genotype_prob(0): " + genotype_prob(GL, 0));
            }
            if (Math.abs(genotype_prob(GL, 1) - 0.00788068) > 1e-6) {
                throw new Error("unexpected genotype_prob(1): " + genotype_prob(GL, 1));
            }
            if (Math.abs(genotype_prob(GL, 2) - 0.99211882) > 1e-6) {
                throw new Error("unexpected genotype_prob(2): " + genotype_prob(GL, 2));
            }
            if (genotype_prob(GL, -1) !== 0.0) {
                throw new Error("expected 0.0 for alts=-1");
            }
            if (genotype_prob([NaN, -1, 0], 2) !== 0.0) {
                throw new Error("expected 0.0 for NaN GL");
            }
            if (GT_prob({ GT: [null, null], GL, alts: 0 }) !== 0.0) {
                throw new Error("expected 0.0 for missing GT");
            }
            if (hwe_alts([{ alts: 0, length: 2, 0: { allele: null }, 1: { allele: null } }]) !== null) {
                throw new Error("expected null when all genotypes are missing");
            }
            "#,
        )
        .filter("set_id(variant) && hwe(variant) !== null")
        .template("${variant.id}")
        .build()
        .unwrap();

    let mut rec = reader.records().next().unwrap().unwrap();
    let EvalOutput::Template(id) = engine.eval(&mut rec).unwrap() else {
        panic!("expected template output");
    };
    assert!(id.starts_with("1-"), "unexpected id: {id}");
}
