//! JavaScript bindings for VCF genotypes (`Genotypes`, `Genotype`, `GTAllele`).

use core::ffi::c_void;
use jsc::{
    kJSPropertyAttributeNone, kJSPropertyAttributeReadOnly, make_bool, make_null, make_number,
    make_string, make_undefined, private_of_class, sys, throw_error, with_js_string_utf8,
    JSClassDefinition, JSContextRef, JSObjectRef, JSStaticFunction, JSStaticValue, JSStringRef,
    JSType, JSValueRef, LazyClass,
};
use rust_htslib::bcf;
use rust_htslib::bcf::record::{self, GenotypeAllele};
use std::fmt;
use std::ptr;

static GT_ALLELE_CLASS: LazyClass = LazyClass::new(|| JSClassDefinition {
    class_name: c"GTAllele".as_ptr(),
    static_values: GT_ALLELE_STATIC_VALUES.as_ptr(),
    static_functions: GT_ALLELE_STATIC_FUNCTIONS.as_ptr(),
    finalize: Some(gt_allele_finalize),
    convert_to_type: Some(gt_allele_convert_to_type),
    ..Default::default()
});

static GENOTYPE_CLASS: LazyClass = LazyClass::new(|| JSClassDefinition {
    class_name: c"Genotype".as_ptr(),
    static_values: GENOTYPE_STATIC_VALUES.as_ptr(),
    static_functions: GENOTYPE_STATIC_FUNCTIONS.as_ptr(),
    finalize: Some(genotype_finalize),
    get_property: Some(genotype_get_property),
    convert_to_type: Some(genotype_convert_to_type),
    ..Default::default()
});

static GENOTYPES_CLASS: LazyClass = LazyClass::new(|| JSClassDefinition {
    class_name: c"Genotypes".as_ptr(),
    static_values: GENOTYPES_STATIC_VALUES.as_ptr(),
    finalize: Some(genotypes_finalize),
    get_property: Some(genotypes_get_property),
    ..Default::default()
});

/// Borrow the private data of `obj` if it is an instance of `class`, else throw.
///
/// Static functions such as `toString` can be called with any `this` (a detached method, or
/// `.call(other)`), so the receiver must be checked before its private pointer is cast.
unsafe fn this_of<'a, T>(
    ctx: JSContextRef,
    obj: JSObjectRef,
    class: &LazyClass,
    type_name: &str,
    exception: *mut JSValueRef,
) -> Option<&'a T> {
    match private_of_class::<T>(ctx, obj, class.get()) {
        Some(p) => Some(&*p),
        None => {
            throw_error(
                ctx,
                exception,
                &format!("{type_name} method called on an object that is not a {type_name}"),
            );
            None
        }
    }
}

// ---------------------------------------------------------------------------
// GTAllele
// ---------------------------------------------------------------------------

struct GTAllele(GenotypeAllele);

unsafe extern "C" fn gt_allele_finalize(object: JSObjectRef) {
    let raw = sys::JSObjectGetPrivate(object) as *mut GTAllele;
    if !raw.is_null() {
        drop(Box::from_raw(raw));
    }
}

unsafe extern "C" fn gt_allele_get_phased(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some(this) = this_of::<GTAllele>(ctx, object, &GT_ALLELE_CLASS, "GTAllele", exception)
    else {
        return make_undefined(ctx);
    };
    let phased = matches!(
        this.0,
        GenotypeAllele::Phased(_) | GenotypeAllele::PhasedMissing
    );
    make_bool(ctx, phased)
}

unsafe extern "C" fn gt_allele_get_allele(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some(this) = this_of::<GTAllele>(ctx, object, &GT_ALLELE_CLASS, "GTAllele", exception)
    else {
        return make_undefined(ctx);
    };
    match this.0 {
        GenotypeAllele::Phased(i) | GenotypeAllele::Unphased(i) => make_number(ctx, i as f64),
        GenotypeAllele::PhasedMissing | GenotypeAllele::UnphasedMissing => make_null(ctx),
    }
}

unsafe extern "C" fn gt_allele_to_string(
    ctx: JSContextRef,
    _function: JSObjectRef,
    this_object: JSObjectRef,
    _argument_count: usize,
    _arguments: *const JSValueRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some(this) = this_of::<GTAllele>(ctx, this_object, &GT_ALLELE_CLASS, "GTAllele", exception)
    else {
        return make_undefined(ctx);
    };
    make_string(ctx, &this.0.to_string())
}

unsafe extern "C" fn gt_allele_convert_to_type(
    ctx: JSContextRef,
    object: JSObjectRef,
    js_type: JSType,
    exception: *mut JSValueRef,
) -> JSValueRef {
    if js_type == JSType::String {
        let Some(this) = this_of::<GTAllele>(ctx, object, &GT_ALLELE_CLASS, "GTAllele", exception)
        else {
            return make_undefined(ctx);
        };
        return make_string(ctx, &this.0.to_string());
    }
    ptr::null()
}

static GT_ALLELE_STATIC_VALUES: &[JSStaticValue] = &[
    JSStaticValue {
        name: c"phased".as_ptr(),
        get_property: Some(gt_allele_get_phased),
        set_property: None,
        attributes: kJSPropertyAttributeReadOnly,
    },
    JSStaticValue {
        name: c"allele".as_ptr(),
        get_property: Some(gt_allele_get_allele),
        set_property: None,
        attributes: kJSPropertyAttributeReadOnly,
    },
    JSStaticValue::EMPTY,
];

static GT_ALLELE_STATIC_FUNCTIONS: &[JSStaticFunction] = &[
    JSStaticFunction {
        name: c"toString".as_ptr(),
        call_as_function: Some(gt_allele_to_string),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticFunction::EMPTY,
];

// ---------------------------------------------------------------------------
// Genotype (inline storage for ploidy <= 4 to avoid heap Vec allocation)
// ---------------------------------------------------------------------------

enum Genotype {
    Inline {
        alleles: [GenotypeAllele; 4],
        len: u8,
    },
    Heap(Vec<GenotypeAllele>),
}

impl Genotype {
    fn from_raw_slice(raw: &[i32]) -> Self {
        let mut inline = [GenotypeAllele::UnphasedMissing; 4];
        let mut count = 0usize;
        for &a in raw {
            if a == rust_htslib::htslib::bcf_int32_vector_end {
                break;
            }
            if count < 4 {
                inline[count] = GenotypeAllele::from(a);
                count += 1;
            } else {
                let mut vec = Vec::with_capacity(raw.len());
                vec.extend_from_slice(&inline);
                vec.push(GenotypeAllele::from(a));
                for &rest in &raw[count + 1..] {
                    if rest == rust_htslib::htslib::bcf_int32_vector_end {
                        break;
                    }
                    vec.push(GenotypeAllele::from(rest));
                }
                return Genotype::Heap(vec);
            }
        }
        Genotype::Inline {
            alleles: inline,
            len: count as u8,
        }
    }

    #[inline]
    fn as_slice(&self) -> &[GenotypeAllele] {
        match self {
            Genotype::Inline { alleles, len } => &alleles[..*len as usize],
            Genotype::Heap(v) => v.as_slice(),
        }
    }
}

impl fmt::Display for Genotype {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let slice = self.as_slice();
        if slice.is_empty() {
            return Ok(());
        }
        write!(f, "{}", slice[0])?;
        for &allele in &slice[1..] {
            let sep = match allele {
                GenotypeAllele::Phased(_) | GenotypeAllele::PhasedMissing => "|",
                GenotypeAllele::Unphased(_) | GenotypeAllele::UnphasedMissing => "/",
            };
            write!(f, "{}{}", sep, allele)?;
        }
        Ok(())
    }
}

unsafe extern "C" fn genotype_finalize(object: JSObjectRef) {
    let raw = sys::JSObjectGetPrivate(object) as *mut Genotype;
    if !raw.is_null() {
        drop(Box::from_raw(raw));
    }
}

unsafe extern "C" fn genotype_get_alts(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some(this) = this_of::<Genotype>(ctx, object, &GENOTYPE_CLASS, "Genotype", exception)
    else {
        return make_undefined(ctx);
    };
    let alts: i32 = this
        .as_slice()
        .iter()
        .map(|a| match a {
            GenotypeAllele::Phased(i) | GenotypeAllele::Unphased(i) if *i > 0 => 1,
            _ => 0,
        })
        .sum();
    make_number(ctx, alts as f64)
}

unsafe extern "C" fn genotype_get_length(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some(this) = this_of::<Genotype>(ctx, object, &GENOTYPE_CLASS, "Genotype", exception)
    else {
        return make_undefined(ctx);
    };
    make_number(ctx, this.as_slice().len() as f64)
}

unsafe extern "C" fn genotype_get_property(
    ctx: JSContextRef,
    object: JSObjectRef,
    property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let idx_opt = with_js_string_utf8(property_name, |name| name.parse::<usize>().ok());
    if let Some(idx) = idx_opt {
        let Some(this) = this_of::<Genotype>(ctx, object, &GENOTYPE_CLASS, "Genotype", exception)
        else {
            return make_undefined(ctx);
        };
        return match this.as_slice().get(idx) {
            Some(&allele) => {
                let boxed = Box::into_raw(Box::new(GTAllele(allele))) as *mut c_void;
                sys::JSObjectMake(ctx, GT_ALLELE_CLASS.get(), boxed) as JSValueRef
            }
            None => make_undefined(ctx),
        };
    }
    ptr::null()
}

unsafe extern "C" fn genotype_to_string(
    ctx: JSContextRef,
    _function: JSObjectRef,
    this_object: JSObjectRef,
    _argument_count: usize,
    _arguments: *const JSValueRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some(this) = this_of::<Genotype>(ctx, this_object, &GENOTYPE_CLASS, "Genotype", exception)
    else {
        return make_undefined(ctx);
    };
    make_string(ctx, &this.to_string())
}

unsafe extern "C" fn genotype_convert_to_type(
    ctx: JSContextRef,
    object: JSObjectRef,
    js_type: JSType,
    exception: *mut JSValueRef,
) -> JSValueRef {
    if js_type == JSType::String {
        let Some(this) = this_of::<Genotype>(ctx, object, &GENOTYPE_CLASS, "Genotype", exception)
        else {
            return make_undefined(ctx);
        };
        return make_string(ctx, &this.to_string());
    }
    ptr::null()
}

static GENOTYPE_STATIC_VALUES: &[JSStaticValue] = &[
    JSStaticValue {
        name: c"alts".as_ptr(),
        get_property: Some(genotype_get_alts),
        set_property: None,
        attributes: kJSPropertyAttributeReadOnly,
    },
    JSStaticValue {
        name: c"length".as_ptr(),
        get_property: Some(genotype_get_length),
        set_property: None,
        attributes: kJSPropertyAttributeReadOnly,
    },
    JSStaticValue::EMPTY,
];

static GENOTYPE_STATIC_FUNCTIONS: &[JSStaticFunction] = &[
    JSStaticFunction {
        name: c"toString".as_ptr(),
        call_as_function: Some(genotype_to_string),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticFunction::EMPTY,
];

// ---------------------------------------------------------------------------
// Genotypes (array-like collection of Genotype per sample)
// ---------------------------------------------------------------------------

pub(crate) struct GenotypesBuffer(
    pub(crate) bcf::record::BufferBacked<'static, Vec<&'static [i32]>, record::Buffer>,
);

unsafe extern "C" fn genotypes_finalize(object: JSObjectRef) {
    let raw = sys::JSObjectGetPrivate(object) as *mut GenotypesBuffer;
    if !raw.is_null() {
        drop(Box::from_raw(raw));
    }
}

unsafe extern "C" fn genotypes_get_length(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some(this) =
        this_of::<GenotypesBuffer>(ctx, object, &GENOTYPES_CLASS, "Genotypes", exception)
    else {
        return make_undefined(ctx);
    };
    make_number(ctx, this.0.len() as f64)
}

unsafe extern "C" fn genotypes_get_property(
    ctx: JSContextRef,
    object: JSObjectRef,
    property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let idx_opt = with_js_string_utf8(property_name, |name| name.parse::<usize>().ok());
    if let Some(idx) = idx_opt {
        let Some(this) =
            this_of::<GenotypesBuffer>(ctx, object, &GENOTYPES_CLASS, "Genotypes", exception)
        else {
            return make_undefined(ctx);
        };
        return match this.0.get(idx) {
            Some(&alleles) => {
                let boxed =
                    Box::into_raw(Box::new(Genotype::from_raw_slice(alleles))) as *mut c_void;
                sys::JSObjectMake(ctx, GENOTYPE_CLASS.get(), boxed) as JSValueRef
            }
            None => make_undefined(ctx),
        };
    }
    ptr::null()
}

static GENOTYPES_STATIC_VALUES: &[JSStaticValue] = &[
    JSStaticValue {
        name: c"length".as_ptr(),
        get_property: Some(genotypes_get_length),
        set_property: None,
        attributes: kJSPropertyAttributeReadOnly,
    },
    JSStaticValue::EMPTY,
];

/// Create a JS `Genotypes` object for a `bcf::Record`.
///
/// # Safety
/// `ctx` must be a valid `JSContextRef`.
pub(crate) unsafe fn make_genotypes_object(
    ctx: JSContextRef,
    record: &bcf::Record,
    exception: *mut JSValueRef,
) -> JSValueRef {
    match record.format(b"GT").integer() {
        Ok(genotypes) => {
            let boxed = Box::into_raw(Box::new(GenotypesBuffer(genotypes))) as *mut c_void;
            sys::JSObjectMake(ctx, GENOTYPES_CLASS.get(), boxed) as JSValueRef
        }
        Err(e) => throw_error(ctx, exception, &e.to_string()),
    }
}

#[cfg(test)]
mod tests {
    use crate::engine::Engine;
    use rust_htslib::bcf;

    #[test]
    fn test_gts_expression() {
        let mut header = bcf::Header::new();
        header.push_record(r#"##contig=<ID=chr1,length=10000>"#.as_bytes());
        header.push_record(
            r#"##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">"#.as_bytes(),
        );
        header.push_sample("NA12878".as_bytes());
        header.push_sample("NA12879".as_bytes());

        let tmp_path = "_test_gts.bcf";
        let vcf = bcf::Writer::from_path(tmp_path, &header, true, bcf::Format::Vcf).unwrap();
        let mut record = vcf.empty_record();
        record.set_rid(Some(vcf.header().name2rid(b"chr1").unwrap()));
        record.set_pos(6);
        record.set_id(b"rs1234").unwrap();
        let alleles = &[
            bcf::record::GenotypeAllele::Unphased(0),
            bcf::record::GenotypeAllele::Phased(1),
            bcf::record::GenotypeAllele::Unphased(1),
            bcf::record::GenotypeAllele::Unphased(1),
        ];
        record.push_genotypes(alleles).unwrap();

        let mut engine = Engine::builder(vcf.header()).build().unwrap();
        let expr = engine
            .compile(
                r#"
                const gts = variant.genotypes;
                const gt = gts[0];
                return `${gt} ${gt[0]} ${gt[1]} ${gt.alts} ${gt[1].phased} ${gt[1].allele} len=${gts.length}`;
                "#,
            )
            .unwrap();
        let gtstring = engine.eval_string(&expr, &mut record).unwrap();
        assert_eq!(gtstring, "0|1 0 1 1 true 1 len=2");

        let arr_expr = engine
            .compile("Array.from(variant.genotypes, g => g.alts).join(',')")
            .unwrap();
        assert_eq!(engine.eval_string(&arr_expr, &mut record).unwrap(), "1,2");

        let _ = std::fs::remove_file(tmp_path);
    }
}
