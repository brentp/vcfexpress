//! JavaScript bindings for `rust_htslib::bcf::Record`.

use core::ffi::{c_char, c_void};
use jsc::{
    js_string_to_rust, kJSPropertyAttributeNone, kJSPropertyAttributeReadOnly, make_array,
    make_array_from_iter, make_bool, make_empty_object, make_null, make_number, make_string,
    make_string_from_ref, make_undefined, private_of_class, set_property_raw, sys, throw_error,
    value_to_bool, value_to_number, value_to_string, value_to_string_vec, with_value_utf8,
    ArrayBuilder, JSClassDefinition, JSContextRef, JSObjectRef, JSStaticFunction, JSStaticValue,
    JSStringRef, JSType, JSValueRef, JsClass, JsString, LazyClass,
};
use log::{debug, error, log_enabled, warn, Level};
use rust_htslib::bcf;
use rust_htslib::bcf::header::{TagLength, TagType};
use rust_htslib::bcf::record::{Buffer, BufferBacked, GenotypeAllele};
use rust_htslib::errors::{Error, Result};
use rustc_hash::FxHashMap;
use std::cell::RefCell;
use std::ptr;

/// Reusable raw buffer for 4-byte `htslib::bcf_get_info_values` (`BCF_HT_INT` / `BCF_HT_REAL`).
const _: () = assert!(std::mem::size_of::<i32>() == std::mem::size_of::<f32>());

struct InfoRawBuffer {
    dst: *mut c_void,
    ndst: i32,
}

impl InfoRawBuffer {
    fn new() -> Self {
        Self {
            dst: ptr::null_mut(),
            ndst: 0,
        }
    }
}

impl Drop for InfoRawBuffer {
    fn drop(&mut self) {
        if !self.dst.is_null() {
            unsafe { libc::free(self.dst) };
        }
    }
}

struct CachedFormatField {
    tag: String,
    typ: TagType,
    num: TagLength,
    is_gt: bool,
    js_key: JsString,
}

/// Per-engine cache of header metadata, pre-interned `JsString`s, and reusable htslib buffers.
pub struct HeaderMap {
    info_types: RefCell<FxHashMap<String, (TagType, TagLength)>>,
    format_types: RefCell<FxHashMap<String, (TagType, TagLength)>>,
    format_fields: RefCell<Option<Vec<CachedFormatField>>>,
    sample_names: RefCell<Option<Vec<JsString>>>,
    chrom_cache: RefCell<FxHashMap<u32, JsString>>,
    filter_cache: RefCell<FxHashMap<u32, JsString>>,
    info_buf: RefCell<InfoRawBuffer>,
    // Pre-interned frequent keys and single-base alleles
    key_gt: JsString,
    key_phase: JsString,
    key_alts: JsString,
    base_a: JsString,
    base_c: JsString,
    base_g: JsString,
    base_t: JsString,
    base_n: JsString,
    base_dot: JsString,
}

impl HeaderMap {
    pub fn new() -> Self {
        Self {
            info_types: RefCell::new(FxHashMap::default()),
            format_types: RefCell::new(FxHashMap::default()),
            format_fields: RefCell::new(None),
            sample_names: RefCell::new(None),
            chrom_cache: RefCell::new(FxHashMap::default()),
            filter_cache: RefCell::new(FxHashMap::default()),
            info_buf: RefCell::new(InfoRawBuffer::new()),
            key_gt: JsString::new("GT"),
            key_phase: JsString::new("phase"),
            key_alts: JsString::new("alts"),
            base_a: JsString::new("A"),
            base_c: JsString::new("C"),
            base_g: JsString::new("G"),
            base_t: JsString::new("T"),
            base_n: JsString::new("N"),
            base_dot: JsString::new("."),
        }
    }

    pub fn info_type(&self, record: &bcf::Record, key: &str) -> Result<(TagType, TagLength)> {
        if let Some(&t) = self.info_types.borrow().get(key) {
            return Ok(t);
        }
        let t = record.header().info_type(key.as_bytes())?;
        self.info_types.borrow_mut().insert(key.to_string(), t);
        Ok(t)
    }

    pub fn format_type(&self, record: &bcf::Record, key: &str) -> Result<(TagType, TagLength)> {
        if let Some(&t) = self.format_types.borrow().get(key) {
            return Ok(t);
        }
        let t = record.header().format_type(key.as_bytes())?;
        self.format_types.borrow_mut().insert(key.to_string(), t);
        Ok(t)
    }

    #[inline]
    unsafe fn make_allele_string(&self, ctx: JSContextRef, allele: &[u8]) -> JSValueRef {
        if allele.len() == 1 {
            let sref = match allele[0] {
                b'A' => Some(self.base_a.as_raw()),
                b'C' => Some(self.base_c.as_raw()),
                b'G' => Some(self.base_g.as_raw()),
                b'T' => Some(self.base_t.as_raw()),
                b'N' => Some(self.base_n.as_raw()),
                b'.' => Some(self.base_dot.as_raw()),
                _ => None,
            };
            if let Some(r) = sref {
                return make_string_from_ref(ctx, r);
            }
        }
        make_string(ctx, &String::from_utf8_lossy(allele))
    }

    #[inline]
    unsafe fn make_chrom_string(
        &self,
        ctx: JSContextRef,
        record: &bcf::Record,
        rid: u32,
    ) -> Result<JSValueRef> {
        if let Some(cached) = self.chrom_cache.borrow().get(&rid) {
            return Ok(make_string_from_ref(ctx, cached.as_raw()));
        }
        let name = record.header().rid2name(rid)?;
        let js = JsString::new(&String::from_utf8_lossy(name));
        let val = make_string_from_ref(ctx, js.as_raw());
        self.chrom_cache.borrow_mut().insert(rid, js);
        Ok(val)
    }

    #[inline]
    unsafe fn make_filter_string(
        &self,
        ctx: JSContextRef,
        record: &bcf::Record,
        id: bcf::header::Id,
    ) -> JSValueRef {
        let raw_id = *id;
        if let Some(cached) = self.filter_cache.borrow().get(&raw_id) {
            return make_string_from_ref(ctx, cached.as_raw());
        }
        let name = record.header().id_to_name(id);
        let js = JsString::new(&String::from_utf8_lossy(&name));
        let val = make_string_from_ref(ctx, js.as_raw());
        self.filter_cache.borrow_mut().insert(raw_id, js);
        val
    }

    fn ensure_format_fields(&self, record: &bcf::Record) {
        if self.format_fields.borrow().is_some() {
            return;
        }
        let mut fields = Vec::new();
        for r in record.header().header_records().iter() {
            if let bcf::header::HeaderRecord::Format { key: _, values } = r {
                if let Some(tag) = values.get("ID") {
                    if let Ok((typ, num)) = record.header().format_type(tag.as_bytes()) {
                        let is_gt = tag == "GT";
                        let js_key = JsString::new(tag);
                        fields.push(CachedFormatField {
                            tag: tag.clone(),
                            typ,
                            num,
                            is_gt,
                            js_key,
                        });
                    }
                }
            }
        }
        *self.format_fields.borrow_mut() = Some(fields);
    }

    fn ensure_sample_names(&self, record: &bcf::Record) {
        if self.sample_names.borrow().is_some() {
            return;
        }
        let names: Vec<JsString> = record
            .header()
            .samples()
            .iter()
            .map(|s| JsString::new(&String::from_utf8_lossy(s)))
            .collect();
        *self.sample_names.borrow_mut() = Some(names);
    }
}

impl Default for HeaderMap {
    fn default() -> Self {
        Self::new()
    }
}

/// Borrowed pointers stored in the JS `Variant` object's private slot during a single evaluation.
pub(crate) struct VariantRef {
    pub(crate) record: *mut bcf::Record,
    pub(crate) header_map: *const HeaderMap,
}

#[inline]
unsafe fn get_variant<'a>(
    ctx: JSContextRef,
    obj: JSObjectRef,
    exception: *mut JSValueRef,
) -> Option<(&'a bcf::Record, &'a HeaderMap)> {
    let Some(raw) = private_of_class::<VariantRef>(ctx, obj, VARIANT_CLASS.get()) else {
        throw_error(
            ctx,
            exception,
            "Variant method called on an object that is not a Variant",
        );
        return None;
    };
    let vref = &*raw;
    if vref.record.is_null() || vref.header_map.is_null() {
        throw_error(
            ctx,
            exception,
            "variant is only valid during expression evaluation",
        );
        return None;
    }
    Some((&*vref.record, &*vref.header_map))
}

#[inline]
unsafe fn get_variant_mut<'a>(
    ctx: JSContextRef,
    obj: JSObjectRef,
    exception: *mut JSValueRef,
) -> Option<&'a mut bcf::Record> {
    let Some(raw) = private_of_class::<VariantRef>(ctx, obj, VARIANT_CLASS.get()) else {
        throw_error(
            ctx,
            exception,
            "Variant method called on an object that is not a Variant",
        );
        return None;
    };
    let vref = &mut *raw;
    if vref.record.is_null() {
        throw_error(
            ctx,
            exception,
            "variant is only valid during expression evaluation",
        );
        return None;
    }
    Some(&mut *vref.record)
}

fn format_record_to_string(record: &bcf::Record) -> String {
    let mut kstr = rust_htslib::htslib::kstring_t {
        l: 0,
        m: 0,
        s: ptr::null_mut(),
    };
    let h = record.header();
    unsafe { rust_htslib::htslib::vcf_format(h.inner, record.inner(), &mut kstr) };
    unsafe {
        if kstr.s.is_null() || kstr.l == 0 {
            if !kstr.s.is_null() {
                libc::free(kstr.s as *mut c_void);
            }
            return String::new();
        }
        let slice = std::slice::from_raw_parts(kstr.s as *const u8, kstr.l as usize);
        let s = String::from_utf8_lossy(slice).into_owned();
        libc::free(kstr.s as *mut c_void);
        s
    }
}

// ---------------------------------------------------------------------------
// Property getters & setters
// ---------------------------------------------------------------------------

unsafe extern "C" fn variant_get_chrom(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some((record, header_map)) = get_variant(ctx, object, exception) else {
        return make_undefined(ctx);
    };
    match record.rid() {
        Some(rid) => match header_map.make_chrom_string(ctx, record, rid) {
            Ok(v) => v,
            Err(e) => throw_error(ctx, exception, &e.to_string()),
        },
        None => make_string(ctx, ""),
    }
}

unsafe extern "C" fn variant_get_qual(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some((record, _)) = get_variant(ctx, object, exception) else {
        return make_undefined(ctx);
    };
    make_number(ctx, record.qual() as f64)
}

unsafe extern "C" fn variant_set_qual(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    value: JSValueRef,
    exception: *mut JSValueRef,
) -> bool {
    let Some(record) = get_variant_mut(ctx, object, exception) else {
        return false;
    };
    match value_to_number(ctx, value) {
        Ok(n) => {
            record.set_qual(n as f32);
            true
        }
        Err(e) => {
            throw_error(ctx, exception, &e.message);
            false
        }
    }
}

unsafe extern "C" fn variant_get_pos(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some((record, _)) = get_variant(ctx, object, exception) else {
        return make_undefined(ctx);
    };
    make_number(ctx, record.pos() as f64)
}

unsafe extern "C" fn variant_set_pos(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    value: JSValueRef,
    exception: *mut JSValueRef,
) -> bool {
    let Some(record) = get_variant_mut(ctx, object, exception) else {
        return false;
    };
    match value_to_number(ctx, value) {
        Ok(n) => {
            record.set_pos(n as i64);
            true
        }
        Err(e) => {
            throw_error(ctx, exception, &e.message);
            false
        }
    }
}

unsafe extern "C" fn variant_get_stop(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some((record, _)) = get_variant(ctx, object, exception) else {
        return make_undefined(ctx);
    };
    make_number(ctx, record.end() as f64)
}

unsafe extern "C" fn variant_get_id(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some((record, header_map)) = get_variant(ctx, object, exception) else {
        return make_undefined(ctx);
    };
    let id = record.id();
    if id.as_slice() == b"." {
        return make_string_from_ref(ctx, header_map.base_dot.as_raw());
    }
    make_string(ctx, &String::from_utf8_lossy(&id))
}

unsafe extern "C" fn variant_set_id(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    value: JSValueRef,
    exception: *mut JSValueRef,
) -> bool {
    let Some(record) = get_variant_mut(ctx, object, exception) else {
        return false;
    };
    match value_to_string(ctx, value) {
        Ok(s) => match record.set_id(s.as_bytes()) {
            Ok(_) => true,
            Err(e) => {
                throw_error(ctx, exception, &e.to_string());
                false
            }
        },
        Err(e) => {
            throw_error(ctx, exception, &e.message);
            false
        }
    }
}

unsafe extern "C" fn variant_get_ref(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some((record, header_map)) = get_variant(ctx, object, exception) else {
        return make_undefined(ctx);
    };
    let alleles = record.alleles();
    if alleles.is_empty() {
        return make_string(ctx, "");
    }
    header_map.make_allele_string(ctx, alleles[0])
}

unsafe extern "C" fn variant_set_ref(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    value: JSValueRef,
    exception: *mut JSValueRef,
) -> bool {
    let Some(record) = get_variant_mut(ctx, object, exception) else {
        return false;
    };
    let val = match value_to_string(ctx, value) {
        Ok(s) => s,
        Err(e) => {
            throw_error(ctx, exception, &e.message);
            return false;
        }
    };
    let alt_alleles: Vec<Vec<u8>> = record
        .alleles()
        .iter()
        .skip(1)
        .map(|&a| a.to_owned())
        .collect();
    let mut alleles: Vec<&[u8]> = Vec::with_capacity(1 + alt_alleles.len());
    alleles.push(val.as_bytes());
    alleles.extend(alt_alleles.iter().map(|a| a.as_slice()));
    match record.set_alleles(&alleles) {
        Ok(_) => true,
        Err(e) => {
            throw_error(ctx, exception, &e.to_string());
            false
        }
    }
}

unsafe extern "C" fn variant_get_alt(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some((record, header_map)) = get_variant(ctx, object, exception) else {
        return make_undefined(ctx);
    };
    let alleles = record.alleles();
    if alleles.len() == 2 {
        // Common biallelic fast path: stack slice of 1 element, zero Vec allocation
        let elem = [header_map.make_allele_string(ctx, alleles[1])];
        return match make_array(ctx, &elem) {
            Ok(arr) => arr as JSValueRef,
            Err(e) => throw_error(ctx, exception, &e.message),
        };
    }
    if alleles.len() <= 1 {
        let elem = [make_string_from_ref(ctx, header_map.base_dot.as_raw())];
        return match make_array(ctx, &elem) {
            Ok(arr) => arr as JSValueRef,
            Err(e) => throw_error(ctx, exception, &e.message),
        };
    }
    match make_array_from_iter(
        ctx,
        alleles
            .iter()
            .skip(1)
            .map(|&a| header_map.make_allele_string(ctx, a)),
    ) {
        Ok(arr) => arr as JSValueRef,
        Err(e) => throw_error(ctx, exception, &e.message),
    }
}

unsafe extern "C" fn variant_set_alt(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    value: JSValueRef,
    exception: *mut JSValueRef,
) -> bool {
    let Some(record) = get_variant_mut(ctx, object, exception) else {
        return false;
    };
    let alts = match value_to_string_vec(ctx, value) {
        Ok(v) => v,
        Err(e) => {
            throw_error(ctx, exception, &e.message);
            return false;
        }
    };
    let Some(ref_slice) = record.alleles().first().copied() else {
        throw_error(
            ctx,
            exception,
            "cannot set ALT on variant with no REF allele",
        );
        return false;
    };
    let ref_allele = ref_slice.to_owned();
    let mut alleles: Vec<&[u8]> = Vec::with_capacity(1 + alts.len());
    alleles.push(&ref_allele);
    alleles.extend(alts.iter().map(|a| a.as_bytes()));
    match record.set_alleles(&alleles) {
        Ok(_) => true,
        Err(e) => {
            throw_error(ctx, exception, &e.to_string());
            false
        }
    }
}

unsafe extern "C" fn variant_get_filter(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some((record, header_map)) = get_variant(ctx, object, exception) else {
        return make_undefined(ctx);
    };
    if let Some(id) = record.filters().next() {
        return header_map.make_filter_string(ctx, record, id);
    }
    make_null(ctx)
}

unsafe extern "C" fn variant_set_filter(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    value: JSValueRef,
    exception: *mut JSValueRef,
) -> bool {
    let Some(record) = get_variant_mut(ctx, object, exception) else {
        return false;
    };
    let filter = match value_to_string(ctx, value) {
        Ok(s) => s,
        Err(e) => {
            throw_error(ctx, exception, &e.message);
            return false;
        }
    };
    match record.set_filters(&[filter.as_bytes()]) {
        Ok(_) => true,
        Err(e) => {
            throw_error(ctx, exception, &e.to_string());
            false
        }
    }
}

unsafe extern "C" fn variant_get_filters(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some((record, header_map)) = get_variant(ctx, object, exception) else {
        return make_undefined(ctx);
    };
    match make_array_from_iter(
        ctx,
        record
            .filters()
            .map(|id| header_map.make_filter_string(ctx, record, id)),
    ) {
        Ok(arr) => arr as JSValueRef,
        Err(e) => throw_error(ctx, exception, &e.message),
    }
}

unsafe extern "C" fn variant_set_filters(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    value: JSValueRef,
    exception: *mut JSValueRef,
) -> bool {
    let Some(record) = get_variant_mut(ctx, object, exception) else {
        return false;
    };
    let filters: Vec<String> = if sys::JSValueIsArray(ctx, value) {
        match value_to_string_vec(ctx, value) {
            Ok(v) => v,
            Err(e) => {
                throw_error(ctx, exception, &e.message);
                return false;
            }
        }
    } else {
        match value_to_string(ctx, value) {
            Ok(s) => vec![s],
            Err(e) => {
                throw_error(ctx, exception, &e.message);
                return false;
            }
        }
    };
    let bytes: Vec<&[u8]> = filters.iter().map(|s| s.as_bytes()).collect();
    match record.set_filters(&bytes) {
        Ok(_) => true,
        Err(e) => {
            throw_error(ctx, exception, &e.to_string());
            false
        }
    }
}

unsafe extern "C" fn variant_get_genotypes(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some((record, _)) = get_variant(ctx, object, exception) else {
        return make_undefined(ctx);
    };
    crate::genotypes::make_genotypes_object(ctx, record, exception)
}

// ---------------------------------------------------------------------------
// INFO & FORMAT helpers
// ---------------------------------------------------------------------------

unsafe fn handle_string_info(
    ctx: JSContextRef,
    v: Option<BufferBacked<'_, Vec<&[u8]>, Buffer>>,
    num: TagLength,
    index: Option<usize>,
    exception: *mut JSValueRef,
) -> JSValueRef {
    match v {
        Some(v) => match (num, index) {
            (TagLength::Fixed(1), None) => make_string(ctx, &String::from_utf8_lossy(v[0])),
            (_, Some(i)) => match v.get(i) {
                Some(s) => make_string(ctx, &String::from_utf8_lossy(s)),
                None => make_null(ctx),
            },
            _ => {
                match make_array_from_iter(
                    ctx,
                    v.iter()
                        .map(|s| make_string(ctx, &String::from_utf8_lossy(s))),
                ) {
                    Ok(arr) => arr as JSValueRef,
                    Err(e) => throw_error(ctx, exception, &e.message),
                }
            }
        },
        None => make_null(ctx),
    }
}

unsafe fn handle_format_integer(
    ctx: JSContextRef,
    v: &BufferBacked<'_, Vec<&[i32]>, Buffer>,
    num: &TagLength,
    sample_id: usize,
    is_gt: bool,
    exception: *mut JSValueRef,
) -> JSValueRef {
    match num {
        TagLength::Fixed(1) if !is_gt => make_number(ctx, v[sample_id][0] as f64),
        _ => {
            let elems: Vec<JSValueRef> = v[sample_id]
                .iter()
                .map(|&val| make_number(ctx, val as f64))
                .collect();
            match make_array(ctx, &elems) {
                Ok(arr) => arr as JSValueRef,
                Err(e) => throw_error(ctx, exception, &e.message),
            }
        }
    }
}

unsafe fn handle_format_float(
    ctx: JSContextRef,
    v: &BufferBacked<'_, Vec<&[f32]>, Buffer>,
    num: &TagLength,
    sample_id: usize,
    exception: *mut JSValueRef,
) -> JSValueRef {
    match num {
        TagLength::Fixed(1) => make_number(ctx, f64::from(v[sample_id][0])),
        _ => {
            let elems: Vec<JSValueRef> = v[sample_id]
                .iter()
                .map(|&val| make_number(ctx, f64::from(val)))
                .collect();
            match make_array(ctx, &elems) {
                Ok(arr) => arr as JSValueRef,
                Err(e) => throw_error(ctx, exception, &e.message),
            }
        }
    }
}

unsafe fn handle_format_string(
    ctx: JSContextRef,
    v: &BufferBacked<'_, Vec<&[u8]>, Buffer>,
    num: &TagLength,
    sample_id: usize,
    tag: &str,
) -> JSValueRef {
    match num {
        TagLength::Fixed(1) => make_string(ctx, &String::from_utf8_lossy(v[sample_id])),
        _ => {
            warn!("string format tag {} is not fixed length", tag);
            make_null(ctx)
        }
    }
}

/// Populate `GT`, `phase`, and `alts` on a JS sample object from raw BCF GT integers.
unsafe fn populate_sample_gt(
    ctx: JSContextRef,
    header_map: &HeaderMap,
    sample_obj: JSObjectRef,
    raw_alleles: &[i32],
    exception: *mut JSValueRef,
) -> bool {
    let mut gt_vals = [ptr::null(); 8];
    let mut phase_vals = [ptr::null(); 8];
    let mut count = 0usize;
    let mut gt_heap: Option<Vec<JSValueRef>> = None;
    let mut phase_heap: Option<Vec<JSValueRef>> = None;
    let mut alts: i32 = 0;

    for &raw in raw_alleles {
        if raw == rust_htslib::htslib::bcf_int32_vector_end {
            break;
        }
        let ga = GenotypeAllele::from(raw);
        let phased = matches!(
            ga,
            GenotypeAllele::Phased(_) | GenotypeAllele::PhasedMissing
        );
        let pval = make_bool(ctx, phased);
        let aval = match ga {
            GenotypeAllele::Phased(i) | GenotypeAllele::Unphased(i) => {
                if i > 0 {
                    alts += 1;
                }
                make_number(ctx, i as f64)
            }
            GenotypeAllele::PhasedMissing | GenotypeAllele::UnphasedMissing => make_null(ctx),
        };
        if let (Some(gh), Some(ph)) = (gt_heap.as_mut(), phase_heap.as_mut()) {
            gh.push(aval);
            ph.push(pval);
        } else if count < 8 {
            gt_vals[count] = aval;
            phase_vals[count] = pval;
            count += 1;
        } else {
            let mut gh = Vec::with_capacity(raw_alleles.len());
            gh.extend_from_slice(&gt_vals);
            gh.push(aval);
            let mut ph = Vec::with_capacity(raw_alleles.len());
            ph.extend_from_slice(&phase_vals);
            ph.push(pval);
            gt_heap = Some(gh);
            phase_heap = Some(ph);
        }
    }

    let gt_slice = match &gt_heap {
        Some(v) => v.as_slice(),
        None => &gt_vals[..count],
    };
    let phase_slice = match &phase_heap {
        Some(v) => v.as_slice(),
        None => &phase_vals[..count],
    };

    let gt_arr = match make_array(ctx, gt_slice) {
        Ok(a) => a as JSValueRef,
        Err(e) => {
            throw_error(ctx, exception, &e.message);
            return false;
        }
    };
    let phase_arr = match make_array(ctx, phase_slice) {
        Ok(a) => a as JSValueRef,
        Err(e) => {
            throw_error(ctx, exception, &e.message);
            return false;
        }
    };

    if let Err(e) = set_property_raw(ctx, sample_obj, header_map.key_gt.as_raw(), gt_arr) {
        throw_error(ctx, exception, &e.message);
        return false;
    }
    if let Err(e) = set_property_raw(ctx, sample_obj, header_map.key_phase.as_raw(), phase_arr) {
        throw_error(ctx, exception, &e.message);
        return false;
    }
    if let Err(e) = set_property_raw(
        ctx,
        sample_obj,
        header_map.key_alts.as_raw(),
        make_number(ctx, alts as f64),
    ) {
        throw_error(ctx, exception, &e.message);
        return false;
    }
    true
}

/// Helper to pass a short tag name as a NUL-terminated `*const c_char` without heap allocation.
#[inline]
fn with_c_tag<R>(tag: &str, f: impl FnOnce(*const c_char) -> R) -> R {
    let bytes = tag.as_bytes();
    if bytes.len() < 64 && !bytes.contains(&0) {
        let mut buf = [0u8; 64];
        buf[..bytes.len()].copy_from_slice(bytes);
        buf[bytes.len()] = 0;
        return f(buf.as_ptr() as *const c_char);
    }
    let cstr = std::ffi::CString::new(tag).unwrap_or_default();
    f(cstr.as_ptr())
}

// ---------------------------------------------------------------------------
// Methods
// ---------------------------------------------------------------------------

unsafe extern "C" fn variant_info(
    ctx: JSContextRef,
    _function: JSObjectRef,
    this_object: JSObjectRef,
    argument_count: usize,
    arguments: *const JSValueRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some((record, header_map)) = get_variant(ctx, this_object, exception) else {
        return make_undefined(ctx);
    };
    if argument_count < 1 {
        return throw_error(ctx, exception, "variant.info requires a field name");
    }
    let args = std::slice::from_raw_parts(arguments, argument_count);
    let index = if argument_count >= 2
        && !sys::JSValueIsUndefined(ctx, args[1])
        && !sys::JSValueIsNull(ctx, args[1])
    {
        match value_to_number(ctx, args[1]) {
            Ok(n) if n.is_finite() && n >= 0.0 => Some(n as usize),
            Ok(n) => {
                return throw_error(
                    ctx,
                    exception,
                    &format!("invalid index {} in variant.info", n),
                )
            }
            Err(e) => return throw_error(ctx, exception, &e.message),
        }
    } else {
        None
    };

    let res = with_value_utf8(ctx, args[0], |key| {
        let (typ, num) = match header_map.info_type(record, key) {
            Ok(t) => t,
            Err(e) => {
                error!("info tag '{}' not found in VCF", key);
                return throw_error(ctx, exception, &e.to_string());
            }
        };

        match typ {
            TagType::Integer => {
                let mut buf = header_map.info_buf.borrow_mut();
                let n = with_c_tag(key, |ctag| {
                    rust_htslib::htslib::bcf_get_info_values(
                        record.header().inner,
                        record.inner() as *const _ as *mut _,
                        ctag,
                        &mut buf.dst,
                        &mut buf.ndst,
                        rust_htslib::htslib::BCF_HT_INT as i32,
                    )
                });
                if n <= 0 {
                    return make_null(ctx);
                }
                let slice = std::slice::from_raw_parts(buf.dst as *const i32, n as usize);
                match (num, index) {
                    (TagLength::Fixed(1), None) => make_number(ctx, slice[0] as f64),
                    (_, Some(i)) => match slice.get(i) {
                        Some(&val) => make_number(ctx, val as f64),
                        None => make_null(ctx),
                    },
                    _ => {
                        let elems: Vec<JSValueRef> = slice
                            .iter()
                            .map(|&val| make_number(ctx, val as f64))
                            .collect();
                        match make_array(ctx, &elems) {
                            Ok(arr) => arr as JSValueRef,
                            Err(e) => throw_error(ctx, exception, &e.message),
                        }
                    }
                }
            }
            TagType::Float => {
                let mut buf = header_map.info_buf.borrow_mut();
                let n = with_c_tag(key, |ctag| {
                    rust_htslib::htslib::bcf_get_info_values(
                        record.header().inner,
                        record.inner() as *const _ as *mut _,
                        ctag,
                        &mut buf.dst,
                        &mut buf.ndst,
                        rust_htslib::htslib::BCF_HT_REAL as i32,
                    )
                });
                if n <= 0 {
                    return make_null(ctx);
                }
                let slice = std::slice::from_raw_parts(buf.dst as *const f32, n as usize);
                match (num, index) {
                    (TagLength::Fixed(1), None) => make_number(ctx, f64::from(slice[0])),
                    (_, Some(i)) => match slice.get(i) {
                        Some(&val) => make_number(ctx, f64::from(val)),
                        None => make_null(ctx),
                    },
                    _ => {
                        let elems: Vec<JSValueRef> = slice
                            .iter()
                            .map(|&val| make_number(ctx, f64::from(val)))
                            .collect();
                        match make_array(ctx, &elems) {
                            Ok(arr) => arr as JSValueRef,
                            Err(e) => throw_error(ctx, exception, &e.message),
                        }
                    }
                }
            }
            TagType::Flag => {
                let mut ndst: i32 = 0;
                let n = with_c_tag(key, |ctag| {
                    rust_htslib::htslib::bcf_get_info_values(
                        record.header().inner,
                        record.inner() as *const _ as *mut _,
                        ctag,
                        ptr::null_mut(),
                        &mut ndst,
                        rust_htslib::htslib::BCF_HT_FLAG as i32,
                    )
                });
                make_bool(ctx, n > 0)
            }
            TagType::String => {
                let b = Buffer::new();
                let info = record.info_shared_buffer(key.as_bytes(), b);
                match info.string() {
                    Ok(v) => handle_string_info(ctx, v, num, index, exception),
                    Err(e) => throw_error(ctx, exception, &e.to_string()),
                }
            }
        }
    });

    match res {
        Ok(v) => v,
        Err(e) => throw_error(ctx, exception, &e.message),
    }
}

/// Build an array with one sub-array of numbers per sample.
///
/// Each sub-array goes into a protected [`ArrayBuilder`] as soon as it is made: holding them in a
/// `Vec` would hide them from the GC while later ones are allocated.
unsafe fn make_nested_number_array<'a, T: Copy + 'a>(
    ctx: JSContextRef,
    rows: impl Iterator<Item = &'a [T]>,
    conv: impl Fn(T) -> f64,
) -> jsc::JsResult<JSObjectRef> {
    let mut out = ArrayBuilder::new(ctx)?;
    let mut sub: Vec<JSValueRef> = Vec::new();
    for vals in rows {
        sub.clear();
        sub.extend(vals.iter().map(|&x| make_number(ctx, conv(x))));
        out.push(make_array(ctx, &sub)? as JSValueRef)?;
    }
    Ok(out.finish())
}

unsafe extern "C" fn variant_format(
    ctx: JSContextRef,
    _function: JSObjectRef,
    this_object: JSObjectRef,
    argument_count: usize,
    arguments: *const JSValueRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some((record, header_map)) = get_variant(ctx, this_object, exception) else {
        return make_undefined(ctx);
    };
    if argument_count < 1 {
        return throw_error(ctx, exception, "variant.format requires a field name");
    }
    let res = with_value_utf8(ctx, *arguments, |format_name| {
        let (typ, num) = match header_map.format_type(record, format_name) {
            Ok(t) => t,
            Err(e) => return throw_error(ctx, exception, &e.to_string()),
        };
        let fmt = record.format(format_name.as_bytes());
        match typ {
            TagType::Integer => match fmt.integer() {
                Ok(v) => {
                    let arr = if matches!(num, TagLength::Fixed(1)) {
                        // Numbers are immediates, so a plain Vec is GC-safe here.
                        let elems: Vec<JSValueRef> = v
                            .iter()
                            .map(|vals| make_number(ctx, vals[0] as f64))
                            .collect();
                        make_array(ctx, &elems)
                    } else {
                        make_nested_number_array(ctx, v.iter().copied(), |x| x as f64)
                    };
                    match arr {
                        Ok(arr) => arr as JSValueRef,
                        Err(e) => throw_error(ctx, exception, &e.message),
                    }
                }
                Err(e) => throw_error(ctx, exception, &e.to_string()),
            },
            TagType::Float => match fmt.float() {
                Ok(v) => {
                    let arr = if matches!(num, TagLength::Fixed(1)) {
                        // Numbers are immediates, so a plain Vec is GC-safe here.
                        let elems: Vec<JSValueRef> = v
                            .iter()
                            .map(|vals| make_number(ctx, f64::from(vals[0])))
                            .collect();
                        make_array(ctx, &elems)
                    } else {
                        make_nested_number_array(ctx, v.iter().copied(), f64::from)
                    };
                    match arr {
                        Ok(arr) => arr as JSValueRef,
                        Err(e) => throw_error(ctx, exception, &e.message),
                    }
                }
                Err(e) => throw_error(ctx, exception, &e.to_string()),
            },
            TagType::String => match fmt.string() {
                Ok(v) => {
                    match make_array_from_iter(
                        ctx,
                        v.iter()
                            .map(|vals| make_string(ctx, &String::from_utf8_lossy(vals))),
                    ) {
                        Ok(arr) => arr as JSValueRef,
                        Err(e) => throw_error(ctx, exception, &e.message),
                    }
                }
                Err(_) => {
                    if log_enabled!(Level::Debug) {
                        debug!("format tag {} not found", format_name);
                    }
                    make_null(ctx)
                }
            },
            TagType::Flag => throw_error(ctx, exception, "unsupported Flag FORMAT type"),
        }
    });

    match res {
        Ok(v) => v,
        Err(e) => throw_error(ctx, exception, &e.message),
    }
}

unsafe extern "C" fn variant_sample(
    ctx: JSContextRef,
    _function: JSObjectRef,
    this_object: JSObjectRef,
    argument_count: usize,
    arguments: *const JSValueRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some((record, header_map)) = get_variant(ctx, this_object, exception) else {
        return make_undefined(ctx);
    };
    if argument_count < 1 {
        return throw_error(ctx, exception, "variant.sample requires a sample name");
    }
    let sample_id = match with_value_utf8(ctx, *arguments, |sample_name| {
        record
            .header()
            .sample_id(sample_name.as_bytes())
            .ok_or_else(|| format!("sample '{}' not found in VCF", sample_name))
    }) {
        Ok(Ok(id)) => id,
        Ok(Err(msg)) => return throw_error(ctx, exception, &msg),
        Err(e) => return throw_error(ctx, exception, &e.message),
    };

    header_map.ensure_format_fields(record);
    let fields_borrow = header_map.format_fields.borrow();
    let fields = fields_borrow.as_ref().unwrap();

    let sample_obj = make_empty_object(ctx);
    for field in fields {
        let fmt = record.format(field.tag.as_bytes());
        match (field.typ, field.is_gt) {
            (TagType::Integer, _) | (TagType::String, true) => match fmt.integer() {
                Err(Error::BcfMissingTag { .. }) => continue,
                Err(e) => {
                    error!("format tag '{}' error: {:?}", field.tag, e);
                    continue;
                }
                Ok(v) => {
                    if field.is_gt {
                        if !populate_sample_gt(ctx, header_map, sample_obj, v[sample_id], exception)
                        {
                            return make_undefined(ctx);
                        }
                    } else {
                        let val = handle_format_integer(
                            ctx,
                            &v,
                            &field.num,
                            sample_id,
                            field.is_gt,
                            exception,
                        );
                        if let Err(e) =
                            set_property_raw(ctx, sample_obj, field.js_key.as_raw(), val)
                        {
                            return throw_error(ctx, exception, &e.message);
                        }
                    }
                }
            },
            (TagType::Float, _) => match fmt.float() {
                Err(Error::BcfMissingTag { .. }) => continue,
                Err(e) => {
                    error!("format tag '{}' error: {:?}", field.tag, e);
                    continue;
                }
                Ok(v) => {
                    let val = handle_format_float(ctx, &v, &field.num, sample_id, exception);
                    if let Err(e) = set_property_raw(ctx, sample_obj, field.js_key.as_raw(), val) {
                        return throw_error(ctx, exception, &e.message);
                    }
                }
            },
            (TagType::String, _) => match fmt.string() {
                Err(Error::BcfMissingTag { .. }) => continue,
                Err(e) => {
                    error!("format tag '{}' error: {:?}", field.tag, e);
                    continue;
                }
                Ok(v) => {
                    let val = handle_format_string(ctx, &v, &field.num, sample_id, &field.tag);
                    if let Err(e) = set_property_raw(ctx, sample_obj, field.js_key.as_raw(), val) {
                        return throw_error(ctx, exception, &e.message);
                    }
                }
            },
            _ => continue,
        }
    }
    sample_obj as JSValueRef
}

/// Parse optional `fields` argument to `variant.samples([fields])`.
/// Accepts either `["DP", "GQ"]` or `{ DP: true, GQ: true }`.
unsafe fn parse_requested_fields(
    ctx: JSContextRef,
    val: JSValueRef,
) -> jsc::JsResult<Option<Vec<String>>> {
    if sys::JSValueIsUndefined(ctx, val) || sys::JSValueIsNull(ctx, val) {
        return Ok(None);
    }
    if sys::JSValueIsArray(ctx, val) {
        return Ok(Some(value_to_string_vec(ctx, val)?));
    }
    if sys::JSValueIsObject(ctx, val) {
        let mut exc: JSValueRef = ptr::null();
        let obj = sys::JSValueToObject(ctx, val, &mut exc);
        if !exc.is_null() || obj.is_null() {
            return Err(jsc::JsError::new(jsc::format_exception(ctx, exc)));
        }
        let names = sys::JSObjectCopyPropertyNames(ctx, obj);
        let count = sys::JSPropertyNameArrayGetCount(names);
        let mut out = Vec::with_capacity(count);
        for i in 0..count {
            let key_ref = sys::JSPropertyNameArrayGetNameAtIndex(names, i);
            let mut exc: JSValueRef = ptr::null();
            let prop_val = sys::JSObjectGetProperty(ctx, obj, key_ref, &mut exc);
            if !exc.is_null() {
                sys::JSPropertyNameArrayRelease(names);
                return Err(jsc::JsError::new(jsc::format_exception(ctx, exc)));
            }
            if value_to_bool(ctx, prop_val) {
                out.push(js_string_to_rust(key_ref));
            }
        }
        sys::JSPropertyNameArrayRelease(names);
        return Ok(Some(out));
    }
    Err(jsc::JsError::new(
        "variant.samples(fields) expects an array of field names or an object",
    ))
}

unsafe extern "C" fn variant_samples(
    ctx: JSContextRef,
    _function: JSObjectRef,
    this_object: JSObjectRef,
    argument_count: usize,
    arguments: *const JSValueRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some((record, header_map)) = get_variant(ctx, this_object, exception) else {
        return make_undefined(ctx);
    };
    let requested = if argument_count >= 1 {
        match parse_requested_fields(ctx, *arguments) {
            Ok(f) => f,
            Err(e) => return throw_error(ctx, exception, &e.message),
        }
    } else {
        None
    };

    header_map.ensure_sample_names(record);
    header_map.ensure_format_fields(record);

    let sample_names_borrow = header_map.sample_names.borrow();
    let sample_names = sample_names_borrow.as_ref().unwrap();
    let fields_borrow = header_map.format_fields.borrow();
    let fields = fields_borrow.as_ref().unwrap();

    let samples_obj = make_empty_object(ctx);
    let mut sample_objs = Vec::with_capacity(sample_names.len());
    for js_name in sample_names {
        let sobj = make_empty_object(ctx);
        if let Err(e) = set_property_raw(ctx, samples_obj, js_name.as_raw(), sobj as JSValueRef) {
            return throw_error(ctx, exception, &e.message);
        }
        sample_objs.push(sobj);
    }

    for field in fields {
        if !field.is_gt {
            if let Some(ref req) = requested {
                if !req.iter().any(|r| r == &field.tag) {
                    continue;
                }
            }
        }

        let fmt = record.format(field.tag.as_bytes());
        match (field.typ, field.is_gt) {
            (TagType::Integer, _) | (TagType::String, true) => match fmt.integer() {
                Err(Error::BcfMissingTag { .. }) => continue,
                Err(e) => {
                    error!("format tag '{}' error: {:?}", field.tag, e);
                    continue;
                }
                Ok(v) => {
                    if field.is_gt {
                        for (sample_id, &sobj) in sample_objs.iter().enumerate() {
                            if !populate_sample_gt(ctx, header_map, sobj, v[sample_id], exception) {
                                return make_undefined(ctx);
                            }
                        }
                    } else {
                        for (sample_id, &sobj) in sample_objs.iter().enumerate() {
                            let val = handle_format_integer(
                                ctx, &v, &field.num, sample_id, false, exception,
                            );
                            if let Err(e) = set_property_raw(ctx, sobj, field.js_key.as_raw(), val)
                            {
                                return throw_error(ctx, exception, &e.message);
                            }
                        }
                    }
                }
            },
            (TagType::Float, _) => match fmt.float() {
                Err(Error::BcfMissingTag { .. }) => continue,
                Err(e) => {
                    error!("format tag '{}' error: {:?}", field.tag, e);
                    continue;
                }
                Ok(v) => {
                    for (sample_id, &sobj) in sample_objs.iter().enumerate() {
                        let val = handle_format_float(ctx, &v, &field.num, sample_id, exception);
                        if let Err(e) = set_property_raw(ctx, sobj, field.js_key.as_raw(), val) {
                            return throw_error(ctx, exception, &e.message);
                        }
                    }
                }
            },
            (TagType::String, _) => match fmt.string() {
                Err(Error::BcfMissingTag { .. }) => continue,
                Err(e) => {
                    error!("format tag '{}' error: {:?}", field.tag, e);
                    continue;
                }
                Ok(v) => {
                    for (sample_id, &sobj) in sample_objs.iter().enumerate() {
                        let val = handle_format_string(ctx, &v, &field.num, sample_id, &field.tag);
                        if let Err(e) = set_property_raw(ctx, sobj, field.js_key.as_raw(), val) {
                            return throw_error(ctx, exception, &e.message);
                        }
                    }
                }
            },
            _ => continue,
        }
    }

    samples_obj as JSValueRef
}

unsafe extern "C" fn variant_to_string(
    ctx: JSContextRef,
    _function: JSObjectRef,
    this_object: JSObjectRef,
    _argument_count: usize,
    _arguments: *const JSValueRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some((record, _)) = get_variant(ctx, this_object, exception) else {
        return make_undefined(ctx);
    };
    make_string(ctx, &format_record_to_string(record))
}

unsafe extern "C" fn variant_convert_to_type(
    ctx: JSContextRef,
    object: JSObjectRef,
    js_type: JSType,
    exception: *mut JSValueRef,
) -> JSValueRef {
    if js_type == JSType::String {
        let Some((record, _)) = get_variant(ctx, object, exception) else {
            return make_undefined(ctx);
        };
        return make_string(ctx, &format_record_to_string(record));
    }
    ptr::null()
}

static VARIANT_STATIC_VALUES: &[JSStaticValue] = &[
    JSStaticValue {
        name: c"chrom".as_ptr(),
        get_property: Some(variant_get_chrom),
        set_property: None,
        attributes: kJSPropertyAttributeReadOnly,
    },
    JSStaticValue {
        name: c"qual".as_ptr(),
        get_property: Some(variant_get_qual),
        set_property: Some(variant_set_qual),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticValue {
        name: c"start".as_ptr(),
        get_property: Some(variant_get_pos),
        set_property: None,
        attributes: kJSPropertyAttributeReadOnly,
    },
    JSStaticValue {
        name: c"stop".as_ptr(),
        get_property: Some(variant_get_stop),
        set_property: None,
        attributes: kJSPropertyAttributeReadOnly,
    },
    JSStaticValue {
        name: c"pos".as_ptr(),
        get_property: Some(variant_get_pos),
        set_property: Some(variant_set_pos),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticValue {
        name: c"id".as_ptr(),
        get_property: Some(variant_get_id),
        set_property: Some(variant_set_id),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticValue {
        name: c"REF".as_ptr(),
        get_property: Some(variant_get_ref),
        set_property: Some(variant_set_ref),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticValue {
        name: c"ALT".as_ptr(),
        get_property: Some(variant_get_alt),
        set_property: Some(variant_set_alt),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticValue {
        name: c"FILTER".as_ptr(),
        get_property: Some(variant_get_filter),
        set_property: Some(variant_set_filter),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticValue {
        name: c"filters".as_ptr(),
        get_property: Some(variant_get_filters),
        set_property: Some(variant_set_filters),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticValue {
        name: c"genotypes".as_ptr(),
        get_property: Some(variant_get_genotypes),
        set_property: None,
        attributes: kJSPropertyAttributeReadOnly,
    },
    JSStaticValue::EMPTY,
];

static VARIANT_STATIC_FUNCTIONS: &[JSStaticFunction] = &[
    JSStaticFunction {
        name: c"info".as_ptr(),
        call_as_function: Some(variant_info),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticFunction {
        name: c"format".as_ptr(),
        call_as_function: Some(variant_format),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticFunction {
        name: c"sample".as_ptr(),
        call_as_function: Some(variant_sample),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticFunction {
        name: c"samples".as_ptr(),
        call_as_function: Some(variant_samples),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticFunction {
        name: c"toString".as_ptr(),
        call_as_function: Some(variant_to_string),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticFunction::EMPTY,
];

static VARIANT_CLASS: LazyClass = LazyClass::new(|| JSClassDefinition {
    class_name: c"Variant".as_ptr(),
    static_values: VARIANT_STATIC_VALUES.as_ptr(),
    static_functions: VARIANT_STATIC_FUNCTIONS.as_ptr(),
    convert_to_type: Some(variant_convert_to_type),
    ..Default::default()
});

pub(crate) fn create_variant_class() -> JsClass {
    unsafe { JsClass::retained(VARIANT_CLASS.get()) }
}

#[cfg(test)]
mod tests {
    use crate::engine::Engine;
    use rust_htslib::bcf;

    fn setup() -> (Engine, bcf::Record, String) {
        let mut header = bcf::Header::new();
        header.push_record(r#"##contig=<ID=chr1,length=10000>"#.as_bytes());
        header.push_record(
            r#"##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">"#.as_bytes(),
        );
        header.push_record(
            r#"##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">"#.as_bytes(),
        );
        header.push_record(
            r#"##FORMAT=<ID=GQ,Number=1,Type=Float,Description="Genotype Quality">"#.as_bytes(),
        );
        header.push_record(
            r#"##FORMAT=<ID=HQ,Number=2,Type=Integer,Description="Haplotype Quality">"#.as_bytes(),
        );
        header.push_record(r#"##FILTER=<ID=PASS,Description="All filters passed">"#.as_bytes());
        header.push_record(
            r#"##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">"#.as_bytes(),
        );
        header.push_sample("NA12878".as_bytes());
        header.push_sample("NA12879".as_bytes());

        let tmp_path = "_test_variant.vcf".to_string();
        let vcf = bcf::Writer::from_path(&tmp_path, &header, true, bcf::Format::Vcf).unwrap();
        let mut record = vcf.empty_record();
        record.set_rid(Some(vcf.header().name2rid(b"chr1").unwrap()));
        record.set_pos(6);
        record.set_alleles(&[b"A", b"AT"]).unwrap();
        record.set_id(b"rs1234").unwrap();
        record.set_filters(&["PASS".as_bytes()]).unwrap();
        record.push_info_integer(b"DP", &[10]).unwrap();
        let alleles = &[
            bcf::record::GenotypeAllele::Unphased(0),
            bcf::record::GenotypeAllele::Phased(1),
            bcf::record::GenotypeAllele::Unphased(1),
            bcf::record::GenotypeAllele::Unphased(1),
        ];
        record.push_genotypes(alleles).unwrap();
        record.push_format_integer(b"DP", &[11, 12]).unwrap();
        record.push_format_float(b"GQ", &[40.0, 50.0]).unwrap();
        record
            .push_format_integer(b"HQ", &[10, 20, 30, 40])
            .unwrap();

        let engine = Engine::builder(vcf.header()).build().unwrap();
        (engine, record, tmp_path)
    }

    #[test]
    fn test_js_variant_expressions() {
        let (mut engine, mut record, tmp_path) = setup();

        let expressions = vec![
            (r#"variant.id"#, "rs1234"),
            (r#"variant.id = 'rsabc'; return variant.id"#, "rsabc"),
            (r#"variant.REF"#, "A"),
            (r#"variant.REF = 'T'; return variant.REF"#, "T"),
            (r#"variant.ALT = ['A', 'G']; return variant.REF"#, "T"),
            (r#"variant.ALT[0]"#, "A"),
            (r#"variant.ALT[1]"#, "G"),
            (r#"variant.FILTER"#, "PASS"),
            (r#"variant.info("DP")"#, "10"),
            // 0-based indexing in JS!
            (r#"variant.sample('NA12878').GT[0]"#, "0"),
            (r#"variant.sample('NA12878').GT[1]"#, "1"),
            (r#"String(variant.sample('NA12878').phase[1])"#, "true"),
            (r#"variant.sample('NA12878').DP"#, "11"),
            (r#"variant.sample('NA12879').DP"#, "12"),
            (r#"variant.sample('NA12878').GQ"#, "40"),
            (r#"variant.sample('NA12879').GQ"#, "50"),
            (r#"variant.sample('NA12878').HQ[0]"#, "10"),
            (r#"variant.sample('NA12878').HQ[1]"#, "20"),
            (r#"variant.sample('NA12879').HQ[0]"#, "30"),
            (r#"variant.sample('NA12879').HQ[1]"#, "40"),
            // samples()
            (r#"variant.samples().NA12878.GT[0]"#, "0"),
            (r#"variant.samples().NA12878.GT[1]"#, "1"),
            (r#"variant.samples().NA12879.GT[0]"#, "1"),
            (r#"variant.samples().NA12879.GT[1]"#, "1"),
            (r#"String(variant.samples().NA12878.phase[1])"#, "true"),
            (r#"variant.samples().NA12878.DP"#, "11"),
            (r#"variant.samples().NA12879.DP"#, "12"),
            (r#"variant.samples().NA12878.GQ"#, "40"),
            (r#"variant.samples().NA12879.GQ"#, "50"),
            (r#"variant.samples().NA12878.HQ[0]"#, "10"),
            (r#"variant.samples().NA12878.HQ[1]"#, "20"),
            // samples() with array field filtering
            (r#"variant.samples(["DP"]).NA12878.DP"#, "11"),
            (r#"variant.samples(["DP"]).NA12879.DP"#, "12"),
            (r#"variant.samples(["DP"]).NA12878.GT[0]"#, "0"),
            (r#"variant.samples(["DP"]).NA12878.GT[1]"#, "1"),
            (r#"String(variant.samples(["DP"]).NA12878.GQ)"#, "undefined"),
            (r#"String(variant.samples(["DP"]).NA12878.HQ)"#, "undefined"),
            (r#"variant.samples(["DP", "GQ"]).NA12878.GQ"#, "40"),
            (r#"variant.samples(["DP", "GQ"]).NA12879.GQ"#, "50"),
            (
                r#"String(variant.samples(["DP"]).NA12878.phase[1])"#,
                "true",
            ),
            (r#"variant.samples(["DP"]).NA12878.alts"#, "1"),
            // samples() with object field filtering (backwards-friendly)
            (r#"variant.samples({DP: true}).NA12878.DP"#, "11"),
            (
                r#"String(variant.samples({DP: true}).NA12878.GQ)"#,
                "undefined",
            ),
        ];

        for (expression, expected) in expressions {
            let compiled = engine
                .compile(expression)
                .unwrap_or_else(|e| panic!("failed to compile '{}': {}", expression, e));
            let result = engine
                .eval_string(&compiled, &mut record)
                .unwrap_or_else(|e| panic!("failed to eval '{}': {}", expression, e));
            assert_eq!(result, expected, "expression: {}", expression);
        }

        let _ = std::fs::remove_file(tmp_path);
    }
}
