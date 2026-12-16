//! JavaScript bindings for `rust_htslib::bcf::Record`.

use crate::buffers::{
    standalone_genotypes, standalone_numeric_format, standalone_sample, standalone_samples,
    FormatBuffers,
};
use crate::js::{
    get_internal_ptr, set_internal_ptr, throw_error, v8_str, value_to_number, value_to_string,
    value_to_string_vec, JsResult,
};
use core::ffi::{c_char, c_void};
use log::{debug, error, log_enabled, Level};
use rust_htslib::bcf;
use rust_htslib::bcf::header::{TagLength, TagType};
use rust_htslib::bcf::record::{Buffer, BufferBacked};
use rust_htslib::errors::Result;
use rustc_hash::FxHashMap;
use std::cell::RefCell;
use std::ptr;

static VARIANT_TAG: u8 = 0;

#[inline]
fn variant_tag() -> *mut c_void {
    &VARIANT_TAG as *const u8 as *mut c_void
}

/// Holds `v8::Weak` handles for owned `variant.copy()` objects so their guaranteed finalizers
/// run on GC or isolate disposal. Stored on `Engine` AFTER `isolate` so `Weak::drop` runs
/// after `OwnedIsolate::drop` has executed all guaranteed finalizers.
pub(crate) struct OwnedVariants {
    weaks: RefCell<Vec<v8::Weak<v8::Object>>>,
}

impl OwnedVariants {
    pub(crate) fn new() -> Self {
        Self {
            weaks: RefCell::new(Vec::new()),
        }
    }

    pub(crate) fn push(&self, weak: v8::Weak<v8::Object>) {
        let mut weaks = self.weaks.borrow_mut();
        if weaks.len() >= 64 {
            weaks.retain(|w| !w.is_empty());
        }
        weaks.push(weak);
    }
}

/// Raw pointer to `Engine`'s `OwnedVariants` stored in an isolate slot so `variant.copy()`
/// can register weak finalizers without owning any V8 handles inside the isolate slot.
pub(crate) struct OwnedVariantsSlot(pub(crate) *const OwnedVariants);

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

/// Per-engine cache of header metadata, pre-interned V8 strings, and reusable htslib buffers.
pub struct HeaderMap {
    info_types: RefCell<FxHashMap<String, (TagType, TagLength)>>,
    format_types: RefCell<FxHashMap<String, (TagType, TagLength)>>,
    chrom_cache: RefCell<FxHashMap<u32, v8::Global<v8::String>>>,
    filter_cache: RefCell<FxHashMap<u32, v8::Global<v8::String>>>,
    info_buf: RefCell<InfoRawBuffer>,
    pub(crate) buffers: RefCell<FormatBuffers>,
    // Pre-interned single-base alleles
    base_a: v8::Global<v8::String>,
    base_c: v8::Global<v8::String>,
    base_g: v8::Global<v8::String>,
    base_t: v8::Global<v8::String>,
    base_n: v8::Global<v8::String>,
    base_dot: v8::Global<v8::String>,
}

impl HeaderMap {
    pub fn new(scope: &mut v8::PinScope<'_, '_>) -> JsResult<Self> {
        let intern = |s: &mut v8::PinScope<'_, '_>, text: &str| {
            let local = v8_str(s, text);
            v8::Global::new(s, local)
        };
        let base_a = intern(scope, "A");
        let base_c = intern(scope, "C");
        let base_g = intern(scope, "G");
        let base_t = intern(scope, "T");
        let base_n = intern(scope, "N");
        let base_dot = intern(scope, ".");
        let buffers = FormatBuffers::new(scope);
        Ok(Self {
            info_types: RefCell::new(FxHashMap::default()),
            format_types: RefCell::new(FxHashMap::default()),
            chrom_cache: RefCell::new(FxHashMap::default()),
            filter_cache: RefCell::new(FxHashMap::default()),
            info_buf: RefCell::new(InfoRawBuffer::new()),
            buffers: RefCell::new(buffers),
            base_a,
            base_c,
            base_g,
            base_t,
            base_n,
            base_dot,
        })
    }

    #[inline]
    pub(crate) fn begin_record(&self, record: &bcf::Record) {
        self.buffers.borrow_mut().begin_record(record);
    }

    #[inline]
    pub(crate) fn end_record(&self) {
        self.buffers.borrow_mut().end_record();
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
    fn make_allele_string<'s>(
        &self,
        scope: &mut v8::PinScope<'s, '_>,
        allele: &[u8],
    ) -> v8::Local<'s, v8::String> {
        if allele.len() == 1 {
            let g = match allele[0] {
                b'A' => Some(&self.base_a),
                b'C' => Some(&self.base_c),
                b'G' => Some(&self.base_g),
                b'T' => Some(&self.base_t),
                b'N' => Some(&self.base_n),
                b'.' => Some(&self.base_dot),
                _ => None,
            };
            if let Some(g) = g {
                return v8::Local::new(scope, g);
            }
        }
        v8_str(scope, &String::from_utf8_lossy(allele))
    }

    #[inline]
    fn make_chrom_string<'s>(
        &self,
        scope: &mut v8::PinScope<'s, '_>,
        record: &bcf::Record,
        rid: u32,
    ) -> Result<v8::Local<'s, v8::String>> {
        if let Some(cached) = self.chrom_cache.borrow().get(&rid) {
            return Ok(v8::Local::new(scope, cached));
        }
        let name = record.header().rid2name(rid)?;
        let local = v8_str(scope, &String::from_utf8_lossy(name));
        let global = v8::Global::new(scope, local);
        self.chrom_cache.borrow_mut().insert(rid, global);
        Ok(local)
    }

    #[inline]
    fn make_filter_string<'s>(
        &self,
        scope: &mut v8::PinScope<'s, '_>,
        record: &bcf::Record,
        id: bcf::header::Id,
    ) -> v8::Local<'s, v8::String> {
        let raw_id = *id;
        if let Some(cached) = self.filter_cache.borrow().get(&raw_id) {
            return v8::Local::new(scope, cached);
        }
        let name = record.header().id_to_name(id);
        let local = v8_str(scope, &String::from_utf8_lossy(&name));
        let global = v8::Global::new(scope, local);
        self.filter_cache.borrow_mut().insert(raw_id, global);
        local
    }
}

/// Pointers stored in a JS `Variant` object's internal slot.
///
/// For the engine's global `variant`, `owned` is `false` and `record` is bound per evaluation.
/// For objects created by `variant.copy()`, `owned` is `true`, `record` is a `Box::into_raw`
/// cloned `bcf::Record`, `header_map` is null, and a guaranteed weak finalizer frees both on GC
/// or isolate disposal.
pub(crate) struct VariantRef {
    pub(crate) record: *mut bcf::Record,
    pub(crate) header_map: *const HeaderMap,
    pub(crate) owned: bool,
}

unsafe fn free_owned_variant(raw: *mut VariantRef) {
    if !raw.is_null() && (*raw).owned {
        if !(*raw).record.is_null() {
            drop(Box::from_raw((*raw).record));
        }
        drop(Box::from_raw(raw));
    }
}

#[inline]
unsafe fn get_variant<'a>(
    scope: &mut v8::PinScope<'_, '_>,
    obj: v8::Local<'_, v8::Object>,
) -> Option<(&'a bcf::Record, Option<&'a HeaderMap>)> {
    let Some(raw) = get_internal_ptr::<VariantRef>(scope, obj, variant_tag()) else {
        throw_error(
            scope,
            "Variant method called on an object that is not a Variant",
        );
        return None;
    };
    if raw.is_null() {
        throw_error(scope, "variant is only valid during expression evaluation");
        return None;
    }
    let vref = &*raw;
    if vref.record.is_null() || (!vref.owned && vref.header_map.is_null()) {
        throw_error(scope, "variant is only valid during expression evaluation");
        return None;
    }
    let hm = if vref.header_map.is_null() {
        None
    } else {
        Some(&*vref.header_map)
    };
    Some((&*vref.record, hm))
}

#[inline]
unsafe fn get_variant_mut<'a>(
    scope: &mut v8::PinScope<'_, '_>,
    obj: v8::Local<'_, v8::Object>,
) -> Option<&'a mut bcf::Record> {
    let Some(raw) = get_internal_ptr::<VariantRef>(scope, obj, variant_tag()) else {
        throw_error(
            scope,
            "Variant method called on an object that is not a Variant",
        );
        return None;
    };
    if raw.is_null() {
        throw_error(scope, "variant is only valid during expression evaluation");
        return None;
    }
    let vref = &mut *raw;
    if vref.record.is_null() {
        throw_error(scope, "variant is only valid during expression evaluation");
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
    unsafe { rust_htslib::htslib::vcf_format(h.as_ptr(), record.inner(), &mut kstr) };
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

fn variant_get_chrom(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    args: v8::PropertyCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, header_map)) = (unsafe { get_variant(scope, args.holder()) }) else {
        return;
    };
    match record.rid() {
        Some(rid) => match header_map {
            Some(hm) => match hm.make_chrom_string(scope, record, rid) {
                Ok(v) => rv.set(v.into()),
                Err(e) => throw_error(scope, &e.to_string()),
            },
            None => match record.header().rid2name(rid) {
                Ok(name) => rv.set(v8_str(scope, &String::from_utf8_lossy(name)).into()),
                Err(e) => throw_error(scope, &e.to_string()),
            },
        },
        None => rv.set(v8_str(scope, "").into()),
    }
}

fn variant_get_qual(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    args: v8::PropertyCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, _)) = (unsafe { get_variant(scope, args.holder()) }) else {
        return;
    };
    rv.set_double(record.qual() as f64);
}

fn variant_set_qual(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    value: v8::Local<'_, v8::Value>,
    args: v8::PropertyCallbackArguments,
    _rv: v8::ReturnValue<()>,
) {
    let Some(record) = (unsafe { get_variant_mut(scope, args.holder()) }) else {
        return;
    };
    match value_to_number(scope, value) {
        Ok(n) => record.set_qual(n as f32),
        Err(e) => throw_error(scope, &e.message),
    }
}

fn variant_get_pos(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    args: v8::PropertyCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, _)) = (unsafe { get_variant(scope, args.holder()) }) else {
        return;
    };
    rv.set_double(record.pos() as f64);
}

fn variant_set_pos(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    value: v8::Local<'_, v8::Value>,
    args: v8::PropertyCallbackArguments,
    _rv: v8::ReturnValue<()>,
) {
    let Some(record) = (unsafe { get_variant_mut(scope, args.holder()) }) else {
        return;
    };
    match value_to_number(scope, value) {
        Ok(n) => record.set_pos(n as i64),
        Err(e) => throw_error(scope, &e.message),
    }
}

fn variant_get_stop(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    args: v8::PropertyCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, _)) = (unsafe { get_variant(scope, args.holder()) }) else {
        return;
    };
    rv.set_double(record.end() as f64);
}

fn variant_get_id(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    args: v8::PropertyCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, header_map)) = (unsafe { get_variant(scope, args.holder()) }) else {
        return;
    };
    let id = record.id();
    if id.as_slice() == b"." {
        if let Some(hm) = header_map {
            let s = v8::Local::new(scope, &hm.base_dot);
            rv.set(s.into());
            return;
        }
    }
    rv.set(v8_str(scope, &String::from_utf8_lossy(&id)).into());
}

fn variant_set_id(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    value: v8::Local<'_, v8::Value>,
    args: v8::PropertyCallbackArguments,
    _rv: v8::ReturnValue<()>,
) {
    let Some(record) = (unsafe { get_variant_mut(scope, args.holder()) }) else {
        return;
    };
    match value_to_string(scope, value) {
        Ok(s) => {
            if let Err(e) = record.set_id(s.as_bytes()) {
                throw_error(scope, &e.to_string());
            }
        }
        Err(e) => throw_error(scope, &e.message),
    }
}

fn variant_get_ref(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    args: v8::PropertyCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, header_map)) = (unsafe { get_variant(scope, args.holder()) }) else {
        return;
    };
    let alleles = record.alleles();
    if alleles.is_empty() {
        rv.set(v8_str(scope, "").into());
        return;
    }
    let s = match header_map {
        Some(hm) => hm.make_allele_string(scope, alleles[0]),
        None => v8_str(scope, &String::from_utf8_lossy(alleles[0])),
    };
    rv.set(s.into());
}

fn variant_set_ref(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    value: v8::Local<'_, v8::Value>,
    args: v8::PropertyCallbackArguments,
    _rv: v8::ReturnValue<()>,
) {
    let Some(record) = (unsafe { get_variant_mut(scope, args.holder()) }) else {
        return;
    };
    let val = match value_to_string(scope, value) {
        Ok(s) => s,
        Err(e) => {
            throw_error(scope, &e.message);
            return;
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
    if let Err(e) = record.set_alleles(&alleles) {
        throw_error(scope, &e.to_string());
    }
}

fn variant_get_alt(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    args: v8::PropertyCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, header_map)) = (unsafe { get_variant(scope, args.holder()) }) else {
        return;
    };
    let alleles = record.alleles();
    if alleles.len() == 2 {
        let a = match header_map {
            Some(hm) => hm.make_allele_string(scope, alleles[1]),
            None => v8_str(scope, &String::from_utf8_lossy(alleles[1])),
        };
        let arr = v8::Array::new_with_elements(scope, &[a.into()]);
        rv.set(arr.into());
        return;
    }
    if alleles.len() <= 1 {
        let a = match header_map {
            Some(hm) => hm.make_allele_string(scope, b"."),
            None => v8_str(scope, "."),
        };
        let arr = v8::Array::new_with_elements(scope, &[a.into()]);
        rv.set(arr.into());
        return;
    }
    let arr = v8::Array::new(scope, (alleles.len() - 1) as i32);
    for (i, &allele) in alleles.iter().skip(1).enumerate() {
        let a = match header_map {
            Some(hm) => hm.make_allele_string(scope, allele),
            None => v8_str(scope, &String::from_utf8_lossy(allele)),
        };
        arr.set_index(scope, i as u32, a.into());
    }
    rv.set(arr.into());
}

fn variant_set_alt(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    value: v8::Local<'_, v8::Value>,
    args: v8::PropertyCallbackArguments,
    _rv: v8::ReturnValue<()>,
) {
    let Some(record) = (unsafe { get_variant_mut(scope, args.holder()) }) else {
        return;
    };
    let alts = match value_to_string_vec(scope, value) {
        Ok(v) => v,
        Err(e) => {
            throw_error(scope, &e.message);
            return;
        }
    };
    let Some(ref_slice) = record.alleles().first().copied() else {
        throw_error(scope, "cannot set ALT on variant with no REF allele");
        return;
    };
    let ref_allele = ref_slice.to_owned();
    let mut alleles: Vec<&[u8]> = Vec::with_capacity(1 + alts.len());
    alleles.push(&ref_allele);
    alleles.extend(alts.iter().map(|a| a.as_bytes()));
    if let Err(e) = record.set_alleles(&alleles) {
        throw_error(scope, &e.to_string());
    }
}

fn variant_get_filter(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    args: v8::PropertyCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, header_map)) = (unsafe { get_variant(scope, args.holder()) }) else {
        return;
    };
    if let Some(id) = record.filters().next() {
        let s = match header_map {
            Some(hm) => hm.make_filter_string(scope, record, id),
            None => v8_str(scope, &String::from_utf8_lossy(&record.header().id_to_name(id))),
        };
        rv.set(s.into());
        return;
    }
    rv.set_null();
}

fn variant_set_filter(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    value: v8::Local<'_, v8::Value>,
    args: v8::PropertyCallbackArguments,
    _rv: v8::ReturnValue<()>,
) {
    let Some(record) = (unsafe { get_variant_mut(scope, args.holder()) }) else {
        return;
    };
    let filter = match value_to_string(scope, value) {
        Ok(s) => s,
        Err(e) => {
            throw_error(scope, &e.message);
            return;
        }
    };
    if let Err(e) = record.set_filters(&[filter.as_bytes()]) {
        throw_error(scope, &e.to_string());
    }
}

fn variant_get_filters(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    args: v8::PropertyCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, header_map)) = (unsafe { get_variant(scope, args.holder()) }) else {
        return;
    };
    let filters: Vec<_> = record.filters().collect();
    let arr = v8::Array::new(scope, filters.len() as i32);
    for (i, id) in filters.into_iter().enumerate() {
        let s = match header_map {
            Some(hm) => hm.make_filter_string(scope, record, id),
            None => v8_str(scope, &String::from_utf8_lossy(&record.header().id_to_name(id))),
        };
        arr.set_index(scope, i as u32, s.into());
    }
    rv.set(arr.into());
}

fn variant_set_filters(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    value: v8::Local<'_, v8::Value>,
    args: v8::PropertyCallbackArguments,
    _rv: v8::ReturnValue<()>,
) {
    let Some(record) = (unsafe { get_variant_mut(scope, args.holder()) }) else {
        return;
    };
    let filters: Vec<String> = if value.is_array() {
        match value_to_string_vec(scope, value) {
            Ok(v) => v,
            Err(e) => {
                throw_error(scope, &e.message);
                return;
            }
        }
    } else {
        match value_to_string(scope, value) {
            Ok(s) => vec![s],
            Err(e) => {
                throw_error(scope, &e.message);
                return;
            }
        }
    };
    let bytes: Vec<&[u8]> = filters.iter().map(|s| s.as_bytes()).collect();
    if let Err(e) = record.set_filters(&bytes) {
        throw_error(scope, &e.to_string());
    }
}

fn variant_get_genotypes(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    args: v8::PropertyCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, header_map)) = (unsafe { get_variant(scope, args.holder()) }) else {
        return;
    };
    let val = match header_map {
        Some(hm) => unsafe { FormatBuffers::get_genotypes(&hm.buffers, scope, record) },
        None => standalone_genotypes(scope, record),
    };
    if let Some(v) = val {
        rv.set(v);
    }
}

// ---------------------------------------------------------------------------
// INFO & FORMAT helpers
// ---------------------------------------------------------------------------

fn handle_string_info<'s>(
    scope: &mut v8::PinScope<'s, '_>,
    v: Option<BufferBacked<'_, Vec<&[u8]>, Buffer>>,
    num: TagLength,
    index: Option<usize>,
) -> v8::Local<'s, v8::Value> {
    match v {
        Some(v) => match (num, index) {
            (TagLength::Fixed(1), None) => v8_str(scope, &String::from_utf8_lossy(v[0])).into(),
            (_, Some(i)) => match v.get(i) {
                Some(s) => v8_str(scope, &String::from_utf8_lossy(s)).into(),
                None => v8::null(scope).into(),
            },
            _ => {
                let arr = v8::Array::new(scope, v.len() as i32);
                for (i, s) in v.iter().enumerate() {
                    let js_s = v8_str(scope, &String::from_utf8_lossy(s));
                    arr.set_index(scope, i as u32, js_s.into());
                }
                arr.into()
            }
        },
        None => v8::null(scope).into(),
    }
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

fn variant_info(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, header_map)) = (unsafe { get_variant(scope, args.this()) }) else {
        return;
    };
    if args.length() < 1 {
        throw_error(scope, "variant.info requires a field name");
        return;
    }
    let index = if args.length() >= 2 && !args.get(1).is_null_or_undefined() {
        match value_to_number(scope, args.get(1)) {
            Ok(n) if n.is_finite() && n >= 0.0 => Some(n as usize),
            Ok(n) => {
                throw_error(scope, &format!("invalid index {} in variant.info", n));
                return;
            }
            Err(e) => {
                throw_error(scope, &e.message);
                return;
            }
        }
    } else {
        None
    };

    let key = match value_to_string(scope, args.get(0)) {
        Ok(k) => k,
        Err(e) => {
            throw_error(scope, &e.message);
            return;
        }
    };

    let info_type_res = match header_map {
        Some(hm) => hm.info_type(record, &key),
        None => record.header().info_type(key.as_bytes()),
    };
    let (typ, num) = match info_type_res {
        Ok(t) => t,
        Err(e) => {
            error!("info tag '{}' not found in VCF", key);
            throw_error(scope, &e.to_string());
            return;
        }
    };

    let mut local_buf = InfoRawBuffer::new();
    let mut hm_buf_guard = header_map.map(|hm| hm.info_buf.borrow_mut());
    let buf: &mut InfoRawBuffer = match hm_buf_guard.as_deref_mut() {
        Some(b) => b,
        None => &mut local_buf,
    };

    match typ {
        TagType::Integer => {
            let n = unsafe {
                with_c_tag(&key, |ctag| {
                    rust_htslib::htslib::bcf_get_info_values(
                        record.header().as_ptr(),
                        record.inner() as *const _ as *mut _,
                        ctag,
                        &mut buf.dst,
                        &mut buf.ndst,
                        rust_htslib::htslib::BCF_HT_INT as i32,
                    )
                })
            };
            if n <= 0 {
                rv.set_null();
                return;
            }
            let slice = unsafe { std::slice::from_raw_parts(buf.dst as *const i32, n as usize) };
            match (num, index) {
                (TagLength::Fixed(1), None) => rv.set_int32(slice[0]),
                (_, Some(i)) => match slice.get(i) {
                    Some(&val) => rv.set_int32(val),
                    None => rv.set_null(),
                },
                _ => {
                    let arr = v8::Array::new(scope, slice.len() as i32);
                    for (i, &val) in slice.iter().enumerate() {
                        let v = v8::Integer::new(scope, val);
                        arr.set_index(scope, i as u32, v.into());
                    }
                    rv.set(arr.into());
                }
            }
        }
        TagType::Float => {
            let n = unsafe {
                with_c_tag(&key, |ctag| {
                    rust_htslib::htslib::bcf_get_info_values(
                        record.header().as_ptr(),
                        record.inner() as *const _ as *mut _,
                        ctag,
                        &mut buf.dst,
                        &mut buf.ndst,
                        rust_htslib::htslib::BCF_HT_REAL as i32,
                    )
                })
            };
            if n <= 0 {
                rv.set_null();
                return;
            }
            let slice = unsafe { std::slice::from_raw_parts(buf.dst as *const f32, n as usize) };
            match (num, index) {
                (TagLength::Fixed(1), None) => rv.set_double(f64::from(slice[0])),
                (_, Some(i)) => match slice.get(i) {
                    Some(&val) => rv.set_double(f64::from(val)),
                    None => rv.set_null(),
                },
                _ => {
                    let arr = v8::Array::new(scope, slice.len() as i32);
                    for (i, &val) in slice.iter().enumerate() {
                        let v = v8::Number::new(scope, f64::from(val));
                        arr.set_index(scope, i as u32, v.into());
                    }
                    rv.set(arr.into());
                }
            }
        }
        TagType::Flag => {
            let mut ndst: i32 = 0;
            let n = unsafe {
                with_c_tag(&key, |ctag| {
                    rust_htslib::htslib::bcf_get_info_values(
                        record.header().as_ptr(),
                        record.inner() as *const _ as *mut _,
                        ctag,
                        ptr::null_mut(),
                        &mut ndst,
                        rust_htslib::htslib::BCF_HT_FLAG as i32,
                    )
                })
            };
            rv.set_bool(n > 0);
        }
        TagType::String => {
            let b = Buffer::new();
            let info = record.info_shared_buffer(key.as_bytes(), b);
            match info.string() {
                Ok(v) => rv.set(handle_string_info(scope, v, num, index)),
                Err(e) => throw_error(scope, &e.to_string()),
            }
        }
    }
}

fn variant_format(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, header_map)) = (unsafe { get_variant(scope, args.this()) }) else {
        return;
    };
    if args.length() < 1 {
        throw_error(scope, "variant.format requires a field name");
        return;
    }
    let format_name = match value_to_string(scope, args.get(0)) {
        Ok(s) => s,
        Err(e) => {
            throw_error(scope, &e.message);
            return;
        }
    };

    if let Some(hm) = header_map {
        match unsafe { FormatBuffers::get_numeric_format(&hm.buffers, scope, record, &format_name) }
        {
            Ok(Some(val)) => {
                rv.set(val);
                return;
            }
            Ok(None) => {}
            Err(e) => {
                throw_error(scope, &e.message);
                return;
            }
        }
    }

    let fmt_type_res = match header_map {
        Some(hm) => hm.format_type(record, &format_name),
        None => record.header().format_type(format_name.as_bytes()),
    };
    let (typ, num) = match fmt_type_res {
        Ok(t) => t,
        Err(e) => {
            throw_error(scope, &e.to_string());
            return;
        }
    };
    if header_map.is_none()
        && matches!(typ, TagType::Integer | TagType::Float)
        && format_name != "GT"
    {
        rv.set(standalone_numeric_format(
            scope,
            record,
            &format_name,
            typ,
            num,
        ));
        return;
    }
    let fmt = record.format(format_name.as_bytes());
    match typ {
        TagType::String => match fmt.string() {
            Ok(v) => {
                let arr = v8::Array::new(scope, v.len() as i32);
                for (i, vals) in v.iter().enumerate() {
                    let s = v8_str(scope, &String::from_utf8_lossy(vals));
                    arr.set_index(scope, i as u32, s.into());
                }
                rv.set(arr.into());
            }
            Err(_) => {
                if log_enabled!(Level::Debug) {
                    debug!("format tag {} not found", format_name);
                }
                rv.set_null();
            }
        },
        TagType::Flag => throw_error(scope, "unsupported Flag FORMAT type"),
        _ => throw_error(scope, &format!("format tag '{}' not available", format_name)),
    }
}

fn variant_sample(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, header_map)) = (unsafe { get_variant(scope, args.this()) }) else {
        return;
    };
    if args.length() < 1 {
        throw_error(scope, "variant.sample requires a sample name");
        return;
    }
    let sample_name = match value_to_string(scope, args.get(0)) {
        Ok(s) => s,
        Err(e) => {
            throw_error(scope, &e.message);
            return;
        }
    };
    let val = match header_map {
        Some(hm) => unsafe { FormatBuffers::get_sample(&hm.buffers, scope, record, &sample_name) },
        None => standalone_sample(scope, record, &sample_name),
    };
    if let Some(v) = val {
        rv.set(v);
    }
}

fn variant_samples(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, header_map)) = (unsafe { get_variant(scope, args.this()) }) else {
        return;
    };
    let fields = if args.length() >= 1 {
        Some(args.get(0))
    } else {
        None
    };
    let val = match header_map {
        Some(hm) => unsafe { FormatBuffers::get_samples(&hm.buffers, scope, record, fields) },
        None => standalone_samples(scope, record, fields),
    };
    if let Some(v) = val {
        rv.set(v);
    }
}

fn variant_copy(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, _)) = (unsafe { get_variant(scope, args.this()) }) else {
        return;
    };
    let cloned = Box::into_raw(Box::new(record.clone()));
    let vref = Box::into_raw(Box::new(VariantRef {
        record: cloned,
        header_map: ptr::null(),
        owned: true,
    }));
    let obj = create_variant_object(scope, vref);
    let weak = v8::Weak::with_guaranteed_finalizer(
        scope,
        obj,
        Box::new(move || unsafe {
            free_owned_variant(vref);
        }),
    );
    if let Some(slot) = scope.get_slot::<OwnedVariantsSlot>() {
        unsafe {
            (*slot.0).push(weak);
        }
    }
    rv.set(obj.into());
}

fn variant_to_string(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some((record, _)) = (unsafe { get_variant(scope, args.this()) }) else {
        return;
    };
    rv.set(v8_str(scope, &format_record_to_string(record)).into());
}

pub(crate) fn create_variant_object<'s>(
    scope: &mut v8::PinScope<'s, '_>,
    vref: *mut VariantRef,
) -> v8::Local<'s, v8::Object> {
    let tmpl = v8::ObjectTemplate::new(scope);
    tmpl.set_internal_field_count(2);

    macro_rules! add_ro {
        ($name:expr, $getter:ident) => {{
            let k = v8_str(scope, $name);
            tmpl.set_accessor(k.into(), $getter);
        }};
    }
    macro_rules! add_rw {
        ($name:expr, $getter:ident, $setter:ident) => {{
            let k = v8_str(scope, $name);
            tmpl.set_accessor_with_setter(k.into(), $getter, $setter);
        }};
    }
    macro_rules! add_method {
        ($name:expr, $cb:ident) => {{
            let k = v8_str(scope, $name);
            let f = v8::FunctionTemplate::new(scope, $cb);
            tmpl.set(k.into(), f.into());
        }};
    }

    // Read-only properties
    add_ro!("chrom", variant_get_chrom);
    add_ro!("start", variant_get_pos);
    add_ro!("stop", variant_get_stop);
    add_ro!("genotypes", variant_get_genotypes);

    // Read-write properties
    add_rw!("qual", variant_get_qual, variant_set_qual);
    add_rw!("pos", variant_get_pos, variant_set_pos);
    add_rw!("id", variant_get_id, variant_set_id);
    add_rw!("REF", variant_get_ref, variant_set_ref);
    add_rw!("ALT", variant_get_alt, variant_set_alt);
    add_rw!("FILTER", variant_get_filter, variant_set_filter);
    add_rw!("filters", variant_get_filters, variant_set_filters);

    // Methods
    add_method!("info", variant_info);
    add_method!("format", variant_format);
    add_method!("sample", variant_sample);
    add_method!("samples", variant_samples);
    add_method!("copy", variant_copy);
    add_method!("toString", variant_to_string);

    let obj = tmpl
        .new_instance(scope)
        .expect("failed to instantiate Variant object");
    set_internal_ptr(scope, obj, variant_tag(), vref as *mut c_void);
    obj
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
