//! JavaScript bindings for `rust_htslib::bcf::header::HeaderView`.

use core::ffi::c_void;
use rust_htslib::bcf::header::{Header, HeaderView};
use rust_htslib::bcf::HeaderRecord;
use std::collections::HashMap;
use std::ptr;

use crate::js::{
    get_internal_ptr, set_internal_ptr, throw_error, v8_str, value_to_string, value_to_string_map,
    value_to_string_vec,
};

static HEADER_TAG: u8 = 0;

#[inline]
fn header_tag() -> *mut c_void {
    &HEADER_TAG as *const u8 as *mut c_void
}

/// Pointer + mutability flag + cached `samples` JS array stored in the JS `Header` object's internal slot.
pub(crate) struct HeaderRef {
    pub(crate) ptr: *mut HeaderView,
    pub(crate) mutable: bool,
    pub(crate) cached_samples: Option<v8::Global<v8::Array>>,
}

unsafe fn get_header_ref_mut<'a>(
    scope: &mut v8::PinScope<'_, '_>,
    obj: v8::Local<'_, v8::Object>,
) -> Option<&'a mut HeaderRef> {
    let Some(raw) = get_internal_ptr::<HeaderRef>(scope, obj, header_tag()) else {
        throw_error(
            scope,
            "Header method called on an object that is not a Header",
        );
        return None;
    };
    if raw.is_null() || (*raw).ptr.is_null() {
        throw_error(
            scope,
            "header is only valid during prelude or expression evaluation",
        );
        return None;
    }
    Some(&mut *raw)
}

unsafe fn get_header<'a>(
    scope: &mut v8::PinScope<'_, '_>,
    obj: v8::Local<'_, v8::Object>,
) -> Option<&'a HeaderView> {
    get_header_ref_mut(scope, obj).map(|href| &*href.ptr)
}

unsafe fn get_header_mut<'a>(
    scope: &mut v8::PinScope<'_, '_>,
    obj: v8::Local<'_, v8::Object>,
) -> Option<&'a mut HeaderView> {
    let href = get_header_ref_mut(scope, obj)?;
    if !href.mutable {
        throw_error(scope, "header is read-only during variant evaluation");
        return None;
    }
    Some(&mut *href.ptr)
}

fn handle_hash_get<'a>(
    tbl: &'a HashMap<String, String>,
    key: &str,
    func: &str,
) -> Result<&'a str, String> {
    match tbl.get(key) {
        Some(x) => Ok(x),
        None => Err(format!(
            "must specify {} in the argument to add_{}. got {:?}",
            key, func, tbl
        )),
    }
}

macro_rules! find_record_match {
    ($record:expr, $key:expr, $record_type:ident) => {
        match $record {
            HeaderRecord::$record_type { key: _, values } => {
                if values.get("ID").map(|s| s.as_str()) != Some($key) {
                    return None;
                }
                Some(HashMap::from_iter(
                    values
                        .into_iter()
                        .map(|(k, v)| (k.to_string(), v.to_string())),
                ))
            }
            _ => None,
        }
    };
}

fn find_record(
    records: &[HeaderRecord],
    key: &str,
    hdr_type: ::libc::c_uint,
) -> Option<HashMap<String, String>> {
    records
        .iter()
        .filter_map(|x| {
            if hdr_type == rust_htslib::htslib::BCF_HL_INFO {
                find_record_match!(x, key, Info)
            } else if hdr_type == rust_htslib::htslib::BCF_HL_FMT {
                find_record_match!(x, key, Format)
            } else {
                None
            }
        })
        .next()
}

fn map_to_js_object<'s>(
    scope: &mut v8::PinScope<'s, '_>,
    map: &HashMap<String, String>,
) -> v8::Local<'s, v8::Object> {
    let obj = v8::Object::new(scope);
    for (k, v) in map {
        let js_k = v8_str(scope, k);
        let js_v = v8_str(scope, v);
        obj.set(scope, js_k.into(), js_v.into());
    }
    obj
}

fn format_header_to_string(hv: &HeaderView) -> Result<String, String> {
    let mut kstr = rust_htslib::htslib::kstring_t {
        l: 0,
        m: 0,
        s: ptr::null_mut(),
    };
    if unsafe { rust_htslib::htslib::bcf_hdr_format(hv.as_ptr(), 0, &mut kstr) } != 0 {
        return Err(std::io::Error::last_os_error().to_string());
    }
    let s = unsafe {
        if kstr.s.is_null() || kstr.l == 0 {
            if !kstr.s.is_null() {
                libc::free(kstr.s as *mut c_void);
            }
            return Ok(String::new());
        }
        let slice = std::slice::from_raw_parts(kstr.s as *const u8, kstr.l as usize);
        let out = String::from_utf8_lossy(slice).into_owned();
        libc::free(kstr.s as *mut c_void);
        out
    };
    Ok(s)
}

fn header_get_samples(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    args: v8::PropertyCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some(href) = (unsafe { get_header_ref_mut(scope, args.holder()) }) else {
        return;
    };
    if let Some(ref cached) = href.cached_samples {
        let local = v8::Local::new(scope, cached);
        rv.set(local.into());
        return;
    }
    let this = unsafe { &*href.ptr };
    let samples = this.samples();
    let arr = v8::Array::new(scope, samples.len() as i32);
    for (i, &s) in samples.iter().enumerate() {
        let js_s = v8_str(scope, &String::from_utf8_lossy(s));
        arr.set_index(scope, i as u32, js_s.into());
    }
    href.cached_samples = Some(v8::Global::new(scope, arr));
    rv.set(arr.into());
}

fn header_set_samples(
    scope: &mut v8::PinScope<'_, '_>,
    _key: v8::Local<'_, v8::Name>,
    value: v8::Local<'_, v8::Value>,
    args: v8::PropertyCallbackArguments,
    _rv: v8::ReturnValue<()>,
) {
    let Some(href) = (unsafe { get_header_ref_mut(scope, args.holder()) }) else {
        return;
    };
    if !href.mutable {
        throw_error(scope, "header is read-only during variant evaluation");
        return;
    }
    let samples = match value_to_string_vec(scope, value) {
        Ok(s) => s,
        Err(e) => {
            throw_error(scope, &e.message);
            return;
        }
    };
    let this = unsafe { &mut *href.ptr };
    let sample_bytes: Vec<&[u8]> = samples.iter().map(|s| s.as_bytes()).collect();
    match Header::from_template_subset(this, &sample_bytes) {
        Ok(h) => {
            let header_t = unsafe { rust_htslib::htslib::bcf_hdr_dup(h.inner_ptr()) };
            *this = unsafe { HeaderView::from_ptr(header_t) };
            href.cached_samples = None;
        }
        Err(e) => {
            throw_error(scope, &e.to_string());
        }
    }
}

fn header_info_get(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some(this) = (unsafe { get_header(scope, args.this()) }) else {
        return;
    };
    if args.length() < 1 {
        throw_error(scope, "header.info_get requires a field name");
        return;
    }
    let key = match value_to_string(scope, args.get(0)) {
        Ok(k) => k,
        Err(e) => {
            throw_error(scope, &e.message);
            return;
        }
    };
    match find_record(
        &this.header_records(),
        &key,
        rust_htslib::htslib::BCF_HL_INFO,
    ) {
        Some(map) => rv.set(map_to_js_object(scope, &map).into()),
        None => rv.set_null(),
    }
}

fn header_format_get(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some(this) = (unsafe { get_header(scope, args.this()) }) else {
        return;
    };
    if args.length() < 1 {
        throw_error(scope, "header.format_get requires a field name");
        return;
    }
    let key = match value_to_string(scope, args.get(0)) {
        Ok(k) => k,
        Err(e) => {
            throw_error(scope, &e.message);
            return;
        }
    };
    match find_record(
        &this.header_records(),
        &key,
        rust_htslib::htslib::BCF_HL_FMT,
    ) {
        Some(map) => rv.set(map_to_js_object(scope, &map).into()),
        None => rv.set_null(),
    }
}

fn header_add_info(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    _rv: v8::ReturnValue,
) {
    let Some(this) = (unsafe { get_header_mut(scope, args.this()) }) else {
        return;
    };
    if args.length() < 1 {
        throw_error(scope, "header.add_info requires an object argument");
        return;
    }
    let tbl = match value_to_string_map(scope, args.get(0)) {
        Ok(m) => m,
        Err(e) => {
            throw_error(scope, &e.message);
            return;
        }
    };
    let line = match (
        handle_hash_get(&tbl, "ID", "info"),
        handle_hash_get(&tbl, "Number", "info"),
        handle_hash_get(&tbl, "Type", "info"),
        handle_hash_get(&tbl, "Description", "info"),
    ) {
        (Ok(id), Ok(num), Ok(typ), Ok(desc)) => {
            format!(
                r#"##INFO=<ID={},Number={},Type={},Description="{}">"#,
                id, num, typ, desc
            )
        }
        (Err(e), _, _, _) | (_, Err(e), _, _) | (_, _, Err(e), _) | (_, _, _, Err(e)) => {
            throw_error(scope, &e);
            return;
        }
    };
    let c_str = std::ffi::CString::new(line).expect("CString::new failed");
    let ret = unsafe { rust_htslib::htslib::bcf_hdr_append(this.as_ptr(), c_str.as_ptr()) };
    if ret != 0 {
        throw_error(
            scope,
            &format!("Error adding INFO field for {:?}: {}", tbl, ret),
        );
        return;
    }
    let ret = unsafe { rust_htslib::htslib::bcf_hdr_sync(this.as_ptr()) };
    if ret != 0 {
        log::warn!(
            "Error syncing header after adding INFO field for {:?}: {}",
            tbl,
            ret
        );
    }
}

fn header_add_filter(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    _rv: v8::ReturnValue,
) {
    let Some(this) = (unsafe { get_header_mut(scope, args.this()) }) else {
        return;
    };
    if args.length() < 1 {
        throw_error(scope, "header.add_filter requires an object argument");
        return;
    }
    let tbl = match value_to_string_map(scope, args.get(0)) {
        Ok(m) => m,
        Err(e) => {
            throw_error(scope, &e.message);
            return;
        }
    };
    let line = match (
        handle_hash_get(&tbl, "ID", "filter"),
        handle_hash_get(&tbl, "Description", "filter"),
    ) {
        (Ok(id), Ok(desc)) => format!(r#"##FILTER=<ID={},Description="{}">"#, id, desc),
        (Err(e), _) | (_, Err(e)) => {
            throw_error(scope, &e);
            return;
        }
    };
    let c_str = std::ffi::CString::new(line).expect("CString::new failed");
    let ret = unsafe { rust_htslib::htslib::bcf_hdr_append(this.as_ptr(), c_str.as_ptr()) };
    if ret != 0 {
        throw_error(
            scope,
            &format!("Error adding FILTER field for {:?}: {}", tbl, ret),
        );
        return;
    }
    let ret = unsafe { rust_htslib::htslib::bcf_hdr_sync(this.as_ptr()) };
    if ret != 0 {
        log::warn!(
            "Error syncing header after adding FILTER field for {:?}: {}",
            tbl,
            ret
        );
    }
}

fn header_add_format(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    _rv: v8::ReturnValue,
) {
    let Some(this) = (unsafe { get_header_mut(scope, args.this()) }) else {
        return;
    };
    if args.length() < 1 {
        throw_error(scope, "header.add_format requires an object argument");
        return;
    }
    let tbl = match value_to_string_map(scope, args.get(0)) {
        Ok(m) => m,
        Err(e) => {
            throw_error(scope, &e.message);
            return;
        }
    };
    let line = match (
        handle_hash_get(&tbl, "ID", "format"),
        handle_hash_get(&tbl, "Number", "format"),
        handle_hash_get(&tbl, "Type", "format"),
        handle_hash_get(&tbl, "Description", "format"),
    ) {
        (Ok(id), Ok(num), Ok(typ), Ok(desc)) => {
            format!(
                r#"##FORMAT=<ID={},Number={},Type={},Description="{}">"#,
                id, num, typ, desc
            )
        }
        (Err(e), _, _, _) | (_, Err(e), _, _) | (_, _, Err(e), _) | (_, _, _, Err(e)) => {
            throw_error(scope, &e);
            return;
        }
    };
    let c_str = std::ffi::CString::new(line).expect("CString::new failed");
    let ret = unsafe { rust_htslib::htslib::bcf_hdr_append(this.as_ptr(), c_str.as_ptr()) };
    if ret != 0 {
        throw_error(
            scope,
            &format!("Error adding FORMAT field for {:?}: {}", tbl, ret),
        );
        return;
    }
    let _ = unsafe { rust_htslib::htslib::bcf_hdr_sync(this.as_ptr()) };
}

fn header_to_string(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some(this) = (unsafe { get_header(scope, args.this()) }) else {
        return;
    };
    match format_header_to_string(this) {
        Ok(s) => rv.set(v8_str(scope, &s).into()),
        Err(e) => throw_error(scope, &e),
    }
}

pub(crate) fn create_header_object<'s>(
    scope: &mut v8::PinScope<'s, '_>,
    href: *mut HeaderRef,
) -> v8::Local<'s, v8::Object> {
    let tmpl = v8::ObjectTemplate::new(scope);
    tmpl.set_internal_field_count(2);

    let k_samples = v8_str(scope, "samples");
    tmpl.set_accessor_with_setter(k_samples.into(), header_get_samples, header_set_samples);

    macro_rules! add_method {
        ($name:expr, $cb:ident) => {{
            let k = v8_str(scope, $name);
            let f = v8::FunctionTemplate::new(scope, $cb);
            tmpl.set(k.into(), f.into());
        }};
    }
    add_method!("info_get", header_info_get);
    add_method!("format_get", header_format_get);
    add_method!("add_info", header_add_info);
    add_method!("add_filter", header_add_filter);
    add_method!("add_format", header_add_format);
    add_method!("toString", header_to_string);

    let obj = tmpl
        .new_instance(scope)
        .expect("failed to instantiate Header object");
    set_internal_ptr(scope, obj, header_tag(), href as *mut c_void);
    obj
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::js::{
        call0, clear_internal_ptr, compile_expression, ensure_v8_initialized, value_to_string,
    };

    fn make_header() -> HeaderView {
        let mut header = Header::new();
        header.push_record(r#"##contig=<ID=chr1,length=10000>"#.as_bytes());
        header.push_sample("Sample1".as_bytes());
        header.push_sample("Sample2".as_bytes());
        unsafe { rust_htslib::htslib::bcf_hdr_sync(header.inner_ptr()) };
        let header_t = unsafe { rust_htslib::htslib::bcf_hdr_dup(header.inner_ptr()) };
        unsafe { HeaderView::from_ptr(header_t) }
    }

    fn eval_with_header(hv: &mut HeaderView, code: &str) -> String {
        ensure_v8_initialized();
        let isolate = &mut v8::Isolate::new(Default::default());
        let scope = std::pin::pin!(v8::HandleScope::new(isolate));
        let mut scope = scope.init();
        let context = v8::Context::new(&scope, Default::default());
        let scope = &mut v8::ContextScope::new(&mut scope, context);

        let mut href = HeaderRef {
            ptr: hv as *mut HeaderView,
            mutable: true,
            cached_samples: None,
        };
        let obj = create_header_object(scope, &mut href as *mut HeaderRef);
        let global = context.global(scope);
        let k = v8_str(scope, "header");
        global.set(scope, k.into(), obj.into());

        let f = compile_expression(scope, code, None).unwrap();
        let res = call0(scope, &f).unwrap();
        let s = value_to_string(scope, res).unwrap();
        clear_internal_ptr(scope, obj);
        href.cached_samples = None;
        s
    }

    #[test]
    fn test_js_header_samples() {
        let mut hv = make_header();
        let res = eval_with_header(
            &mut hv,
            r#"
            header.samples = ["Sample1"];
            return header.samples.join(",");
            "#,
        );
        assert_eq!(res, "Sample1");
    }

    #[test]
    fn test_add_info() {
        let mut hv = make_header();
        let res = eval_with_header(
            &mut hv,
            r#"
            header.add_info({ID: "TEST", Number: "1", Type: "Integer", Description: "Test field"});
            return String(header);
            "#,
        );
        let expected = "##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n##contig=<ID=chr1,length=10000>\n##INFO=<ID=TEST,Number=1,Type=Integer,Description=\"Test field\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample1\tSample2\n";
        assert_eq!(res, expected);
    }

    #[test]
    fn test_add_filter() {
        let mut hv = make_header();
        let res = eval_with_header(
            &mut hv,
            r#"
            header.add_filter({ID: "LowQual", Description: "Qual less than 50"});
            return header.toString();
            "#,
        );
        assert!(res.contains("##FILTER=<ID=LowQual"));
    }

    #[test]
    fn test_add_format() {
        let mut hv = make_header();
        let res = eval_with_header(
            &mut hv,
            r#"
            header.add_format({ID: "TEST", Number: "1", Type: "Integer", Description: "Test field"});
            return String(header);
            "#,
        );
        let expected = "##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n##contig=<ID=chr1,length=10000>\n##FORMAT=<ID=TEST,Number=1,Type=Integer,Description=\"Test field\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample1\tSample2\n";
        assert_eq!(res, expected);
    }

    #[test]
    fn test_info_get() {
        let mut hv = make_header();
        let res = eval_with_header(
            &mut hv,
            r#"
            header.add_info({ID: "TEST", Number: "1", Type: "Integer", Description: "Test field"});
            const info = header.info_get("TEST");
            if (info.ID !== "TEST") throw new Error("bad ID");
            if (info.Number !== "1") throw new Error("bad Number");
            if (info.Type !== "Integer") throw new Error("bad Type");
            if (info.Description !== '"Test field"') throw new Error("bad Description: " + info.Description);
            const missing = header.info_get("NONEXISTENT");
            if (missing !== null) throw new Error("expected null");
            return "ok";
            "#,
        );
        assert_eq!(res, "ok");
    }
}
