//! JavaScript bindings for `rust_htslib::bcf::header::HeaderView`.

use core::ffi::c_void;
use jsc::{
    kJSPropertyAttributeNone, make_array_from_iter, make_empty_object, make_null, make_string,
    make_undefined, private_of_class, set_property, throw_error, value_to_string,
    value_to_string_map, value_to_string_vec, JSClassDefinition, JSContextRef, JSGlobalContextRef,
    JSObjectRef, JSStaticFunction, JSStaticValue, JSStringRef, JSType, JSValueRef, JsClass,
    LazyClass, ProtectedObject,
};
use rust_htslib::bcf::header::{Header, HeaderView};
use rust_htslib::bcf::HeaderRecord;
use std::collections::HashMap;
use std::ptr;

/// Pointer + mutability flag + cached `samples` JS array stored in the JS `Header` object's private slot.
pub(crate) struct HeaderRef {
    pub(crate) ptr: *mut HeaderView,
    pub(crate) mutable: bool,
    pub(crate) global_ctx: JSGlobalContextRef,
    pub(crate) cached_samples: Option<ProtectedObject>,
}

unsafe fn get_header_ref_mut<'a>(
    ctx: JSContextRef,
    obj: JSObjectRef,
    exception: *mut JSValueRef,
) -> Option<&'a mut HeaderRef> {
    let Some(raw) = private_of_class::<HeaderRef>(ctx, obj, HEADER_CLASS.get()) else {
        throw_error(
            ctx,
            exception,
            "Header method called on an object that is not a Header",
        );
        return None;
    };
    if (*raw).ptr.is_null() {
        throw_error(
            ctx,
            exception,
            "header is only valid during prelude or expression evaluation",
        );
        return None;
    }
    Some(&mut *raw)
}

unsafe fn get_header<'a>(
    ctx: JSContextRef,
    obj: JSObjectRef,
    exception: *mut JSValueRef,
) -> Option<&'a HeaderView> {
    get_header_ref_mut(ctx, obj, exception).map(|href| &*href.ptr)
}

unsafe fn get_header_mut<'a>(
    ctx: JSContextRef,
    obj: JSObjectRef,
    exception: *mut JSValueRef,
) -> Option<&'a mut HeaderView> {
    let href = get_header_ref_mut(ctx, obj, exception)?;
    if !href.mutable {
        throw_error(
            ctx,
            exception,
            "header is read-only during variant evaluation",
        );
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

unsafe fn map_to_js_object(
    ctx: JSContextRef,
    map: &HashMap<String, String>,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let obj = make_empty_object(ctx);
    for (k, v) in map {
        let js_v = make_string(ctx, v);
        if let Err(e) = set_property(ctx, obj, k, js_v) {
            return throw_error(ctx, exception, &e.message);
        }
    }
    obj as JSValueRef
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

unsafe extern "C" fn header_get_samples(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some(href) = get_header_ref_mut(ctx, object, exception) else {
        return make_undefined(ctx);
    };
    if let Some(ref cached) = href.cached_samples {
        return cached.as_raw() as JSValueRef;
    }
    let this = &*href.ptr;
    match make_array_from_iter(
        ctx,
        this.samples()
            .iter()
            .map(|&s| make_string(ctx, &String::from_utf8_lossy(s))),
    ) {
        Ok(arr) => {
            if !href.global_ctx.is_null() {
                href.cached_samples = Some(ProtectedObject::new(href.global_ctx, arr));
            }
            arr as JSValueRef
        }
        Err(e) => throw_error(ctx, exception, &e.message),
    }
}

unsafe extern "C" fn header_set_samples(
    ctx: JSContextRef,
    object: JSObjectRef,
    _property_name: JSStringRef,
    value: JSValueRef,
    exception: *mut JSValueRef,
) -> bool {
    let Some(href) = get_header_ref_mut(ctx, object, exception) else {
        return false;
    };
    if !href.mutable {
        throw_error(
            ctx,
            exception,
            "header is read-only during variant evaluation",
        );
        return false;
    }
    let this = &mut *href.ptr;
    let samples = match value_to_string_vec(ctx, value) {
        Ok(s) => s,
        Err(e) => {
            throw_error(ctx, exception, &e.message);
            return false;
        }
    };
    let sample_bytes: Vec<&[u8]> = samples.iter().map(|s| s.as_bytes()).collect();
    match Header::from_template_subset(this, &sample_bytes) {
        Ok(h) => {
            let header_t = rust_htslib::htslib::bcf_hdr_dup(h.inner_ptr());
            *this = HeaderView::from_ptr(header_t);
            href.cached_samples = None;
            true
        }
        Err(e) => {
            throw_error(ctx, exception, &e.to_string());
            false
        }
    }
}

unsafe extern "C" fn header_info_get(
    ctx: JSContextRef,
    _function: JSObjectRef,
    this_object: JSObjectRef,
    argument_count: usize,
    arguments: *const JSValueRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some(this) = get_header(ctx, this_object, exception) else {
        return make_undefined(ctx);
    };
    if argument_count < 1 {
        return throw_error(ctx, exception, "header.info_get requires a field name");
    }
    let key = match value_to_string(ctx, *arguments) {
        Ok(k) => k,
        Err(e) => return throw_error(ctx, exception, &e.message),
    };
    match find_record(
        &this.header_records(),
        &key,
        rust_htslib::htslib::BCF_HL_INFO,
    ) {
        Some(map) => map_to_js_object(ctx, &map, exception),
        None => make_null(ctx),
    }
}

unsafe extern "C" fn header_format_get(
    ctx: JSContextRef,
    _function: JSObjectRef,
    this_object: JSObjectRef,
    argument_count: usize,
    arguments: *const JSValueRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some(this) = get_header(ctx, this_object, exception) else {
        return make_undefined(ctx);
    };
    if argument_count < 1 {
        return throw_error(ctx, exception, "header.format_get requires a field name");
    }
    let key = match value_to_string(ctx, *arguments) {
        Ok(k) => k,
        Err(e) => return throw_error(ctx, exception, &e.message),
    };
    match find_record(
        &this.header_records(),
        &key,
        rust_htslib::htslib::BCF_HL_FMT,
    ) {
        Some(map) => map_to_js_object(ctx, &map, exception),
        None => make_null(ctx),
    }
}

unsafe extern "C" fn header_add_info(
    ctx: JSContextRef,
    _function: JSObjectRef,
    this_object: JSObjectRef,
    argument_count: usize,
    arguments: *const JSValueRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some(this) = get_header_mut(ctx, this_object, exception) else {
        return make_undefined(ctx);
    };
    if argument_count < 1 {
        return throw_error(
            ctx,
            exception,
            "header.add_info requires an object argument",
        );
    }
    let tbl = match value_to_string_map(ctx, *arguments) {
        Ok(m) => m,
        Err(e) => return throw_error(ctx, exception, &e.message),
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
            return throw_error(ctx, exception, &e);
        }
    };
    let c_str = std::ffi::CString::new(line).expect("CString::new failed");
    let ret = rust_htslib::htslib::bcf_hdr_append(this.as_ptr(), c_str.as_ptr());
    if ret != 0 {
        return throw_error(
            ctx,
            exception,
            &format!("Error adding INFO field for {:?}: {}", tbl, ret),
        );
    }
    let ret = rust_htslib::htslib::bcf_hdr_sync(this.as_ptr());
    if ret != 0 {
        log::warn!(
            "Error syncing header after adding INFO field for {:?}: {}",
            tbl,
            ret
        );
    }
    make_undefined(ctx)
}

unsafe extern "C" fn header_add_filter(
    ctx: JSContextRef,
    _function: JSObjectRef,
    this_object: JSObjectRef,
    argument_count: usize,
    arguments: *const JSValueRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some(this) = get_header_mut(ctx, this_object, exception) else {
        return make_undefined(ctx);
    };
    if argument_count < 1 {
        return throw_error(
            ctx,
            exception,
            "header.add_filter requires an object argument",
        );
    }
    let tbl = match value_to_string_map(ctx, *arguments) {
        Ok(m) => m,
        Err(e) => return throw_error(ctx, exception, &e.message),
    };
    let line = match (
        handle_hash_get(&tbl, "ID", "filter"),
        handle_hash_get(&tbl, "Description", "filter"),
    ) {
        (Ok(id), Ok(desc)) => format!(r#"##FILTER=<ID={},Description="{}">"#, id, desc),
        (Err(e), _) | (_, Err(e)) => return throw_error(ctx, exception, &e),
    };
    let c_str = std::ffi::CString::new(line).expect("CString::new failed");
    let ret = rust_htslib::htslib::bcf_hdr_append(this.as_ptr(), c_str.as_ptr());
    if ret != 0 {
        return throw_error(
            ctx,
            exception,
            &format!("Error adding FILTER field for {:?}: {}", tbl, ret),
        );
    }
    let ret = rust_htslib::htslib::bcf_hdr_sync(this.as_ptr());
    if ret != 0 {
        log::warn!(
            "Error syncing header after adding FILTER field for {:?}: {}",
            tbl,
            ret
        );
    }
    make_undefined(ctx)
}

unsafe extern "C" fn header_add_format(
    ctx: JSContextRef,
    _function: JSObjectRef,
    this_object: JSObjectRef,
    argument_count: usize,
    arguments: *const JSValueRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some(this) = get_header_mut(ctx, this_object, exception) else {
        return make_undefined(ctx);
    };
    if argument_count < 1 {
        return throw_error(
            ctx,
            exception,
            "header.add_format requires an object argument",
        );
    }
    let tbl = match value_to_string_map(ctx, *arguments) {
        Ok(m) => m,
        Err(e) => return throw_error(ctx, exception, &e.message),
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
            return throw_error(ctx, exception, &e);
        }
    };
    let c_str = std::ffi::CString::new(line).expect("CString::new failed");
    let ret = rust_htslib::htslib::bcf_hdr_append(this.as_ptr(), c_str.as_ptr());
    if ret != 0 {
        return throw_error(
            ctx,
            exception,
            &format!("Error adding FORMAT field for {:?}: {}", tbl, ret),
        );
    }
    let _ = rust_htslib::htslib::bcf_hdr_sync(this.as_ptr());
    make_undefined(ctx)
}

unsafe extern "C" fn header_to_string(
    ctx: JSContextRef,
    _function: JSObjectRef,
    this_object: JSObjectRef,
    _argument_count: usize,
    _arguments: *const JSValueRef,
    exception: *mut JSValueRef,
) -> JSValueRef {
    let Some(this) = get_header(ctx, this_object, exception) else {
        return make_undefined(ctx);
    };
    match format_header_to_string(this) {
        Ok(s) => make_string(ctx, &s),
        Err(e) => throw_error(ctx, exception, &e),
    }
}

unsafe extern "C" fn header_convert_to_type(
    ctx: JSContextRef,
    object: JSObjectRef,
    js_type: JSType,
    exception: *mut JSValueRef,
) -> JSValueRef {
    if js_type == JSType::String {
        let Some(this) = get_header(ctx, object, exception) else {
            return make_undefined(ctx);
        };
        return match format_header_to_string(this) {
            Ok(s) => make_string(ctx, &s),
            Err(e) => throw_error(ctx, exception, &e),
        };
    }
    ptr::null()
}

static HEADER_STATIC_VALUES: &[JSStaticValue] = &[
    JSStaticValue {
        name: c"samples".as_ptr(),
        get_property: Some(header_get_samples),
        set_property: Some(header_set_samples),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticValue::EMPTY,
];

static HEADER_STATIC_FUNCTIONS: &[JSStaticFunction] = &[
    JSStaticFunction {
        name: c"info_get".as_ptr(),
        call_as_function: Some(header_info_get),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticFunction {
        name: c"format_get".as_ptr(),
        call_as_function: Some(header_format_get),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticFunction {
        name: c"add_info".as_ptr(),
        call_as_function: Some(header_add_info),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticFunction {
        name: c"add_filter".as_ptr(),
        call_as_function: Some(header_add_filter),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticFunction {
        name: c"add_format".as_ptr(),
        call_as_function: Some(header_add_format),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticFunction {
        name: c"toString".as_ptr(),
        call_as_function: Some(header_to_string),
        attributes: kJSPropertyAttributeNone,
    },
    JSStaticFunction::EMPTY,
];

static HEADER_CLASS: LazyClass = LazyClass::new(|| JSClassDefinition {
    class_name: c"Header".as_ptr(),
    static_values: HEADER_STATIC_VALUES.as_ptr(),
    static_functions: HEADER_STATIC_FUNCTIONS.as_ptr(),
    convert_to_type: Some(header_convert_to_type),
    ..Default::default()
});

pub(crate) fn create_header_class() -> JsClass {
    unsafe { JsClass::retained(HEADER_CLASS.get()) }
}

#[cfg(test)]
mod tests {
    use super::*;
    use jsc::{sys, value_to_string, JsContext};

    fn setup() -> (JsContext, JsClass, HeaderView) {
        let ctx = JsContext::new();
        let class = create_header_class();

        let mut header = Header::new();
        header.push_record(r#"##contig=<ID=chr1,length=10000>"#.as_bytes());
        header.push_sample("Sample1".as_bytes());
        header.push_sample("Sample2".as_bytes());
        unsafe { rust_htslib::htslib::bcf_hdr_sync(header.inner_ptr()) };
        let header_t = unsafe { rust_htslib::htslib::bcf_hdr_dup(header.inner_ptr()) };
        let header_view = unsafe { HeaderView::from_ptr(header_t) };

        (ctx, class, header_view)
    }

    fn eval_with_header(
        ctx: &JsContext,
        class: &JsClass,
        hv: &mut HeaderView,
        code: &str,
    ) -> String {
        let mut href = HeaderRef {
            ptr: hv as *mut HeaderView,
            mutable: true,
            global_ctx: ctx.as_global_raw(),
            cached_samples: None,
        };
        let obj = unsafe { ctx.make_object(class, &mut href as *mut HeaderRef as *mut c_void) };
        unsafe { ctx.set_global("header", obj as JSValueRef).unwrap() };
        let f = ctx.compile_expression(code, None).unwrap();
        let res = f.call0().unwrap();
        let s = unsafe { value_to_string(ctx.as_raw(), res) }.unwrap();
        unsafe { sys::JSObjectSetPrivate(obj, ptr::null_mut()) };
        s
    }

    #[test]
    fn test_js_header_samples() {
        let (ctx, class, mut hv) = setup();
        let res = eval_with_header(
            &ctx,
            &class,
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
        let (ctx, class, mut hv) = setup();
        let res = eval_with_header(
            &ctx,
            &class,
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
        let (ctx, class, mut hv) = setup();
        let res = eval_with_header(
            &ctx,
            &class,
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
        let (ctx, class, mut hv) = setup();
        let res = eval_with_header(
            &ctx,
            &class,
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
        let (ctx, class, mut hv) = setup();
        let res = eval_with_header(
            &ctx,
            &class,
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
