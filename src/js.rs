//! V8 runtime initialization, error handling, value conversion, and zero-copy TypedArray helpers.

use core::ffi::c_void;
use std::collections::HashMap;
use std::fmt;
use std::marker::PhantomData;
use std::ptr;
use std::sync::Once;

static V8_INIT: Once = Once::new();

/// Initialize the V8 platform and engine once per process.
pub(crate) fn ensure_v8_initialized() {
    V8_INIT.call_once(|| {
        let platform = v8::new_default_platform(0, false).make_shared();
        v8::V8::initialize_platform(platform);
        v8::V8::initialize();
    });
}

/// An error raised by V8 or a host callback.
#[derive(Debug, Clone)]
pub struct JsError {
    pub message: String,
}

impl JsError {
    pub fn new(msg: impl Into<String>) -> Self {
        Self {
            message: msg.into(),
        }
    }
}

impl fmt::Display for JsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for JsError {}

pub type JsResult<T> = Result<T, JsError>;

// ---------------------------------------------------------------------------
// Strings & exceptions
// ---------------------------------------------------------------------------

#[inline]
pub(crate) fn v8_str<'s>(scope: &mut v8::PinScope<'s, '_>, s: &str) -> v8::Local<'s, v8::String> {
    v8::String::new(scope, s).expect("v8::String::new failed")
}

#[inline]
pub(crate) fn throw_error<'s>(scope: &mut v8::PinScope<'s, '_>, msg: &str) {
    let s = v8_str(scope, msg);
    let err = v8::Exception::error(scope, s);
    scope.throw_exception(err);
}

pub(crate) fn format_try_catch(tc: &mut v8::PinScope<'_, '_>, exc: Option<v8::Local<'_, v8::Value>>, msg: Option<v8::Local<'_, v8::Message>>) -> JsError {
    if let Some(exc) = exc {
        let base = exc.to_rust_string_lossy(tc);
        if let Some(m) = msg {
            let line = m.get_line_number(tc);
            let res = m
                .get_script_resource_name(tc)
                .map(|v| v.to_rust_string_lossy(tc))
                .filter(|s| !s.is_empty());
            return match (res, line) {
                (Some(r), Some(l)) => JsError::new(format!("{base} (at {r}:{l})")),
                (None, Some(l)) => JsError::new(format!("{base} (line {l})")),
                _ => JsError::new(base),
            };
        }
        return JsError::new(base);
    }
    if let Some(m) = msg {
        return JsError::new(m.get(tc).to_rust_string_lossy(tc));
    }
    JsError::new("unknown JavaScript exception")
}

// ---------------------------------------------------------------------------
// Type-tagged internal fields
// ---------------------------------------------------------------------------

#[inline]
pub(crate) fn set_internal_ptr<'s>(
    scope: &mut v8::PinScope<'s, '_>,
    obj: v8::Local<'s, v8::Object>,
    tag: *mut c_void,
    ptr: *mut c_void,
) {
    let tag_ext = v8::External::new(scope, tag);
    let ptr_ext = v8::External::new(scope, ptr);
    obj.set_internal_field(0, tag_ext.into());
    obj.set_internal_field(1, ptr_ext.into());
}

#[inline]
pub(crate) fn clear_internal_ptr<'s>(
    scope: &mut v8::PinScope<'s, '_>,
    obj: v8::Local<'s, v8::Object>,
) {
    let null_ext = v8::External::new(scope, ptr::null_mut());
    obj.set_internal_field(1, null_ext.into());
}

#[inline]
pub(crate) fn get_internal_ptr<T>(
    scope: &mut v8::PinScope<'_, '_>,
    obj: v8::Local<'_, v8::Object>,
    expected_tag: *mut c_void,
) -> Option<*mut T> {
    if obj.internal_field_count() < 2 {
        return None;
    }
    let tag_data = obj.get_internal_field(scope, 0)?;
    let tag_ext = v8::Local::<v8::External>::try_from(tag_data).ok()?;
    if tag_ext.value() != expected_tag {
        return None;
    }
    let ptr_data = obj.get_internal_field(scope, 1)?;
    let ptr_ext = v8::Local::<v8::External>::try_from(ptr_data).ok()?;
    Some(ptr_ext.value() as *mut T)
}

// ---------------------------------------------------------------------------
// Value conversions
// ---------------------------------------------------------------------------

#[inline]
pub(crate) fn value_to_bool(scope: &v8::PinScope<'_, '_>, val: v8::Local<'_, v8::Value>) -> bool {
    val.boolean_value(scope)
}

pub(crate) fn value_to_number(
    scope: &mut v8::PinScope<'_, '_>,
    val: v8::Local<'_, v8::Value>,
) -> JsResult<f64> {
    let tc = std::pin::pin!(v8::TryCatch::new(scope));
    let mut tc = tc.init();
    match val.number_value(&tc) {
        Some(n) => Ok(n),
        None => {
            let exc = tc.exception();
            let msg = tc.message();
            Err(format_try_catch(&mut tc, exc, msg))
        }
    }
}

pub(crate) fn value_to_string(
    scope: &mut v8::PinScope<'_, '_>,
    val: v8::Local<'_, v8::Value>,
) -> JsResult<String> {
    let tc = std::pin::pin!(v8::TryCatch::new(scope));
    let mut tc = tc.init();
    match val.to_string(&tc) {
        Some(s) => Ok(s.to_rust_string_lossy(&tc)),
        None => {
            let exc = tc.exception();
            let msg = tc.message();
            Err(format_try_catch(&mut tc, exc, msg))
        }
    }
}

pub(crate) fn value_to_string_into(
    scope: &mut v8::PinScope<'_, '_>,
    val: v8::Local<'_, v8::Value>,
    buf: &mut String,
) -> JsResult<()> {
    buf.clear();
    let tc = std::pin::pin!(v8::TryCatch::new(scope));
    let mut tc = tc.init();
    match val.to_string(&tc) {
        Some(s) => {
            buf.push_str(&s.to_rust_string_lossy(&tc));
            Ok(())
        }
        None => {
            let exc = tc.exception();
            let msg = tc.message();
            Err(format_try_catch(&mut tc, exc, msg))
        }
    }
}

pub(crate) fn value_to_string_vec(
    scope: &mut v8::PinScope<'_, '_>,
    val: v8::Local<'_, v8::Value>,
) -> JsResult<Vec<String>> {
    let tc = std::pin::pin!(v8::TryCatch::new(scope));
    let mut tc = tc.init();
    let Ok(arr) = v8::Local::<v8::Array>::try_from(val) else {
        return Err(JsError::new("expected an array"));
    };
    let len = arr.length();
    let mut out = Vec::with_capacity(len as usize);
    for i in 0..len {
        let Some(elem) = arr.get_index(&tc, i) else {
            let exc = tc.exception();
            let msg = tc.message();
            return Err(format_try_catch(&mut tc, exc, msg));
        };
        let Some(s) = elem.to_string(&tc) else {
            let exc = tc.exception();
            let msg = tc.message();
            return Err(format_try_catch(&mut tc, exc, msg));
        };
        out.push(s.to_rust_string_lossy(&tc));
    }
    Ok(out)
}

pub(crate) fn value_to_string_map(
    scope: &mut v8::PinScope<'_, '_>,
    val: v8::Local<'_, v8::Value>,
) -> JsResult<HashMap<String, String>> {
    let tc = std::pin::pin!(v8::TryCatch::new(scope));
    let mut tc = tc.init();
    let Ok(obj) = v8::Local::<v8::Object>::try_from(val) else {
        return Err(JsError::new("expected an object"));
    };
    let Some(keys) = obj.get_own_property_names(&tc, Default::default()) else {
        let exc = tc.exception();
        let msg = tc.message();
        return Err(format_try_catch(&mut tc, exc, msg));
    };
    let len = keys.length();
    let mut out = HashMap::with_capacity(len as usize);
    for i in 0..len {
        let Some(k) = keys.get_index(&tc, i) else {
            let exc = tc.exception();
            let msg = tc.message();
            return Err(format_try_catch(&mut tc, exc, msg));
        };
        let Some(v) = obj.get(&tc, k) else {
            let exc = tc.exception();
            let msg = tc.message();
            return Err(format_try_catch(&mut tc, exc, msg));
        };
        let Some(ks) = k.to_string(&tc) else {
            let exc = tc.exception();
            let msg = tc.message();
            return Err(format_try_catch(&mut tc, exc, msg));
        };
        let Some(vs) = v.to_string(&tc) else {
            let exc = tc.exception();
            let msg = tc.message();
            return Err(format_try_catch(&mut tc, exc, msg));
        };
        out.insert(ks.to_rust_string_lossy(&tc), vs.to_rust_string_lossy(&tc));
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// Script evaluation & expression compilation
// ---------------------------------------------------------------------------

fn make_origin<'s>(scope: &mut v8::PinScope<'s, '_>, name: &str) -> v8::ScriptOrigin<'s> {
    let resource_name = v8_str(scope, name);
    v8::ScriptOrigin::new(
        scope,
        resource_name.into(),
        0,
        0,
        false,
        0,
        None,
        false,
        false,
        false,
        None,
    )
}

pub(crate) fn eval_script<'s>(
    scope: &mut v8::PinScope<'s, '_>,
    code: &str,
    name: Option<&str>,
) -> JsResult<v8::Local<'s, v8::Value>> {
    let tc = std::pin::pin!(v8::TryCatch::new(scope));
    let mut tc = tc.init();
    let src = v8_str(&mut tc, code);
    let origin = name.map(|n| make_origin(&mut tc, n));
    let Some(script) = v8::Script::compile(&tc, src, origin.as_ref()) else {
        let exc = tc.exception();
        let msg = tc.message();
        return Err(format_try_catch(&mut tc, exc, msg));
    };
    match script.run(&tc) {
        Some(v) => Ok(v),
        None => {
            let exc = tc.exception();
            let msg = tc.message();
            Err(format_try_catch(&mut tc, exc, msg))
        }
    }
}

/// Compile a JavaScript expression into a reusable `v8::Global<v8::Function>`.
///
/// Tries implicit-return expression form first (`(function() { return (<expr>); })`),
/// falling back to a full function body (`(function() { <expr> })`) on syntax error.
pub(crate) fn compile_expression(
    scope: &mut v8::PinScope<'_, '_>,
    expr: &str,
    name: Option<&str>,
) -> JsResult<v8::Global<v8::Function>> {
    let trimmed = expr.trim();
    let candidate = trimmed.strip_suffix(';').unwrap_or(trimmed);
    let expr_src = format!("(function() {{ return (\n{candidate}\n); }})");

    let fn_val = {
        let tc = std::pin::pin!(v8::TryCatch::new(scope));
        let mut tc = tc.init();
        let src = v8_str(&mut tc, &expr_src);
        let origin = name.map(|n| make_origin(&mut tc, n));
        match v8::Script::compile(&tc, src, origin.as_ref()) {
            Some(script) => match script.run(&tc) {
                Some(v) => Ok(v),
                None => {
                    let exc = tc.exception();
                    let msg = tc.message();
                    Err(format_try_catch(&mut tc, exc, msg))
                }
            },
            None => {
                // Fall back to function body form.
                tc.reset();
                let body_src = format!("(function() {{\n{expr}\n}})");
                let bsrc = v8_str(&mut tc, &body_src);
                let borigin = name.map(|n| make_origin(&mut tc, n));
                let Some(script) = v8::Script::compile(&tc, bsrc, borigin.as_ref()) else {
                    let exc = tc.exception();
                    let msg = tc.message();
                    return Err(format_try_catch(&mut tc, exc, msg));
                };
                match script.run(&tc) {
                    Some(v) => Ok(v),
                    None => {
                        let exc = tc.exception();
                        let msg = tc.message();
                        Err(format_try_catch(&mut tc, exc, msg))
                    }
                }
            }
        }
    }?;

    let func = v8::Local::<v8::Function>::try_from(fn_val)
        .map_err(|_| JsError::new("compiled expression did not produce a function"))?;
    Ok(v8::Global::new(scope, func))
}

#[inline]
pub(crate) fn call0<'s>(
    scope: &mut v8::PinScope<'s, '_>,
    func: &v8::Global<v8::Function>,
) -> JsResult<v8::Local<'s, v8::Value>> {
    let tc = std::pin::pin!(v8::TryCatch::new(scope));
    let mut tc = tc.init();
    let local_fn = v8::Local::new(&tc, func);
    let recv = v8::undefined(&tc).into();
    match local_fn.call(&tc, recv, &[]) {
        Some(v) => Ok(v),
        None => {
            let exc = tc.exception();
            let msg = tc.message();
            Err(format_try_catch(&mut tc, exc, msg))
        }
    }
}

// ---------------------------------------------------------------------------
// Zero-copy SharedTypedArray<T>
// ---------------------------------------------------------------------------

pub(crate) trait TypedArrayElement: Copy + Default + 'static {
    fn new_typed_array<'s>(
        scope: &mut v8::PinScope<'s, '_>,
        ab: v8::Local<'s, v8::ArrayBuffer>,
        byte_offset: usize,
        length: usize,
    ) -> v8::Local<'s, v8::TypedArray>;
}

impl TypedArrayElement for i32 {
    #[inline]
    fn new_typed_array<'s>(
        scope: &mut v8::PinScope<'s, '_>,
        ab: v8::Local<'s, v8::ArrayBuffer>,
        byte_offset: usize,
        length: usize,
    ) -> v8::Local<'s, v8::TypedArray> {
        v8::Int32Array::new(scope, ab, byte_offset, length)
            .expect("v8::Int32Array::new failed")
            .into()
    }
}

impl TypedArrayElement for f32 {
    #[inline]
    fn new_typed_array<'s>(
        scope: &mut v8::PinScope<'s, '_>,
        ab: v8::Local<'s, v8::ArrayBuffer>,
        byte_offset: usize,
        length: usize,
    ) -> v8::Local<'s, v8::TypedArray> {
        v8::Float32Array::new(scope, ab, byte_offset, length)
            .expect("v8::Float32Array::new failed")
            .into()
    }
}

/// A growable buffer shared zero-copy between Rust and V8 via a `v8::BackingStore`.
pub(crate) struct SharedTypedArray<T: TypedArrayElement> {
    store: v8::SharedRef<v8::BackingStore>,
    array_buffer: v8::Global<v8::ArrayBuffer>,
    typed_array: v8::Global<v8::TypedArray>,
    len: usize,
    ptr: *mut T,
    _marker: PhantomData<T>,
}

impl<T: TypedArrayElement> SharedTypedArray<T> {
    pub(crate) fn new(scope: &mut v8::PinScope<'_, '_>, len: usize) -> Self {
        let cap = len.max(1);
        let byte_len = cap * std::mem::size_of::<T>();
        let store = v8::ArrayBuffer::new_backing_store(scope, byte_len).make_shared();
        let ptr = store
            .data()
            .map(|p| p.as_ptr() as *mut T)
            .unwrap_or(ptr::null_mut());
        let ab = v8::ArrayBuffer::with_backing_store(scope, &store);
        let ta = T::new_typed_array(scope, ab, 0, cap);
        let array_buffer = v8::Global::new(scope, ab);
        let typed_array = v8::Global::new(scope, ta);
        Self {
            store,
            array_buffer,
            typed_array,
            len: cap,
            ptr,
            _marker: PhantomData,
        }
    }

    /// Ensure capacity is at least `min_len` elements. Returns `true` if reallocated.
    pub(crate) fn ensure_capacity(
        &mut self,
        scope: &mut v8::PinScope<'_, '_>,
        min_len: usize,
    ) -> bool {
        if min_len <= self.len {
            return false;
        }
        let new_len = min_len.max(self.len.saturating_mul(2));
        *self = Self::new(scope, new_len);
        true
    }

    #[inline]
    pub(crate) fn capacity(&self) -> usize {
        self.len
    }

    #[inline]
    pub(crate) fn as_mut_ptr(&mut self) -> *mut T {
        self.ptr
    }

    #[inline]
    pub(crate) fn as_slice(&self) -> &[T] {
        unsafe { std::slice::from_raw_parts(self.ptr, self.len) }
    }

    #[inline]
    pub(crate) fn as_mut_slice(&mut self) -> &mut [T] {
        let _ = &self.store;
        unsafe { std::slice::from_raw_parts_mut(self.ptr, self.len) }
    }

    #[inline]
    pub(crate) fn typed_array_local<'s>(
        &self,
        scope: &mut v8::PinScope<'s, '_>,
    ) -> v8::Local<'s, v8::TypedArray> {
        v8::Local::new(scope, &self.typed_array)
    }

    /// Create a zero-copy `TypedArray` view over `offset..offset + count` of the same `ArrayBuffer`.
    #[inline]
    pub(crate) fn view<'s>(
        &self,
        scope: &mut v8::PinScope<'s, '_>,
        offset: usize,
        count: usize,
    ) -> v8::Local<'s, v8::TypedArray> {
        debug_assert!(offset + count <= self.len);
        let ab = v8::Local::new(scope, &self.array_buffer);
        T::new_typed_array(scope, ab, offset * std::mem::size_of::<T>(), count)
    }
}

/// Create a standalone V8 `TypedArray` owning a copy of `data`.
pub(crate) fn make_typed_array_from_slice<'s, T: TypedArrayElement>(
    scope: &mut v8::PinScope<'s, '_>,
    data: &[T],
) -> v8::Local<'s, v8::TypedArray> {
    let byte_len = std::mem::size_of_val(data);
    let store = v8::ArrayBuffer::new_backing_store(scope, byte_len).make_shared();
    if byte_len > 0 {
        if let Some(dst) = store.data() {
            unsafe {
                ptr::copy_nonoverlapping(
                    data.as_ptr() as *const u8,
                    dst.as_ptr() as *mut u8,
                    byte_len,
                );
            }
        }
    }
    let ab = v8::ArrayBuffer::with_backing_store(scope, &store);
    T::new_typed_array(scope, ab, 0, data.len())
}
