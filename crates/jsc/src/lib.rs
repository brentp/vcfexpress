//! Thin, zero-dependency Rust bindings to the JavaScriptCore C API.

pub mod sys;

use core::ffi::{c_char, c_void};
use std::ffi::CString;
use std::fmt;
use std::ptr;

pub use sys::{
    kJSClassAttributeNoAutomaticPrototype, kJSClassAttributeNone, kJSPropertyAttributeDontDelete,
    kJSPropertyAttributeDontEnum, kJSPropertyAttributeNone, kJSPropertyAttributeReadOnly,
    JSClassDefinition, JSClassRef, JSContextRef, JSGlobalContextRef, JSObjectRef,
    JSPropertyAttributes, JSStaticFunction, JSStaticValue, JSStringRef, JSType, JSValueRef,
};

/// An error raised by JavaScriptCore or a host callback.
#[derive(Debug, Clone)]
pub struct JsError {
    pub message: String,
}

impl JsError {
    pub fn new(message: impl Into<String>) -> Self {
        Self {
            message: message.into(),
        }
    }
}

impl fmt::Display for JsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.message)
    }
}

impl std::error::Error for JsError {}

pub type JsResult<T> = Result<T, JsError>;

/// An owned, reference-counted `JSStringRef`.
pub struct JsString {
    raw: JSStringRef,
}

impl JsString {
    pub fn new(s: &str) -> Self {
        let bytes = s.as_bytes();
        // Fast path: stack-allocated NUL-terminated buffer for short strings without interior NULs.
        if bytes.len() < 256 && !bytes.contains(&0) {
            let mut buf = [0u8; 256];
            buf[..bytes.len()].copy_from_slice(bytes);
            buf[bytes.len()] = 0;
            let raw = unsafe { sys::JSStringCreateWithUTF8CString(buf.as_ptr() as *const c_char) };
            return Self { raw };
        }
        // Fallback for long strings or strings containing interior NULs.
        let cstr = match CString::new(s) {
            Ok(c) => c,
            Err(_) => {
                let sanitized: String = s.chars().filter(|&c| c != '\0').collect();
                CString::new(sanitized).unwrap()
            }
        };
        let raw = unsafe { sys::JSStringCreateWithUTF8CString(cstr.as_ptr()) };
        Self { raw }
    }

    /// Wrap a `JSStringRef` that we already own (e.g. from `JSValueToStringCopy`).
    ///
    /// # Safety
    /// `raw` must be a valid, owned `JSStringRef` that should be released on drop.
    pub unsafe fn from_owned(raw: JSStringRef) -> Self {
        Self { raw }
    }

    pub fn as_raw(&self) -> JSStringRef {
        self.raw
    }

    pub fn to_rust_string(&self) -> String {
        unsafe { js_string_to_rust(self.raw) }
    }
}

impl Drop for JsString {
    fn drop(&mut self) {
        if !self.raw.is_null() {
            unsafe { sys::JSStringRelease(self.raw) };
        }
    }
}

/// Borrow a `JSStringRef` as a UTF-8 `&str` using a stack buffer for short strings (<= 255 bytes).
///
/// # Safety
/// `s` must be a valid `JSStringRef` (or null).
pub unsafe fn with_js_string_utf8<R>(s: JSStringRef, f: impl FnOnce(&str) -> R) -> R {
    if s.is_null() {
        return f("");
    }
    let max_size = sys::JSStringGetMaximumUTF8CStringSize(s);
    if max_size == 0 {
        return f("");
    }
    if max_size <= 256 {
        let mut buf = [0u8; 256];
        let written = sys::JSStringGetUTF8CString(s, buf.as_mut_ptr() as *mut c_char, max_size);
        if written <= 1 {
            return f("");
        }
        let slice = &buf[..written - 1];
        return match std::str::from_utf8(slice) {
            Ok(st) => f(st),
            Err(_) => f(&String::from_utf8_lossy(slice)),
        };
    }
    let mut buf = vec![0u8; max_size];
    let written = sys::JSStringGetUTF8CString(s, buf.as_mut_ptr() as *mut c_char, max_size);
    if written <= 1 {
        return f("");
    }
    buf.truncate(written - 1);
    match std::str::from_utf8(&buf) {
        Ok(st) => f(st),
        Err(_) => f(&String::from_utf8_lossy(&buf)),
    }
}

/// Convert a borrowed `JSStringRef` to a Rust `String` without releasing it.
///
/// # Safety
/// `s` must be a valid `JSStringRef` (or null, in which case an empty string is returned).
pub unsafe fn js_string_to_rust(s: JSStringRef) -> String {
    if s.is_null() {
        return String::new();
    }
    let max_size = sys::JSStringGetMaximumUTF8CStringSize(s);
    if max_size == 0 {
        return String::new();
    }
    if max_size <= 512 {
        let mut buf = [0u8; 512];
        let written = sys::JSStringGetUTF8CString(s, buf.as_mut_ptr() as *mut c_char, max_size);
        if written <= 1 {
            return String::new();
        }
        let slice = &buf[..written - 1];
        return match std::str::from_utf8(slice) {
            Ok(st) => st.to_owned(),
            Err(_) => String::from_utf8_lossy(slice).into_owned(),
        };
    }
    let mut buf = vec![0u8; max_size];
    let written = sys::JSStringGetUTF8CString(s, buf.as_mut_ptr() as *mut c_char, max_size);
    if written <= 1 {
        return String::new();
    }
    buf.truncate(written - 1);
    match String::from_utf8(buf) {
        Ok(st) => st,
        Err(e) => String::from_utf8_lossy(e.as_bytes()).into_owned(),
    }
}

/// Convert a `JSValueRef` to a temporary UTF-8 `&str` using a stack buffer when small.
///
/// # Safety
/// `ctx` and `val` must be valid.
pub unsafe fn with_value_utf8<R>(
    ctx: JSContextRef,
    val: JSValueRef,
    f: impl FnOnce(&str) -> R,
) -> JsResult<R> {
    let mut exc: JSValueRef = ptr::null();
    let s = sys::JSValueToStringCopy(ctx, val, &mut exc);
    if !exc.is_null() || s.is_null() {
        return Err(JsError::new(format_exception(ctx, exc)));
    }
    let owned = JsString::from_owned(s);
    Ok(with_js_string_utf8(owned.as_raw(), f))
}

/// An owned `JSClassRef`.
pub struct JsClass {
    raw: JSClassRef,
}

impl JsClass {
    pub fn create(def: &JSClassDefinition) -> Self {
        let raw = unsafe { sys::JSClassCreate(def) };
        assert!(!raw.is_null(), "JSClassCreate returned null");
        Self { raw }
    }

    /// Take a new reference to an existing class (e.g. one held by a [`LazyClass`]).
    ///
    /// # Safety
    /// `raw` must be a valid `JSClassRef`.
    pub unsafe fn retained(raw: JSClassRef) -> Self {
        Self {
            raw: sys::JSClassRetain(raw),
        }
    }

    pub fn as_raw(&self) -> JSClassRef {
        self.raw
    }
}

impl Drop for JsClass {
    fn drop(&mut self) {
        if !self.raw.is_null() {
            unsafe { sys::JSClassRelease(self.raw) };
        }
    }
}

/// A `JSClassRef` created on first use and kept for the life of the process.
///
/// Class refs are context-independent, so a single static instance can be shared by every
/// context. Having a stable, globally reachable ref lets native callbacks verify their
/// receiver with [`private_of_class`].
pub struct LazyClass {
    cell: std::sync::OnceLock<ClassPtr>,
    def: fn() -> JSClassDefinition,
}

struct ClassPtr(JSClassRef);
// SAFETY: JSClassRef is an immutable, internally reference-counted, thread-safe handle.
unsafe impl Send for ClassPtr {}
unsafe impl Sync for ClassPtr {}

impl LazyClass {
    pub const fn new(def: fn() -> JSClassDefinition) -> Self {
        Self {
            cell: std::sync::OnceLock::new(),
            def,
        }
    }

    pub fn get(&self) -> JSClassRef {
        self.cell
            .get_or_init(|| {
                let def = (self.def)();
                let raw = unsafe { sys::JSClassCreate(&def) };
                assert!(!raw.is_null(), "JSClassCreate returned null");
                ClassPtr(raw)
            })
            .0
    }
}

/// Return the private pointer of `obj` only if it is an instance of `class` and the pointer is
/// non-null.
///
/// Static functions in JSC are called with whatever `this` the script supplies (e.g. via
/// `.call()` or a detached method reference), so a callback must not assume `this` is of its
/// own class before casting the private pointer.
///
/// # Safety
/// `ctx` must be valid; `obj` must be a valid object or null.
pub unsafe fn private_of_class<T>(
    ctx: JSContextRef,
    obj: JSObjectRef,
    class: JSClassRef,
) -> Option<*mut T> {
    if obj.is_null() || !sys::JSValueIsObjectOfClass(ctx, obj as JSValueRef, class) {
        return None;
    }
    let p = sys::JSObjectGetPrivate(obj) as *mut T;
    (!p.is_null()).then_some(p)
}

/// Whether `word` appears in `s` as a whole identifier (not as part of a longer one).
fn contains_word(s: &str, word: &str) -> bool {
    let is_ident = |c: char| c.is_alphanumeric() || c == '_' || c == '$';
    s.match_indices(word).any(|(i, _)| {
        let before = s[..i].chars().next_back();
        let after = s[i + word.len()..].chars().next();
        !before.is_some_and(is_ident) && !after.is_some_and(is_ident)
    })
}

/// An owned `JSGlobalContextRef`.
pub struct JsContext {
    raw: JSGlobalContextRef,
}

impl JsContext {
    pub fn new() -> Self {
        let raw = unsafe { sys::JSGlobalContextCreate(ptr::null_mut()) };
        assert!(!raw.is_null(), "JSGlobalContextCreate returned null");
        Self { raw }
    }

    pub fn as_raw(&self) -> JSContextRef {
        self.raw as JSContextRef
    }

    pub fn as_global_raw(&self) -> JSGlobalContextRef {
        self.raw
    }

    pub fn global_object(&self) -> JSObjectRef {
        unsafe { sys::JSContextGetGlobalObject(self.as_raw()) }
    }

    /// Evaluate a JavaScript script in the global scope.
    pub fn eval(&self, script: &str, source_url: Option<&str>) -> JsResult<JSValueRef> {
        let js_script = JsString::new(script);
        let js_url = source_url.map(JsString::new);
        let url_ptr = js_url.as_ref().map_or(ptr::null_mut(), |u| u.as_raw());
        let mut exc: JSValueRef = ptr::null();
        let val = unsafe {
            sys::JSEvaluateScript(
                self.as_raw(),
                js_script.as_raw(),
                ptr::null_mut(),
                url_ptr,
                1,
                &mut exc,
            )
        };
        if !exc.is_null() {
            return Err(JsError::new(unsafe {
                format_exception(self.as_raw(), exc)
            }));
        }
        if val.is_null() {
            return Err(JsError::new("JavaScript evaluation returned null"));
        }
        Ok(val)
    }

    /// Check syntax of a script without executing it.
    pub fn check_syntax(&self, script: &str, source_url: Option<&str>) -> JsResult<()> {
        let js_script = JsString::new(script);
        let js_url = source_url.map(JsString::new);
        let url_ptr = js_url.as_ref().map_or(ptr::null_mut(), |u| u.as_raw());
        let mut exc: JSValueRef = ptr::null();
        let ok = unsafe {
            sys::JSCheckScriptSyntax(self.as_raw(), js_script.as_raw(), url_ptr, 1, &mut exc)
        };
        if !ok {
            let msg = if !exc.is_null() {
                unsafe { format_exception(self.as_raw(), exc) }
            } else {
                "syntax error".to_string()
            };
            return Err(JsError::new(msg));
        }
        Ok(())
    }

    /// Compile a JS expression or function body into a GC-protected `JsFunction`.
    ///
    /// First tries implicit return: `(function() { return (<expr>); })`, also with any trailing
    /// semicolons removed (so `x > 1;` works). If that does not parse (e.g. contains `return`,
    /// statements, `const`/`let`), falls back to a function body: `(function() { <expr> })`.
    ///
    /// A function body with no `return` would silently yield `undefined` for every call, so it
    /// is rejected with an error asking for an explicit `return`.
    pub fn compile_expression(&self, expr: &str, source_url: Option<&str>) -> JsResult<JsFunction> {
        let trimmed = expr.trim_end();
        let no_semi = trimmed.trim_end_matches(|c: char| c == ';' || c.is_whitespace());
        let candidates: &[&str] = if no_semi.len() != trimmed.len() && !no_semi.is_empty() {
            &[expr, no_semi]
        } else {
            &[expr]
        };
        for &cand in candidates {
            let implicit = format!("(function() {{ return (\n{}\n); }})", cand);
            if self.check_syntax(&implicit, source_url).is_ok() {
                let val = self.eval(&implicit, source_url)?;
                return self.value_to_function(val);
            }
        }
        let body = format!("(function() {{\n{}\n}})", expr);
        self.check_syntax(&body, source_url)?;
        if !contains_word(expr, "return") {
            return Err(JsError::new(format!(
                "expression has multiple statements but no `return`, so it would always \
                 produce undefined; add `return <value>`: {}",
                expr.trim()
            )));
        }
        let val = self.eval(&body, source_url)?;
        self.value_to_function(val)
    }

    fn value_to_function(&self, val: JSValueRef) -> JsResult<JsFunction> {
        let mut exc: JSValueRef = ptr::null();
        let obj = unsafe { sys::JSValueToObject(self.as_raw(), val, &mut exc) };
        if !exc.is_null() || obj.is_null() {
            return Err(JsError::new(unsafe {
                format_exception(self.as_raw(), exc)
            }));
        }
        if !unsafe { sys::JSObjectIsFunction(self.as_raw(), obj) } {
            return Err(JsError::new("compiled value is not a function"));
        }
        Ok(unsafe { JsFunction::new(self.raw, obj) })
    }

    /// Register a global property on the global object.
    ///
    /// # Safety
    /// `value` must be a valid `JSValueRef` belonging to this context.
    pub unsafe fn set_global(&self, name: &str, value: JSValueRef) -> JsResult<()> {
        set_property(self.as_raw(), self.global_object(), name, value)
    }

    /// Create an object of the given class with optional private data.
    ///
    /// # Safety
    /// `data` must match the private data layout expected by `class` callbacks.
    pub unsafe fn make_object(&self, class: &JsClass, data: *mut c_void) -> JSObjectRef {
        sys::JSObjectMake(self.as_raw(), class.as_raw(), data)
    }

    /// Trigger garbage collection.
    pub fn gc(&self) {
        unsafe { sys::JSGarbageCollect(self.as_raw()) };
    }
}

impl Default for JsContext {
    fn default() -> Self {
        Self::new()
    }
}

impl Drop for JsContext {
    fn drop(&mut self) {
        if !self.raw.is_null() {
            unsafe { sys::JSGlobalContextRelease(self.raw) };
        }
    }
}

/// A GC-protected JavaScript function tied to a `JSGlobalContextRef`.
///
/// Retains the context so dropping the function after the `JsContext` is always safe.
pub struct JsFunction {
    ctx: JSGlobalContextRef,
    func: JSObjectRef,
}

impl JsFunction {
    /// # Safety
    /// `ctx` must be a valid `JSGlobalContextRef` and `func` a valid function `JSObjectRef`.
    pub unsafe fn new(ctx: JSGlobalContextRef, func: JSObjectRef) -> Self {
        sys::JSGlobalContextRetain(ctx);
        sys::JSValueProtect(ctx as JSContextRef, func as JSValueRef);
        Self { ctx, func }
    }

    /// Call the function with no arguments.
    pub fn call0(&self) -> JsResult<JSValueRef> {
        self.call(&[])
    }

    /// Call the function with the provided arguments.
    pub fn call(&self, args: &[JSValueRef]) -> JsResult<JSValueRef> {
        let mut exc: JSValueRef = ptr::null();
        let res = unsafe {
            sys::JSObjectCallAsFunction(
                self.ctx as JSContextRef,
                self.func,
                ptr::null_mut(),
                args.len(),
                if args.is_empty() {
                    ptr::null()
                } else {
                    args.as_ptr()
                },
                &mut exc,
            )
        };
        if !exc.is_null() {
            return Err(JsError::new(unsafe {
                format_exception(self.ctx as JSContextRef, exc)
            }));
        }
        Ok(res)
    }

    pub fn ctx(&self) -> JSContextRef {
        self.ctx as JSContextRef
    }
}

impl Drop for JsFunction {
    fn drop(&mut self) {
        unsafe {
            sys::JSValueUnprotect(self.ctx as JSContextRef, self.func as JSValueRef);
            sys::JSGlobalContextRelease(self.ctx);
        }
    }
}

/// A GC-protected `JSObjectRef` tied to a `JSGlobalContextRef`.
pub struct ProtectedObject {
    ctx: JSGlobalContextRef,
    obj: JSObjectRef,
}

impl ProtectedObject {
    /// # Safety
    /// `ctx` and `obj` must be valid.
    pub unsafe fn new(ctx: JSGlobalContextRef, obj: JSObjectRef) -> Self {
        sys::JSGlobalContextRetain(ctx);
        sys::JSValueProtect(ctx as JSContextRef, obj as JSValueRef);
        Self { ctx, obj }
    }

    pub fn as_raw(&self) -> JSObjectRef {
        self.obj
    }

    /// # Safety
    /// `data` must remain valid for as long as JS callbacks may access this object's private slot.
    pub unsafe fn set_private(&self, data: *mut c_void) {
        sys::JSObjectSetPrivate(self.obj, data);
    }
}

impl Drop for ProtectedObject {
    fn drop(&mut self) {
        unsafe {
            sys::JSObjectSetPrivate(self.obj, ptr::null_mut());
            sys::JSValueUnprotect(self.ctx as JSContextRef, self.obj as JSValueRef);
            sys::JSGlobalContextRelease(self.ctx);
        }
    }
}

// ---------------------------------------------------------------------------
// Helper functions for callbacks and value conversions
// ---------------------------------------------------------------------------

/// Format a JS exception value into a human-readable string.
///
/// # Safety
/// `ctx` must be a valid `JSContextRef`.
pub unsafe fn format_exception(ctx: JSContextRef, exc: JSValueRef) -> String {
    if exc.is_null() {
        return "unknown JavaScript error".to_string();
    }
    let mut ignored: JSValueRef = ptr::null();
    let s = sys::JSValueToStringCopy(ctx, exc, &mut ignored);
    if s.is_null() {
        return "unknown JavaScript error".to_string();
    }
    let msg = JsString::from_owned(s).to_rust_string();
    // Try to include line number if available on the error object
    if sys::JSValueIsObject(ctx, exc) {
        let obj = sys::JSValueToObject(ctx, exc, &mut ignored);
        if !obj.is_null() {
            let line_key = JsString::new("line");
            let line_val = sys::JSObjectGetProperty(ctx, obj, line_key.as_raw(), &mut ignored);
            if !line_val.is_null() && sys::JSValueIsNumber(ctx, line_val) {
                let line = sys::JSValueToNumber(ctx, line_val, &mut ignored) as i64;
                if line > 0 {
                    return format!("{} (line {})", msg, line);
                }
            }
        }
    }
    msg
}

/// Set an Error object into `*exception` and return `JSValueMakeUndefined(ctx)`.
///
/// # Safety
/// `ctx` must be a valid `JSContextRef`.
pub unsafe fn throw_error(ctx: JSContextRef, exception: *mut JSValueRef, msg: &str) -> JSValueRef {
    if !exception.is_null() {
        let js_msg = make_string(ctx, msg);
        let mut ignored: JSValueRef = ptr::null();
        let err = sys::JSObjectMakeError(ctx, 1, &js_msg, &mut ignored);
        if !err.is_null() {
            *exception = err as JSValueRef;
        } else {
            *exception = js_msg;
        }
    }
    sys::JSValueMakeUndefined(ctx)
}

/// # Safety
/// `ctx` and `s` must be valid.
pub unsafe fn make_string_from_ref(ctx: JSContextRef, s: JSStringRef) -> JSValueRef {
    sys::JSValueMakeString(ctx, s)
}

/// # Safety
/// `ctx` must be valid.
pub unsafe fn make_string(ctx: JSContextRef, s: &str) -> JSValueRef {
    let js = JsString::new(s);
    sys::JSValueMakeString(ctx, js.as_raw())
}

/// # Safety
/// `ctx` must be valid.
pub unsafe fn make_number(ctx: JSContextRef, n: f64) -> JSValueRef {
    sys::JSValueMakeNumber(ctx, n)
}

/// # Safety
/// `ctx` must be valid.
pub unsafe fn make_bool(ctx: JSContextRef, b: bool) -> JSValueRef {
    sys::JSValueMakeBoolean(ctx, b)
}

/// # Safety
/// `ctx` must be valid.
pub unsafe fn make_null(ctx: JSContextRef) -> JSValueRef {
    sys::JSValueMakeNull(ctx)
}

/// # Safety
/// `ctx` must be valid.
pub unsafe fn make_undefined(ctx: JSContextRef) -> JSValueRef {
    sys::JSValueMakeUndefined(ctx)
}

/// # Safety
/// `ctx` must be valid.
pub unsafe fn make_empty_object(ctx: JSContextRef) -> JSObjectRef {
    sys::JSObjectMake(ctx, ptr::null_mut(), ptr::null_mut())
}

/// Create a JS Array from a slice of values.
///
/// JSC's GC scans the native stack conservatively but not the Rust heap. Values in `elems`
/// that are heap cells (strings, objects, arrays) must be reachable some other way until this
/// call returns: either `elems` lives on the stack, or the values are protected. To build an
/// array of strings or sub-arrays from a `Vec`, use [`ArrayBuilder`] instead. Numbers, booleans,
/// `null` and `undefined` are immediates on 64-bit targets and are always safe here.
///
/// # Safety
/// `ctx` must be valid.
pub unsafe fn make_array(ctx: JSContextRef, elems: &[JSValueRef]) -> JsResult<JSObjectRef> {
    let mut exc: JSValueRef = ptr::null();
    let arr = sys::JSObjectMakeArray(
        ctx,
        elems.len(),
        if elems.is_empty() {
            ptr::null()
        } else {
            elems.as_ptr()
        },
        &mut exc,
    );
    if !exc.is_null() || arr.is_null() {
        return Err(JsError::new(format_exception(ctx, exc)));
    }
    Ok(arr)
}

/// Builds a JS Array one element at a time.
///
/// Each pushed value is stored in a GC-protected JS array right away, so it stays reachable
/// while later elements are allocated (unlike a `Vec<JSValueRef>`, which the GC cannot see).
pub struct ArrayBuilder {
    ctx: JSContextRef,
    arr: JSObjectRef,
    len: u32,
}

impl ArrayBuilder {
    /// # Safety
    /// `ctx` must be valid for the lifetime of the builder.
    pub unsafe fn new(ctx: JSContextRef) -> JsResult<Self> {
        let arr = make_array(ctx, &[])?;
        sys::JSValueProtect(ctx, arr as JSValueRef);
        Ok(Self { ctx, arr, len: 0 })
    }

    /// Append `val`. `val` only needs to be reachable until this call returns.
    ///
    /// # Safety
    /// `val` must be a valid value from this builder's context.
    pub unsafe fn push(&mut self, val: JSValueRef) -> JsResult<()> {
        let mut exc: JSValueRef = ptr::null();
        sys::JSObjectSetPropertyAtIndex(self.ctx, self.arr, self.len, val, &mut exc);
        if !exc.is_null() {
            return Err(JsError::new(format_exception(self.ctx, exc)));
        }
        self.len += 1;
        Ok(())
    }

    /// Unprotect and return the array. The caller must keep it on the stack or hand it to JS.
    pub fn finish(self) -> JSObjectRef {
        let arr = self.arr;
        drop(self);
        arr
    }
}

/// Build a JS Array from an iterator, pushing each value as soon as it is produced.
///
/// Safe for iterators that allocate strings or objects lazily (e.g. `.map(|s| make_string(..))`).
///
/// # Safety
/// `ctx` must be valid.
pub unsafe fn make_array_from_iter(
    ctx: JSContextRef,
    iter: impl IntoIterator<Item = JSValueRef>,
) -> JsResult<JSObjectRef> {
    let mut b = ArrayBuilder::new(ctx)?;
    for v in iter {
        b.push(v)?;
    }
    Ok(b.finish())
}

impl Drop for ArrayBuilder {
    fn drop(&mut self) {
        unsafe { sys::JSValueUnprotect(self.ctx, self.arr as JSValueRef) };
    }
}

/// Write a `JSValueRef`'s string representation into a reusable `String` buffer (clearing it first).
///
/// # Safety
/// `ctx` and `val` must be valid.
pub unsafe fn value_to_string_into(
    ctx: JSContextRef,
    val: JSValueRef,
    out: &mut String,
) -> JsResult<()> {
    out.clear();
    let mut exc: JSValueRef = ptr::null();
    let s = sys::JSValueToStringCopy(ctx, val, &mut exc);
    if !exc.is_null() || s.is_null() {
        return Err(JsError::new(format_exception(ctx, exc)));
    }
    let owned = JsString::from_owned(s);
    with_js_string_utf8(owned.as_raw(), |st| out.push_str(st));
    Ok(())
}

/// # Safety
/// `ctx` and `val` must be valid.
pub unsafe fn value_to_string(ctx: JSContextRef, val: JSValueRef) -> JsResult<String> {
    let mut exc: JSValueRef = ptr::null();
    let s = sys::JSValueToStringCopy(ctx, val, &mut exc);
    if !exc.is_null() || s.is_null() {
        return Err(JsError::new(format_exception(ctx, exc)));
    }
    Ok(JsString::from_owned(s).to_rust_string())
}

/// # Safety
/// `ctx` and `val` must be valid.
pub unsafe fn value_to_number(ctx: JSContextRef, val: JSValueRef) -> JsResult<f64> {
    let mut exc: JSValueRef = ptr::null();
    let n = sys::JSValueToNumber(ctx, val, &mut exc);
    if !exc.is_null() {
        return Err(JsError::new(format_exception(ctx, exc)));
    }
    Ok(n)
}

/// # Safety
/// `ctx` and `val` must be valid.
pub unsafe fn value_to_bool(ctx: JSContextRef, val: JSValueRef) -> bool {
    sys::JSValueToBoolean(ctx, val)
}

/// # Safety
/// `ctx`, `obj`, and `key` must be valid.
pub unsafe fn set_property_raw(
    ctx: JSContextRef,
    obj: JSObjectRef,
    key: JSStringRef,
    val: JSValueRef,
) -> JsResult<()> {
    let mut exc: JSValueRef = ptr::null();
    sys::JSObjectSetProperty(ctx, obj, key, val, kJSPropertyAttributeNone, &mut exc);
    if !exc.is_null() {
        return Err(JsError::new(format_exception(ctx, exc)));
    }
    Ok(())
}

/// # Safety
/// `ctx` and `obj` must be valid.
pub unsafe fn set_property(
    ctx: JSContextRef,
    obj: JSObjectRef,
    name: &str,
    val: JSValueRef,
) -> JsResult<()> {
    let key = JsString::new(name);
    set_property_raw(ctx, obj, key.as_raw(), val)
}

/// # Safety
/// `ctx` and `obj` must be valid.
pub unsafe fn get_property(
    ctx: JSContextRef,
    obj: JSObjectRef,
    name: &str,
) -> JsResult<JSValueRef> {
    let key = JsString::new(name);
    let mut exc: JSValueRef = ptr::null();
    let val = sys::JSObjectGetProperty(ctx, obj, key.as_raw(), &mut exc);
    if !exc.is_null() {
        return Err(JsError::new(format_exception(ctx, exc)));
    }
    Ok(val)
}

/// Extract a `Vec<String>` from a JS Array.
///
/// # Safety
/// `ctx` and `val` must be valid.
pub unsafe fn value_to_string_vec(ctx: JSContextRef, val: JSValueRef) -> JsResult<Vec<String>> {
    if !sys::JSValueIsArray(ctx, val) {
        return Err(JsError::new("expected an Array"));
    }
    let mut exc: JSValueRef = ptr::null();
    let obj = sys::JSValueToObject(ctx, val, &mut exc);
    if !exc.is_null() || obj.is_null() {
        return Err(JsError::new(format_exception(ctx, exc)));
    }
    let len_val = get_property(ctx, obj, "length")?;
    let len = value_to_number(ctx, len_val)? as u32;
    let mut out = Vec::with_capacity(len as usize);
    for i in 0..len {
        let mut exc: JSValueRef = ptr::null();
        let elem = sys::JSObjectGetPropertyAtIndex(ctx, obj, i, &mut exc);
        if !exc.is_null() {
            return Err(JsError::new(format_exception(ctx, exc)));
        }
        out.push(value_to_string(ctx, elem)?);
    }
    Ok(out)
}

/// Extract a `HashMap<String, String>` from a plain JS object.
///
/// # Safety
/// `ctx` and `val` must be valid.
pub unsafe fn value_to_string_map(
    ctx: JSContextRef,
    val: JSValueRef,
) -> JsResult<std::collections::HashMap<String, String>> {
    if !sys::JSValueIsObject(ctx, val) {
        return Err(JsError::new("expected an Object"));
    }
    let mut exc: JSValueRef = ptr::null();
    let obj = sys::JSValueToObject(ctx, val, &mut exc);
    if !exc.is_null() || obj.is_null() {
        return Err(JsError::new(format_exception(ctx, exc)));
    }
    let names = sys::JSObjectCopyPropertyNames(ctx, obj);
    let count = sys::JSPropertyNameArrayGetCount(names);
    let mut map = std::collections::HashMap::with_capacity(count);
    for i in 0..count {
        let key_ref = sys::JSPropertyNameArrayGetNameAtIndex(names, i);
        let key = js_string_to_rust(key_ref);
        let mut exc: JSValueRef = ptr::null();
        let v = sys::JSObjectGetProperty(ctx, obj, key_ref, &mut exc);
        if !exc.is_null() {
            sys::JSPropertyNameArrayRelease(names);
            return Err(JsError::new(format_exception(ctx, exc)));
        }
        if !sys::JSValueIsUndefined(ctx, v) && !sys::JSValueIsNull(ctx, v) {
            let s = value_to_string(ctx, v)?;
            map.insert(key, s);
        }
    }
    sys::JSPropertyNameArrayRelease(names);
    Ok(map)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_eval_basic() {
        let ctx = JsContext::new();
        let val = ctx.eval("1 + 2 * 3", None).unwrap();
        let n = unsafe { value_to_number(ctx.as_raw(), val) }.unwrap();
        assert_eq!(n, 7.0);
    }

    #[test]
    fn test_compile_implicit_and_explicit() {
        let ctx = JsContext::new();
        let f1 = ctx.compile_expression("10 > 5", None).unwrap();
        let r1 = f1.call0().unwrap();
        assert!(unsafe { value_to_bool(ctx.as_raw(), r1) });

        let f2 = ctx
            .compile_expression("const x = 40; return x + 2;", None)
            .unwrap();
        let r2 = f2.call0().unwrap();
        assert_eq!(unsafe { value_to_number(ctx.as_raw(), r2) }.unwrap(), 42.0);
    }

    #[test]
    fn test_compile_trailing_semicolon_and_missing_return() {
        let ctx = JsContext::new();
        let f = ctx.compile_expression("10 > 5;", None).unwrap();
        assert!(unsafe { value_to_bool(ctx.as_raw(), f.call0().unwrap()) });
        let f = ctx.compile_expression("10 > 5 ;; \n", None).unwrap();
        assert!(unsafe { value_to_bool(ctx.as_raw(), f.call0().unwrap()) });

        let err = ctx
            .compile_expression("const x = 1; x > 0", None)
            .err()
            .expect("should fail");
        assert!(err.message.contains("no `return`"), "got: {}", err);
        // `returned` is not the `return` keyword
        let err = ctx
            .compile_expression("const returned = 1; returned", None)
            .err()
            .expect("should fail");
        assert!(err.message.contains("no `return`"), "got: {}", err);

        // Syntax errors still report as syntax errors.
        let err = ctx
            .compile_expression("const = ;", None)
            .err()
            .expect("should fail");
        assert!(!err.message.contains("no `return`"), "got: {}", err);
    }

    #[test]
    fn test_array_builder_survives_gc() {
        let ctx = JsContext::new();
        let raw = ctx.as_raw();
        let arr = unsafe {
            let mut b = ArrayBuilder::new(raw).unwrap();
            for i in 0..2000 {
                b.push(make_string(raw, &format!("s{i}"))).unwrap();
                if i % 250 == 0 {
                    ctx.gc();
                }
            }
            b.finish()
        };
        unsafe { ctx.set_global("arr", arr as JSValueRef).unwrap() };
        ctx.gc();
        let v = ctx
            .eval(
                "arr.length === 2000 && arr.every((s, i) => s === 's' + i)",
                None,
            )
            .unwrap();
        assert!(unsafe { value_to_bool(raw, v) });

        let nested = unsafe {
            make_array_from_iter(
                raw,
                (0..500).map(|i| {
                    let inner = [make_number(raw, i as f64), make_number(raw, 1.0)];
                    let a = make_array(raw, &inner).unwrap() as JSValueRef;
                    if i % 100 == 0 {
                        ctx.gc();
                    }
                    a
                }),
            )
            .unwrap()
        };
        unsafe { ctx.set_global("nested", nested as JSValueRef).unwrap() };
        let v = ctx
            .eval("nested.every((a, i) => a[0] === i && a[1] === 1)", None)
            .unwrap();
        assert!(unsafe { value_to_bool(raw, v) });
    }

    #[test]
    fn test_exception_reporting() {
        let ctx = JsContext::new();
        let err = ctx.eval("nonexistentVar + 1", None).unwrap_err();
        assert!(err.message.contains("ReferenceError"), "got: {}", err);
    }
}
