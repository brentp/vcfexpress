//! Built-in JavaScript prelude helpers (`print`, `console`, `pprint`, `all`, `any`, `map`, `filter`).

use std::io::Write;

use jsc::{
    sys::{self, JSContextRef, JSObjectRef, JSValueRef},
    value_to_string, JsContext, JsResult, JsString,
};

/// `print`, `console.log`, `console.warn` and `console.error`.
///
/// Output goes to stderr: stdout carries the VCF or template output when no `-o` is given,
/// and interleaving script output there would corrupt it. Write errors (e.g. a closed pipe) are
/// ignored: panicking inside this `extern "C"` callback would abort the process.
unsafe extern "C" fn js_print(
    ctx: JSContextRef,
    _function: JSObjectRef,
    _this_object: JSObjectRef,
    argument_count: usize,
    arguments: *const JSValueRef,
    _exception: *mut JSValueRef,
) -> JSValueRef {
    let args = if argument_count == 0 {
        &[]
    } else {
        std::slice::from_raw_parts(arguments, argument_count)
    };
    let mut line = String::new();
    for (i, &arg) in args.iter().enumerate() {
        if i > 0 {
            line.push(' ');
        }
        if let Ok(s) = value_to_string(ctx, arg) {
            line.push_str(&s);
        }
    }
    line.push('\n');
    let _ = std::io::stderr().lock().write_all(line.as_bytes());
    sys::JSValueMakeUndefined(ctx)
}

pub const JS_PRELUDE: &str = r#"
// Arrays and array-likes (e.g. `variant.genotypes`, which has `length` and indexed access but
// no enumerable index keys) are used as-is; other objects are iterated by their values.
function _vcfxSeq(iterable) {
    if (Array.isArray(iterable)) return iterable;
    if (iterable !== null && iterable !== undefined && typeof iterable.length === "number") {
        return iterable;
    }
    return Object.values(iterable);
}

function pprint(val) {
    if (val === null || val === undefined || typeof val !== "object") {
        print(String(val));
        return;
    }
    try {
        print(JSON.stringify(val, (_k, v) => (ArrayBuffer.isView(v) ? Array.from(v) : v), 2));
    } catch (_) {
        print(String(val));
    }
}

function map(fn, iterable, skipNull) {
    const arr = _vcfxSeq(iterable);
    const out = [];
    for (let i = 0; i < arr.length; i++) {
        const v = arr[i];
        if (v !== null && v !== undefined || !skipNull) {
            out.push(fn(v, i));
        }
    }
    return out;
}

function filter(fn, iterable, skipNull) {
    const arr = _vcfxSeq(iterable);
    const out = [];
    for (let i = 0; i < arr.length; i++) {
        const v = arr[i];
        if (v !== null && v !== undefined || !skipNull) {
            if (fn(v, i)) out.push(v);
        }
    }
    return out;
}

function all(fn, iterable, skipNull) {
    const arr = _vcfxSeq(iterable);
    for (let i = 0; i < arr.length; i++) {
        const v = arr[i];
        if ((v !== null && v !== undefined || !skipNull) && !fn(v, i)) {
            return false;
        }
    }
    return true;
}

function any(fn, iterable, skipNull) {
    const arr = _vcfxSeq(iterable);
    for (let i = 0; i < arr.length; i++) {
        const v = arr[i];
        if ((v !== null && v !== undefined || !skipNull) && fn(v, i)) {
            return true;
        }
    }
    return false;
}
"#;

/// Install `print`, `console.{log,warn,error}`, `pprint`, `map`, `filter`, `all`, `any`.
pub fn install_prelude(ctx: &JsContext) -> JsResult<()> {
    unsafe {
        let raw = ctx.as_raw();
        let print_name = JsString::new("print");
        let print_fn =
            sys::JSObjectMakeFunctionWithCallback(raw, print_name.as_raw(), Some(js_print));
        ctx.set_global("print", print_fn as JSValueRef)?;

        let console_obj = jsc::make_empty_object(raw);
        for name in ["log", "warn", "error"] {
            jsc::set_property(raw, console_obj, name, print_fn as JSValueRef)?;
        }
        ctx.set_global("console", console_obj as JSValueRef)?;
    }
    ctx.eval(JS_PRELUDE, Some("vcfexpress:prelude.js"))?;
    Ok(())
}
