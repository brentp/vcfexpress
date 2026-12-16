//! Built-in JavaScript prelude helpers (`print`, `console`, `pprint`, `all`, `any`, `map`, `filter`).

use std::io::Write;

use crate::js::{eval_script, v8_str, JsResult};

/// `print`, `console.log`, `console.warn` and `console.error`.
///
/// Output goes to stderr: stdout carries the VCF or template output when no `-o` is given,
/// and interleaving script output there would corrupt it.
fn js_print(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    _rv: v8::ReturnValue,
) {
    let mut line = String::new();
    for i in 0..args.length() {
        if i > 0 {
            line.push(' ');
        }
        let arg = args.get(i);
        if let Some(s) = arg.to_string(scope) {
            line.push_str(&s.to_rust_string_lossy(scope));
        }
    }
    line.push('\n');
    let _ = std::io::stderr().lock().write_all(line.as_bytes());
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
pub fn install_prelude(scope: &mut v8::PinScope<'_, '_>) -> JsResult<()> {
    let global = scope.get_current_context().global(scope);
    let print_fn = v8::Function::new(scope, js_print).expect("failed to create print function");
    let print_key = v8_str(scope, "print");
    global.set(scope, print_key.into(), print_fn.into());

    let console_obj = v8::Object::new(scope);
    for name in ["log", "warn", "error"] {
        let k = v8_str(scope, name);
        console_obj.set(scope, k.into(), print_fn.into());
    }
    let console_key = v8_str(scope, "console");
    global.set(scope, console_key.into(), console_obj.into());

    eval_script(scope, JS_PRELUDE, Some("vcfexpress:prelude.js"))?;
    Ok(())
}
