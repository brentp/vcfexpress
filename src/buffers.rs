//! Zero-copy shared `TypedArray` buffers and JS runtime for FORMAT fields, genotypes, and samples.
//!
//! Numeric FORMAT fields and raw BCF genotypes are decoded directly by `htslib` into
//! `SharedTypedArray<i32>` / `SharedTypedArray<f32>` buffers backed by V8 `ArrayBuffer`s.
//! Buffers are populated lazily on first access per variant (tracked by a generation counter
//! in `META`) and never `realloc`-ed by `htslib`: capacity is always checked against `fmt->n`
//! before calling `bcf_get_format_values`.

use core::ffi::c_void;
use rust_htslib::bcf;
use rust_htslib::bcf::header::{HeaderView, TagLength, TagType};
use rust_htslib::bcf::record::GenotypeAllele;
use rustc_hash::FxHashMap;
use std::cell::RefCell;
use std::ffi::CString;
use std::ptr;

use crate::js::{
    eval_script, format_try_catch, make_typed_array_from_slice, throw_error, v8_str,
    value_to_bool, value_to_number, value_to_string_vec, JsError, JsResult, SharedTypedArray,
};

const META_GEN: usize = 0;
const META_NSAMPLES: usize = 1;
const META_GT_PLOIDY: usize = 2;
const META_GT_GEN: usize = 3;
const META_LEN: usize = 4;

const RUNTIME_JS: &str = r#"
(function(meta, fmtN, fmtGen, sampleNames, fmtMeta, loadFmt, loadGt, loadFmtStr) {
  "use strict";
  const META_GEN = 0;
  const META_NSAMPLES = 1;
  const META_GT_PLOIDY = 2;
  const META_GT_GEN = 3;
  const VECTOR_END = -2147483647; // bcf_int32_vector_end

  const fmtBufs = new Array(fmtMeta.length).fill(null);
  const fmtByName = Object.create(null);
  const fmtFixed1 = new Uint8Array(fmtMeta.length);
  const fmtIsStr = new Uint8Array(fmtMeta.length);
  const fmtIsGt = new Uint8Array(fmtMeta.length);
  const fmtNames = new Array(fmtMeta.length);
  for (let id = 0; id < fmtMeta.length; id++) {
    const m = fmtMeta[id];
    fmtByName[m.name] = id;
    fmtNames[id] = m.name;
    fmtFixed1[id] = m.fixed1 ? 1 : 0;
    fmtIsStr[id] = m.isStr ? 1 : 0;
    fmtIsGt[id] = m.isGt ? 1 : 0;
  }

  let gtBuf = null;

  function ensureGt() {
    if (meta[META_GT_GEN] !== meta[META_GEN]) {
      loadGt();
    }
    return meta[META_GT_PLOIDY];
  }

  function ensureFmt(id) {
    if (fmtGen[id] !== meta[META_GEN]) {
      loadFmt(id);
    }
    return fmtN[id];
  }

  // -------------------------------------------------------------------------
  // GTAllele & Genotype (zero-copy over gtBuf)
  // -------------------------------------------------------------------------
  class GTAllele {
    constructor(raw) {
      this._raw = raw;
    }
    get phased() {
      if (!(this instanceof GTAllele)) {
        throw new TypeError("GTAllele method called on an object that is not a GTAllele");
      }
      return (this._raw & 1) !== 0;
    }
    get allele() {
      if (!(this instanceof GTAllele)) {
        throw new TypeError("GTAllele method called on an object that is not a GTAllele");
      }
      return this._raw <= 1 ? null : (this._raw >> 1) - 1;
    }
    toString() {
      if (!(this instanceof GTAllele)) {
        throw new TypeError("GTAllele method called on an object that is not a GTAllele");
      }
      return this._raw <= 1 ? "." : String((this._raw >> 1) - 1);
    }
  }

  class Genotype {
    constructor(idx) {
      this._idx = idx;
    }
    get alts() {
      if (!(this instanceof Genotype)) {
        throw new TypeError("Genotype method called on an object that is not a Genotype");
      }
      const ploidy = meta[META_GT_PLOIDY];
      const base = this._idx * ploidy;
      let c = 0;
      for (let j = 0; j < ploidy; j++) {
        const raw = gtBuf[base + j];
        if (raw === VECTOR_END) break;
        if (raw >= 4) c++;
      }
      return c;
    }
    get length() {
      if (!(this instanceof Genotype)) {
        throw new TypeError("Genotype method called on an object that is not a Genotype");
      }
      const ploidy = meta[META_GT_PLOIDY];
      const base = this._idx * ploidy;
      let n = 0;
      for (let j = 0; j < ploidy; j++) {
        if (gtBuf[base + j] === VECTOR_END) break;
        n++;
      }
      return n;
    }
    toString() {
      if (!(this instanceof Genotype)) {
        throw new TypeError("Genotype method called on an object that is not a Genotype");
      }
      const ploidy = meta[META_GT_PLOIDY];
      const base = this._idx * ploidy;
      let s = "";
      for (let j = 0; j < ploidy; j++) {
        const raw = gtBuf[base + j];
        if (raw === VECTOR_END) break;
        if (j > 0) s += (raw & 1) !== 0 ? "|" : "/";
        s += raw <= 1 ? "." : String((raw >> 1) - 1);
      }
      return s;
    }
  }

  const gtHandler = {
    get(target, prop, receiver) {
      if (prop === "alts") {
        const ploidy = meta[META_GT_PLOIDY];
        const base = target._idx * ploidy;
        let c = 0;
        for (let j = 0; j < ploidy; j++) {
          const raw = gtBuf[base + j];
          if (raw === VECTOR_END) break;
          if (raw >= 4) c++;
        }
        return c;
      }
      if (typeof prop === "string") {
        const c0 = prop.charCodeAt(0);
        if (c0 >= 48 && c0 <= 57) {
          const j = prop >>> 0;
          if (String(j) === prop) {
            const ploidy = meta[META_GT_PLOIDY];
            if (j >= ploidy) return undefined;
            const base = target._idx * ploidy;
            for (let k = 0; k <= j; k++) {
              if (gtBuf[base + k] === VECTOR_END) return undefined;
            }
            return new GTAllele(gtBuf[base + j]);
          }
        }
      }
      return Reflect.get(target, prop, receiver);
    },
  };

  const gtArray = new Array(sampleNames.length);
  for (let i = 0; i < sampleNames.length; i++) {
    gtArray[i] = new Proxy(new Genotype(i), gtHandler);
  }

  // -------------------------------------------------------------------------
  // Sample Proxy (zero-copy lazy reads over fmtBufs / gtBuf)
  // -------------------------------------------------------------------------
  function readSampleField(idx, prop, allowed) {
    if (prop === "alts") {
      const ploidy = ensureGt();
      if (ploidy === 0) return undefined;
      const base = idx * ploidy;
      let c = 0;
      for (let j = 0; j < ploidy; j++) {
        const raw = gtBuf[base + j];
        if (raw === VECTOR_END) break;
        if (raw >= 4) c++;
      }
      return c;
    }
    if (prop === "GT") {
      const ploidy = ensureGt();
      if (ploidy === 0) return undefined;
      const base = idx * ploidy;
      const out = [];
      for (let j = 0; j < ploidy; j++) {
        const raw = gtBuf[base + j];
        if (raw === VECTOR_END) break;
        out.push(raw <= 1 ? null : (raw >> 1) - 1);
      }
      return out;
    }
    if (prop === "phase") {
      const ploidy = ensureGt();
      if (ploidy === 0) return undefined;
      const base = idx * ploidy;
      const out = [];
      for (let j = 0; j < ploidy; j++) {
        const raw = gtBuf[base + j];
        if (raw === VECTOR_END) break;
        out.push((raw & 1) !== 0);
      }
      return out;
    }
    if (typeof prop !== "string") return undefined;
    const id = fmtByName[prop];
    if (id === undefined || fmtIsGt[id]) return undefined;
    if (allowed !== null && !allowed[id]) return undefined;
    if (fmtIsStr[id]) {
      return loadFmtStr(id, idx);
    }
    const n = ensureFmt(id);
    if (n === 0) return undefined;
    const buf = fmtBufs[id];
    if (fmtFixed1[id]) {
      return buf[idx];
    }
    const start = idx * n;
    return buf.subarray(start, start + n);
  }

  function makeSampleHandler(allowed) {
    return {
      get(target, prop) {
        if (prop === "toJSON") return undefined;
        return readSampleField(target._idx, prop, allowed);
      },
      has(target, prop) {
        return readSampleField(target._idx, prop, allowed) !== undefined;
      },
      ownKeys(target) {
        const keys = [];
        if (ensureGt() > 0) {
          keys.push("GT", "phase", "alts");
        }
        for (let id = 0; id < fmtNames.length; id++) {
          if (fmtIsGt[id]) continue;
          if (allowed !== null && !allowed[id]) continue;
          if (fmtIsStr[id]) {
            if (loadFmtStr(id, target._idx) !== undefined) keys.push(fmtNames[id]);
          } else if (ensureFmt(id) > 0) {
            keys.push(fmtNames[id]);
          }
        }
        return keys;
      },
      getOwnPropertyDescriptor(target, prop) {
        const v = readSampleField(target._idx, prop, allowed);
        if (v === undefined) return undefined;
        return { value: v, writable: false, enumerable: true, configurable: true };
      },
    };
  }

  function buildSamplesMap(allowed) {
    const handler = makeSampleHandler(allowed);
    const list = new Array(sampleNames.length);
    const map = {};
    for (let i = 0; i < sampleNames.length; i++) {
      const p = new Proxy({ _idx: i }, handler);
      list[i] = p;
      map[sampleNames[i]] = p;
    }
    return { map, list };
  }

  const allSamples = buildSamplesMap(null);
  const filteredCache = Object.create(null);

  function getSamplesFiltered(fields) {
    let names;
    if (Array.isArray(fields)) {
      names = fields;
    } else if (fields !== null && typeof fields === "object") {
      names = [];
      for (const k of Object.keys(fields)) {
        if (fields[k]) names.push(k);
      }
    } else {
      throw new TypeError("variant.samples(fields) expects an array of field names or an object");
    }
    const key = names.join("\0");
    let cached = filteredCache[key];
    if (cached !== undefined) return cached;
    const allowed = new Uint8Array(fmtNames.length);
    for (let i = 0; i < names.length; i++) {
      const id = fmtByName[String(names[i])];
      if (id !== undefined) allowed[id] = 1;
    }
    cached = buildSamplesMap(allowed).map;
    filteredCache[key] = cached;
    return cached;
  }

  return {
    gtArray,
    samplesMap: allSamples.map,
    sampleList: allSamples.list,
    setGtBuf(b) { gtBuf = b; },
    setFmtBuf(id, b) { fmtBufs[id] = b; },
    getSamplesFiltered,
  };
})
"#;

enum TagBuf {
    Uninit,
    Int(SharedTypedArray<i32>),
    Float(SharedTypedArray<f32>),
}

struct FormatEntry {
    tag: String,
    tag_cstr: CString,
    typ: TagType,
    num: TagLength,
    is_gt: bool,
    last_gen: i32,
    last_n_per_sample: usize,
    buf: TagBuf,
    /// Cached return value for `variant.format(tag)`:
    /// `(n_samples, n_per_sample, js_object)` where `js_object` is either a `TypedArray`
    /// (for `Fixed(1)`) or a JS `Array` of `TypedArray` subviews (for multi-value tags).
    cached_view: Option<(usize, usize, v8::Global<v8::Value>)>,
}

struct JsRuntime {
    gt_array: v8::Global<v8::Object>,
    samples_map: v8::Global<v8::Object>,
    sample_list: v8::Global<v8::Object>,
    set_gt_buf: v8::Global<v8::Function>,
    set_fmt_buf: v8::Global<v8::Function>,
    get_samples_filtered: v8::Global<v8::Function>,
}

/// Shared zero-copy buffers and JS runtime state owned by [`Engine`].
pub(crate) struct FormatBuffers {
    meta: SharedTypedArray<i32>,
    fmt_n: Option<SharedTypedArray<i32>>,
    fmt_gen: Option<SharedTypedArray<i32>>,
    generation: i32,
    entries: Vec<FormatEntry>,
    name_to_id: FxHashMap<String, usize>,
    sample_name_to_id: FxHashMap<String, usize>,
    gt_buf: Option<SharedTypedArray<i32>>,
    gt_cstr: CString,
    runtime: Option<JsRuntime>,
    /// Pointer to the currently active `bcf::Record` during evaluation (set/cleared with `VariantRef`).
    active_record: *const bcf::Record,
}

impl Drop for FormatBuffers {
    fn drop(&mut self) {
        self.active_record = ptr::null();
    }
}

impl FormatBuffers {
    pub(crate) fn new(scope: &mut v8::PinScope<'_, '_>) -> Self {
        let meta = SharedTypedArray::new(scope, META_LEN);
        Self {
            meta,
            fmt_n: None,
            fmt_gen: None,
            generation: 0,
            entries: Vec::new(),
            name_to_id: FxHashMap::default(),
            sample_name_to_id: FxHashMap::default(),
            gt_buf: None,
            gt_cstr: CString::new("GT").unwrap(),
            runtime: None,
            active_record: ptr::null(),
        }
    }

    /// Advance the generation counter for a new record evaluation (O(1), zero allocations).
    #[inline]
    pub(crate) fn begin_record(&mut self, record: &bcf::Record) {
        self.active_record = record as *const bcf::Record;
        let mut next = self.generation.wrapping_add(1);
        if next <= 0 {
            // Wrapped after ~2^31 records: reset per-tag generation stamps.
            for e in &mut self.entries {
                e.last_gen = 0;
            }
            if let Some(ref mut fg) = self.fmt_gen {
                fg.as_mut_slice().fill(0);
            }
            self.meta.as_mut_slice()[META_GT_GEN] = 0;
            next = 1;
        }
        self.generation = next;
        let meta = self.meta.as_mut_slice();
        meta[META_GEN] = next;
        meta[META_NSAMPLES] = record.sample_count() as i32;
    }

    #[inline]
    pub(crate) fn end_record(&mut self) {
        self.active_record = ptr::null();
    }

    /// Populate header metadata and instantiate the JS runtime lazily on first FORMAT/GT/sample use.
    unsafe fn ensure_initialized(
        cell: &RefCell<Self>,
        scope: &mut v8::PinScope<'_, '_>,
        header: &HeaderView,
    ) -> JsResult<()> {
        if cell.borrow().runtime.is_some() {
            return Ok(());
        }

        // Gather header FORMAT tags and sample names.
        let mut entries = Vec::new();
        let mut name_to_id = FxHashMap::default();
        for r in header.header_records().iter() {
            if let bcf::header::HeaderRecord::Format { key: _, values } = r {
                if let Some(tag) = values.get("ID") {
                    if name_to_id.contains_key(tag) {
                        continue;
                    }
                    if let Ok((typ, num)) = header.format_type(tag.as_bytes()) {
                        let is_gt = tag == "GT";
                        if let Ok(tag_cstr) = CString::new(tag.as_str()) {
                            let id = entries.len();
                            name_to_id.insert(tag.clone(), id);
                            entries.push(FormatEntry {
                                tag: tag.clone(),
                                tag_cstr,
                                typ,
                                num,
                                is_gt,
                                last_gen: 0,
                                last_n_per_sample: 0,
                                buf: TagBuf::Uninit,
                                cached_view: None,
                            });
                        }
                    }
                }
            }
        }

        let sample_names: Vec<String> = header
            .samples()
            .iter()
            .map(|s| String::from_utf8_lossy(s).into_owned())
            .collect();
        let mut sample_name_to_id = FxHashMap::default();
        for (i, name) in sample_names.iter().enumerate() {
            sample_name_to_id.insert(name.clone(), i);
        }

        let meta_ta = {
            let mut b = cell.borrow_mut();
            let n_fmt = entries.len().max(1);
            b.fmt_n = Some(SharedTypedArray::new(scope, n_fmt));
            b.fmt_gen = Some(SharedTypedArray::new(scope, n_fmt));
            b.entries = entries;
            b.name_to_id = name_to_id;
            b.sample_name_to_id = sample_name_to_id;
            b.meta.typed_array_local(scope)
        };

        let (fmt_n_ta, fmt_gen_ta, js_fmt_meta) = {
            let b = cell.borrow();
            let key_name = v8_str(scope, "name");
            let key_fixed1 = v8_str(scope, "fixed1");
            let key_is_str = v8_str(scope, "isStr");
            let key_is_gt = v8_str(scope, "isGt");
            let arr = v8::Array::new(scope, b.entries.len() as i32);
            for (i, e) in b.entries.iter().enumerate() {
                let obj = v8::Object::new(scope);
                let tag_s = v8_str(scope, &e.tag);
                let fixed1 = v8::Boolean::new(scope, matches!(e.num, TagLength::Fixed(1)));
                let is_str =
                    v8::Boolean::new(scope, matches!(e.typ, TagType::String) && !e.is_gt);
                let is_gt = v8::Boolean::new(scope, e.is_gt);
                obj.set(scope, key_name.into(), tag_s.into());
                obj.set(scope, key_fixed1.into(), fixed1.into());
                obj.set(scope, key_is_str.into(), is_str.into());
                obj.set(scope, key_is_gt.into(), is_gt.into());
                arr.set_index(scope, i as u32, obj.into());
            }
            (
                b.fmt_n.as_ref().unwrap().typed_array_local(scope),
                b.fmt_gen.as_ref().unwrap().typed_array_local(scope),
                arr,
            )
        };

        let js_sample_names = v8::Array::new(scope, sample_names.len() as i32);
        for (i, s) in sample_names.iter().enumerate() {
            let js_s = v8_str(scope, s);
            js_sample_names.set_index(scope, i as u32, js_s.into());
        }

        // Native callbacks bound to `cell` via `v8::External` data.
        let cell_ext = v8::External::new(scope, cell as *const RefCell<Self> as *mut c_void);
        let load_fmt_fn = v8::Function::builder(cb_load_fmt)
            .data(cell_ext.into())
            .build(scope)
            .ok_or_else(|| JsError::new("failed to create loadFmt callback"))?;
        let load_gt_fn = v8::Function::builder(cb_load_gt)
            .data(cell_ext.into())
            .build(scope)
            .ok_or_else(|| JsError::new("failed to create loadGt callback"))?;
        let load_fmt_str_fn = v8::Function::builder(cb_load_fmt_str)
            .data(cell_ext.into())
            .build(scope)
            .ok_or_else(|| JsError::new("failed to create loadFmtStr callback"))?;

        // Evaluate the runtime factory and invoke it.
        let factory_val = eval_script(scope, RUNTIME_JS, Some("vcfexpress:buffers.js"))?;
        let factory_fn = v8::Local::<v8::Function>::try_from(factory_val)
            .map_err(|_| JsError::new("buffers runtime did not return a function"))?;

        let rt_val = {
            let tc = std::pin::pin!(v8::TryCatch::new(scope));
            let mut tc = tc.init();
            let args: [v8::Local<v8::Value>; 8] = [
                meta_ta.into(),
                fmt_n_ta.into(),
                fmt_gen_ta.into(),
                js_sample_names.into(),
                js_fmt_meta.into(),
                load_fmt_fn.into(),
                load_gt_fn.into(),
                load_fmt_str_fn.into(),
            ];
            let recv = v8::undefined(&tc).into();
            match factory_fn.call(&tc, recv, &args) {
                Some(v) => v,
                None => {
                    let exc = tc.exception();
                    let msg = tc.message();
                    return Err(format_try_catch(&mut tc, exc, msg));
                }
            }
        };

        let rt_obj = v8::Local::<v8::Object>::try_from(rt_val)
            .map_err(|_| JsError::new("buffers runtime did not return an object"))?;

        let get_obj = |s: &mut v8::PinScope<'_, '_>, name: &str| -> JsResult<v8::Global<v8::Object>> {
            let k = v8_str(s, name);
            let v = rt_obj
                .get(s, k.into())
                .ok_or_else(|| JsError::new(format!("missing runtime property '{name}'")))?;
            let o = v8::Local::<v8::Object>::try_from(v)
                .map_err(|_| JsError::new(format!("runtime property '{name}' is not an object")))?;
            Ok(v8::Global::new(s, o))
        };
        let get_fn = |s: &mut v8::PinScope<'_, '_>, name: &str| -> JsResult<v8::Global<v8::Function>> {
            let k = v8_str(s, name);
            let v = rt_obj
                .get(s, k.into())
                .ok_or_else(|| JsError::new(format!("missing runtime function '{name}'")))?;
            let f = v8::Local::<v8::Function>::try_from(v).map_err(|_| {
                JsError::new(format!("runtime property '{name}' is not a function"))
            })?;
            Ok(v8::Global::new(s, f))
        };

        let runtime = JsRuntime {
            gt_array: get_obj(scope, "gtArray")?,
            samples_map: get_obj(scope, "samplesMap")?,
            sample_list: get_obj(scope, "sampleList")?,
            set_gt_buf: get_fn(scope, "setGtBuf")?,
            set_fmt_buf: get_fn(scope, "setFmtBuf")?,
            get_samples_filtered: get_fn(scope, "getSamplesFiltered")?,
        };
        cell.borrow_mut().runtime = Some(runtime);
        Ok(())
    }

    /// Ensure `GT` is decoded into `gt_buf` for the active record.
    /// Returns `Ok(ploidy)` (`0` if GT is absent on this record).
    unsafe fn load_gt_inner(
        &mut self,
        scope: &mut v8::PinScope<'_, '_>,
        record: &bcf::Record,
    ) -> JsResult<usize> {
        let cur_gen = self.generation;
        if self.meta.as_slice()[META_GT_GEN] == cur_gen {
            return Ok(self.meta.as_slice()[META_GT_PLOIDY] as usize);
        }

        let fmt_ptr = rust_htslib::htslib::bcf_get_fmt(
            record.header().as_ptr(),
            record.inner() as *const _ as *mut _,
            self.gt_cstr.as_ptr(),
        );
        if fmt_ptr.is_null() || (*fmt_ptr).p.is_null() {
            let m = self.meta.as_mut_slice();
            m[META_GT_PLOIDY] = 0;
            m[META_GT_GEN] = cur_gen;
            return Ok(0);
        }

        let n_samples = record.sample_count() as usize;
        let ploidy = (*fmt_ptr).n as usize;
        let needed = n_samples * ploidy;
        if needed == 0 {
            let m = self.meta.as_mut_slice();
            m[META_GT_PLOIDY] = 0;
            m[META_GT_GEN] = cur_gen;
            return Ok(0);
        }

        let changed = match &mut self.gt_buf {
            Some(buf) => buf.ensure_capacity(scope, needed),
            None => {
                self.gt_buf = Some(SharedTypedArray::new(scope, needed));
                true
            }
        };

        let buf = self.gt_buf.as_mut().unwrap();
        let mut dst = buf.as_mut_ptr() as *mut c_void;
        let mut ndst = buf.capacity() as i32;
        let orig_dst = dst;
        let ret = rust_htslib::htslib::bcf_get_format_values(
            record.header().as_ptr(),
            record.inner() as *const _ as *mut _,
            self.gt_cstr.as_ptr(),
            &mut dst,
            &mut ndst,
            rust_htslib::htslib::BCF_HT_INT as i32,
        );
        debug_assert_eq!(dst, orig_dst, "htslib must never realloc V8-owned GT buffer");

        if ret <= 0 {
            let m = self.meta.as_mut_slice();
            m[META_GT_PLOIDY] = 0;
            m[META_GT_GEN] = cur_gen;
            return Ok(0);
        }

        if changed {
            let ta: v8::Local<v8::Value> = buf.typed_array_local(scope).into();
            if let Some(ref rt) = self.runtime {
                let tc = std::pin::pin!(v8::TryCatch::new(scope));
                let mut tc = tc.init();
                let set_fn = v8::Local::new(&tc, &rt.set_gt_buf);
                let recv = v8::undefined(&tc).into();
                if set_fn.call(&tc, recv, &[ta]).is_none() {
                    let exc = tc.exception();
                    let msg = tc.message();
                    return Err(format_try_catch(&mut tc, exc, msg));
                }
            }
        }

        let m = self.meta.as_mut_slice();
        m[META_GT_PLOIDY] = ploidy as i32;
        m[META_GT_GEN] = cur_gen;
        Ok(ploidy)
    }

    /// Ensure numeric FORMAT tag `id` is decoded into its `SharedTypedArray` for `record`.
    /// Returns `Ok(n_per_sample)` (`0` if absent on this record).
    unsafe fn load_fmt_inner(
        &mut self,
        scope: &mut v8::PinScope<'_, '_>,
        record: &bcf::Record,
        id: usize,
    ) -> JsResult<usize> {
        let cur_gen = self.generation;
        if self.entries[id].last_gen == cur_gen {
            return Ok(self.entries[id].last_n_per_sample);
        }

        let tag_cstr_ptr = self.entries[id].tag_cstr.as_ptr();
        let fmt_ptr = rust_htslib::htslib::bcf_get_fmt(
            record.header().as_ptr(),
            record.inner() as *const _ as *mut _,
            tag_cstr_ptr,
        );
        if fmt_ptr.is_null() || (*fmt_ptr).p.is_null() {
            self.entries[id].last_gen = cur_gen;
            self.entries[id].last_n_per_sample = 0;
            if let Some(ref mut fn_arr) = self.fmt_n {
                fn_arr.as_mut_slice()[id] = 0;
            }
            if let Some(ref mut fg_arr) = self.fmt_gen {
                fg_arr.as_mut_slice()[id] = cur_gen;
            }
            return Ok(0);
        }

        let n_samples = record.sample_count() as usize;
        let n_per_sample = (*fmt_ptr).n as usize;
        let needed = n_samples * n_per_sample;
        if needed == 0 {
            self.entries[id].last_gen = cur_gen;
            self.entries[id].last_n_per_sample = 0;
            if let Some(ref mut fn_arr) = self.fmt_n {
                fn_arr.as_mut_slice()[id] = 0;
            }
            if let Some(ref mut fg_arr) = self.fmt_gen {
                fg_arr.as_mut_slice()[id] = cur_gen;
            }
            return Ok(0);
        }

        let typ = self.entries[id].typ;
        let changed = match (&mut self.entries[id].buf, typ) {
            (TagBuf::Int(b), TagType::Integer) => b.ensure_capacity(scope, needed),
            (TagBuf::Float(b), TagType::Float) => b.ensure_capacity(scope, needed),
            (slot @ TagBuf::Uninit, TagType::Integer) => {
                *slot = TagBuf::Int(SharedTypedArray::new(scope, needed));
                true
            }
            (slot @ TagBuf::Uninit, TagType::Float) => {
                *slot = TagBuf::Float(SharedTypedArray::new(scope, needed));
                true
            }
            _ => {
                return Err(JsError::new(format!(
                    "unsupported numeric FORMAT type for '{}'",
                    self.entries[id].tag
                )));
            }
        };

        if changed {
            self.entries[id].cached_view = None;
        }

        let (mut dst, mut ndst, ht_type, ta_local) = match &mut self.entries[id].buf {
            TagBuf::Int(b) => (
                b.as_mut_ptr() as *mut c_void,
                b.capacity() as i32,
                rust_htslib::htslib::BCF_HT_INT as i32,
                b.typed_array_local(scope),
            ),
            TagBuf::Float(b) => (
                b.as_mut_ptr() as *mut c_void,
                b.capacity() as i32,
                rust_htslib::htslib::BCF_HT_REAL as i32,
                b.typed_array_local(scope),
            ),
            TagBuf::Uninit => unreachable!(),
        };

        let orig_dst = dst;
        let ret = rust_htslib::htslib::bcf_get_format_values(
            record.header().as_ptr(),
            record.inner() as *const _ as *mut _,
            tag_cstr_ptr,
            &mut dst,
            &mut ndst,
            ht_type,
        );
        debug_assert_eq!(dst, orig_dst, "htslib must never realloc V8-owned FORMAT buffer");

        if ret <= 0 {
            self.entries[id].last_gen = cur_gen;
            self.entries[id].last_n_per_sample = 0;
            if let Some(ref mut fn_arr) = self.fmt_n {
                fn_arr.as_mut_slice()[id] = 0;
            }
            if let Some(ref mut fg_arr) = self.fmt_gen {
                fg_arr.as_mut_slice()[id] = cur_gen;
            }
            return Ok(0);
        }

        if changed {
            if let Some(ref rt) = self.runtime {
                let tc = std::pin::pin!(v8::TryCatch::new(scope));
                let mut tc = tc.init();
                let set_fn = v8::Local::new(&tc, &rt.set_fmt_buf);
                let id_val = v8::Integer::new(&tc, id as i32).into();
                let ta_val: v8::Local<v8::Value> = ta_local.into();
                let recv = v8::undefined(&tc).into();
                if set_fn.call(&tc, recv, &[id_val, ta_val]).is_none() {
                    let exc = tc.exception();
                    let msg = tc.message();
                    return Err(format_try_catch(&mut tc, exc, msg));
                }
            }
        }

        self.entries[id].last_gen = cur_gen;
        self.entries[id].last_n_per_sample = n_per_sample;
        if let Some(ref mut fn_arr) = self.fmt_n {
            fn_arr.as_mut_slice()[id] = n_per_sample as i32;
        }
        if let Some(ref mut fg_arr) = self.fmt_gen {
            fg_arr.as_mut_slice()[id] = cur_gen;
        }
        Ok(n_per_sample)
    }

    // -----------------------------------------------------------------------
    // Entry points called from `variant.rs`
    // -----------------------------------------------------------------------

    /// Zero-copy `variant.genotypes`.
    pub(crate) unsafe fn get_genotypes<'s>(
        cell: &RefCell<Self>,
        scope: &mut v8::PinScope<'s, '_>,
        record: &bcf::Record,
    ) -> Option<v8::Local<'s, v8::Value>> {
        if let Err(e) = Self::ensure_initialized(cell, scope, record.header()) {
            throw_error(scope, &e.message);
            return None;
        }
        let mut b = cell.borrow_mut();
        match b.load_gt_inner(scope, record) {
            Ok(0) => {
                throw_error(scope, "tag GT missing from record");
                None
            }
            Ok(_) => {
                let obj = v8::Local::new(scope, &b.runtime.as_ref().unwrap().gt_array);
                Some(obj.into())
            }
            Err(e) => {
                throw_error(scope, &e.message);
                None
            }
        }
    }

    /// Zero-copy `variant.format(tag)` for numeric (`Integer` / `Float`) FORMAT tags.
    /// Returns `Ok(Some(val))` if handled, `Ok(None)` if `tag` is a non-numeric tag (caller handles).
    pub(crate) unsafe fn get_numeric_format<'s>(
        cell: &RefCell<Self>,
        scope: &mut v8::PinScope<'s, '_>,
        record: &bcf::Record,
        tag: &str,
    ) -> JsResult<Option<v8::Local<'s, v8::Value>>> {
        Self::ensure_initialized(cell, scope, record.header())?;
        let mut b = cell.borrow_mut();
        let Some(&id) = b.name_to_id.get(tag) else {
            return Ok(None);
        };
        let entry_typ = b.entries[id].typ;
        if !matches!(entry_typ, TagType::Integer | TagType::Float) || b.entries[id].is_gt {
            return Ok(None);
        }

        let n_per_sample = match b.load_fmt_inner(scope, record, id)? {
            0 => return Ok(Some(v8::null(scope).into())),
            n => n,
        };

        let n_samples = record.sample_count() as usize;
        let entry = &mut b.entries[id];

        if let Some((cn, ck, ref cached)) = entry.cached_view {
            if cn == n_samples && ck == n_per_sample {
                return Ok(Some(v8::Local::new(scope, cached)));
            }
        }

        // Build and cache the zero-copy view for (n_samples, n_per_sample).
        let view_val: v8::Local<v8::Value> = if matches!(entry.num, TagLength::Fixed(1)) {
            match &entry.buf {
                TagBuf::Int(ta) => ta.view(scope, 0, n_samples).into(),
                TagBuf::Float(ta) => ta.view(scope, 0, n_samples).into(),
                TagBuf::Uninit => unreachable!(),
            }
        } else {
            let arr = v8::Array::new(scope, n_samples as i32);
            for i in 0..n_samples {
                let off = i * n_per_sample;
                let sub: v8::Local<v8::Value> = match &entry.buf {
                    TagBuf::Int(ta) => ta.view(scope, off, n_per_sample).into(),
                    TagBuf::Float(ta) => ta.view(scope, off, n_per_sample).into(),
                    TagBuf::Uninit => unreachable!(),
                };
                arr.set_index(scope, i as u32, sub);
            }
            arr.into()
        };

        let global_view = v8::Global::new(scope, view_val);
        entry.cached_view = Some((n_samples, n_per_sample, global_view));
        Ok(Some(view_val))
    }

    /// Zero-copy `variant.sample(name)`.
    pub(crate) unsafe fn get_sample<'s>(
        cell: &RefCell<Self>,
        scope: &mut v8::PinScope<'s, '_>,
        record: &bcf::Record,
        sample_name: &str,
    ) -> Option<v8::Local<'s, v8::Value>> {
        if let Err(e) = Self::ensure_initialized(cell, scope, record.header()) {
            throw_error(scope, &e.message);
            return None;
        }
        let b = cell.borrow();
        let Some(&sample_id) = b.sample_name_to_id.get(sample_name) else {
            throw_error(scope, &format!("sample '{}' not found in VCF", sample_name));
            return None;
        };
        let list = v8::Local::new(scope, &b.runtime.as_ref().unwrap().sample_list);
        drop(b);
        list.get_index(scope, sample_id as u32)
    }

    /// Zero-copy `variant.samples([fields])`.
    pub(crate) unsafe fn get_samples<'s>(
        cell: &RefCell<Self>,
        scope: &mut v8::PinScope<'s, '_>,
        record: &bcf::Record,
        fields_arg: Option<v8::Local<'_, v8::Value>>,
    ) -> Option<v8::Local<'s, v8::Value>> {
        if let Err(e) = Self::ensure_initialized(cell, scope, record.header()) {
            throw_error(scope, &e.message);
            return None;
        }
        let b = cell.borrow();
        let rt = b.runtime.as_ref().unwrap();
        let Some(fields) = fields_arg else {
            let map = v8::Local::new(scope, &rt.samples_map);
            return Some(map.into());
        };
        if fields.is_null_or_undefined() {
            let map = v8::Local::new(scope, &rt.samples_map);
            return Some(map.into());
        }
        let get_filtered = v8::Local::new(scope, &rt.get_samples_filtered);
        drop(b);
        let recv = v8::undefined(scope).into();
        get_filtered.call(scope, recv, &[fields])
    }
}

// ---------------------------------------------------------------------------
// Internal callbacks for JS -> Rust lazy loading
// ---------------------------------------------------------------------------

unsafe fn bridge_cell<'a>(
    scope: &mut v8::PinScope<'_, '_>,
    args: &v8::FunctionCallbackArguments,
) -> Option<&'a RefCell<FormatBuffers>> {
    let Ok(ext) = v8::Local::<v8::External>::try_from(args.data()) else {
        throw_error(scope, "internal buffer bridge called with invalid data");
        return None;
    };
    let raw = ext.value() as *const RefCell<FormatBuffers>;
    if raw.is_null() {
        throw_error(scope, "internal buffer bridge is no longer valid");
        return None;
    }
    Some(&*raw)
}

fn cb_load_gt(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    _rv: v8::ReturnValue,
) {
    let Some(cell) = (unsafe { bridge_cell(scope, &args) }) else {
        return;
    };
    let mut b = cell.borrow_mut();
    if b.active_record.is_null() {
        throw_error(scope, "variant is only valid during expression evaluation");
        return;
    }
    let record = unsafe { &*b.active_record };
    if let Err(e) = unsafe { b.load_gt_inner(scope, record) } {
        throw_error(scope, &e.message);
    }
}

fn cb_load_fmt(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    _rv: v8::ReturnValue,
) {
    let Some(cell) = (unsafe { bridge_cell(scope, &args) }) else {
        return;
    };
    if args.length() < 1 {
        return;
    }
    let id = match value_to_number(scope, args.get(0)) {
        Ok(n) => n as usize,
        Err(e) => {
            throw_error(scope, &e.message);
            return;
        }
    };
    let mut b = cell.borrow_mut();
    if b.active_record.is_null() {
        throw_error(scope, "variant is only valid during expression evaluation");
        return;
    }
    let record = unsafe { &*b.active_record };
    if id < b.entries.len() {
        if let Err(e) = unsafe { b.load_fmt_inner(scope, record, id) } {
            throw_error(scope, &e.message);
        }
    }
}

fn cb_load_fmt_str(
    scope: &mut v8::PinScope<'_, '_>,
    args: v8::FunctionCallbackArguments,
    mut rv: v8::ReturnValue,
) {
    let Some(cell) = (unsafe { bridge_cell(scope, &args) }) else {
        return;
    };
    if args.length() < 2 {
        return;
    }
    let id = match value_to_number(scope, args.get(0)) {
        Ok(n) => n as usize,
        Err(e) => {
            throw_error(scope, &e.message);
            return;
        }
    };
    let sample_id = match value_to_number(scope, args.get(1)) {
        Ok(n) => n as usize,
        Err(e) => {
            throw_error(scope, &e.message);
            return;
        }
    };
    let b = cell.borrow();
    if b.active_record.is_null() {
        throw_error(scope, "variant is only valid during expression evaluation");
        return;
    }
    let record = unsafe { &*b.active_record };
    let Some(entry) = b.entries.get(id) else {
        return;
    };
    if let Ok(v) = record.format(entry.tag.as_bytes()).string() {
        if matches!(entry.num, TagLength::Fixed(1)) {
            rv.set(v8_str(scope, &String::from_utf8_lossy(v[sample_id])).into());
        } else {
            rv.set_null();
        }
    }
}

// ---------------------------------------------------------------------------
// Standalone (detached) helpers for owned copies created via `variant.copy()`
// ---------------------------------------------------------------------------

const STANDALONE_GT_JS: &str = r#"
(function(gtBuf, nSamples, ploidy) {
  "use strict";
  const VECTOR_END = -2147483647;
  class GTAllele {
    constructor(raw) { this._raw = raw; }
    get phased() {
      if (!(this instanceof GTAllele)) throw new TypeError("GTAllele method called on an object that is not a GTAllele");
      return (this._raw & 1) !== 0;
    }
    get allele() {
      if (!(this instanceof GTAllele)) throw new TypeError("GTAllele method called on an object that is not a GTAllele");
      return this._raw <= 1 ? null : (this._raw >> 1) - 1;
    }
    toString() {
      if (!(this instanceof GTAllele)) throw new TypeError("GTAllele method called on an object that is not a GTAllele");
      return this._raw <= 1 ? "." : String((this._raw >> 1) - 1);
    }
  }
  class Genotype {
    constructor(idx) { this._idx = idx; }
    get alts() {
      if (!(this instanceof Genotype)) throw new TypeError("Genotype method called on an object that is not a Genotype");
      const base = this._idx * ploidy;
      let c = 0;
      for (let j = 0; j < ploidy; j++) {
        const raw = gtBuf[base + j];
        if (raw === VECTOR_END) break;
        if (raw >= 4) c++;
      }
      return c;
    }
    get length() {
      if (!(this instanceof Genotype)) throw new TypeError("Genotype method called on an object that is not a Genotype");
      const base = this._idx * ploidy;
      let n = 0;
      for (let j = 0; j < ploidy; j++) {
        if (gtBuf[base + j] === VECTOR_END) break;
        n++;
      }
      return n;
    }
    toString() {
      if (!(this instanceof Genotype)) throw new TypeError("Genotype method called on an object that is not a Genotype");
      const base = this._idx * ploidy;
      let s = "";
      for (let j = 0; j < ploidy; j++) {
        const raw = gtBuf[base + j];
        if (raw === VECTOR_END) break;
        if (j > 0) s += (raw & 1) !== 0 ? "|" : "/";
        s += raw <= 1 ? "." : String((raw >> 1) - 1);
      }
      return s;
    }
  }
  const handler = {
    get(target, prop, receiver) {
      if (typeof prop === "string") {
        const c0 = prop.charCodeAt(0);
        if (c0 >= 48 && c0 <= 57) {
          const j = prop >>> 0;
          if (String(j) === prop) {
            if (j >= ploidy) return undefined;
            const base = target._idx * ploidy;
            for (let k = 0; k <= j; k++) {
              if (gtBuf[base + k] === VECTOR_END) return undefined;
            }
            return new GTAllele(gtBuf[base + j]);
          }
        }
      }
      return Reflect.get(target, prop, receiver);
    },
  };
  const out = new Array(nSamples);
  for (let i = 0; i < nSamples; i++) out[i] = new Proxy(new Genotype(i), handler);
  return out;
})
"#;

/// Standalone `genotypes` array for an owned `variant.copy()` record.
pub(crate) fn standalone_genotypes<'s>(
    scope: &mut v8::PinScope<'s, '_>,
    record: &bcf::Record,
) -> Option<v8::Local<'s, v8::Value>> {
    let v = match record.format(b"GT").integer() {
        Ok(v) => v,
        Err(e) => {
            throw_error(scope, &e.to_string());
            return None;
        }
    };
    let n_samples = v.len();
    let ploidy = if n_samples > 0 { v[0].len() } else { 0 };
    let mut flat = Vec::with_capacity(n_samples * ploidy);
    for row in v.iter() {
        flat.extend_from_slice(row);
    }
    let gt_ta = make_typed_array_from_slice(scope, &flat);
    let factory_val = match eval_script(scope, STANDALONE_GT_JS, Some("vcfexpress:standalone_gt.js"))
    {
        Ok(v) => v,
        Err(e) => {
            throw_error(scope, &e.message);
            return None;
        }
    };
    let Ok(factory_fn) = v8::Local::<v8::Function>::try_from(factory_val) else {
        throw_error(scope, "standalone GT runtime did not return a function");
        return None;
    };
    let args: [v8::Local<v8::Value>; 3] = [
        gt_ta.into(),
        v8::Integer::new(scope, n_samples as i32).into(),
        v8::Integer::new(scope, ploidy as i32).into(),
    ];
    let recv = v8::undefined(scope).into();
    factory_fn.call(scope, recv, &args)
}

/// Standalone `format(tag)` for numeric FORMAT tags on an owned `variant.copy()` record.
pub(crate) fn standalone_numeric_format<'s>(
    scope: &mut v8::PinScope<'s, '_>,
    record: &bcf::Record,
    tag: &str,
    typ: TagType,
    num: TagLength,
) -> v8::Local<'s, v8::Value> {
    let fmt = record.format(tag.as_bytes());
    match typ {
        TagType::Integer => match fmt.integer() {
            Ok(v) => {
                if matches!(num, TagLength::Fixed(1)) {
                    let vals: Vec<i32> = v.iter().map(|s| s[0]).collect();
                    make_typed_array_from_slice(scope, &vals).into()
                } else {
                    let arr = v8::Array::new(scope, v.len() as i32);
                    for (i, row) in v.iter().enumerate() {
                        let ta = make_typed_array_from_slice(scope, row);
                        arr.set_index(scope, i as u32, ta.into());
                    }
                    arr.into()
                }
            }
            Err(_) => v8::null(scope).into(),
        },
        TagType::Float => match fmt.float() {
            Ok(v) => {
                if matches!(num, TagLength::Fixed(1)) {
                    let vals: Vec<f32> = v.iter().map(|s| s[0]).collect();
                    make_typed_array_from_slice(scope, &vals).into()
                } else {
                    let arr = v8::Array::new(scope, v.len() as i32);
                    for (i, row) in v.iter().enumerate() {
                        let ta = make_typed_array_from_slice(scope, row);
                        arr.set_index(scope, i as u32, ta.into());
                    }
                    arr.into()
                }
            }
            Err(_) => v8::null(scope).into(),
        },
        _ => v8::null(scope).into(),
    }
}

fn populate_standalone_sample_obj<'s>(
    scope: &mut v8::PinScope<'s, '_>,
    record: &bcf::Record,
    sample_id: usize,
    requested: Option<&[String]>,
) -> v8::Local<'s, v8::Object> {
    let obj = v8::Object::new(scope);
    for r in record.header().header_records().iter() {
        let bcf::header::HeaderRecord::Format { values, .. } = r else {
            continue;
        };
        let Some(tag) = values.get("ID") else {
            continue;
        };
        let is_gt = tag == "GT";
        if !is_gt {
            if let Some(req) = requested {
                if !req.iter().any(|x| x == tag) {
                    continue;
                }
            }
        }
        let Ok((typ, num)) = record.header().format_type(tag.as_bytes()) else {
            continue;
        };
        let fmt = record.format(tag.as_bytes());
        match (typ, is_gt) {
            (TagType::Integer, _) | (TagType::String, true) => {
                let Ok(v) = fmt.integer() else { continue };
                if is_gt {
                    let mut gt_vals: Vec<v8::Local<v8::Value>> = Vec::new();
                    let mut phase_vals: Vec<v8::Local<v8::Value>> = Vec::new();
                    let mut alts = 0i32;
                    for &raw in v[sample_id] {
                        if raw == rust_htslib::htslib::bcf_int32_vector_end {
                            break;
                        }
                        let ga = GenotypeAllele::from(raw);
                        phase_vals.push(
                            v8::Boolean::new(
                                scope,
                                matches!(
                                    ga,
                                    GenotypeAllele::Phased(_) | GenotypeAllele::PhasedMissing
                                ),
                            )
                            .into(),
                        );
                        match ga {
                            GenotypeAllele::Phased(i) | GenotypeAllele::Unphased(i) => {
                                if i > 0 {
                                    alts += 1;
                                }
                                gt_vals.push(v8::Integer::new(scope, i).into());
                            }
                            GenotypeAllele::PhasedMissing | GenotypeAllele::UnphasedMissing => {
                                gt_vals.push(v8::null(scope).into());
                            }
                        }
                    }
                    let gt_arr = v8::Array::new_with_elements(scope, &gt_vals);
                    let ph_arr = v8::Array::new_with_elements(scope, &phase_vals);
                    let k_gt = v8_str(scope, "GT");
                    let k_phase = v8_str(scope, "phase");
                    let k_alts = v8_str(scope, "alts");
                    let v_alts = v8::Integer::new(scope, alts);
                    obj.set(scope, k_gt.into(), gt_arr.into());
                    obj.set(scope, k_phase.into(), ph_arr.into());
                    obj.set(scope, k_alts.into(), v_alts.into());
                } else {
                    let val: v8::Local<v8::Value> = if matches!(num, TagLength::Fixed(1)) {
                        v8::Integer::new(scope, v[sample_id][0]).into()
                    } else {
                        make_typed_array_from_slice(scope, v[sample_id]).into()
                    };
                    let k = v8_str(scope, tag);
                    obj.set(scope, k.into(), val);
                }
            }
            (TagType::Float, _) => {
                let Ok(v) = fmt.float() else { continue };
                let val: v8::Local<v8::Value> = if matches!(num, TagLength::Fixed(1)) {
                    v8::Number::new(scope, f64::from(v[sample_id][0])).into()
                } else {
                    make_typed_array_from_slice(scope, v[sample_id]).into()
                };
                let k = v8_str(scope, tag);
                obj.set(scope, k.into(), val);
            }
            (TagType::String, _) => {
                let Ok(v) = fmt.string() else { continue };
                let val: v8::Local<v8::Value> = if matches!(num, TagLength::Fixed(1)) {
                    v8_str(scope, &String::from_utf8_lossy(v[sample_id])).into()
                } else {
                    v8::null(scope).into()
                };
                let k = v8_str(scope, tag);
                obj.set(scope, k.into(), val);
            }
            _ => {}
        }
    }
    obj
}

/// Standalone `sample(name)` for an owned `variant.copy()` record.
pub(crate) fn standalone_sample<'s>(
    scope: &mut v8::PinScope<'s, '_>,
    record: &bcf::Record,
    sample_name: &str,
) -> Option<v8::Local<'s, v8::Value>> {
    let Some(sample_id) = record.header().sample_id(sample_name.as_bytes()) else {
        throw_error(scope, &format!("sample '{}' not found in VCF", sample_name));
        return None;
    };
    Some(populate_standalone_sample_obj(scope, record, sample_id, None).into())
}

/// Standalone `samples([fields])` for an owned `variant.copy()` record.
pub(crate) fn standalone_samples<'s>(
    scope: &mut v8::PinScope<'s, '_>,
    record: &bcf::Record,
    fields_arg: Option<v8::Local<'_, v8::Value>>,
) -> Option<v8::Local<'s, v8::Value>> {
    let requested: Option<Vec<String>> = match fields_arg {
        None => None,
        Some(v) if v.is_null_or_undefined() => None,
        Some(v) if v.is_array() => match value_to_string_vec(scope, v) {
            Ok(list) => Some(list),
            Err(e) => {
                throw_error(scope, &e.message);
                return None;
            }
        },
        Some(v) if v.is_object() => {
            let obj = v8::Local::<v8::Object>::try_from(v).ok()?;
            let names = obj.get_own_property_names(scope, Default::default())?;
            let count = names.length();
            let mut out = Vec::with_capacity(count as usize);
            for i in 0..count {
                let key_val = names.get_index(scope, i)?;
                let pv = obj.get(scope, key_val)?;
                if value_to_bool(scope, pv) {
                    if let Some(ks) = key_val.to_string(scope) {
                        out.push(ks.to_rust_string_lossy(scope));
                    }
                }
            }
            Some(out)
        }
        Some(_) => {
            throw_error(
                scope,
                "variant.samples(fields) expects an array of field names or an object",
            );
            return None;
        }
    };

    let map = v8::Object::new(scope);
    for (sample_id, sample_bytes) in record.header().samples().iter().enumerate() {
        let sobj =
            populate_standalone_sample_obj(scope, record, sample_id, requested.as_deref());
        let name = String::from_utf8_lossy(sample_bytes);
        let k = v8_str(scope, &name);
        map.set(scope, k.into(), sobj.into());
    }
    Some(map.into())
}

#[cfg(test)]
mod tests {
    use crate::engine::Engine;
    use rust_htslib::bcf;
    use rust_htslib::bcf::record::GenotypeAllele;

    fn make_multi_record_vcf(path: &str) -> (bcf::Writer, Vec<bcf::Record>) {
        let mut header = bcf::Header::new();
        header.push_record(br#"##contig=<ID=chr1,length=10000>"#);
        header.push_record(br#"##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">"#);
        header.push_record(br#"##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">"#);
        header.push_record(br#"##FORMAT=<ID=GQ,Number=1,Type=Float,Description="Qual">"#);
        header.push_record(br#"##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic Depths">"#);
        header.push_sample(b"NA12878");
        header.push_sample(b"NA12879");

        let vcf = bcf::Writer::from_path(path, &header, true, bcf::Format::Vcf).unwrap();

        // Record 0: biallelic (AD len=2), diploid GT (0|1, 1/1), DP & GQ present
        let mut r0 = vcf.empty_record();
        r0.set_rid(Some(vcf.header().name2rid(b"chr1").unwrap()));
        r0.set_pos(10);
        r0.set_alleles(&[b"A", b"G"]).unwrap();
        r0.push_genotypes(&[
            GenotypeAllele::Unphased(0),
            GenotypeAllele::Phased(1),
            GenotypeAllele::Unphased(1),
            GenotypeAllele::Unphased(1),
        ])
        .unwrap();
        r0.push_format_integer(b"DP", &[11, 22]).unwrap();
        r0.push_format_float(b"GQ", &[30.5, 40.5]).unwrap();
        r0.push_format_integer(b"AD", &[5, 6, 0, 22]).unwrap();

        // Record 1: multiallelic (AD len=3 -> forces buffer grow!), DP absent, missing GT
        let mut r1 = vcf.empty_record();
        r1.set_rid(Some(vcf.header().name2rid(b"chr1").unwrap()));
        r1.set_pos(20);
        r1.set_alleles(&[b"A", b"G", b"T"]).unwrap();
        r1.push_genotypes(&[
            GenotypeAllele::UnphasedMissing,
            GenotypeAllele::UnphasedMissing,
            GenotypeAllele::Unphased(2),
            GenotypeAllele::Phased(1),
        ])
        .unwrap();
        r1.push_format_float(b"GQ", &[55.0, 65.0]).unwrap();
        r1.push_format_integer(b"AD", &[1, 2, 3, 4, 5, 6]).unwrap();

        // Record 2: back to biallelic (AD len=2 -> shrinks view), DP present again
        let mut r2 = vcf.empty_record();
        r2.set_rid(Some(vcf.header().name2rid(b"chr1").unwrap()));
        r2.set_pos(30);
        r2.set_alleles(&[b"C", b"T"]).unwrap();
        r2.push_genotypes(&[
            GenotypeAllele::Unphased(0),
            GenotypeAllele::Unphased(0),
            GenotypeAllele::Unphased(0),
            GenotypeAllele::Unphased(1),
        ])
        .unwrap();
        r2.push_format_integer(b"DP", &[99, 100]).unwrap();
        r2.push_format_integer(b"AD", &[90, 9, 50, 50]).unwrap();

        (vcf, vec![r0, r1, r2])
    }

    #[test]
    fn test_gts_expression() {
        let tmp_path = "_test_gts_buffers.bcf";
        let (vcf, mut recs) = make_multi_record_vcf(tmp_path);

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
        assert_eq!(
            engine.eval_string(&expr, &mut recs[0]).unwrap(),
            "0|1 0 1 1 true 1 len=2"
        );
        // Record 1 has ./. and 2|1
        assert_eq!(
            engine.eval_string(&expr, &mut recs[1]).unwrap(),
            "./. . . 0 false null len=2"
        );

        let arr_expr = engine
            .compile("Array.from(variant.genotypes, g => g.alts).join(',')")
            .unwrap();
        assert_eq!(engine.eval_string(&arr_expr, &mut recs[0]).unwrap(), "1,2");
        assert_eq!(engine.eval_string(&arr_expr, &mut recs[1]).unwrap(), "0,2");
        assert_eq!(engine.eval_string(&arr_expr, &mut recs[2]).unwrap(), "0,1");

        let _ = std::fs::remove_file(tmp_path);
    }

    #[test]
    fn test_format_zero_copy_growth_missing_and_slice() {
        let tmp_path = "_test_fmt_growth.vcf";
        let (vcf, mut recs) = make_multi_record_vcf(tmp_path);

        let mut engine = Engine::builder(vcf.header()).build().unwrap();

        // DP is an Int32Array; .slice() preserves values across records.
        let save_dp = engine
            .compile(
                r#"
                const dp = variant.format("DP");
                globalThis.savedDp = dp.slice();
                return `${ArrayBuffer.isView(dp)} ${dp[0]},${dp[1]}`;
                "#,
            )
            .unwrap();
        assert_eq!(
            engine.eval_string(&save_dp, &mut recs[0]).unwrap(),
            "true 11,22"
        );

        // Record 1: DP is absent -> format("DP") is null, sample.DP is undefined, savedDp intact.
        let check_missing = engine
            .compile(
                r#"
                const dp = variant.format("DP");
                const s0 = variant.sample("NA12878");
                return `${dp === null} ${s0.DP === undefined} ${globalThis.savedDp[0]},${globalThis.savedDp[1]}`;
                "#,
            )
            .unwrap();
        assert_eq!(
            engine.eval_string(&check_missing, &mut recs[1]).unwrap(),
            "true true 11,22"
        );

        // Record 2: DP returns again.
        let check_dp2 = engine
            .compile(r#"const dp = variant.format("DP"); return `${dp[0]},${dp[1]}`;"#)
            .unwrap();
        assert_eq!(
            engine.eval_string(&check_dp2, &mut recs[2]).unwrap(),
            "99,100"
        );

        // Multi-value AD: len=2 -> len=3 (buffer grow) -> len=2 (shrink view).
        let check_ad = engine
            .compile(
                r#"
                const ad = variant.format("AD");
                return ad.map(a => Array.from(a).join(":")).join("|");
                "#,
            )
            .unwrap();
        assert_eq!(
            engine.eval_string(&check_ad, &mut recs[0]).unwrap(),
            "5:6|0:22"
        );
        assert_eq!(
            engine.eval_string(&check_ad, &mut recs[1]).unwrap(),
            "1:2:3|4:5:6"
        );
        assert_eq!(
            engine.eval_string(&check_ad, &mut recs[2]).unwrap(),
            "90:9|50:50"
        );

        // Sample Proxy keys & JSON serialization work cleanly.
        let keys_expr = engine
            .compile(
                r#"
                const s = variant.sample("NA12878");
                return JSON.stringify(Object.keys(s).sort());
                "#,
            )
            .unwrap();
        assert_eq!(
            engine.eval_string(&keys_expr, &mut recs[0]).unwrap(),
            r#"["AD","DP","GQ","GT","alts","phase"]"#
        );
        // Record 1 has no DP.
        assert_eq!(
            engine.eval_string(&keys_expr, &mut recs[1]).unwrap(),
            r#"["AD","GQ","GT","alts","phase"]"#
        );

        let _ = std::fs::remove_file(tmp_path);
    }

    #[test]
    fn test_stashed_sample_throws_outside_eval() {
        let tmp_path = "_test_stashed_sample.vcf";
        let (vcf, mut recs) = make_multi_record_vcf(tmp_path);

        let mut engine = Engine::builder(vcf.header()).build().unwrap();
        let stash = engine
            .compile(r#"globalThis.leakedSample = variant.sample("NA12878"); return true;"#)
            .unwrap();
        assert!(engine.eval_bool(&stash, &mut recs[0]).unwrap());

        // Reading a field not yet loaded on the stashed sample outside eval must error cleanly.
        let err = engine.exec("globalThis.leakedSample.DP").unwrap_err();
        assert!(
            err.to_string()
                .contains("only valid during expression evaluation"),
            "unexpected error: {}",
            err
        );

        let _ = std::fs::remove_file(tmp_path);
    }

    #[test]
    fn test_variant_copy_persists_across_records_and_outside_eval() {
        let tmp_path = "_test_variant_copy.vcf";
        let (vcf, mut recs) = make_multi_record_vcf(tmp_path);

        let mut engine = Engine::builder(vcf.header()).build().unwrap();

        // Copy record 0 into a global variable.
        let save_copy = engine
            .compile("globalThis.prev = variant.copy(); return variant.pos;")
            .unwrap();
        assert_eq!(engine.eval_i64(&save_copy, &mut recs[0]).unwrap(), 10);

        // Evaluate record 2 while comparing against `prev` (record 0) without clobbering live buffers.
        let compare = engine
            .compile(
                r#"
                const prev = globalThis.prev;
                const liveDp = variant.format("DP");
                const prevDp = prev.format("DP");
                const liveAd = variant.format("AD");
                const prevAd = prev.format("AD");
                const prevGt = prev.genotypes;
                const liveGt = variant.genotypes;
                const prevS0 = prev.sample("NA12878");
                const prevSamples = prev.samples(["DP"]);
                return [
                    `${prev.chrom}:${prev.pos}:${prev.REF}>${prev.ALT[0]}`,
                    `dp=${prevDp[0]},${prevDp[1]}|${liveDp[0]},${liveDp[1]}`,
                    `ad=${prevAd[0][0]}:${prevAd[0][1]}|${liveAd[0][0]}:${liveAd[0][1]}`,
                    `gt=${prevGt[0]}(${prevGt[0].alts})|${liveGt[0]}(${liveGt[0].alts})`,
                    `s0=${prevS0.DP},${prevS0.GQ},${prevS0.alts},${prevS0.AD[1]}`,
                    `sf=${prevSamples.NA12878.DP},${prevSamples.NA12878.GQ === undefined}`,
                ].join(" ");
                "#,
            )
            .unwrap();
        assert_eq!(
            engine.eval_string(&compare, &mut recs[2]).unwrap(),
            "chr1:10:A>G dp=11,22|99,100 ad=5:6|90:9 gt=0|1(1)|0/0(0) s0=11,30.5,1,6 sf=11,true"
        );

        // Mutating the copy does not affect the live record, and the copy works outside `eval()`.
        engine
            .exec("globalThis.prev.pos = 777; globalThis.prev.id = 'rs999';")
            .unwrap();
        assert_eq!(recs[0].pos(), 10);
        let check_outside = engine
            .compile("return `${globalThis.prev.pos}:${globalThis.prev.id}:${globalThis.prev.format('DP')[0]}`;")
            .unwrap();
        assert_eq!(
            engine.eval_string(&check_outside, &mut recs[1]).unwrap(),
            "777:rs999:11"
        );

        let _ = std::fs::remove_file(tmp_path);
    }
}
