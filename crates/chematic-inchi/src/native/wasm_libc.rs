//! The parts of the C library that the IUPAC InChI sources need on
//! `wasm32-unknown-unknown` and that are best written in Rust: memory
//! allocation (through Rust's allocator), math (through `libm`), `strtod`
//! (through Rust's correctly rounded parser), `clock`, and the printing of
//! floating-point numbers. The rest lives in `wasm-libc/libc.c`.
//!
//! Every symbol carries a `chematic_wasm_` prefix (the shim headers map the C
//! names onto them), so nothing here replaces a symbol that Rust's standard
//! library or other crates link to.

use std::alloc::{Layout, alloc, alloc_zeroed, dealloc, realloc as rust_realloc};
use std::ffi::{c_char, c_int, c_void};

use super::c_format::{float_prefix, format_double};

/// Every block starts with a header that records its size, so `free` and
/// `realloc` can rebuild the layout. 16 bytes keeps C's alignment guarantee.
const HEADER: usize = 16;

fn layout(size: usize) -> Option<Layout> {
    Layout::from_size_align(size.checked_add(HEADER)?, HEADER).ok()
}

unsafe fn finish(block: *mut u8, size: usize) -> *mut c_void {
    if block.is_null() {
        return std::ptr::null_mut();
    }
    // SAFETY: `block` holds at least HEADER bytes, aligned to 16.
    unsafe {
        (block as *mut usize).write(size);
        block.add(HEADER) as *mut c_void
    }
}

unsafe fn header(p: *mut c_void) -> (*mut u8, usize) {
    // SAFETY: `p` came from `finish`, so its header sits HEADER bytes before.
    unsafe {
        let block = (p as *mut u8).sub(HEADER);
        (block, (block as *const usize).read())
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn chematic_wasm_malloc(size: usize) -> *mut c_void {
    match layout(size) {
        // SAFETY: the layout has a non-zero size.
        Some(l) => unsafe { finish(alloc(l), size) },
        None => std::ptr::null_mut(),
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn chematic_wasm_calloc(n: usize, size: usize) -> *mut c_void {
    match n
        .checked_mul(size)
        .and_then(|total| Some((total, layout(total)?)))
    {
        // SAFETY: the layout has a non-zero size.
        Some((total, l)) => unsafe { finish(alloc_zeroed(l), total) },
        None => std::ptr::null_mut(),
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn chematic_wasm_free(p: *mut c_void) {
    if p.is_null() {
        return;
    }
    // SAFETY: `p` came from malloc, calloc or realloc above.
    unsafe {
        let (block, size) = header(p);
        dealloc(block, layout(size).expect("layout of a live block"));
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn chematic_wasm_realloc(p: *mut c_void, size: usize) -> *mut c_void {
    if p.is_null() {
        // SAFETY: plain allocation.
        return unsafe { chematic_wasm_malloc(size) };
    }
    let Some(new) = layout(size) else {
        return std::ptr::null_mut();
    };
    // SAFETY: `p` came from malloc, calloc or realloc above.
    unsafe {
        let (block, old) = header(p);
        let old = layout(old).expect("layout of a live block");
        finish(rust_realloc(block, old, new.size()), size)
    }
}

macro_rules! math {
    ($($name:ident($($arg:ident),*)),* $(,)?) => {$(
        // Prefixed, so these never replace the math symbols Rust's own
        // f64 methods link to (that would change chematic's 3D results).
        #[unsafe(export_name = concat!("chematic_wasm_", stringify!($name)))]
        pub extern "C" fn $name($($arg: f64),*) -> f64 {
            libm::$name($($arg),*)
        }
    )*};
}

math!(
    atan2(y, x),
    atan(x),
    acos(x),
    asin(x),
    cos(x),
    sin(x),
    tan(x),
    exp(x),
    log(x),
    log10(x),
    pow(x, y),
    sqrt(x),
    fabs(x),
    floor(x),
    ceil(x),
    round(x),
    trunc(x),
    fmod(x, y),
);

/// The InChI library times itself; no clock is needed for its results.
#[unsafe(no_mangle)]
pub extern "C" fn chematic_wasm_clock() -> std::ffi::c_long {
    0
}

/// # Safety
/// `s` must be a NUL-terminated string; `end`, if not null, must be writable.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn chematic_wasm_strtod(s: *const c_char, end: *mut *mut c_char) -> f64 {
    // SAFETY: the caller passes a C string.
    let bytes = unsafe { std::ffi::CStr::from_ptr(s) }.to_bytes();
    let space = bytes
        .iter()
        .take_while(|c| matches!(c, b' ' | b'\t'..=b'\r'))
        .count();
    let len = float_prefix(&bytes[space..]);
    let value = if len == 0 {
        0.0
    } else {
        std::str::from_utf8(&bytes[space..space + len])
            .ok()
            .and_then(|t| t.parse::<f64>().ok())
            .unwrap_or(0.0)
    };
    if !end.is_null() {
        let used = if len == 0 { 0 } else { space + len };
        // SAFETY: the caller allows writing `end`.
        unsafe { *end = s.add(used) as *mut c_char };
    }
    value
}

/// # Safety
/// `buf` must be writable for `cap` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn chematic_wasm_format_double(
    buf: *mut c_char,
    cap: usize,
    v: f64,
    conv: c_int,
    precision: c_int,
    alternate: c_int,
) -> usize {
    let text = format_double(v, conv as u8, precision.max(0) as usize, alternate != 0);
    let n = text.len().min(cap);
    // SAFETY: the caller allows `cap` bytes.
    unsafe { std::ptr::copy_nonoverlapping(text.as_ptr(), buf as *mut u8, n) };
    text.len()
}
