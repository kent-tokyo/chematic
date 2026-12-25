//! Shared constructors for the `io::Error` values returned by snapshot and
//! segmented searches. Returning closures keeps each call site on one
//! expression instead of repeating an inline closure per error path.

use std::io;

/// Error for a failed `try_reserve` (or any other allocation-like failure).
pub(crate) fn alloc_error<E>(message: &'static str) -> impl FnOnce(E) -> io::Error {
    move |_| io::Error::other(message)
}

/// `InvalidInput` error for an `Option` that came back empty.
pub(crate) fn input_error(message: &'static str) -> impl FnOnce() -> io::Error {
    move || io::Error::new(io::ErrorKind::InvalidInput, message)
}

/// `InvalidData` error replacing any conversion error.
#[cfg(feature = "snapshot")]
pub(crate) fn data_error_from<E>(message: &'static str) -> impl FnOnce(E) -> io::Error {
    move |_| io::Error::new(io::ErrorKind::InvalidData, message)
}
