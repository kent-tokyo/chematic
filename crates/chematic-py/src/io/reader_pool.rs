//! Threads for readers that parse ahead.
//!
//! The readers do not use rayon's global pool: a process forked after the pool
//! started (`multiprocessing` with "fork", a PyTorch `DataLoader`) inherits no
//! worker threads and would wait on them forever. Here a child process gets a
//! pool of its own.
//!
//! The pool's lock is only ever tried: a process forked while another thread
//! held it inherits it held, with no thread to release it, and reads on one
//! thread instead. Modelled in `formal/tla/ReaderPool.tla`.

use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc::{Receiver, channel};
use std::sync::{Arc, Mutex};

use pyo3::prelude::*;
use pyo3::types::{PyCFunction, PyDict};
use rayon::prelude::*;
use rayon::{ThreadPool, ThreadPoolBuilder};

/// Parsing can recurse deeply on very large molecules.
const STACK_BYTES: usize = 16 << 20;

static POOL: Mutex<Option<(u32, Option<Arc<ThreadPool>>)>> = Mutex::new(None);

fn pool() -> Option<Arc<ThreadPool>> {
    let process = std::process::id();
    let mut slot = POOL.try_lock().ok()?;
    match slot.as_ref() {
        Some((owner, pool)) if *owner == process => pool.clone(),
        _ => {
            // A parent's pool is leaked: dropping it would signal threads that
            // do not exist in this process.
            if let Some((_, Some(inherited))) = slot.take() {
                std::mem::forget(inherited);
            }
            let pool = ThreadPoolBuilder::new()
                .stack_size(STACK_BYTES)
                .build()
                .ok()
                .filter(|pool| pool.current_num_threads() > 1)
                .map(Arc::new);
            *slot = Some((process, pool.clone()));
            pool
        }
    }
}

/// `items.map(parse)` in order, on several threads when that can help.
pub(super) fn map_in_order<T: Send, U: Send>(
    items: Vec<T>,
    parse: impl Fn(T) -> U + Sync + Send,
) -> Vec<U> {
    match pool().filter(|_| items.len() > 1) {
        Some(pool) => pool.install(|| items.into_par_iter().map(parse).collect()),
        None => items.into_iter().map(parse).collect(),
    }
}

/// Batches being parsed in the background.
static IN_FLIGHT: AtomicUsize = AtomicUsize::new(0);

struct InFlight;

impl Drop for InFlight {
    fn drop(&mut self) {
        IN_FLIGHT.fetch_sub(1, Ordering::SeqCst);
    }
}

/// `items.map(parse)` under way while the caller does something else.
pub(super) struct Ahead<T, U> {
    items: Arc<Vec<T>>,
    parse: fn(&T) -> U,
    /// The process that started the work, and where its result arrives.
    running: Option<(u32, Mutex<Receiver<Vec<U>>>)>,
}

impl<T: Send + Sync + 'static, U: Send + 'static> Ahead<T, U> {
    pub(super) fn start(items: Vec<T>, parse: fn(&T) -> U) -> Self {
        let items = Arc::new(items);
        let running = pool().map(|pool| {
            let (sender, receiver) = channel();
            let work = Arc::clone(&items);
            IN_FLIGHT.fetch_add(1, Ordering::SeqCst);
            let counted = InFlight;
            pool.spawn(move || {
                let _counted = counted;
                // A panic drops the sender, and `take` repeats the work on the
                // caller's thread, where it surfaces as an exception.
                let done = catch_unwind(AssertUnwindSafe(|| work.par_iter().map(parse).collect()));
                if let Ok(done) = done {
                    let _ = sender.send(done);
                }
            });
            (std::process::id(), Mutex::new(receiver))
        });
        Self {
            items,
            parse,
            running,
        }
    }

    pub(super) fn take(self) -> Vec<U> {
        match self.running {
            Some((owner, receiver)) if owner == std::process::id() => {
                if let Ok(Ok(done)) = receiver.into_inner().map(|receiver| receiver.recv()) {
                    return done;
                }
            }
            // A forked child has no thread that would send, and the channel
            // may be mid-send: leave it alone.
            Some((_, receiver)) => std::mem::forget(receiver),
            None => {}
        }
        self.items.iter().map(self.parse).collect()
    }
}

/// Wait until no batch is being parsed.
fn wait_for_readers(py: Python<'_>) {
    py.detach(|| {
        while IN_FLIGHT.load(Ordering::SeqCst) > 0 {
            std::thread::sleep(std::time::Duration::from_micros(50));
        }
    });
}

/// Let background parsing finish before `os.fork`, so that a child does not
/// inherit a worker stopped halfway.
pub(super) fn wait_before_fork(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let os = m.py().import("os")?;
    if let Ok(register) = os.getattr("register_at_fork") {
        let hooks = PyDict::new(m.py());
        // A closure, so that the hook adds no function to the module.
        let wait =
            PyCFunction::new_closure(m.py(), None, None, |args, _| wait_for_readers(args.py()))?;
        hooks.set_item("before", wait)?;
        register.call((), Some(&hooks))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What a child forked while the pool was being built inherits.
    #[test]
    fn a_held_lock_does_not_block_a_read() {
        let held = POOL.lock().unwrap();
        let (done, result) = std::sync::mpsc::channel();
        std::thread::spawn(move || done.send(map_in_order(vec![1, 2, 3], |n| n * 2)));
        let parsed = result.recv_timeout(std::time::Duration::from_secs(30));
        drop(held);
        assert_eq!(
            parsed.expect("the read must not wait for the lock"),
            [2, 4, 6]
        );
    }
}
