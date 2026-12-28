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
//!
//! The reading thread waits for a background batch on a condition variable and
//! never parks: on macOS a parked thread waits on a libdispatch semaphore, and
//! a forked child that reuses its parent's traps (SIGTRAP).
//!
//! A fork waits for batches being parsed in the background and keeps new ones
//! off the pool until it is done; the child starts its counts afresh. Modelled
//! in `formal/tla/ReaderAhead.tla`.

use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex};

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

/// Forks under way in this process. Readers do not hold the GIL, so without
/// this one could start a batch between a fork's wait and the fork itself.
static FORKS: AtomicUsize = AtomicUsize::new(0);

struct InFlight;

impl Drop for InFlight {
    fn drop(&mut self) {
        IN_FLIGHT.fetch_sub(1, Ordering::SeqCst);
    }
}

/// `None` while parsing; `Some(None)` if parsing panicked.
struct Slot<U> {
    result: Mutex<Option<Option<Vec<U>>>>,
    ready: Condvar,
}

/// The worker's end. Dropping it unfilled, as a panic does, still wakes the
/// reader.
struct Outbox<U> {
    slot: Arc<Slot<U>>,
}

impl<U> Outbox<U> {
    fn fill(&self, result: Option<Vec<U>>) {
        if let Ok(mut slot) = self.slot.result.lock() {
            slot.get_or_insert(result);
            self.slot.ready.notify_all();
        }
    }
}

impl<U> Drop for Outbox<U> {
    fn drop(&mut self) {
        self.fill(None);
    }
}

/// Where a batch's result arrives, in the process that started it.
struct Inbox<U> {
    owner: u32,
    slot: Option<Arc<Slot<U>>>,
}

impl<U> Inbox<U> {
    fn new() -> (Outbox<U>, Self) {
        let slot = Arc::new(Slot {
            result: Mutex::new(None),
            ready: Condvar::new(),
        });
        let inbox = Self {
            owner: std::process::id(),
            slot: Some(Arc::clone(&slot)),
        };
        (Outbox { slot }, inbox)
    }

    /// The result; `None` if parsing panicked or happens in another process.
    fn wait(mut self) -> Option<Vec<U>> {
        if self.owner != std::process::id() {
            return None;
        }
        let slot = self.slot.take()?;
        let result = slot.result.lock().ok()?;
        let mut result = slot.ready.wait_while(result, |r| r.is_none()).ok()?;
        result.take().flatten()
    }
}

impl<U> Drop for Inbox<U> {
    fn drop(&mut self) {
        // A forked child has no thread that would finish the parse, and the
        // lock or condition variable may be in use: leak them.
        if self.owner != std::process::id() {
            std::mem::forget(self.slot.take());
        }
    }
}

/// `items.map(parse)` under way while the caller does something else.
pub(super) struct Ahead<T, U> {
    items: Arc<Vec<T>>,
    parse: fn(&T) -> U,
    running: Option<Inbox<U>>,
}

impl<T: Send + Sync + 'static, U: Send + 'static> Ahead<T, U> {
    pub(super) fn start(items: Vec<T>, parse: fn(&T) -> U) -> Self {
        let items = Arc::new(items);
        let running = pool().and_then(|pool| {
            // Counted before looking at `FORKS`, as a fork raises `FORKS`
            // before looking at the count: one of the two sees the other.
            IN_FLIGHT.fetch_add(1, Ordering::SeqCst);
            let counted = InFlight;
            if FORKS.load(Ordering::SeqCst) > 0 {
                return None;
            }
            let (outbox, inbox) = Inbox::new();
            let work = Arc::clone(&items);
            pool.spawn(move || {
                let _counted = counted;
                // After a panic `take` repeats the work on the caller's
                // thread, where it surfaces as an exception.
                let done = catch_unwind(AssertUnwindSafe(|| work.par_iter().map(parse).collect()));
                outbox.fill(done.ok());
            });
            Some(inbox)
        });
        Self {
            items,
            parse,
            running,
        }
    }

    pub(super) fn take(self) -> Vec<U> {
        if let Some(done) = self.running.and_then(Inbox::wait) {
            return done;
        }
        self.items.iter().map(self.parse).collect()
    }
}

/// Keep new batches off the pool and wait until none is being parsed.
fn before_fork(py: Python<'_>) {
    FORKS.fetch_add(1, Ordering::SeqCst);
    py.detach(|| {
        while IN_FLIGHT.load(Ordering::SeqCst) > 0 {
            std::thread::sleep(std::time::Duration::from_micros(50));
        }
    });
}

fn after_fork_in_parent(_: Python<'_>) {
    FORKS.fetch_sub(1, Ordering::SeqCst);
}

/// The child has neither the parent's workers nor its other forking threads,
/// so nothing would ever lower the counts it inherited.
fn after_fork_in_child(_: Python<'_>) {
    IN_FLIGHT.store(0, Ordering::SeqCst);
    FORKS.store(0, Ordering::SeqCst);
}

/// Let background parsing finish before `os.fork`, so that a child does not
/// inherit a worker stopped halfway.
pub(super) fn register_fork_hooks(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = m.py();
    let os = py.import("os")?;
    if let Ok(register) = os.getattr("register_at_fork") {
        let hooks = PyDict::new(py);
        for (name, hook) in [
            ("before", before_fork as fn(Python<'_>)),
            ("after_in_parent", after_fork_in_parent),
            ("after_in_child", after_fork_in_child),
        ] {
            // A closure, so that the hook adds no function to the module.
            let hook = PyCFunction::new_closure(py, None, None, move |args, _| hook(args.py()))?;
            hooks.set_item(name, hook)?;
        }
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
    #[test]
    fn a_dropped_outbox_wakes_the_reader() {
        let (outbox, inbox) = Inbox::<i32>::new();
        let worker = std::thread::spawn(move || drop(outbox));
        assert_eq!(inbox.wait(), None);
        worker.join().unwrap();
    }

    /// Dropping what a forked child inherited must not wait for the parent's
    /// worker, and the child parses the batch itself.
    #[test]
    fn another_process_leaves_the_inbox_alone() {
        let (outbox, mut inbox) = Inbox::<i32>::new();
        let foreign = || Inbox {
            owner: std::process::id().wrapping_add(1),
            slot: None,
        };
        inbox.owner = std::process::id().wrapping_add(1);
        drop(inbox);
        assert_eq!(Arc::strong_count(&outbox.slot), 2, "the slot was leaked");
        let ahead = Ahead {
            items: Arc::new(vec![1, 2, 3]),
            parse: |n: &i32| n * 2,
            running: Some(foreign()),
        };
        assert_eq!(ahead.take(), [2, 4, 6]);
    }
}
