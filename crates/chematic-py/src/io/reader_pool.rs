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

use std::sync::{Arc, Mutex};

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
