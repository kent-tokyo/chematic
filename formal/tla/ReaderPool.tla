----------------------------- MODULE ReaderPool -----------------------------
(* The thread pool of the Python readers that parse ahead
   (crates/chematic-py/src/io/reader_pool.rs). One thread of the parent takes
   the pool's lock to build the pool; another may fork at any moment. The child
   has a copy of memory, including the lock, but only the forking thread. It
   then reads, which needs the pool or a single-threaded fallback. *)
EXTENDS Naturals

CONSTANTS
  TryLock   \* try the lock and fall back, instead of waiting for it

VARIABLES
  lock,     \* parent's lock: "free" or "held"
  builder,  \* parent's building thread: "idle", "building", "done"
  forked,   \* has the fork happened
  inherited,\* the child's copy of the lock
  child     \* "none", "starting", "read", "waiting"

vars == <<lock, builder, forked, inherited, child>>

Init ==
  /\ lock = "free" /\ builder = "idle"
  /\ forked = FALSE /\ inherited = "free" /\ child = "none"

Take ==
  /\ builder = "idle" /\ lock = "free"
  /\ lock' = "held" /\ builder' = "building"
  /\ UNCHANGED <<forked, inherited, child>>

Release ==
  /\ builder = "building"
  /\ lock' = "free" /\ builder' = "done"
  /\ UNCHANGED <<forked, inherited, child>>

Fork ==
  /\ ~forked
  /\ forked' = TRUE /\ inherited' = lock /\ child' = "starting"
  /\ UNCHANGED <<lock, builder>>

\* No thread of the child holds its copy of the lock, so "held" stays held.
ChildReads ==
  /\ child = "starting"
  /\ child' = IF inherited = "free" \/ TryLock THEN "read" ELSE "waiting"
  /\ UNCHANGED <<lock, builder, forked, inherited>>

Next == Take \/ Release \/ Fork \/ ChildReads

Spec == Init /\ [][Next]_vars

ChildNeverStuck == child # "waiting"
=============================================================================
