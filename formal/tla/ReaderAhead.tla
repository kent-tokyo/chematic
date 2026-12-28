---------------------------- MODULE ReaderAhead ----------------------------
(* Background parsing of the Python readers and os.fork
   (crates/chematic-py/src/io/reader_pool.rs). A reading thread of the parent
   counts a batch, hands it to the pool and goes on; it holds no Python lock
   meanwhile. Another thread forks: the "before" hook waits until no batch is
   counted, then the fork copies memory but no worker. The child may fork in
   turn, and may drop the iterator it inherited. *)
EXTENDS Naturals

CONSTANTS
  Batches,    \* batches the reader starts
  Gate,       \* a fork closes a gate that keeps new batches off the pool
  ChildReset, \* the child clears the count and the gate it inherited
  DropLeaks   \* the child leaks an inherited result slot instead of dropping it

VARIABLES
  started,    \* batches started so far
  reader,     \* "idle", "counted" (counted, gate not yet looked at)
  worker,     \* "idle", "parsing", "sending"
  count,      \* IN_FLIGHT of the parent
  gate,       \* forks under way in the parent
  forker,     \* "idle", "waiting", "clear", "done"
  child,      \* "none", "running", "forking", "forked", "dropped", "stuck"
  cCount, cGate, cWorker  \* what the child inherited

vars == <<started, reader, worker, count, gate, forker, child, cCount, cGate, cWorker>>
kid == <<child, cCount, cGate, cWorker>>

Init ==
  /\ started = 0 /\ reader = "idle" /\ worker = "idle"
  /\ count = 0 /\ gate = 0 /\ forker = "idle"
  /\ child = "none" /\ cCount = 0 /\ cGate = 0 /\ cWorker = "idle"

Count ==
  /\ reader = "idle" /\ worker = "idle" /\ started < Batches
  /\ started' = started + 1 /\ count' = count + 1 /\ reader' = "counted"
  /\ UNCHANGED <<worker, gate, forker, kid>>

\* With a gate, a batch counted while a fork is under way is parsed later on
\* the caller's thread.
Spawn ==
  /\ reader = "counted" /\ reader' = "idle"
  /\ IF Gate /\ gate > 0
       THEN count' = count - 1 /\ worker' = worker
       ELSE count' = count /\ worker' = "parsing"
  /\ UNCHANGED <<started, gate, forker, kid>>

Send ==
  /\ worker = "parsing" /\ worker' = "sending"
  /\ UNCHANGED <<started, reader, count, gate, forker, kid>>

Finish ==
  /\ worker = "sending" /\ worker' = "idle" /\ count' = count - 1
  /\ UNCHANGED <<started, reader, gate, forker, kid>>

Before ==
  /\ forker = "idle" /\ forker' = "waiting"
  /\ gate' = IF Gate THEN gate + 1 ELSE gate
  /\ UNCHANGED <<started, reader, worker, count, kid>>

SeesNone ==
  /\ forker = "waiting" /\ count = 0 /\ forker' = "clear"
  /\ UNCHANGED <<started, reader, worker, count, gate, kid>>

Fork ==
  /\ forker = "clear" /\ forker' = "done"
  /\ child' = "running" /\ cWorker' = worker
  /\ cCount' = IF ChildReset THEN 0 ELSE count
  /\ cGate' = IF ChildReset THEN 0 ELSE gate
  /\ gate' = IF Gate THEN gate - 1 ELSE gate
  /\ UNCHANGED <<started, reader, worker, count>>

\* The child's own "before" hook. Nothing in the child lowers an inherited
\* count: its workers do not exist.
ChildForks ==
  /\ child = "running"
  /\ child' = IF cCount = 0 THEN "forked" ELSE "stuck"
  /\ UNCHANGED <<started, reader, worker, count, gate, forker, cCount, cGate, cWorker>>

\* Dropping a slot that is being filled would wait on a worker the child lacks.
ChildDrops ==
  /\ child = "running"
  /\ child' = IF cWorker = "sending" /\ ~DropLeaks THEN "stuck" ELSE "dropped"
  /\ UNCHANGED <<started, reader, worker, count, gate, forker, cCount, cGate, cWorker>>

Next ==
  \/ Count \/ Spawn \/ Send \/ Finish
  \/ Before \/ SeesNone \/ Fork
  \/ ChildForks \/ ChildDrops

Spec == Init /\ [][Next]_vars

ChildNeverStuck == child # "stuck"
\* The child inherits no worker stopped halfway.
QuietFork == cWorker = "idle"
\* The child can still parse ahead.
ChildGateOpen == child # "none" => cGate = 0
=============================================================================
