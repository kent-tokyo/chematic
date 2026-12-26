------------------------------- MODULE Resume -------------------------------
(* `chematic validate --checkpoint/--resume` (and `convert --checked`): the run
   appends one item per input record to an output file and now and then saves a
   checkpoint (how many records are done, and for which input). The process can
   be killed, the machine can lose power, and the input can be edited before the
   run is resumed.

   A file has a length in the page cache (what a reader sees) and a durable
   length (what survives a power loss). Power loss leaves any length between
   the two. The checkpoint is replaced by a synced temporary file and a rename,
   without a directory sync, so power loss keeps either the old or the new one. *)
EXTENDS Naturals, Sequences

CONSTANTS
  Records,         \* records in the input
  SyncBeforeCkpt,  \* sync the output before writing a checkpoint
  CheckInput,      \* refuse to resume when the input changed
  CheckLength      \* refuse to resume when the output is shorter than saved

Hole == <<0, 0>>    \* bytes that no run wrote (set_len extending a file)

VARIABLES
  input,      \* version of the input file
  out,        \* output as a reader sees it
  synced,     \* durable prefix length of the output
  ck,         \* checkpoint as a reader sees it: [n, input] or none
  ckDurable,  \* checkpoint that survives a power loss
  state,      \* "running", "stopped", "done", "refused"
  n           \* records the running process has handled

vars == <<input, out, synced, ck, ckDurable, state, n>>

None == [n |-> 0, input |-> 0]
Min(a, b) == IF a < b THEN a ELSE b

Init ==
  /\ input = 1
  /\ out = <<>>
  /\ synced = 0
  /\ ck = None
  /\ ckDurable = None
  /\ state = "running"
  /\ n = 0

Write ==
  /\ state = "running" /\ n < Records
  /\ out' = Append(out, <<input, n + 1>>)
  /\ n' = n + 1
  /\ UNCHANGED <<input, synced, ck, ckDurable, state>>

SaveCheckpoint ==
  /\ state = "running" /\ n > 0 /\ ck # [n |-> n, input |-> input]
  /\ synced' = IF SyncBeforeCkpt THEN Len(out) ELSE synced
  /\ ck' = [n |-> n, input |-> input]
  /\ UNCHANGED <<input, out, ckDurable, state, n>>

\* The system writes back on its own at any time.
Writeback ==
  /\ synced < Len(out) \/ ckDurable # ck
  /\ synced' \in synced..Len(out)
  /\ ckDurable' \in {ckDurable, ck}
  /\ UNCHANGED <<input, out, ck, state, n>>

Finish ==
  /\ state = "running" /\ n = Records
  /\ state' = "done"
  /\ UNCHANGED <<input, out, synced, ck, ckDurable, n>>

Kill ==
  /\ state = "running"
  /\ state' = "stopped"
  /\ UNCHANGED <<input, out, synced, ck, ckDurable, n>>

PowerLoss ==
  /\ state \in {"running", "stopped"}
  /\ \E k \in synced..Len(out) :
       /\ out' = SubSeq(out, 1, k)
       /\ synced' = k
  /\ ck' \in {ck, ckDurable}
  /\ ckDurable' = ck'
  /\ state' = "stopped"
  /\ UNCHANGED <<input, n>>

EditInput ==
  /\ state = "stopped" /\ input = 1
  /\ input' = 2
  /\ UNCHANGED <<out, synced, ck, ckDurable, state, n>>

\* File::set_len: cut, or extend with bytes nobody wrote.
SetLen(file, len) ==
  [i \in 1..len |-> IF i <= Len(file) THEN file[i] ELSE Hole]

Resume ==
  /\ state = "stopped" /\ ck # None
  /\ IF \/ CheckInput /\ ck.input # input
        \/ CheckLength /\ Len(out) < ck.n
     THEN /\ state' = "refused"
          /\ UNCHANGED <<out, synced, n>>
     ELSE /\ out' = SetLen(out, ck.n)
          /\ synced' = Min(synced, ck.n)
          /\ n' = ck.n
          /\ state' = "running"
  /\ UNCHANGED <<input, ck, ckDurable>>

Next ==
  \/ Write \/ SaveCheckpoint \/ Writeback \/ Finish
  \/ Kill \/ PowerLoss \/ EditInput \/ Resume

Spec == Init /\ [][Next]_vars

(* A finished output is exactly what one uninterrupted run over the present
   input would have written. *)
SameAsUninterrupted ==
  state = "done" => out = [i \in 1..Records |-> <<input, i>>]

(* Resuming is refused only when the input changed. *)
RefusedOnlyForChangedInput ==
  state = "refused" => ck.input # input
=============================================================================
