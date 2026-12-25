------------------------------ MODULE Snapshot ------------------------------
(* Keeping a DynamicFingerprintIndex on disk as a base snapshot and deltas.

   save_snapshot_atomic and save_delta_atomic (crates/chematic-fp/src/search/
   dynamic_persistence.rs, dynamic_delta.rs) write a temporary file, sync it
   and rename it over the destination. They do not sync the directory. The
   caller keeps the base and the ordered deltas, and may fold them into a new
   base ("compaction" here) and delete the old deltas.

   Crash model. File data that was not synced may be lost. Each directory
   change (rename, delete) that was not followed by a directory sync may or
   may not survive, independently of changes to other names. A crash can
   happen in any state, so the properties quantify over every outcome.

   Delta k leads from version k-1 to version k; apply_delta refuses a delta
   on any other base (it checks the base's digest).

     SyncFile     the file is synced before the rename (the library does)
     SyncDir      the caller syncs the directory after each rename and before
                  deleting anything (the library does not)
     DeleteFirst  compaction deletes the old deltas before the new base is
                  saved
*)
EXTENDS Naturals

CONSTANTS MaxVersion, SyncFile, SyncDir, DeleteFirst

None == [v |-> 0, ok |-> FALSE, there |-> FALSE]
File(n) == [v |-> n, ok |-> TRUE, there |-> TRUE]   \* ok: data reached disk

Base == 0
Names == 0..MaxVersion      \* 0 is the base, k the delta to version k

VARIABLES mem,      \* version of the index in memory
          acked,    \* newest version whose save returned success
          dir,      \* name -> file, as the running process sees it
          after,    \* name -> set of files a crash may leave
          pc,       \* "idle", "written", "renamed" or "deleting"
          target,   \* name being saved
          tmp       \* the temporary file

vars == <<mem, acked, dir, after, pc, target, tmp>>

Init == /\ mem = 0 /\ acked = 0
        /\ dir = [n \in Names |-> IF n = Base THEN File(0) ELSE None]
        /\ after = [n \in Names |-> {dir[n]}]
        /\ pc = "idle" /\ target = Base /\ tmp = None

(* Change one name. The old possibilities stay until a directory sync. *)
Change(n, f) == /\ dir' = [dir EXCEPT ![n] = f]
                /\ after' = [after EXCEPT ![n] = @ \cup {f}]

SyncedDir == after' = [n \in Names |-> {dir[n]}]

Write(n) == /\ tmp' = [v |-> mem, ok |-> SyncFile, there |-> TRUE]
            /\ target' = n /\ pc' = "written"

(* The index changes and the change is saved as a delta. *)
Update == /\ pc = "idle" /\ mem < MaxVersion /\ mem = acked
          /\ mem' = mem + 1
          /\ tmp' = [v |-> mem + 1, ok |-> SyncFile, there |-> TRUE]
          /\ target' = mem + 1 /\ pc' = "written"
          /\ UNCHANGED <<acked, dir, after>>

Rename == /\ pc = "written"
          /\ Change(target, tmp)
          /\ pc' = "renamed"
          /\ UNCHANGED <<mem, acked, target, tmp>>

(* The save returns. A compaction then deletes the folded deltas. *)
Return == /\ pc = "renamed"
          /\ IF SyncDir THEN SyncedDir ELSE UNCHANGED after
          /\ acked' = mem
          /\ pc' = IF target = Base /\ ~DeleteFirst THEN "deleting" ELSE "idle"
          /\ UNCHANGED <<mem, dir, target, tmp>>

Compact == /\ pc = "idle" /\ mem = acked /\ mem > 0 /\ dir[Base].v < mem
           /\ IF DeleteFirst
              THEN pc' = "deleting" /\ UNCHANGED <<target, tmp>>
              ELSE Write(Base)
           /\ UNCHANGED <<mem, acked, dir, after>>

Delete == /\ pc = "deleting"
          /\ IF \E n \in Names \ {Base} : dir[n].there
             THEN /\ \E n \in Names \ {Base} :
                       /\ dir[n].there /\ Change(n, None)
                  /\ UNCHANGED <<pc, target, tmp>>
             ELSE /\ IF DeleteFirst THEN Write(Base)
                                    ELSE pc' = "idle" /\ UNCHANGED <<target, tmp>>
                  /\ IF SyncDir THEN SyncedDir ELSE UNCHANGED after
                  /\ UNCHANGED dir
          /\ UNCHANGED <<mem, acked>>

Next == Update \/ Rename \/ Return \/ Compact \/ Delete

Spec == Init /\ [][Next]_vars

(* A name never holds partly written data, whatever the crash. *)
NoTornFile == \A n \in Names : \A f \in after[n] : f.there => f.ok

(* The version a restart gets from one crash outcome. *)
RECURSIVE Replay(_, _)
Replay(d, v) == IF v < MaxVersion /\ d[v + 1].there /\ d[v + 1].ok
                THEN Replay(d, v + 1) ELSE v

Outcomes == {d \in [Names -> UNION {after[n] : n \in Names}] :
                \A n \in Names : d[n] \in after[n]}

(* The index can always be loaded: there is a base. *)
Loadable == \A d \in Outcomes : d[Base].there /\ d[Base].ok

(* A version that was reported saved survives a crash. *)
Durable == \A d \in Outcomes : Replay(d, d[Base].v) >= acked

=============================================================================
