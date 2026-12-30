---------------------------- MODULE SharedOffset ----------------------------
(* Reading records of one open file from processes made by os.fork
   (crates/chematic-core/src/positional_file.rs, used by SdfDataset, the
   indexed trajectory reader, the deferred index SMILES and VerifiedSnapshot).
   The forked processes share the file position. Each reads one record. *)
EXTENDS Naturals

CONSTANTS
  Procs,     \* number of processes
  Records,   \* number of records in the file
  Positional \* a read names its offset instead of seeking first

VARIABLES
  position,  \* the file position shared by every process
  want,      \* the record each process asked for
  got,       \* what it read: 0 before the read
  pc

vars == <<position, want, got, pc>>
P == 1..Procs

Init ==
  /\ position = 1
  /\ want \in [P -> 1..Records]
  /\ got = [p \in P |-> 0]
  /\ pc = [p \in P |-> "start"]

Seek(p) ==
  /\ ~Positional /\ pc[p] = "start"
  /\ position' = want[p]
  /\ pc' = [pc EXCEPT ![p] = "sought"]
  /\ UNCHANGED <<want, got>>

\* Reads at the shared position and moves it on.
Read(p) ==
  /\ ~Positional /\ pc[p] = "sought"
  /\ got' = [got EXCEPT ![p] = position]
  /\ position' = position + 1
  /\ pc' = [pc EXCEPT ![p] = "done"]
  /\ UNCHANGED want

ReadAt(p) ==
  /\ Positional /\ pc[p] = "start"
  /\ got' = [got EXCEPT ![p] = want[p]]
  /\ pc' = [pc EXCEPT ![p] = "done"]
  /\ UNCHANGED <<position, want>>

Next == \E p \in P : Seek(p) \/ Read(p) \/ ReadAt(p)

Spec == Init /\ [][Next]_vars

\* Every finished read returns the record asked for.
RightRecord == \A p \in P : pc[p] = "done" => got[p] = want[p]
=============================================================================
