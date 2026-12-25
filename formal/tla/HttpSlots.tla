----------------------------- MODULE HttpSlots -----------------------------
(* HttpServer::serve in crates/chematic-mcp/src/http.rs.

   One accept loop hands each connection to its own thread. At most MaxServe
   connections are served at once; up to MaxReject more get a 503 from a
   second pool; the rest are closed. The loop takes the slot (fetch_add)
   before it creates the thread. Only the loop adds to the counters, so
   "read, add, compare" is one step: a concurrent thread can only free slots.

   Thread creation may fail (SpawnCanFail).
     SpawnFailureHandled = TRUE   the slot is freed, the connection closed
     SpawnFailureHandled = FALSE  std::thread::spawn panics: the loop dies
*)
EXTENDS Naturals, FiniteSets

CONSTANTS Conns, MaxServe, MaxReject, SpawnCanFail, SpawnFailureHandled

VARIABLES state, active, rejecting, loop

vars == <<state, active, rejecting, loop>>

Init == /\ state = [c \in Conns |-> "waiting"]
        /\ active = 0
        /\ rejecting = 0
        /\ loop = "up"

Set(c, s) == state' = [state EXCEPT ![c] = s]

Pending(c) == loop = "up" /\ state[c] = "waiting"

AcceptServe(c) == /\ Pending(c) /\ active < MaxServe
                  /\ active' = active + 1
                  /\ Set(c, "serving")
                  /\ UNCHANGED <<rejecting, loop>>

AcceptReject(c) == /\ Pending(c) /\ active >= MaxServe /\ rejecting < MaxReject
                   /\ rejecting' = rejecting + 1
                   /\ Set(c, "rejecting")
                   /\ UNCHANGED <<active, loop>>

AcceptDrop(c) == /\ Pending(c) /\ active >= MaxServe /\ rejecting >= MaxReject
                 /\ Set(c, "closed")
                 /\ UNCHANGED <<active, rejecting, loop>>

(* The slot is taken, then the thread cannot be created. *)
SpawnFails(c) ==
  /\ SpawnCanFail /\ Pending(c)
  /\ active < MaxServe \/ rejecting < MaxReject
  /\ Set(c, "closed")
  /\ IF SpawnFailureHandled
     THEN UNCHANGED <<active, rejecting, loop>>
     ELSE /\ loop' = "dead"
          /\ IF active < MaxServe
             THEN active' = active + 1 /\ UNCHANGED rejecting
             ELSE rejecting' = rejecting + 1 /\ UNCHANGED active

Finish(c) ==
  \/ /\ state[c] = "serving"
     /\ active' = active - 1
     /\ Set(c, "closed")
     /\ UNCHANGED <<rejecting, loop>>
  \/ /\ state[c] = "rejecting"
     /\ rejecting' = rejecting - 1
     /\ Set(c, "closed")
     /\ UNCHANGED <<active, loop>>

Accept(c) == AcceptServe(c) \/ AcceptReject(c) \/ AcceptDrop(c)

Next == \E c \in Conns : Accept(c) \/ SpawnFails(c) \/ Finish(c)

(* Threads finish (each read and write has a deadline) and the loop keeps
   accepting. *)
Spec == /\ Init /\ [][Next]_vars
        /\ \A c \in Conns : WF_vars(Finish(c)) /\ WF_vars(Accept(c))

Count(s) == Cardinality({c \in Conns : state[c] = s})

Bounded == Count("serving") <= MaxServe /\ Count("rejecting") <= MaxReject
SlotsExact == loop = "up" => /\ active = Count("serving")
                             /\ rejecting = Count("rejecting")
LoopUp == loop = "up"
AllClosed == \A c \in Conns : <>(state[c] = "closed")

=============================================================================
