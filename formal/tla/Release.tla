------------------------------ MODULE Release ------------------------------
(* The publish part of .github/workflows/publish-pypi.yml.

   publish-crates, publish-npm and publish (PyPI) run in parallel after the
   builds; the GitHub Release job needs all three. A registry version cannot
   be replaced once uploaded. A job may fail at any step (also after its
   upload was accepted), a failed job may be re-run on the same commit, and
   the tag may be moved to another commit, after which a new run starts.

   Assumption: a tag is moved only when the run for the old commit has
   finished or been cancelled.

   ContentChecked is the set of channels whose job fails when the version
   already in the registry came from another commit:
     crates  scripts/release/publish_crates_safely.py  (archive checksum)
     pypi    scripts/release/check_pypi_dist.py --verify-published (hashes)
     npm     scripts/release/check_npm_published.py    (gitHead)
*)
EXTENDS Naturals

CONSTANTS Commits, Channels, ContentChecked, MaxRuns

None == 0   \* commits are numbered from 1

VARIABLES tag,        \* commit the release tag points at
          runCommit,  \* commit of the current run, or None
          runs,       \* number of runs started
          job,        \* state of each publish job in the current run
          registry,   \* commit each channel's version was built from
          release     \* commit of the GitHub Release, or None

vars == <<tag, runCommit, runs, job, registry, release>>

Init == /\ tag \in Commits
        /\ runCommit = None
        /\ runs = 0
        /\ job = [c \in Channels |-> "idle"]
        /\ registry = [c \in Channels |-> None]
        /\ release = None

Start == /\ runs < MaxRuns
         /\ release = None
         /\ runCommit' = tag
         /\ runs' = runs + 1
         /\ job' = [c \in Channels |-> "pending"]
         /\ UNCHANGED <<tag, registry, release>>

Retag == \E t \in Commits :
           /\ t # tag
           /\ release = None
           /\ tag' = t
           /\ runCommit' = None
           /\ job' = [c \in Channels |-> "idle"]
           /\ UNCHANGED <<runs, registry, release>>

Rerun(c) == /\ job[c] = "failed"
            /\ job' = [job EXCEPT ![c] = "pending"]
            /\ UNCHANGED <<tag, runCommit, runs, registry, release>>

Fail(c) == /\ job[c] = "pending"
           /\ job' = [job EXCEPT ![c] = "failed"]
           /\ UNCHANGED <<tag, runCommit, runs, registry, release>>

Upload(c) == /\ job[c] = "pending"
             /\ registry[c] = None
             /\ registry' = [registry EXCEPT ![c] = runCommit]
             /\ \E r \in {"ok", "failed"} : job' = [job EXCEPT ![c] = r]
             /\ UNCHANGED <<tag, runCommit, runs, release>>

Skip(c) == /\ job[c] = "pending"
           /\ registry[c] # None
           /\ job' = [job EXCEPT ![c] =
                 IF c \in ContentChecked /\ registry[c] # runCommit
                 THEN "failed" ELSE "ok"]
           /\ UNCHANGED <<tag, runCommit, runs, registry, release>>

CreateRelease == /\ \A c \in Channels : job[c] = "ok"
                 /\ release = None
                 /\ release' = runCommit
                 /\ UNCHANGED <<tag, runCommit, runs, job, registry>>

Next == \/ Start
        \/ Retag
        \/ CreateRelease
        \/ \E c \in Channels : Rerun(c) \/ Fail(c) \/ Upload(c) \/ Skip(c)

Spec == Init /\ [][Next]_vars

(* A GitHub Release means every channel holds a build of that commit. *)
OneCommit == release # None => \A c \in Channels : registry[c] = release

=============================================================================
