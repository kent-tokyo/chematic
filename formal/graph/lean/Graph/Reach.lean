import Graph.Screen
import Graph.Embed

/-!
Reachability model for an MCS branch. A mapped vertex starts a path. The first
edge out of the mapping must be allowed. Later vertices must be unmapped and
not excluded. This is the invariant used by ReachBound's frontier walk.
-/
namespace Graph.Reach

structure State where
  mapped : Nat → Prop
  excluded : Nat → Prop
  adjacent : Nat → Nat → Prop
  allowed : Nat → Nat → Prop

inductive Reachable (s : State) : Nat → Prop
  | mapped {v} : s.mapped v → Reachable s v
  | first {u v} : s.mapped u → ¬ s.mapped v → ¬ s.excluded v →
      s.adjacent u v → s.allowed u v → Reachable s v
  | later {u v} : Reachable s u → ¬ s.mapped u → ¬ s.mapped v →
      ¬ s.excluded v → s.adjacent u v → Reachable s v

/-- Steps in a connected extension. Every new atom attaches to an earlier
atom and every edge leaving the original mapping must remain allowed. -/
inductive Growth (s : State) : List Nat → Prop
  | initial : Growth s []
  | extend {prior : List Nat} {u v : Nat} :
      Growth s prior →
      (s.mapped u ∨ u ∈ prior) →
      ¬ s.mapped v → ¬ s.excluded v →
      s.adjacent u v → (s.mapped u → s.allowed u v) →
      Growth s (v :: prior)

/-- Every atom in a valid extension belongs to the reachability closure. -/
theorem growth_reachable (s : State) {vertices : List Nat}
    (growth : Growth s vertices) :
    ∀ v ∈ vertices, Reachable s v := by
  induction growth with
  | initial => simp
  | @extend prior u v growth source hu hv edge allowed ih =>
    intro x hx
    rcases List.mem_cons.mp hx with rfl | hx
    · by_cases hm : s.mapped u
      · exact .first hm hu hv edge (allowed hm)
      · cases source with
        | inl h => exact False.elim (hm h)
        | inr h => exact .later (ih u h) hm hu hv edge
    · exact ih x hx

/-- If a vertex was reached by a valid growth path, extending it through an
unmapped, unexcluded neighbor preserves reachability even when its direct
edge to the mapping is unavailable. -/
theorem alternate_path (s : State) (u v : Nat)
    (hu : Reachable s u) (unmappedU : ¬ s.mapped u)
    (unmappedV : ¬ s.mapped v) (availableV : ¬ s.excluded v)
    (edge : s.adjacent u v) : Reachable s v :=
  .later hu unmappedU unmappedV availableV edge

/-- A closed set containing all mapped vertices and all allowed first
steps also contains every valid extension. -/
theorem growth_in_closed_set (s : State) (closed : Nat → Prop)
    (mappedIn : ∀ v, s.mapped v → closed v)
    (firstClosed : ∀ u v, s.mapped u → ¬ s.mapped v → ¬ s.excluded v →
      s.adjacent u v → s.allowed u v → closed v)
    (laterClosed : ∀ u v, closed u → ¬ s.mapped u → ¬ s.mapped v →
      ¬ s.excluded v → s.adjacent u v → closed v)
    {vertices : List Nat} (growth : Growth s vertices) :
    ∀ v ∈ vertices, closed v := by
  have reachClosed : ∀ v, Reachable s v → closed v := by
    intro v hr
    induction hr with
    | mapped h => exact mappedIn _ h
    | first hm hu he ha hal => exact firstClosed _ _ hm hu he ha hal
    | later hr hu hv he ha ih => exact laterClosed _ _ ih hu hv he ha
  intro v hv
  exact reachClosed v (growth_reachable s growth v hv)

/-- The per-class count bound assumes an injective match into each target. -/
theorem element_count_bound {queries : List Graph.Screen.Query}
    {target : List Graph.Screen.Atom}
    (h : Graph.Screen.Fits queries target) (z : Nat) :
    Graph.Screen.need z queries ≤ Graph.Screen.available z target :=
  Graph.Screen.counts_sound h z

/-- Independent reference closure. Edges leaving mapped atoms must be
allowed. Later edges join unmapped atoms and remain available. -/
def closure (n : Nat) (mapped excluded : List Nat)
    (edges allowed : List (Nat × Nat)) : List Nat :=
  let all := List.range n
  let adjacent (es : List (Nat × Nat)) (u v : Nat) :=
    es.contains (u, v) || es.contains (v, u)
  let initial := all.filter fun v => mapped.contains v ||
    (!excluded.contains v && mapped.any (fun u => adjacent allowed u v))
  (List.range n).foldl (fun seen _ =>
    all.filter fun v => seen.contains v ||
      (!excluded.contains v && seen.any fun u =>
        !mapped.contains u && adjacent edges u v)) initial

def referenceBound (labels targets : List Nat) (mapped excluded : List Nat)
    (edges allowed : List (Nat × Nat)) : Nat :=
  let reached := closure labels.length mapped excluded edges allowed
  (List.range 256).foldl (fun total z =>
    let sourceCount := (reached.filter fun i => labels[i]? == some z).length
    let targetCount := ((List.range targets.length).filter fun i => targets[i]? == some z).length
    total + min sourceCount targetCount) 0

/-- Per-class bounds compose into a bound on the total size. The first
hypothesis states that the classes form a partition of the candidate. -/
theorem sum_class_bounds (classes : List Nat)
    (candidate source target : Nat → Nat)
    (hc : ∀ z ∈ classes, candidate z ≤ source z ∧ candidate z ≤ target z)
    (acc : Nat) :
    classes.foldl (fun n z => n + candidate z) acc ≤
      classes.foldl (fun n z => n + min (source z) (target z)) acc := by
  have go : ∀ (cs : List Nat) (a b : Nat),
      a ≤ b →
      (∀ z ∈ cs, candidate z ≤ source z ∧ candidate z ≤ target z) →
      cs.foldl (fun n z => n + candidate z) a ≤
        cs.foldl (fun n z => n + min (source z) (target z)) b := by
    intro cs
    induction cs with
    | nil => simp
    | cons z rest ih =>
      intro a b hab h
      apply ih
      · exact Nat.add_le_add hab (Nat.le_min.mpr (h z (by simp)))
      · intro x hx
        exact h x (by simp [hx])
  exact go classes acc acc (Nat.le_refl _) hc

/-- A finite closure certificate can be checked independently of how the
closure was obtained. Range checks reject edges outside the graph. -/
def closureCertificate (n : Nat) (mapped excluded : List Nat)
    (edges allowed : List (Nat × Nat)) (reached : List Nat) : Bool :=
  let vertices := List.range n
  let edge (u v : Nat) := edges.contains (u, v) || edges.contains (v, u)
  let permitted (u v : Nat) := allowed.contains (u, v) || allowed.contains (v, u)
  vertices.all fun u =>
    (!mapped.contains u || reached.contains u) &&
    vertices.all fun v =>
      (!(mapped.contains u && !mapped.contains v && !excluded.contains v &&
        edge u v && permitted u v) || reached.contains v) &&
      (!(reached.contains u && !mapped.contains u && !mapped.contains v &&
        !excluded.contains v && edge u v) || reached.contains v)

def finiteState (n : Nat) (mapped excluded : List Nat)
    (edges allowed : List (Nat × Nat)) : State where
  mapped := fun v => v < n ∧ v ∈ mapped
  excluded := fun v => v ∈ excluded
  adjacent := fun u v => u < n ∧ v < n ∧ ((u, v) ∈ edges ∨ (v, u) ∈ edges)
  allowed := fun u v => (u, v) ∈ allowed ∨ (v, u) ∈ allowed

theorem certificate_contains_growth (n : Nat) (mapped excluded : List Nat)
    (edges allowed : List (Nat × Nat)) (reached : List Nat)
    (cert : closureCertificate n mapped excluded edges allowed reached = true)
    {vertices : List Nat} (growth : Growth (finiteState n mapped excluded edges allowed) vertices) :
    ∀ v ∈ vertices, v ∈ reached := by
  simp only [closureCertificate, List.all_eq_true, List.mem_range,
    Bool.and_eq_true, Bool.or_eq_true, List.contains_iff_mem] at cert
  apply growth_in_closed_set (finiteState n mapped excluded edges allowed) (· ∈ reached)
  · intro v hv
    exact (cert v hv.1).1.resolve_left (by simpa using hv.2)
  · intro u v hu hv he ha hl
    have hc := (cert u hu.1).2 v ha.2.1 |>.1
    simp only [finiteState] at hu hv he ha hl
    simp_all
    rcases ha.2.2 with h | h <;> rcases hl with h' | h' <;> simp_all
  · intro u v hu hm hv he ha
    simp only [finiteState] at hm hv he ha
    have hc := (cert u ha.1).2 v ha.2.1 |>.2
    simp_all
    rcases ha.2.2 with h | h <;> simp_all
  · exact growth

/-- Once the candidate counts form a partition and are bounded by the
reachable source and the target counts in each class, its total size is
bounded by the same per-class sum used by the reference. -/
theorem candidate_size_bound
    (labels targets : List Nat) (mapped excluded : List Nat)
    (edges allowed : List (Nat × Nat)) (candidateCount : Nat → Nat)
    (candidateSize : Nat)
    (partition : candidateSize =
      (List.range 256).foldl (fun n z => n + candidateCount z) 0)
    (counts : ∀ z ∈ List.range 256,
      candidateCount z ≤ ((closure labels.length mapped excluded edges allowed).filter
        fun i => labels[i]? == some z).length ∧
      candidateCount z ≤ ((List.range targets.length).filter
        fun i => targets[i]? == some z).length) :
    candidateSize ≤ referenceBound labels targets mapped excluded edges allowed := by
  rw [partition]
  exact sum_class_bounds (List.range 256) candidateCount
    (fun z => ((closure labels.length mapped excluded edges allowed).filter
      fun i => labels[i]? == some z).length)
    (fun z => ((List.range targets.length).filter
      fun i => targets[i]? == some z).length) counts 0

/-- Counting any class in a duplicate-free candidate cannot exceed the
count of that class in a set containing the candidate. -/
theorem candidate_class_le_source (labels : List Nat)
    (candidate reached : List Nat) (z : Nat)
    (hn : candidate.Nodup) (hsub : ∀ i ∈ candidate, i ∈ reached) :
    (candidate.filter fun i => labels[i]? == some z).length ≤
      (reached.filter fun i => labels[i]? == some z).length := by
  apply Graph.nodup_length_le (hn.filter _)
  intro i hi
  rw [List.mem_filter] at hi ⊢
  exact ⟨hsub i hi.1, hi.2⟩

/-- An injective label-preserving assignment bounds each source class by
the corresponding number of target atoms. -/
theorem candidate_class_le_target (labels targets : List Nat)
    (candidate : List Nat) (image : Nat → Nat) (z : Nat)
    (hn : candidate.Nodup)
    (hinj : ∀ x ∈ candidate, ∀ y ∈ candidate, image x = image y → x = y)
    (hlabels : ∀ i ∈ candidate, image i < targets.length ∧
      labels[i]? = targets[image i]?) :
    (candidate.filter fun i => labels[i]? == some z).length ≤
      ((List.range targets.length).filter fun i => targets[i]? == some z).length := by
  let selected := candidate.filter fun i => labels[i]? == some z
  let images := selected.map image
  have hnodup : images.Nodup := by
    apply Graph.nodup_map_on (hn.filter _)
    intro x hx y hy
    exact hinj x (List.mem_filter.mp hx).1 y (List.mem_filter.mp hy).1
  have hsubset : ∀ x ∈ images,
      x ∈ (List.range targets.length).filter (fun i => targets[i]? == some z) := by
    intro x hx
    obtain ⟨i, hi, rfl⟩ := List.mem_map.mp hx
    have h := hlabels i (List.mem_filter.mp hi).1
    apply List.mem_filter.mpr
    refine ⟨List.mem_range.mpr h.1, ?_⟩
    simpa [h.2] using (List.mem_filter.mp hi).2
  have hbound := Graph.nodup_length_le hnodup hsubset
  simpa [images, selected] using hbound

private theorem sum_map_add (xs : List Nat) (f g : Nat → Nat) :
    (xs.map fun x => f x + g x).sum =
      (xs.map f).sum + (xs.map g).sum := by
  induction xs with
  | nil => simp
  | cons x xs ih => simp [ih, Nat.add_assoc, Nat.add_left_comm]

private theorem sum_indicators (classes : List Nat) (z : Nat)
    (hn : classes.Nodup) (hz : z ∈ classes) :
    (classes.map fun x => if z == x then 1 else 0).sum = 1 := by
  have hc := hn.count (a := z)
  simp only [hz, if_true] at hc
  have h (values : List Nat) :
      (values.map fun x => if z == x then 1 else 0).sum = values.count z := by
    induction values with
    | nil => simp
    | cons x xs ih =>
      simp only [List.map_cons, List.sum_cons, List.count, List.countP_cons]
      rw [ih]
      rw [List.count_eq_countP]
      by_cases h : z = x
      · subst x; simp [Nat.add_comm]
      · have h' : x ≠ z := Ne.symm h
        simp [h, h']
  exact (h classes).trans hc

theorem candidate_partition (labels candidate : List Nat)
    (valid : ∀ i ∈ candidate, ∃ z < 256, labels[i]? = some z) :
    candidate.length =
      (List.range 256).foldl (fun n z =>
        n + (candidate.filter fun i => labels[i]? == some z).length) 0 := by
  have hsum : ∀ xs : List Nat,
      (∀ i ∈ xs, ∃ z < 256, labels[i]? = some z) →
      ((List.range 256).map fun z =>
        (xs.filter fun i => labels[i]? == some z).length).sum = xs.length := by
    intro xs
    induction xs with
    | nil =>
      intro _
      simp only [List.filter_nil, List.length_nil]
      apply List.sum_eq_zero_iff_forall_eq_nat.mpr
      intro x hx
      obtain ⟨_, _, rfl⟩ := List.mem_map.mp hx
      rfl
    | cons i rest ih =>
      intro h
      obtain ⟨z, hz, hi⟩ := h i (by simp)
      have hr := ih (fun j hj => h j (by simp [hj]))
      have hiSum := sum_indicators (List.range 256) z List.nodup_range
        (List.mem_range.mpr hz)
      have hm : ((List.range 256).map fun x =>
          ((i :: rest).filter fun j => labels[j]? == some x).length) =
          ((List.range 256).map fun x =>
            (rest.filter fun j => labels[j]? == some x).length +
              if z == x then 1 else 0) := by
        apply List.map_congr_left
        intro x hx
        simp only [List.filter_cons, hi, Option.some.injEq, beq_iff_eq]
        split <;> simp_all [Nat.add_comm]
      rw [hm, sum_map_add, hr, hiSum]
      simp
  rw [← List.foldl_map, ← List.sum_eq_foldl_nat]
  exact (hsum candidate valid).symm

/-- A duplicate-free label-preserving match contained in the computed
closure is bounded by the computed class minima. -/
theorem matching_size_le_reference
    (labels targets : List Nat) (mapped excluded : List Nat)
    (edges allowed : List (Nat × Nat)) (candidate : List Nat)
    (image : Nat → Nat)
    (hn : candidate.Nodup)
    (hreach : ∀ i ∈ candidate, i ∈ closure labels.length mapped excluded edges allowed)
    (hinj : ∀ x ∈ candidate, ∀ y ∈ candidate, image x = image y → x = y)
    (hlabels : ∀ i ∈ candidate, image i < targets.length ∧
      labels[i]? = targets[image i]?)
    (valid : ∀ i ∈ candidate, ∃ z < 256, labels[i]? = some z) :
    candidate.length ≤ referenceBound labels targets mapped excluded edges allowed := by
  apply candidate_size_bound labels targets mapped excluded edges allowed
    (fun z => (candidate.filter fun i => labels[i]? == some z).length)
    candidate.length (candidate_partition labels candidate valid)
  intro z _
  exact ⟨candidate_class_le_source labels candidate
      (closure labels.length mapped excluded edges allowed) z hn hreach,
    candidate_class_le_target labels targets candidate image z hn hinj hlabels⟩

/-- A certified closure bounds every injective, label-preserving completion
whose vertices are mapped atoms or atoms in a valid growth sequence. -/
theorem certified_completion_bound
    (labels targets : List Nat) (mapped excluded : List Nat)
    (edges allowed : List (Nat × Nat)) (candidate extension : List Nat)
    (image : Nat → Nat)
    (cert : closureCertificate labels.length mapped excluded edges allowed
      (closure labels.length mapped excluded edges allowed) = true)
    (growth : Growth (finiteState labels.length mapped excluded edges allowed) extension)
    (members : ∀ i ∈ candidate, i ∈ mapped ∨ i ∈ extension)
    (inRange : ∀ i ∈ candidate, i < labels.length)
    (hn : candidate.Nodup)
    (hinj : ∀ x ∈ candidate, ∀ y ∈ candidate, image x = image y → x = y)
    (hlabels : ∀ i ∈ candidate, image i < targets.length ∧
      labels[i]? = targets[image i]?)
    (valid : ∀ i ∈ candidate, ∃ z < 256, labels[i]? = some z) :
    candidate.length ≤ referenceBound labels targets mapped excluded edges allowed := by
  apply matching_size_le_reference labels targets mapped excluded edges allowed
    candidate image hn
  · intro i hi
    rcases members i hi with hm | he
    · have hc := cert
      simp only [closureCertificate, List.all_eq_true, List.mem_range,
        Bool.and_eq_true, Bool.or_eq_true, List.contains_iff_mem] at hc
      exact (hc i (inRange i hi)).1.resolve_left (by simpa using hm)
    · exact certificate_contains_growth labels.length mapped excluded edges allowed
        (closure labels.length mapped excluded edges allowed) cert growth i he
  · exact hinj
  · exact hlabels
  · exact valid

end Graph.Reach
