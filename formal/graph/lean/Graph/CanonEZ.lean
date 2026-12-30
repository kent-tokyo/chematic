import Graph.CanonStereo
/-!
# Canonical SMILES with double-bond (E/Z) stereo

A fact `(a, b, ra, rb, cis)` states the geometry of the double bond `a=b`:
the substituent `ra` of `a` and `rb` of `b` are cis exactly when `cis`.
Because an end of a planar double bond has at most two substituents, on
opposite sides, the relation of any other pair follows: `geom F x y` flips
once for `x ≠ ra` and once for `y ≠ rb`.

`EZIso G H fG fH f` says every fact of `G` is carried by `f` to a fact of `H`
on the image double bond that agrees about **every** pair of substituents.
Facts are read in both directions (`both`). Stated over all pairs, the
relation composes along maps (`ez_trans`) without choosing reference atoms.
`checkEZ` is the executable check (`checkEZ_sound`), and `sameCanonEZ_iso`
is the E/Z version of `Canon.sameCanon_iso`.
-/
namespace Graph.CanonEZ
open Graph.Canon

structure Fact where
  a : Nat
  b : Nat
  ra : Nat
  rb : Nat
  cis : Bool
deriving DecidableEq, Repr

/-- The same geometry read from the other end. -/
def Fact.swap (F : Fact) : Fact := ⟨F.b, F.a, F.rb, F.ra, F.cis⟩

def both (fs : List Fact) : List Fact := fs ++ fs.map Fact.swap

/-- Are substituent `x` of `F.a` and substituent `y` of `F.b` cis? -/
def geom (F : Fact) (x y : Nat) : Bool := xor (xor F.cis (x != F.ra)) (y != F.rb)

/-- The substituents of end `a` of the double bond `a=b`: its other neighbours. -/
def subs (bs : List LBond) (a b : Nat) : List Nat :=
  (bs.filterMap fun e =>
    if e.1 = a then some e.2.1 else if e.2.1 = a then some e.1 else none).filter (· ≠ b)

/-- Each reference is a substituent of its end, which has at most two. -/
def WF (bs : List LBond) (fs : List Fact) : Prop :=
  ∀ F ∈ both fs, F.ra ∈ subs bs F.a F.b ∧ (subs bs F.a F.b).length ≤ 2

/-- Every fact of `G` maps to a fact of `H` with the same geometry, and both
molecules state equally many. -/
structure EZIso (G H : LGraph) (fG fH : List Fact) (f : Nat → Nat) : Prop where
  len : fG.length = fH.length
  map : ∀ F ∈ both fG, ∃ F' ∈ both fH, F'.a = f F.a ∧ F'.b = f F.b ∧
    ∀ x ∈ subs G.bonds F.a F.b, ∀ y ∈ subs G.bonds F.b F.a,
      f x ∈ subs H.bonds F'.a F'.b ∧ f y ∈ subs H.bonds F'.b F'.a ∧
      geom F' (f x) (f y) = geom F x y

/-- **E/Z configurations compose.** -/
theorem ez_trans {G H K : LGraph} {fG fH fK : List Fact} {f g : Nat → Nat}
    (s1 : EZIso G H fG fH f) (s2 : EZIso H K fH fK g) : EZIso G K fG fK (g ∘ f) := by
  refine ⟨s1.len.trans s2.len, fun F hF => ?_⟩
  obtain ⟨F1, h1, ha1, hb1, p1⟩ := s1.map F hF
  obtain ⟨F2, h2, ha2, hb2, p2⟩ := s2.map F1 h1
  refine ⟨F2, h2, by simp [ha2, ha1], by simp [hb2, hb1], fun x hx y hy => ?_⟩
  obtain ⟨mx, my, e1⟩ := p1 x hx y hy
  have mx' : f x ∈ subs H.bonds F1.a F1.b := mx
  obtain ⟨nx, ny, e2⟩ := p2 (f x) mx' (f y) my
  exact ⟨nx, ny, e2.trans e1⟩

/-! ## Executable check -/

def wfB (bs : List LBond) (fs : List Fact) : Bool :=
  (both fs).all fun F => (subs bs F.a F.b).contains F.ra && (subs bs F.a F.b).length ≤ 2

def matchB (G H : LGraph) (f : Nat → Nat) (F F' : Fact) : Bool :=
  F'.a == f F.a && F'.b == f F.b &&
    (subs G.bonds F.a F.b).all fun x => (subs G.bonds F.b F.a).all fun y =>
      (subs H.bonds F'.a F'.b).contains (f x) && (subs H.bonds F'.b F'.a).contains (f y) &&
        geom F' (f x) (f y) == geom F x y

def checkEZ (G H : LGraph) (fG fH : List Fact) (f : Nat → Nat) : Bool :=
  fG.length == fH.length && wfB G.bonds fG && wfB H.bonds fH &&
    (both fG).all fun F => (both fH).any (matchB G H f F)

theorem wfB_sound {bs : List LBond} {fs : List Fact} (h : wfB bs fs = true) : WF bs fs := by
  intro F hF
  simp only [wfB, List.all_eq_true, Bool.and_eq_true, decide_eq_true_eq,
    List.contains_iff_mem] at h
  exact h F hF

theorem checkEZ_sound {G H : LGraph} {fG fH : List Fact} {f : Nat → Nat}
    (h : checkEZ G H fG fH f = true) :
    EZIso G H fG fH f ∧ WF G.bonds fG ∧ WF H.bonds fH := by
  simp only [checkEZ, Bool.and_eq_true, beq_iff_eq] at h
  obtain ⟨⟨⟨hlen, hg⟩, hh⟩, hmap⟩ := h
  refine ⟨⟨hlen, fun F hF => ?_⟩, wfB_sound hg, wfB_sound hh⟩
  rw [List.all_eq_true] at hmap
  obtain ⟨F', hF', hm⟩ := List.any_eq_true.mp (hmap F hF)
  simp only [matchB, Bool.and_eq_true, beq_iff_eq, List.all_eq_true,
    List.contains_iff_mem] at hm
  obtain ⟨⟨ha, hb⟩, hp⟩ := hm
  refine ⟨F', hF', ha, hb, fun x hx y hy => ?_⟩
  obtain ⟨⟨mx, my⟩, e⟩ := hp x hx y hy
  exact ⟨mx, my, e⟩

/-- **Same canonical graph, same molecule, same double-bond geometry.** -/
theorem sameCanonEZ_iso {G H P : LGraph} {fG fH fP : List Fact} {f g : Nat → Nat}
    (hG : checkIso G P f = true) (hH : checkIso P H g = true)
    (eG : checkEZ G P fG fP f = true) (eH : checkEZ P H fP fH g = true) :
    IsIso G H (g ∘ f) ∧ EZIso G H fG fH (g ∘ f) :=
  ⟨sameCanon_iso hG hH, ez_trans (checkEZ_sound eG).1 (checkEZ_sound eH).1⟩

end Graph.CanonEZ
