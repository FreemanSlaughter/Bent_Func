import Std

/-!
A six-bit counterexample to G. P. Nagy's Problem 2.
Lean 4.19.0, standard library only. Bool is F₂, with ^^ for addition and && for
multiplication. All checks use kernel reduction or proof-producing tactics.
-/
namespace Nagy.SixBits

abbrev X := Bool × Bool × Bool × Bool
abbrev Input := X × Bool × Bool
abbrev Output := Bool × Bool

def h (x : X) : Bool := (x.1 && x.2.1) ^^ (x.2.2.1 && x.2.2.2)

-- True selects F and false selects G. The last input is named t in both.
def value (mode u z t : Bool) : Output :=
  (t ^^ u, z && (t ^^ (mode && u)))

def fn (mode : Bool) (i : Input) : Output := value mode (h i.1) i.2.1 i.2.2

-- This literal permutation of eight bit positions is a linear automorphism.
def swap (p : Input × Output) : Input × Output :=
  ((p.1.1, p.1.2.1, p.2.1), (p.1.2.2, p.2.2))

-- Add vectors in the graph space coordinatewise over F₂.
def plus (p q : Input × Output) : Input × Output :=
  let x := p.1.1
  let y := q.1.1
  let xy := (x.1 ^^ y.1, x.2.1 ^^ y.2.1, x.2.2.1 ^^ y.2.2.1, x.2.2.2 ^^ y.2.2.2)
  ((xy, p.1.2.1 ^^ q.1.2.1, p.1.2.2 ^^ q.1.2.2),
   (p.2.1 ^^ q.2.1, p.2.2 ^^ q.2.2))

theorem swap_add (p q : Input × Output) : swap (plus p q) = plus (swap p) (swap q) := rfl

theorem swap_involutive (p : Input × Output) : swap (swap p) = p := rfl

theorem graphs (p : Input × Output) :
    p.2 = fn true p.1 ↔ (swap p).2 = fn false (swap p).1 := by
  have bit : ∀ u z t s v : Bool,
      ((s,v) = value true u z t ↔ (t,v) = value false u z s) := by decide
  exact bit (h p.1.1) p.1.2.1 p.1.2.2 p.2.1 p.2.2

-- All affine coordinates are given by the seven coefficients below.
structure Aff where
  p : X
  c : Bool
  z : Bool
  t : Bool

def form (p : X) (c : Bool) (x : X) : Bool :=
  c ^^ (p.1 && x.1) ^^ (p.2.1 && x.2.1) ^^
    (p.2.2.1 && x.2.2.1) ^^ (p.2.2.2 && x.2.2.2)

def base (a : Aff) (z : Bool) (x : X) : Bool := form a.p (a.c ^^ (a.z && z)) x

def ev (a : Aff) (x : X) (z t : Bool) : Bool :=
  base a z x ^^ (a.t && t)

def bits : List Bool := [false, true]
def points : List X :=
  [(false, false, false, false),
   (false, false, false, true),
   (false, false, true, false),
   (false, false, true, true),
   (false, true, false, false),
   (false, true, false, true),
   (false, true, true, false),
   (false, true, true, true),
   (true, false, false, false),
   (true, false, false, true),
   (true, false, true, false),
   (true, false, true, true),
   (true, true, false, false),
   (true, true, false, true),
   (true, true, true, false),
   (true, true, true, true)]

theorem enumeration : points.length = 16 ∧ points.Nodup ∧
    (∀ x : X, x ∈ points) := by
  refine ⟨by decide, by decide, ?_⟩
  rintro ⟨a,b,c,d⟩
  exact (by decide : ∀ i j k l : Bool, (i,j,k,l) ∈ points) a b c d

def total (f : X → Nat) : Nat := (points.map f).sum

theorem mono {f g : X → Nat} (le : ∀ x, f x ≤ g x) : total f ≤ total g := by
  unfold total
  induction points with
  | nil => exact Nat.le_refl _
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons]
    exact Nat.add_le_add (le x) ih

theorem twice (f : X → Nat) : total (fun x => 2 * f x) = 2 * total f := by
  unfold total
  induction points with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons, ih, Nat.mul_add]

def matchH (v : X → Bool) (x : X) : Nat := if h x = v x then 1 else 0

-- Only 32 affine truth tables on four bits are needed for this bound.
set_option maxRecDepth 8192
set_option maxHeartbeats 2000000
theorem h_bound : ∀ (p : X) (c : Bool), total (matchH (form p c)) ≤ 10 := by
  rintro ⟨a,b,c,d⟩
  exact (by decide : ∀ i j k l t : Bool, total (matchH (form (i,j,k,l) t)) ≤ 10) a b c d

theorem xor_forms (p q : X) (c d : Bool) :
    ∃ r : X, (fun x => form p c x ^^ form q d x) = form r (c ^^ d) := by
  refine ⟨(p.1 ^^ q.1, p.2.1 ^^ q.2.1, p.2.2.1 ^^ q.2.2.1,
           p.2.2.2 ^^ q.2.2.2), ?_⟩
  funext x
  have distribute : ∀ a b c : Bool, ((a ^^ b) && c) = ((a && c) ^^ (b && c)) := by decide
  have group : ∀ a b x y : Bool, ((a ^^ x) ^^ (b ^^ y)) = ((a ^^ b) ^^ (x ^^ y)) := by decide
  simp only [form, distribute]
  rw [group, group (c ^^ _ ^^ _), group (c ^^ _), group c]

-- Agreements for the two choices of the last input, holding x and z fixed.
def pairCount (mode u z α β a b : Bool) : Nat :=
  let hit := fun t => if value mode u z t = (a ^^ (α && t), b ^^ (β && t)) then 1 else 0
  hit false + hit true

theorem slope_one : ∀ mode u z β a b : Bool,
    pairCount mode u z true β a b ≤
      (if z = β then 2 else 1) * (if u = a then 1 else 0) := by decide

theorem slope_zero_F : ∀ u z β a b : Bool,
    pairCount true u z false β a b ≤ 1 := by decide

theorem slope_zero_G : ∀ u z β a b : Bool,
    pairCount false u z false β a b ≤
      (if z = β then 1 else if u = (a ^^ b) then 1 else 0) := by decide

def slice (mode : Bool) (a b : Aff) (z : Bool) : Nat :=
  total fun x => pairCount mode (h x) z a.t b.t (base a z x) (base b z x)

theorem slice_one (mode : Bool) (a b : Aff) (ha : a.t = true) (z : Bool) :
    slice mode a b z ≤ if z = b.t then 20 else 10 := by
  unfold slice
  rw [ha]
  have bound : total (matchH (base a z)) ≤ 10 := h_bound a.p _
  have le := mono (fun x => slope_one mode (h x) z b.t (base a z x) (base b z x))
  change _ ≤ total (fun x => (if z = b.t then 2 else 1) * matchH (base a z) x) at le
  by_cases hz : z = b.t
  · simp only [if_pos hz, twice] at le ⊢
    omega
  · simp only [hz, if_false, Nat.one_mul] at le ⊢
    exact Nat.le_trans le bound

theorem slice_F (a b : Aff) (ha : a.t = false) (z : Bool) :
    slice true a b z ≤ 16 := by
  unfold slice
  rw [ha]
  exact Nat.le_trans (mono (fun x => slope_zero_F (h x) z b.t (base a z x) (base b z x)))
    (by decide : total (fun _ => 1) ≤ 16)

theorem slice_G (a b : Aff) (ha : a.t = false) (z : Bool) :
    slice false a b z ≤ if z = b.t then 16 else 10 := by
  unfold slice
  rw [ha]
  have le := mono (fun x => slope_zero_G (h x) z b.t (base a z x) (base b z x))
  by_cases hz : z = b.t
  · simp only [if_pos hz] at le ⊢
    exact Nat.le_trans le (by decide : total (fun _ => 1) ≤ 16)
  · simp only [if_neg hz] at le ⊢
    refine Nat.le_trans le ?_
    change total (matchH (fun x => base a z x ^^ base b z x)) ≤ 10
    unfold base
    obtain ⟨r, eq⟩ := xor_forms a.p b.p (a.c ^^ (a.z && z)) (b.c ^^ (b.z && z))
    rw [eq]
    exact h_bound r _

-- Each mismatch is counted once, regardless of which output bits differ.
def distance (f : Input → Output) (a b : Aff) : Nat :=
  let hit := fun x z t => if f (x,z,t) = (ev a x z t, ev b x z t) then 1 else 0
  let count := fun z => total (fun x => hit x z false + hit x z true)
  64 - (count false + count true)

theorem lower (a b : Aff) (mode : Bool) :
    (if mode then 32 else 34) ≤ distance (fn mode) a b := by
  change _ ≤ 64 - (slice mode a b false + slice mode a b true)
  cases ha : a.t with
  | true =>
    have l := slice_one mode a b ha false
    have r := slice_one mode a b ha true
    cases hb : b.t <;> cases mode <;> simp [hb] at l r ⊢ <;> omega
  | false =>
    cases mode with
    | true =>
      have l := slice_F a b ha false
      have r := slice_F a b ha true
      simp only [if_true]
      omega
    | false =>
      have l := slice_G a b ha false
      have r := slice_G a b ha true
      cases hb : b.t <;> simp [hb] at l r ⊢ <;> omega

def zero : Aff := ⟨(false,false,false,false), false, false, false⟩
def last : Aff := {zero with t := true}

def exactDistance (f : Input → Output) (n : Nat) : Prop :=
  (∀ a b : Aff, n ≤ distance f a b) ∧ (∃ a b : Aff, distance f a b = n)

theorem counterexample :
    (∀ p q, swap (plus p q) = plus (swap p) (swap q)) ∧
    (∀ p, swap (swap p) = p) ∧
    (∀ p, p.2 = fn true p.1 ↔ (swap p).2 = fn false (swap p).1) ∧
    exactDistance (fn true) 32 ∧ exactDistance (fn false) 34 := by
  exact ⟨swap_add, swap_involutive, graphs,
    ⟨fun a b => lower a b true, zero, zero, by decide⟩,
    ⟨fun a b => lower a b false, last, zero, by decide⟩⟩

#print axioms counterexample
end Nagy.SixBits
