import Std

/-!
A four-input, four-output example for G. P. Nagy's Problem 2.
All sums and products of bits are in F₂. The Hamming distance here counts
inputs with unequal output vectors, regardless of the number of unequal bits.
-/
namespace Nagy.FourBits

abbrev X := Bool × Bool × Bool
abbrev Input := X × Bool
abbrev Output := Bool × X

def add (x y : X) : X := (x.1 ^^ y.1, x.2.1 ^^ y.2.1, x.2.2 ^^ y.2.2)
def mul (t : Bool) (x : X) : X := (t && x.1, t && x.2.1, t && x.2.2)
def h (x : X) : Bool := x.1 && x.2.1

-- True selects F = (u, ux), false selects G = (u, tx), with u = t + h(x).
def value (mode : Bool) (x : X) (t : Bool) : Output :=
  (t ^^ h x, mul (t ^^ (mode && h x)) x)

def fn (mode : Bool) (i : Input) : Output := value mode i.1 i.2

-- Swap the last input bit with the first output bit.
def swap (p : Input × Output) : Input × Output :=
  ((p.1.1, p.2.1), (p.1.2, p.2.2))

def plus (p q : Input × Output) : Input × Output :=
  ((add p.1.1 q.1.1, p.1.2 ^^ q.1.2), (p.2.1 ^^ q.2.1, add p.2.2 q.2.2))

theorem swap_add (p q : Input × Output) : swap (plus p q) = plus (swap p) (swap q) := rfl
theorem swap_involutive (p : Input × Output) : swap (swap p) = p := rfl

theorem graphs (p : Input × Output) :
    p.2 = fn true p.1 ↔ (swap p).2 = fn false (swap p).1 := by
  have bit : ∀ u t s : Bool, s = (t ^^ u) ↔ t = (s ^^ u) := by decide
  rcases p with ⟨⟨x,t⟩,s,y⟩
  simp only [swap, fn, value, Prod.mk.injEq, Bool.true_and, Bool.false_and, Bool.xor_false]
  constructor
  · rintro ⟨rfl, rfl⟩
    exact ⟨(bit _ _ _).mp rfl, rfl⟩
  · rintro ⟨hs, hy⟩
    have e := (bit _ _ _).mpr hs
    exact ⟨e, by rw [← e]; exact hy⟩

-- Each scalar affine coordinate has an arbitrary linear part on x,
-- a constant, and a coefficient of the last input t.
structure Aff where
  p : X
  c : Bool
  t : Bool

def form (p : X) (c : Bool) (x : X) : Bool :=
  c ^^ (p.1 && x.1) ^^ (p.2.1 && x.2.1) ^^ (p.2.2 && x.2.2)

def base (a : Aff) (x : X) : Bool := form a.p a.c x

def predict (a b c d : Aff) (x : X) (t : Bool) : Output :=
  (base a x ^^ (a.t && t), add (base b x, base c x, base d x) (mul t (b.t, c.t, d.t)))

def points : List X :=
  [(false,false,false), (false,false,true), (false,true,false), (false,true,true),
   (true,false,false), (true,false,true), (true,true,false), (true,true,true)]

theorem enumeration : points.length = 8 ∧ points.Nodup ∧ (∀ x : X, x ∈ points) := by
  refine ⟨by decide, by decide, ?_⟩
  rintro ⟨a,b,c⟩
  exact (by decide : ∀ i j k : Bool, (i,j,k) ∈ points) a b c

def total (f : X → Nat) : Nat := (points.map f).sum

theorem mono {f g : X → Nat} (le : ∀ x, f x ≤ g x) : total f ≤ total g := by
  unfold total
  induction points with
  | nil => exact Nat.le_refl _
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons]
    exact Nat.add_le_add (le x) ih

theorem total_add (f g : X → Nat) :
    total (fun x => f x + g x) = total f + total g := by
  unfold total
  induction points with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons, ih]
    omega

def matchH (a : Aff) (x : X) : Nat := if h x = base a x then 1 else 0
def bonus (β x : X) : Nat := if x = β then 1 else 0

-- When the first coordinate has t-slope zero, a hit on G forces
-- t = h + base a and hence this equation on the last output bit.
def lastOK (a d : Aff) (x : X) : Nat :=
  if base d x = ((x.2.2 ^^ d.t) && (h x ^^ base a x)) then 1 else 0

set_option maxRecDepth 8192
set_option maxHeartbeats 4000000

theorem h_bound (a : Aff) : total (matchH a) ≤ 6 := by
  rcases a with ⟨⟨i,j,k⟩,c,t⟩
  exact (by decide : ∀ p q r s : Bool, total (matchH ⟨(p,q,r),s,false⟩) ≤ 6) i j k c

theorem one_bonus (β : X) : total (bonus β) = 1 := by
  rcases β with ⟨i,j,k⟩
  exact (by decide : ∀ p q r : Bool, total (bonus (p,q,r)) = 1) i j k

-- The right hand side has cubic term x₁x₂x₃ and cannot be affine.
-- Check the 16 choices of each affine form and the two slopes.
theorem last_bound (a d : Aff) : total (lastOK a d) ≤ 7 := by
  rcases a with ⟨⟨i,j,k⟩,c,t⟩
  rcases d with ⟨⟨l,m,n⟩,w,u⟩
  exact (by decide : ∀ p q r s e f g v z : Bool,
    total (lastOK ⟨(p,q,r),s,false⟩ ⟨(e,f,g),v,z⟩) ≤ 7) i j k c l m n w u

def hit (mode : Bool) (a b c d : Aff) (x : X) (t : Bool) : Prop :=
  value mode x t = predict a b c d x t

instance (mode : Bool) (a b c d : Aff) (x : X) (t : Bool) :
    Decidable (hit mode a b c d x t) := by unfold hit; infer_instance

def count (mode : Bool) (a b c d : Aff) (x : X) : Nat :=
  (if hit mode a b c d x false then 1 else 0) + (if hit mode a b c d x true then 1 else 0)

theorem first_bit (mode : Bool) (a b c d : Aff) (x : X) (t : Bool)
    (e : hit mode a b c d x t) :
    (t ^^ h x) = (base a x ^^ (a.t && t)) := congrArg Prod.fst e

theorem both_hits (mode : Bool) (a b c d : Aff) (x : X)
    (e : hit mode a b c d x false) (f : hit mode a b c d x true) :
    x = (b.t,c.t,d.t) := by
  have bit : ∀ u v w z : Bool, (u && v) = (w ^^ (false && z)) →
      ((true ^^ u) && v) = (w ^^ (true && z)) → v = z := by decide
  have l := congrArg Prod.snd e
  have r := congrArg Prod.snd f
  simp only [value, predict, add, mul, Bool.false_xor, Prod.mk.injEq] at l r
  exact Prod.ext (bit _ _ _ _ l.1 r.1)
    (Prod.ext (bit _ _ _ _ l.2.1 r.2.1) (bit _ _ _ _ l.2.2 r.2.2))

theorem slope_one (mode : Bool) (a b c d : Aff) (ha : a.t = true) (x : X) :
    count mode a b c d x ≤ matchH a x + bonus (b.t,c.t,d.t) x := by
  have needed : ∀ t, hit mode a b c d x t → h x = base a x := by
    intro t e
    have r := first_bit mode a b c d x t e
    rw [ha] at r
    exact (by decide : ∀ i j k : Bool, (i ^^ j) = (k ^^ (true && i)) → j = k) _ _ _ r
  unfold count matchH bonus
  by_cases h₀ : hit mode a b c d x false
  · by_cases h₁ : hit mode a b c d x true
    · rw [if_pos h₀, if_pos h₁, if_pos (needed _ h₀), if_pos (both_hits mode a b c d x h₀ h₁)]
      decide
    · rw [if_pos h₀, if_neg h₁, if_pos (needed _ h₀)]
      omega
  · rw [if_neg h₀]
    by_cases h₁ : hit mode a b c d x true
    · rw [if_pos h₁, if_pos (needed _ h₁)]
      omega
    · rw [if_neg h₁]
      exact Nat.zero_le _

theorem slope_zero (mode : Bool) (a b c d : Aff) (ha : a.t = false) (x : X) :
    count mode a b c d x ≤ 1 := by
  unfold count
  by_cases e : hit mode a b c d x false
  · have n : ¬ hit mode a b c d x true := by
      intro f
      have l := first_bit mode a b c d x false e
      have r := first_bit mode a b c d x true f
      rw [ha] at l r
      exact (by decide : ∀ i j : Bool, (false ^^ i) = (j ^^ (false && false)) →
        (true ^^ i) = (j ^^ (false && true)) → False) _ _ l r
    rw [if_pos e, if_neg n]
    decide
  · rw [if_neg e]
    split <;> decide

theorem slope_zero_G (a b c d : Aff) (ha : a.t = false) (x : X) :
    count false a b c d x ≤ lastOK a d x := by
  have necessary : ∀ t, hit false a b c d x t →
      base d x = ((x.2.2 ^^ d.t) && (h x ^^ base a x)) := by
    intro t e
    have l := first_bit false a b c d x t e
    rw [ha] at l
    have r := congrArg (fun o : Output => o.2.2.2) e
    exact (by decide : ∀ i j k w u v : Bool,
      (i ^^ j) = (k ^^ (false && i)) →
      ((i ^^ (false && j)) && w) = (u ^^ (i && v)) →
      u = ((w ^^ v) && (j ^^ k))) t (h x) (base a x) x.2.2 (base d x) d.t l r
  unfold lastOK
  split
  · exact slope_zero false a b c d ha x
  · next ne =>
    unfold count
    rw [if_neg (fun e => ne (necessary false e)), if_neg (fun e => ne (necessary true e))]
    decide

def distance (f : Input → Output) (a b c d : Aff) : Nat :=
  let eq := fun x t => if f (x,t) = predict a b c d x t then 1 else 0
  16 - total (fun x => eq x false + eq x true)

theorem lower (mode : Bool) (a b c d : Aff) :
    (if mode then 8 else 9) ≤ distance (fn mode) a b c d := by
  change _ ≤ 16 - total (count mode a b c d)
  cases ha : a.t with
  | true =>
    have le := mono (slope_one mode a b c d ha)
    rw [total_add, one_bonus] at le
    have bound := h_bound a
    cases mode <;> simp <;> omega
  | false =>
    cases mode with
    | true =>
      have le := mono (slope_zero true a b c d ha)
      have n : total (fun _ => 1) = 8 := by decide
      rw [n] at le
      simp
      omega
    | false =>
      have le := Nat.le_trans (mono (slope_zero_G a b c d ha)) (last_bound a d)
      simp
      omega

def zero : Aff := ⟨(false,false,false),false,false⟩
def last : Aff := {zero with t := true}

def exactDistance (f : Input → Output) (n : Nat) : Prop :=
  (∀ a b c d : Aff, n ≤ distance f a b c d) ∧ (∃ a b c d : Aff, distance f a b c d = n)

theorem counterexample :
    (∀ p q, swap (plus p q) = plus (swap p) (swap q)) ∧
    (∀ p, swap (swap p) = p) ∧
    (∀ p, p.2 = fn true p.1 ↔ (swap p).2 = fn false (swap p).1) ∧
    exactDistance (fn true) 8 ∧ exactDistance (fn false) 9 := by
  exact ⟨swap_add, swap_involutive, graphs,
    ⟨lower true, zero, zero, zero, zero, by decide⟩,
    ⟨lower false, last, zero, zero, zero, by decide⟩⟩

#print axioms counterexample
end Nagy.FourBits
