import Std

/-!
Finite certificate for the exponent table of the (20,10) trace example.
The tuple (l,i,j) stands for the two monomials from L and L^(4^l).
All residues are in the interval 0,...,1022.
-/
namespace TraceExample

abbrev Index := Nat × Nat × Nat

def triples : List Index :=
  [1,3,5,7,9].flatMap fun l => (List.range 10).flatMap fun i =>
    (List.range 10).map fun j => (l,i,j)

def residue (p : Index) : Nat :=
  let (l,i,j) := p
  let e := (4^l + 1) / 5
  (2^i + 2^(j+2*l) + (1023 - e % 1023)) % 1023

def orbit (a : Nat) : List Nat :=
  (List.range 10).map fun k => (a * 2^k) % 1023

def hits (d : Nat) : List Index :=
  triples.filter fun p => (orbit d).contains (residue p)

def missesGap (d : Nat) : Bool :=
  (orbit d).all fun r => decide (r < 592 ∨ 597 < r)

set_option maxRecDepth 30000
set_option maxHeartbeats 10000000

theorem exponentTable :
    triples.length = 500 ∧
    (orbit 183).Nodup ∧ (orbit 51).Nodup ∧
    hits 183 = [(5,5,5)] ∧
    hits 51 = [(3,5,9), (5,7,7), (7,9,5)] ∧
    hits 0 = [(1,9,7), (9,7,9)] ∧
    (orbit 1).all (fun a => decide (a ≠ 0) &&
        !(orbit 183).contains a && !(orbit 51).contains a) = true := by decide

theorem missingExponents :
    missesGap 0 = true ∧ missesGap 1 = true ∧
    triples.all (fun p => missesGap (residue p)) = true := by decide

#print axioms exponentTable
#print axioms missingExponents
end TraceExample
