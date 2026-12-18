import Std

/-! Exact arithmetic for the polynomial in the two-output theorem.
A Row stores scaled values for 1, X, X², X³, X⁴ under the normalized
Bernstein coefficient functional on a subinterval. See the note for how
nonnegative coefficients give a pointwise inequality. -/
namespace TwoOutput
structure Row where
  c : Int
  x : Int
  y : Int
  z : Int
  w : Int

-- The four endpoints are in tenths. Scale by 12 * 10^4 to clear denominators.
def row (a b c d : Int) : Row :=
  ⟨120000, 3000*(a+b+c+d), 200*(a*b+a*c+a*d+b*c+b*d+c*d),
   30*(a*b*c+a*b*d+a*c*d+b*c*d), 12*a*b*c*d⟩

def interval (a b : Int) : List Row :=
  [row a a a a, row a a a b, row a a b b, row a b b b, row b b b b]

def rows := interval 0 5 ++ interval 5 10 ++ interval 10 16

def D (a : Row) := a.y - a.c
def R (a : Row) := -a.x + 4*a.y - a.z
def Dsq (a : Row) := a.w - 2*a.y + a.c
def cyc (a b c : Row) :=
  24*a.y*b.x*c.x - 3*D a*(R b*c.c + R c*b.c) - Dsq a*b.c*c.c

def coefficient (a b c : Row) :=
  cyc a b c + cyc b c a + cyc c a b - 72*a.x*b.x*c.x - 9*D a*D b*D c

set_option maxRecDepth 16384
set_option maxHeartbeats 8000000
theorem nonnegative :
    rows.all (fun a => rows.all (fun b => rows.all (fun c =>
      decide (0 ≤ coefficient a b c)))) = true := by decide

#print axioms nonnegative
end TwoOutput
