import Std

/- Labels 1,...,6 map to bits 0,...,5. The denominator is separate.
   Packed entries run through 12,13,...,16,23,...,56. -/
namespace Audit
set_option maxRecDepth 20000
set_option maxHeartbeats 15000000

def bit (s i : Nat) : Nat := (s / 2^i) % 2
def wt (s : Nat) := ((List.range 6).map (bit s)).sum
def choices := (List.range 64).filter fun s => decide (wt s ≤ 3)
def factor (s i : Nat) : Int := 1 + (bit s i : Int)
def entry (a : List Int) (i j : Nat) : Int :=
  if i == j then 0 else
    let u := min i j
    let v := max i j
    a[(u*(11-u))/2 + (v-u-1)]?.getD 0

def bad (d : Int) (a : List Int) (s : Nat) : Bool :=
  (List.range 6).any fun i =>
    let z := ((List.range 6).map (fun j => entry a i j * factor s j)).sum
    decide (z < -d * factor s i ∨ d * factor s i < z)

def obstruction (d : Int) (a : List Int) (expected : List Nat) : Prop :=
  a.length = 15 ∧ 0 < d ∧
  (a.any fun x => decide (7*d ≤ 6*x ∨ 6*x ≤ -7*d)) = true ∧
  choices.filter (bad d a) = expected

instance (d : Int) (a : List Int) (e : List Nat) : Decidable (obstruction d a e) := by
  unfold obstruction
  infer_instance

theorem row8over7 (x a b c d B : Int)
    (hi : 2*x+a+b+c+d ≤ B)
    (ab : -B ≤ x+2*a+2*b+c+d)
    (acd : -B ≤ x+2*a+b+2*c+2*d)
    (bcd : -B ≤ x+a+2*b+2*c+2*d) : 7*x ≤ 8*B := by omega
#print axioms row8over7

theorem witness1 : obstruction 3 [4,-1,-1,-1,-1,-1,-1,-1,-1,0,1,0,0,1,0] [1,2] := by decide +kernel
#print axioms witness1

theorem witness2 : obstruction 6 [7,-3,-3,-2,0,-3,-3,0,-2,6,0,0,0,0,0] [12,28,44] := by decide +kernel
#print axioms witness2

theorem witness3 : obstruction 12 [14,-6,-4,-3,-3,-6,-4,-4,-2,10,2,0,0,0,0] [28,44,52] := by decide +kernel
#print axioms witness3

theorem witness4 : obstruction 60 [6,6,6,10,10,27,27,-30,-30,27,-30,-30,-30,-30,70] [6,10,12,14,17,33,50,52,56] := by decide +kernel
#print axioms witness4

theorem witness5 : obstruction 20 [-3,16,-3,6,-15,-3,-15,-3,25,-3,6,-15,7,15,-15] [5,10,17,20,21,32,33,36,48] := by decide +kernel
#print axioms witness5

end Audit
