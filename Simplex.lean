import Std

/- Integer certificates. Clearing denominators transfers the linear statements
   to rational data. The geometric reduction and real-valued limits are on paper. -/
namespace Simplex

/-- Adding the four disjoint triple lower inequalities and a singleton upper
    bound costs 11/10 in a row of budget b. a,b',c,d are the four links. -/
theorem rowBound (x a b c d B : Int)
    (singleton : 2*x + a+b+c+d ≤ B)
    (abc : -B ≤ x + 2*a + 2*b + 2*c + d)
    (abd : -B ≤ x + 2*a + 2*b + c + 2*d)
    (acd : -B ≤ x + 2*a + b + 2*c + 2*d)
    (bcd : -B ≤ x + a + 2*b + 2*c + 2*d) :
    10*x ≤ 11*B := by omega

theorem smallerBudget (x p q : Int) (hp : 10*x ≤ 11*p) (hq : 10*x ≤ 11*q) :
    10*x ≤ 11*min p q := by omega

/-- Row one when singleton 2 is absent. Each of four outside links is -3B,
    the pair value is 11(B+t), and t/B is at most 1/10. -/
theorem missingSingleton (B t h : Int) (p : 0 ≤ t) (small : 10*t ≤ B)
    (lo : B ≤ h) (hi : h ≤ 3*B) :
    -10*B ≤ 22*(B+t)-12*B-3*h ∧ 22*(B+t)-12*B-3*h ≤ 10*B := by omega

def bit (s i : Nat) : Nat := (s / 2^i) % 2
def wt (s : Nat) := ((List.range 6).map (bit s)).sum
def choices := (List.range 64).filter fun s => decide (wt s ≤ 3)
def factor (s i : Nat) : Int := 1 + (bit s i : Int)
def entry (triple : Bool) (i j : Nat) : Int :=
  if i == j then 0
  else if max i j < 2 then 111
  else if min i j < 2 then
    if triple then (if max i j == 5 then -23 else -33) else -30
  else 20
def passes (triple : Bool) (s : Nat) : Bool :=
  (List.range 6).all fun i =>
    let v := ((List.range 6).map (fun j => entry triple i j * factor s j)).sum
    decide (-100 * factor s i ≤ v ∧ v ≤ 100 * factor s i)

set_option maxRecDepth 8192
set_option maxHeartbeats 6000000

theorem countChoices : choices.length = 42 := by decide +kernel
theorem twoSingletons : (choices.filter fun s => !(passes false s)) = [1,2] := by
  decide +kernel
theorem oneTriple : (choices.filter fun s => !(passes true s)) = [28] := by
  decide +kernel
#print axioms rowBound
#print axioms smallerBudget
#print axioms missingSingleton
#print axioms countChoices
#print axioms twoSingletons
#print axioms oneTriple
end Simplex
