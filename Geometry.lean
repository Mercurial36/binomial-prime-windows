import Std

/- Integer geometry of the short-window argument.
   u = 2p - k, d = 2n - jk. The prime number estimates are external. -/
namespace Window

def Miss (j d u : Nat) : Prop := (j-2)*u ≤ d ∧ d < j*u

theorem compress {j d U u : Nat} (hj : 4 ≤ j)
    (top : Miss j d U) (h : Miss j d u) (hu : u ≤ U) :
    Miss 4 (2*U) u := by
  have hlt : U < 2*u := by
    apply Nat.lt_of_not_ge; intro bad
    have a := Nat.mul_le_mul_left (j-2) (show 2*u ≤ U by omega)
    have b := Nat.mul_le_mul_right u (show j ≤ (j-2)*2 by omega)
    rw [Nat.mul_assoc] at b
    exact (Nat.not_lt_of_le (Nat.le_trans b (Nat.le_trans a top.1))) h.2
  unfold Miss
  omega

theorem interval {u U : Nat} : Miss 4 (2*U) u ↔ U < 2*u ∧ u ≤ U := by
  unfold Miss
  omega

-- Translate the multiple condition n < jp ≤ n + (2p-k).
theorem translate {k n j p : Nat} (hp : k ≤ 2*p) (hj : 2 ≤ j)
    (hn : j*k ≤ 2*n) :
    (n < j*p ∧ j*p ≤ n+(2*p-k)) ↔ Miss j (2*n-j*k) (2*p-k) := by
  unfold Miss
  have h1 := Nat.mul_le_mul_left j hp
  have h2 := Nat.mul_le_mul_right (2*p-k) hj
  rw [Nat.mul_left_comm j 2 p] at h1
  rw [Nat.sub_mul, Nat.mul_sub j, Nat.mul_left_comm j 2 p]
  omega

end Window
#print axioms Window.compress
#print axioms Window.interval
#print axioms Window.translate

namespace Window

-- Integral weights for threshold 1/q. j runs from 0 through m-1.
def mass (q : Int) : Nat → Int
  | 0 => 0
  | m+1 => mass q m + (m : Int)*(2*q-m)

theorem partial_mass (q : Int) (m : Nat) :
    6 * mass q m = (m : Int)*(m-1 : Int)*(6*q-2*m+1) := by
  induction m with
  | zero => simp [mass]
  | succ m ih =>
    rw [mass, Int.mul_add, ih]
    push_cast
    grind

theorem full_mass (q : Nat) :
    6 * (mass q (2*q) - mass q 4) = 8*(q:Int)^3 - 74*q + 84 := by
  rw [Int.mul_sub, partial_mass, partial_mass]
  push_cast
  grind

end Window
#print axioms Window.full_mass
