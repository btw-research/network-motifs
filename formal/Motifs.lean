import Std

/-! Ordered vertex lists supply the forward orientation.
For graphs take distinct vertices and symmetric loopless adjacency. -/
namespace Motifs
variable {α : Type}

def total (xs : List α) (f : α → Int) : Int := (xs.map f).sum

@[simp] theorem total_nil (f : α → Int) : total [] f = 0 := rfl

@[simp] theorem total_cons (x : α) (xs : List α) (f : α → Int) :
    total (x :: xs) f = f x + total xs f := by simp [total]

theorem total_same (xs : List α) (c : Int) :
    total xs (fun _ => c) = xs.length * c := by
  induction xs with
  | nil => simp
  | cons x xs ih => simp [ih, Int.add_mul, Int.add_comm]

def two (f : α → α → Int) : List α → Int
  | [] => 0
  | a :: xs => total xs (f a) + two f xs

def three (f : α → α → α → Int) : List α → Int
  | [] => 0
  | a :: xs => two (f a) xs + three f xs

theorem total_filter (p : α → Bool) (f : α → Int) (xs : List α) :
    total (xs.filter p) f = total xs (fun a => if p a then f a else 0) := by
  induction xs with
  | nil => simp
  | cons a xs ih => cases h : p a <;> simp [h, ih]

theorem two_filter (p : α → Bool) (f : α → α → Int) (xs : List α) :
    two f (xs.filter p) =
      two (fun a b => if p a && p b then f a b else 0) xs := by
  induction xs with
  | nil => simp [two]
  | cons a xs ih =>
    cases h : p a
    · simp [h, two, ih, total_same]
    · simp [h, two, ih, total_filter]

def triangle (e : α → α → Bool) (a b c : α) : Int :=
  if e a b && e a c then (if e b c then 1 else 0) else 0

/-- Count the edges among each vertex's forward neighbors. -/
def forward (e : α → α → Bool) : List α → Int
  | [] => 0
  | a :: xs => two (fun b c => if e b c then 1 else 0) (xs.filter (e a))
      + forward e xs

theorem forward_count (e : α → α → Bool) (xs : List α) :
    forward e xs = three (triangle e) xs := by
  induction xs with
  | nil => rfl
  | cons a xs ih => rw [forward, two_filter, ih]; rfl

def wedges (xs : List α) : Int := two (fun _ _ => 1) xs
def stars (xs : List α) : Int := three (fun _ _ _ => 1) xs

theorem wedges_add_leaf (a : α) (xs : List α) :
    wedges (a :: xs) = (xs.length : Int) + wedges xs := by
  simp [wedges, two, total_same]

theorem stars_add_leaf (a : α) (xs : List α) :
    stars (a :: xs) = wedges xs + stars xs := rfl

theorem wedges_count (xs : List α) :
    2 * wedges xs = (xs.length : Int) * ((xs.length : Int)-1) := by
  induction xs with
  | nil => simp [wedges, two]
  | cons a xs ih =>
    rw [wedges_add_leaf]
    simp only [List.length_cons, Int.natCast_add, Int.natCast_one,
      Int.mul_add, Int.add_mul, Int.mul_sub, Int.mul_one, Int.one_mul]
    simp only [Int.mul_sub, Int.mul_one] at ih
    omega

theorem stars_count (xs : List α) :
    6 * stars xs =
      (xs.length : Int) * ((xs.length : Int)-1) * ((xs.length : Int)-2) := by
  induction xs with
  | nil => simp [stars, three]
  | cons a xs ih =>
    have h := wedges_count xs
    rw [stars_add_leaf]
    simp only [List.length_cons, Int.natCast_add, Int.natCast_one, Int.mul_sub,
      Int.sub_mul, Int.mul_add, Int.add_mul, Int.one_mul, Int.mul_one] at *
    omega

/-- A 32-bit signed denominator overflows before division by 24. -/
def falling4 (n : Nat) := n * (n-1) * (n-2) * (n-3)

theorem falling4_mono {n m : Nat} (h : n ≤ m) : falling4 n ≤ falling4 m := by
  exact Nat.mul_le_mul
    (Nat.mul_le_mul (Nat.mul_le_mul h (Nat.sub_le_sub_right h 1))
      (Nat.sub_le_sub_right h 2)) (Nat.sub_le_sub_right h 3)

theorem first_overflow (n : Nat) : falling4 n > 2147483647 ↔ 217 ≤ n := by
  constructor
  · intro h
    by_cases u : n ≤ 216
    · have m := falling4_mono u
      have b : falling4 216 ≤ 2147483647 := by decide
      omega
    · omega
  · intro h
    exact Nat.lt_of_lt_of_le (by decide : 2147483647 < falling4 217)
      (falling4_mono h)

end Motifs

#guard Motifs.falling4 216 == 2116828080
#guard Motifs.falling4 217 == 2156580720
#print axioms Motifs.forward_count
#print axioms Motifs.wedges_count
#print axioms Motifs.stars_count
#print axioms Motifs.first_overflow
