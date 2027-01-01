(* demo.sml - dense linear algebra on small fixed matrices. The first part
   shows exact integer results (products, transpose, determinant, trace),
   printed with Real.round. The second part uses the library's own text form:
   M.toString for exact values and M.fmt with a fixed number of decimals for
   computed ones, so the output is the same on every run and compiler. *)

structure M = Matrix

(* All demo matrices are integer-valued, so every result is an exact integer
   real; render it as an int to sidestep cross-compiler float formatting. *)
fun ri (r : real) = Int.toString (Real.round r)

fun showMat name m =
  let
    val rs = M.toRows m
  in
    print (name ^ " (" ^ Int.toString (M.rows m) ^ "x" ^ Int.toString (M.cols m) ^ "):\n");
    List.app
      (fn row =>
         print ("  [ " ^ String.concatWith " " (List.map ri row) ^ " ]\n"))
      rs
  end

val a = M.fromRows [[1.0, 2.0], [3.0, 4.0]]
val b = M.fromRows [[5.0, 6.0], [7.0, 8.0]]

val () = showMat "A" a
val () = showMat "B" b
val () = showMat "A * B" (M.mul (a, b))
val () = showMat "transpose A" (M.transpose a)
val () = print ("det A   = " ^ ri (M.det a) ^ "\n")
val () = print ("trace A = " ^ ri (M.trace a) ^ "\n")

(* --- text form, solving, least squares, eigenvalues --- *)

fun fixed d m = M.fmt (StringCvt.FIX (SOME d)) m
fun rowOf xs = M.fromRows [xs]
fun say (name, text) = print (name ^ ":\n" ^ text ^ "\n")

val () = say ("kron (A, B) as text", M.toString (M.kron (a, b)))
val () = say ("A to the 5th power", M.toString (M.pow (a, 5)))
val () = say ("inverse of A", fixed 2 (M.inv a))

(* One factorisation, several right-hand sides. *)
val f = M.luFactor a
val () = say ("solutions of A X = B", fixed 2 (M.luSolve f b))

(* Fit y = c0 + c1 x to (0,1), (1,1), (2,2), (3,2): c0 = 0.9, c1 = 0.4. *)
val design = M.fromRows [[1.0, 0.0], [1.0, 1.0], [1.0, 2.0], [1.0, 3.0]]
val {x = coeffs, rank, ...} = M.lstsqMinNorm design [1.0, 1.0, 2.0, 2.0]
val () = say ("least-squares line (rank " ^ Int.toString rank ^ ")", fixed 3 (rowOf coeffs))

(* Symmetric eigenvalues, ascending: 1 and 3. *)
val {values, ...} = M.eigSym (M.fromRows [[2.0, 1.0], [1.0, 2.0]])
val () = say ("eigenvalues of [[2 1] [1 2]]", fixed 3 (rowOf (Array.foldr (op ::) [] values)))

(* A rotation by a quarter turn has the eigenvalues +i and -i. *)
val ev = M.eigvals (M.fromRows [[0.0, ~1.0], [1.0, 0.0]])
val () = say ("eigenvalues of a quarter turn (re im)",
              fixed 3 (M.fromRows (Vector.foldr (fn ((re, im), l) => [re, im] :: l) [] ev)))

(* The 3x3 counting matrix has rank 2; its null space is spanned by (1, -2, 1). *)
val nine = M.fromRows [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]]
val () = print ("rank of the counting matrix = " ^ Int.toString (M.rank nine) ^ "\n")
val () =
  List.app
    (fn z =>
       (* scale so the first entry is 1 *)
       say ("null vector", fixed 3 (rowOf (Vector.foldr (op ::) []
              (M.Vec.scale (1.0 / Vector.sub (z, 0)) z)))))
    (M.nullSpace nine)

(* Text round trip. *)
val () =
  case M.fromString (M.toString (M.inv a)) of
    SOME m => print ("text round trip is exact: "
                     ^ Bool.toString (M.equalWithin 0.0 (m, M.inv a)) ^ "\n")
  | NONE => print "text round trip failed\n"
