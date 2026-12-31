(* Tests for sml-matrix. All real comparisons use an absolute tolerance via
   `near`/`checkNear` so the printed ok/FAIL lines are identical across MLton
   and Poly/ML (no raw Real.toString in labels). *)

structure MatrixTests =
struct
  open Harness
  structure M = Matrix

  val eps = 1E~9

  fun near (a, b) = Real.abs (a - b) <= eps

  fun checkNear name (expected, actual) =
    check name (near (expected, actual))

  (* Every entry of two equal-shaped matrices agrees within eps. *)
  fun matNear (a, b) =
    M.rows a = M.rows b andalso M.cols a = M.cols b andalso
    let
      val ok = ref true
      val () =
        List.app
          (fn i =>
             List.app
               (fn j =>
                  if near (M.sub (a, i, j), M.sub (b, i, j)) then ()
                  else ok := false)
               (List.tabulate (M.cols a, fn j => j)))
          (List.tabulate (M.rows a, fn i => i))
    in
      !ok
    end

  fun checkMat name (expected, actual) = check name (matNear (expected, actual))


  (* ------------------------------------------------------------------
     Helpers for the later sections. Results are compared to a tolerance
     and only ok/FAIL is printed, so no real number reaches the output.
     ------------------------------------------------------------------ *)

  val macheps = 1.0 / 4503599627370496.0   (* 2^~52 *)

  fun upto n = List.tabulate (n, fn i => i)

  fun allIdx (r, c) p =
    List.all (fn i => List.all (fn j => p (i, j)) (upto c)) (upto r)

  fun maxAbs m = M.foldl (fn (x, b) => if Real.abs x > b then Real.abs x else b) 0.0 m

  (* Same shape and every entry within tol; a NaN on either side fails. *)
  fun within tol (a, b) =
    M.rows a = M.rows b andalso M.cols a = M.cols b andalso
    allIdx (M.rows a, M.cols a)
      (fn (i, j) => Real.abs (M.sub (a, i, j) - M.sub (b, i, j)) <= tol)

  (* Within tol relative to the size of the expected matrix. *)
  fun closeTo tol (expected, actual) =
    within (tol * (1.0 + maxAbs expected)) (expected, actual)

  fun nearTol tol (x : real, y) = Real.abs (x - y) <= tol
  fun relNear tol (expected : real, actual) =
    Real.abs (expected - actual) <= tol * (1.0 + Real.abs expected)

  fun vecList v = Vector.foldr (op ::) [] v
  fun vecNear tol (x, y) =
    Vector.length x = Vector.length y andalso
    ListPair.all (nearTol tol) (vecList x, vecList y)

  fun t m = M.transpose m
  fun mm (a, b) = M.mul (a, b)
  fun mmm (a, b, c) = M.mul (M.mul (a, b), c)

  (* Columns orthonormal to within tol. *)
  fun orthoCols tol q = within tol (M.identity (M.cols q), mm (t q, q))

  fun isUpper m = allIdx (M.rows m, M.cols m)
                    (fn (i, j) => j >= i orelse Real.== (M.sub (m, i, j), 0.0))
  fun isLower m = isUpper (t m)

  fun raisesDim th = (ignore (th ()); false) handle M.Dim _ => true | _ => false
  fun raisesSingular th = (ignore (th ()); false) handle M.Singular => true | _ => false
  fun checkDim name th = check name (raisesDim th)
  fun checkSingular name th = check name (raisesSingular th)

  (* The matrix carrying the vector s on its diagonal, r x c. *)
  fun diagMat (r, c, s : int -> real) =
    M.tabulate (r, c, fn (i, j) => if i = j then s i else 0.0)

  (* Parity (+1.0 / ~1.0) of a permutation, by counting inversions. *)
  fun parity (p : int list) =
    let
      fun inv [] = 0
        | inv (x :: xs) = List.length (List.filter (fn y => y < x) xs) + inv xs
    in
      if inv p mod 2 = 0 then 1.0 else ~1.0
    end

  (* Determinant by cofactor expansion along the first row: an independent,
     exponential-time reference for small matrices. *)
  fun cofactorDet m =
    let
      val n = M.rows m
      fun minor j =
        M.tabulate (n - 1, n - 1, fn (i, k) =>
          M.sub (m, i + 1, if k < j then k else k + 1))
    in
      if n = 1 then M.sub (m, 0, 0)
      else
        List.foldl
          (fn (j, s) =>
             s + (if j mod 2 = 0 then 1.0 else ~1.0)
                 * M.sub (m, 0, j) * cofactorDet (minor j))
          0.0 (upto n)
    end

  (* Hadamard's bound on |det|: the product of the row lengths. *)
  fun hadamardBound m =
    List.foldl (fn (i, p) => p * M.Vec.norm2 (M.row (m, i))) 1.0 (upto (M.rows m))

  (* P*A = L*U for the output of M.lu. *)
  fun luReconstructs tol a =
    let
      val {l, u, p, sign = _} = M.lu a
      val n = M.rows a
    in
      closeTo tol (M.tabulate (n, n, fn (i, j) => M.sub (a, Array.sub (p, i), j)),
                   mm (l, u))
    end

  fun binom (n, k) =
    let fun go (i, acc) = if i > k then acc
                          else go (i + 1, acc * Real.fromInt (n - k + i) / Real.fromInt i)
    in if k < 0 orelse k > n then 0.0 else Real.realRound (go (1, 1.0)) end

  fun hilbert n = M.tabulate (n, n, fn (i, j) => 1.0 / Real.fromInt (i + j + 1))

  (* Closed-form inverse of the Hilbert matrix (integer entries); with
     1-based i, j:  (-1)^(i+j) (i+j-1) C(n+i-1, n-j) C(n+j-1, n-i) C(i+j-2, i-1)^2 *)
  fun hilbertInverse n =
    M.tabulate (n, n, fn (i0, j0) =>
      let val i = i0 + 1 and j = j0 + 1
          val c = binom (i + j - 2, i - 1)
      in
        (if (i + j) mod 2 = 0 then 1.0 else ~1.0) * Real.fromInt (i + j - 1)
        * binom (n + i - 1, n - j) * binom (n + j - 1, n - i) * c * c
      end)

  fun frank n =
    M.tabulate (n, n, fn (i, j) =>
      if j >= i then Real.fromInt (n - j)
      else if j = i - 1 then Real.fromInt (n - i) else 0.0)

  (* Companion matrix of x^n + c_(n-1) x^(n-1) + ... + c_0, given [c_0, ...]. *)
  fun companion cs =
    let val n = List.length cs
    in
      M.tabulate (n, n, fn (i, j) =>
        if j = n - 1 then ~ (List.nth (cs, i))
        else if i = j + 1 then 1.0 else 0.0)
    end

  (* Every expected (re, im) has its own computed eigenvalue within tol. *)
  fun sameSpectrum tol (expected : (real * real) list, actual : (real * real) vector) =
    let
      fun take (_, []) = NONE
        | take ((re, im), (x as (r, i)) :: rest) =
            if nearTol tol (re, r) andalso nearTol tol (im, i) then SOME rest
            else Option.map (fn l => x :: l) (take ((re, im), rest))
      fun go ([], left) = List.null left
        | go (e :: es, left) =
            (case take (e, left) of NONE => false | SOME left' => go (es, left'))
    in
      go (expected, vecList actual)
    end

  (* Zero below the first subdiagonal, and no two consecutive non-zero
     subdiagonal entries: 1 x 1 and 2 x 2 diagonal blocks only. *)
  fun quasiTriangular m =
    let val n = M.rows m
    in
      allIdx (n, n) (fn (i, j) => i <= j + 1 orelse Real.== (M.sub (m, i, j), 0.0))
      andalso
      List.all (fn i => Real.== (M.sub (m, i, i - 1), 0.0)
                        orelse Real.== (M.sub (m, i + 1, i), 0.0))
        (List.tabulate (Int.max (n - 2, 0), fn i => i + 1))
    end

  fun showM m = M.fmt (StringCvt.SCI (SOME 17)) m

  (* Run a property; on failure print the shrunk counterexample too. *)
  fun prop name p =
    case Check.quickCheck p of
      Check.Passed _ => check name true
    | r => (check name false; print (Check.report r ^ "\n"))

  (* Random r x c matrix with entries in [-10, 10]. *)
  val genEntry10 = Check.realRange (~10.0, 10.0)
  fun genShape (r, c) : M.t Check.gen =
    Check.map (fn xs => M.fromVector (r, c, Vector.fromList xs))
      (Check.listOfLen (r * c) genEntry10)
  val genAny : M.t Check.gen =
    Check.bind (Check.choose (1, 6)) (fn r =>
    Check.bind (Check.choose (1, 6)) (fn c => genShape (r, c)))
  val genSquare : M.t Check.gen =
    Check.bind (Check.choose (1, 6)) (fn n => genShape (n, n))
  val genSquarePair : (M.t * M.t) Check.gen =
    Check.bind (Check.choose (1, 6)) (fn n =>
      Check.tuple2 (genShape (n, n), genShape (n, n)))
  val genTall : M.t Check.gen =
    Check.bind (Check.choose (1, 6)) (fn c =>
    Check.bind (Check.choose (c, 6)) (fn r => genShape (r, c)))

  (* ||a - b||_F <= c * n * macheps * ||a||_F *)
  fun residualOk c (a, b) =
    M.normFro (M.sub' (a, b))
    <= c * Real.fromInt (Int.max (M.rows a, M.cols a)) * macheps * M.normFro a

  (* Fixtures shared by the later sections. *)
  val a23 = M.fromRows [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]
  val nine = M.fromRows [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]]
  val two = M.fromRows [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 10.0]]
  val k2 = M.fromRows [[1.0, 2.0], [3.0, 4.0]]
  val sing2 = M.fromRows [[1.0, 2.0], [2.0, 4.0]]
  val dep = M.fromRows [[1.0, 2.0], [2.0, 4.0], [3.0, 6.0]]
  val d43 = M.fromRows [[2.0, ~1.0, 3.0], [0.5, 4.0, ~2.0], [~3.0, 1.0, 1.0], [1.0, 2.0, 5.0]]
  val spd = M.fromRows [[4.0, 12.0, ~16.0], [12.0, 37.0, ~43.0], [~16.0, ~43.0, 98.0]]
  (* det sa = ~1; sa * (2, 3, ~1) = sb *)
  val sa = M.fromRows [[2.0, 1.0, ~1.0], [~3.0, ~1.0, 2.0], [~2.0, 1.0, 2.0]]
  val sb = [8.0, ~11.0, ~3.0]

  fun pow2 k = if k <= 0 then 1.0 else 2.0 * pow2 (k - 1)
  fun pow10 k = if k <= 0 then 1.0 else 10.0 * pow10 (k - 1)

  (* schur / eigvals that turn a failure to converge into NaN results, so a
     regression prints FAIL lines instead of aborting the whole suite. *)
  fun nanMat n = M.make (n, n) (0.0 / 0.0)
  fun schurS a = M.schur a handle M.NoConvergence => {t = nanMat (M.rows a), z = nanMat (M.rows a)}
  fun eigS a = M.eigvals a
               handle M.NoConvergence => Vector.tabulate (M.rows a, fn _ => (0.0 / 0.0, 0.0 / 0.0))

  (* ------------------------------------------------------------------
     Regression tests for the faults found in review.
     ------------------------------------------------------------------ *)
  fun reviewFixes () =
    let
      val h5 = M.tabulate (5, 5, fn (i, j) => Real.fromInt ((7 * i + 3 * j * j + i * j) mod 11 - 5))
      val rot90 = M.fromRows [[0.0, ~1.0], [1.0, 0.0]]
      val scales = [("1e-300", 1E~300), ("1e-200", 1E~200), ("1e-160", 1E~160),
                    ("1e160", 1E160), ("1e200", 1E200), ("1e300", 1E300)]
      fun unscaleEv k ev = Vector.map (fn (re, im) => (re / k, im / k)) ev

      val () = section "review: schur / eigvals at any scale"
      (* [[1 2],[3 4]] has eigenvalues (5 +- sqrt 33) / 2 *)
      val r33 = Math.sqrt 33.0
      val () =
        List.app
          (fn (nm, k) =>
             let
               val {t = tt, z} = schurS (M.scale k h5)
             in
               check ("eigvals of k * [[1 2],[3 4]], k = " ^ nm)
                 (sameSpectrum 1E~12 ([((5.0 + r33) / 2.0, 0.0), ((5.0 - r33) / 2.0, 0.0)],
                                      unscaleEv k (eigS (M.scale k k2))));
               check ("eigvals of k * quarter turn, k = " ^ nm)
                 (sameSpectrum 1E~12 ([(0.0, 1.0), (0.0, ~1.0)], unscaleEv k (eigS (M.scale k rot90))));
               check ("eigvals of k * 5x5 are k times the eigenvalues, k = " ^ nm)
                 (sameSpectrum 1E~9 (vecList (eigS h5), unscaleEv k (eigS (M.scale k h5))));
               check ("schur of k * 5x5: a = z * t * transpose z, k = " ^ nm)
                 (closeTo 1E~11 (h5, mmm (z, M.scale (1.0 / k) tt, t z))
                  andalso orthoCols 1E~12 z andalso quasiTriangular tt);
               check ("schur of k * 2x2 symmetric is diagonal, k = " ^ nm)
                 (let val {t = t2, ...} = schurS (M.scale k (M.fromRows [[2.0, 1.0], [1.0, 2.0]]))
                  in sameSpectrum 1E~12 ([(3.0, 0.0), (1.0, 0.0)],
                                         Vector.fromList [(M.sub (t2, 0, 0) / k, M.sub (t2, 1, 0) / k),
                                                          (M.sub (t2, 1, 1) / k, M.sub (t2, 0, 1) / k)]) end)
             end)
          scales
      val () = check "scaling by a power of two scales the eigenvalues exactly"
                 (ListPair.allEq (fn ((a, b), (c, d)) => Real.== (a * pow2 700, c) andalso Real.== (b * pow2 700, d))
                    (vecList (eigS (M.scale 4.0 h5)), vecList (eigS (M.scale (4.0 * pow2 700) h5))))

      val () = section "review: schur / eigvals converge where single exceptional shifts stalled"
      val stall = M.fromRows [[0.0, 0.0, 1.0, 0.0], [~4E~10, 0.0, 0.0, 1.0],
                              [1.0, 0.0, 0.0, 1E~9], [0.0, 1.0, 0.0, 0.0]]
      val () = check "perturbed permutation 4x4: eigvals converges"
                 ((ignore (M.eigvals stall); true) handle M.NoConvergence => false)
      val () = check "perturbed permutation 4x4: schur converges"
                 ((ignore (M.schur stall); true) handle M.NoConvergence => false)
      val {t = st, z = sz} = schurS stall
      val () = check "perturbed permutation 4x4: a = z * t * transpose z"
                 (closeTo 1E~12 (stall, mmm (sz, st, t sz)) andalso orthoCols 1E~12 sz
                  andalso quasiTriangular st)
      (* the unperturbed permutation has the double eigenvalues 1 and ~1 *)
      val () = check "perturbed permutation 4x4: eigenvalues near 1, 1, ~1, ~1"
                 (sameSpectrum 1E~8 ([(1.0, 0.0), (1.0, 0.0), (~1.0, 0.0), (~1.0, 0.0)],
                                     Vector.map (fn (re, im) => (re, if Real.abs im < 1E~8 then 0.0 else im)) (eigS stall)))
      (* A deterministic batch of signed permutations with a few tiny
         perturbations, the family that used to stall. *)
      (* small enough that the product fits a 32-bit int *)
      val state = ref 12345
      fun rnd n = (state := (!state * 1103 + 12345) mod 1048573; (!state div 8) mod n)
      fun perturbed n =
        let
          val p = Array.tabulate (n, fn i => i)
          val () = List.app (fn i => let val j = rnd (i + 1) val x = Array.sub (p, i)
                                     in Array.update (p, i, Array.sub (p, j)); Array.update (p, j, x) end)
                     (List.rev (upto n))
        in
          M.tabulate (n, n, fn (i, j) =>
            (if Array.sub (p, i) = j then (if rnd 2 = 0 then 1.0 else ~1.0) else 0.0)
            + (if rnd 5 = 0 then Real.fromInt (rnd 21 - 10) * 1E~10 else 0.0))
        end
      val batch = List.tabulate (400, fn i => perturbed (4 + i mod 6))
      val () = check "400 perturbed signed permutations: schur converges with a small residual"
                 (List.all (fn a => let val {t = tt, z} = schurS a
                                    in closeTo 1E~11 (a, mmm (z, tt, t z)) andalso quasiTriangular tt end) batch)
      val () = check "400 perturbed signed permutations: eigenvalues have modulus 1"
                 (List.all (fn a => Vector.all (fn (re, im) => nearTol 1E~6 (1.0, Math.sqrt (re * re + im * im)))
                                      (eigS a)) batch)

      val () = section "review: eigvals balances"
      (* D * S * inverse D for a symmetric S and D = diag (1E8, 1E~8, 1E8, 1E~8):
         the eigenvalues are those of S, which eigSym gives. Without balancing
         the QR iteration returns the diagonal 1, 2, 3, 4 instead. *)
      val symS = M.tabulate (4, 4, fn (i, j) => if i = j then Real.fromInt (i + 1) else 1.0)
      fun dscale i = if i mod 2 = 0 then 1E8 else 1E~8
      val unbal = M.mapi (fn (i, j, x) => x * dscale i / dscale j) symS
      val () = check "badly scaled similarity of a symmetric matrix keeps its eigenvalues"
                 (sameSpectrum 1E~9
                    (List.map (fn x => (x, 0.0)) (Array.foldr (op ::) [] (#values (M.eigSym symS))),
                     eigS unbal))

      val () = section "review: SVD-based additions at any scale"
      fun one x = M.fromRows [[x]]
      val () = check "svdValues 1x1 huge and tiny"
                 (vecNear 0.0 (Vector.fromList [1E300], M.svdValues (one 1E300))
                  andalso vecNear 0.0 (Vector.fromList [1E~300], M.svdValues (one ~1E~300)))
      val () = check "a tiny non-zero 1x1 matrix has no null space"
                 (List.null (M.nullSpace (one 1E~300)) andalso List.null (M.nullSpace (one 1E300)))
      val () = check "range and projector of a tiny 1x1 matrix"
                 (List.length (M.range (one 1E~300)) = 1
                  andalso within 0.0 (one 1.0, M.projector (one 1E~300))
                  andalso within 0.0 (one 1.0, M.projector (one 1E300)))
      val () = check "rankWith on tiny and huge 1x1"
                 (M.rankWith 1E~12 (one 1E~300) = 1 andalso M.rankWith 1E~12 (one 1E300) = 1)
      val () = check "pinvWith on tiny and huge 1x1"
                 (relNear 1E~15 (1.0, M.sub (M.pinvWith 1E~12 (one 1E~300), 0, 0) * 1E~300)
                  andalso relNear 1E~15 (1.0, M.sub (M.pinvWith 1E~12 (one 1E300), 0, 0) * 1E300))
      val () = check "lstsqMinNorm on a huge 1x1"
                 (let val {x, rank, residual} = M.lstsqMinNorm (one 1E300) [~2.0]
                  in rank = 1 andalso relNear 1E~15 (~2.0, hd x * 1E300) andalso residual <= 1E~12 end)
      val base = M.svdValues k2
      val () =
        List.app
          (fn (nm, k) =>
             let
               val a = M.scale k d43
               val {u, s, vt} = M.svdFull a
               val sc = diagMat (4, 3, fn i => Vector.sub (s, i) / k)
             in
               check ("svdValues scale with the matrix, k = " ^ nm)
                 (ListPair.allEq (relNear 1E~12)
                    (vecList base, List.map (fn x => x / k) (vecList (M.svdValues (M.scale k k2)))));
               check ("svdFull reconstructs, k = " ^ nm)
                 (closeTo 1E~12 (d43, mmm (u, sc, vt)) andalso orthoCols 1E~8 u andalso orthoCols 1E~8 vt);
               check ("rank, null space and range do not depend on the scale, k = " ^ nm)
                 (M.rankWith 1E~9 a = 3 andalso List.null (M.nullSpace a)
                  andalso List.length (M.range a) = 3
                  andalso M.rankWith 1E~9 (M.scale k nine) = 2
                  andalso List.length (M.nullSpace (M.scale k nine)) = 1
                  andalso List.length (M.range (M.scale k nine)) = 2);
               check ("projector does not depend on the scale, k = " ^ nm)
                 (within 1E~8 (M.projector nine, M.projector (M.scale k nine)));
               check ("pinvWith: a * pinv a * a = a, k = " ^ nm)
                 (closeTo 1E~9 (d43, mmm (d43, M.scale k (M.pinvWith 1E~9 a), d43)));
               check ("lstsqMinNorm scales inversely, k = " ^ nm)
                 (let val {x, rank, ...} = M.lstsqMinNorm (M.scale k nine) [1.0, 0.0, 2.0]
                      val {x = x0, ...} = M.lstsqMinNorm nine [1.0, 0.0, 2.0]
                  in rank = 2 andalso ListPair.allEq (nearTol 1E~9) (x0, List.map (fn v => v * k) x) end)
             end)
          [("1e-300", 1E~300), ("1e-200", 1E~200), ("1e200", 1E200), ("1e300", 1E300)]
      val () = check "qrPivot rank at scale 1e300"
                 (#rank (M.qrPivot (M.scale 1E300 nine)) = 2 andalso #rank (M.qrPivot (M.scale 1E~300 nine)) = 2)

      val () = section "review: qrPivot cut-off, text, pow, sizes"
      fun dg (x, y) = M.fromRows [[x, 0.0], [0.0, y]]
      val () = checkInt "qrPivot keeps a diagonal entry of 1e-6" (2, #rank (M.qrPivot (dg (1.0, 1E~6))))
      val () = checkInt "qrPivot drops a diagonal entry of 1e-10" (1, #rank (M.qrPivot (dg (1.0, 1E~10))))
      val () = checkString "toString keeps the sign of negative zero" ("0 -0", M.toString (M.fromRows [[0.0, ~0.0]]))
      val () = check "negative zero survives the round trip"
                 (case M.fromString (M.toString (M.fromRows [[~0.0, 0.0]])) of
                    SOME m => Real.signBit (M.sub (m, 0, 0)) andalso not (Real.signBit (M.sub (m, 0, 1)))
                              andalso Real.== (M.sub (m, 0, 0), 0.0)
                  | NONE => false)
      val () = checkString "fmt still prints no negative zero" ("0.0", M.fmt (StringCvt.FIX (SOME 1)) (M.fromRows [[~0.0]]))
      (* Just below a power of two only the decimal on the far side is short. *)
      val () = checkString "2^-1017 prints with 16 digits"
                 ("7.120236347223045E-307", M.toString (M.fromRows [[1.0 / pow2 1017]]))
      val () = check "every power of two reads back exactly and needs at most 17 digits"
                 (List.all
                    (fn x =>
                       let val s = M.toString (M.fromRows [[x]])
                           val digits = List.filter Char.isDigit
                                          (String.explode (hd (String.tokens (fn c => c = #"E") s)))
                           fun strip (#"0" :: r) = strip r | strip l = l
                       in
                         List.length (strip (List.rev (strip digits))) <= 17 andalso
                         (case M.fromString s of SOME m => Real.== (M.sub (m, 0, 0), x) | NONE => false)
                       end)
                    (List.tabulate (1024, pow2)
                     @ List.tabulate (1022, fn k => 1.0 / pow2 (k + 1))
                     @ List.tabulate (52, fn k => Real.minPos * pow2 k)))
      val () = check "form feed and vertical tab are not blanks"
                 (not (Option.isSome (M.fromString "1\f2")) andalso not (Option.isSome (M.fromString "1\v2"))
                  andalso not (Option.isSome (M.fromString "1 2\f\n3 4")))
      val () = check "a number of more than 100000 digits is refused"
                 (not (Option.isSome (M.fromString (CharVector.tabulate (100001, fn _ => #"1"))))
                  andalso Option.isSome (M.fromString (CharVector.tabulate (1000, fn _ => #"1"))))
      val infm = M.fromRows [[Real.posInf, 1.0], [1.0, 1.0]]
      val () = check "pow (a, 1) is a, entry for entry, even with an infinite entry"
                 (allIdx (2, 2) (fn (i, j) => Real.== (M.sub (infm, i, j), M.sub (M.pow (infm, 1), i, j))))
      val () = check "pow (a, 1) is a copy"
                 (let val a = M.copy k2 val b = M.pow (a, 1)
                  in M.update (b, 0, 0, 99.0); Real.== (M.sub (a, 0, 0), 1.0) end)
      val () = check "pow 2, 3, 4, 7 against repeated mul"
                 (within 0.0 (mm (k2, k2), M.pow (k2, 2))
                  andalso within 0.0 (mm (mm (k2, k2), k2), M.pow (k2, 3))
                  andalso within 0.0 (mm (mm (k2, k2), mm (k2, k2)), M.pow (k2, 4))
                  andalso within 0.0 (mm (mm (mm (k2, k2), mm (k2, k2)), mm (mm (k2, k2), k2)), M.pow (k2, 7)))
      val () = checkDim "fromVector with an area beyond int is Dim, not Overflow"
                 (fn () => M.fromVector (65536, 65536, Vector.fromList []))
    in
      ()
    end

  fun additions5 () =
    let
      (* ============ row 13: properties on random matrices ============ *)
      val () = section "Matrix: properties on random 1..6 x 1..6 matrices (sml-check)"
      fun show2 (a, b) = showM a ^ "\n--\n" ^ showM b

      val () = prop "prop: P*A = L*U to rounding error"
        (Check.forAll genSquare showM (fn a =>
           let
             val {l, u, p, sign} = M.lu a
             val n = M.rows a
             val pa = M.tabulate (n, n, fn (i, j) => M.sub (a, Array.sub (p, i), j))
           in
             residualOk 20.0 (pa, mm (l, u)) andalso isLower l andalso isUpper u
             andalso Real.== (sign, parity (Array.foldr (op ::) [] p))
           end))

      val () = prop "prop: A = Q*R (Gram-Schmidt qr) to rounding error"
        (Check.forAll genTall showM (fn a =>
           (let val {q, r} = M.qr a
            in residualOk 20.0 (a, mm (q, r)) andalso isUpper r end)
           handle M.Singular => true))

      val () = prop "prop: A = Q*R (qrThin, qrFull, qrPivot), any shape"
        (Check.forAll genAny showM (fn a =>
           let
             val {q, r} = M.qrThin a
             val {q = qf, r = rf} = M.qrFull a
             val {q = qp, r = rp, perm, ...} = M.qrPivot a
             val ap = M.tabulate (M.rows a, M.cols a, fn (i, j) => M.sub (a, i, Vector.sub (perm, j)))
           in
             residualOk 20.0 (a, mm (q, r)) andalso residualOk 20.0 (a, mm (qf, rf))
             andalso residualOk 20.0 (ap, mm (qp, rp))
             andalso orthoCols 1E~13 q andalso orthoCols 1E~13 qf andalso orthoCols 1E~13 qp
             andalso isUpper r andalso isUpper rf andalso isUpper rp
           end))

      val () = prop "prop: A^T A + I = L * L^T to rounding error"
        (Check.forAll genAny showM (fn a =>
           let
             val s = M.add (mm (t a, a), M.identity (M.cols a))
             val l = M.cholesky s
           in
             residualOk 20.0 (s, mm (l, t l)) andalso isLower l
           end))

      val () = prop "prop: A = U*S*Vt to rounding error, U and V orthonormal to 1e-8"
        (Check.forAll genAny showM (fn a =>
           let
             val {u, s, vt} = M.svd a
             val k = Array.length s
           in
             residualOk 50.0 (a, mmm (u, diagMat (k, k, fn i => Array.sub (s, i)), vt))
             andalso orthoCols 1E~8 u andalso orthoCols 1E~8 (t vt)
           end))

      (* eigSym stops when the off-diagonal part is below eps = 1E~9 of the
         matrix, so that is the residual to expect. *)
      val () = prop "prop: (A + A^T) V = V D to 1e-8, V orthonormal"
        (Check.forAll genSquare showM (fn a =>
           let
             val s = M.add (a, t a)
             val {values, vectors} = M.eigSym s
             val n = M.rows a
             val d = diagMat (n, n, fn i => Array.sub (values, i))
           in
             M.normFro (M.sub' (mm (s, vectors), mm (vectors, d))) <= 1E~8 * (1.0 + M.normFro s)
             andalso orthoCols 1E~8 vectors
           end))

      val () = prop "prop: A = Z*T*Z^T (schur) to rounding error, T quasi-triangular"
        (Check.forAll genSquare showM (fn a =>
           let val {t = tt, z} = schurS a
           in
             residualOk 200.0 (a, mmm (z, tt, t z)) andalso orthoCols 1E~12 z
             andalso quasiTriangular tt
           end))

      val () = prop "prop: A = Q*H*Q^T (hessenberg) to rounding error"
        (Check.forAll genSquare showM (fn a =>
           let val {h, q} = M.hessenberg a
           in residualOk 50.0 (a, mmm (q, h, t q)) andalso orthoCols 1E~13 q end))

      val () = prop "prop: eigenvalues sum to the trace and multiply to the determinant"
        (Check.forAll genSquare showM (fn a =>
           let
             val ev = vecList (eigS a)
             val (pr, pi) = List.foldl (fn ((x, y), (c, d)) => (x * c - y * d, x * d + y * c)) (1.0, 0.0) ev
             val bound = hadamardBound a
           in
             nearTol (1E~9 * (1.0 + maxAbs a)) (M.trace a, List.foldl (fn ((x, _), s) => s + x) 0.0 ev)
             andalso nearTol (1E~8 * (1.0 + bound)) (M.det a, pr)
             andalso Real.abs pi <= 1E~8 * (1.0 + bound)
           end))

      val () = prop "prop: transpose (A*B) = transpose B * transpose A"
        (Check.forAll
           (Check.bind (Check.choose (1, 6)) (fn r =>
            Check.bind (Check.choose (1, 6)) (fn k =>
            Check.bind (Check.choose (1, 6)) (fn c =>
              Check.tuple2 (genShape (r, k), genShape (k, c))))))
           show2
           (fn (a, b) => within 0.0 (t (mm (a, b)), mm (t b, t a))))

      val () = prop "prop: det (A*B) = det A * det B"
        (Check.forAll genSquarePair show2 (fn (a, b) =>
           nearTol (1E~10 * (1.0 + hadamardBound a * hadamardBound b))
             (M.det a * M.det b, M.det (mm (a, b)))))

      val () = prop "prop: det agrees with cofactor expansion (n <= 4)"
        (Check.forAll
           (Check.bind (Check.choose (1, 4)) (fn n => genShape (n, n)))
           showM
           (fn a => nearTol (1E~11 * (1.0 + hadamardBound a)) (cofactorDet a, M.det a)))

      val () = prop "prop: logDet agrees with det"
        (Check.forAll genSquare showM (fn a =>
           let val {sign, logAbs} = M.logDet a
               val d = M.det a
           in nearTol (1E~10 * (1.0 + Real.abs d)) (d, sign * Math.exp logAbs) end))

      val () = prop "prop: solve agrees with inv then mul (well-conditioned A)"
        (Check.forAll
           (Check.bind (Check.choose (1, 6)) (fn n =>
              Check.tuple2 (genShape (n, n), genShape (n, 1))))
           show2
           (fn (a, b) =>
              (if M.cond a > 1E6 then true
               else
                 let
                   val x = M.solve a (vecList (M.col (b, 0)))
                   val y = mm (M.inv a, b)
                   val scale = 1.0 + maxAbs y
                 in
                   ListPair.all (nearTol (1E~8 * scale)) (x, vecList (M.col (y, 0)))
                   andalso within 0.0 (M.solveMany (a, b), M.fromCols [Vector.fromList x])
                 end)
              handle M.Singular => true))

      val () = prop "prop: A * inv A = I (well-conditioned A)"
        (Check.forAll genSquare showM (fn a =>
           (M.cond a > 1E6 orelse within 1E~8 (M.identity (M.rows a), mm (a, M.inv a)))
           handle M.Singular => true))

      val () = prop "prop: singular values squared are the eigenvalues of A^T A"
        (Check.forAll genAny showM (fn a =>
           let
             val g = if M.rows a >= M.cols a then mm (t a, a) else mm (a, t a)
             val {values, ...} = M.eigSym g
             val s = M.svdValues a
             val k = Vector.length s
             val top = Vector.sub (s, 0)
           in
             (* values ascend, s descends *)
             List.all (fn i => nearTol (1E~7 * (1.0 + top * top))
                                 (Array.sub (values, k - 1 - i), Vector.sub (s, i) * Vector.sub (s, i)))
               (upto k)
           end))

      (* U * diag (d) * V^T with orthogonal U, V and r values of d in [1, 2],
         the rest zero: rank exactly r, singular values d. *)
      val genKnownRank =
        Check.bind genAny (fn a =>
        Check.bind (Check.choose (0, Int.min (M.rows a, M.cols a))) (fn r =>
        Check.map (fn ds => (a, r, ds)) (Check.listOfLen r (Check.realRange (1.0, 2.0)))))
      fun knownRank (a, r, ds) =
        let
          val u = #q (M.qrFull a) and v = #q (M.qrFull (t a))
        in
          mmm (u, diagMat (M.rows a, M.cols a, fn i => if i < r then List.nth (ds, i) else 0.0), t v)
        end
      fun showKnown (a, r, ds) = showM a ^ "\nrank " ^ Int.toString r
      val () = prop "prop: rank, rankWith, qrPivot, nullSpace and range on a matrix of known rank"
        (Check.forAll genKnownRank showKnown (fn (x as (a, r, _)) =>
           let val b = knownRank x
           in
             M.rank b = r andalso M.rankWith 1E~6 b = r andalso #rank (M.qrPivot b) = r
             andalso List.length (M.nullSpace b) = M.cols b - r
             andalso List.length (M.range b) = r
             andalso #rank (M.lstsqMinNorm b (List.tabulate (M.rows b, fn i => Real.fromInt i))) = r
           end))

      val () = prop "prop: singular values of a matrix built from known ones"
        (Check.forAll genKnownRank showKnown (fn (x as (a, r, ds)) =>
           let
             val s = vecList (M.svdValues (knownRank x))
             (* descending order of the chosen values, padded with zeros *)
             fun insert (v : real, []) = [v]
               | insert (v, y :: ys) = if v >= y then v :: y :: ys else y :: insert (v, ys)
             val expected = List.foldl insert [] ds
                            @ List.tabulate (List.length s - r, fn _ => 0.0)
           in
             ListPair.allEq (nearTol 1E~9) (expected, s)
           end))

      (* Regression for the scale-dependent tolerances: neither the rank nor
         the condition number may change when the matrix is rescaled. *)
      val () = prop "prop: rank and cond are invariant under scaling by 1e-12 and 1e12"
        (Check.forAll genKnownRank showKnown (fn x =>
           let
             val b = knownRank x
             val c = M.cond b
             fun same k =
               let val bk = M.scale k b
                   val ck = M.cond bk
               in
                 M.rank bk = M.rank b
                 andalso #rank (M.qrPivot bk) = #rank (M.qrPivot b)
                 andalso (if Real.isFinite c then relNear 1E~6 (1.0, ck / c)
                          else not (Real.isFinite ck))
               end
           in
             same 1E~12 andalso same 1E12
           end))

      val () = prop "prop: pinv satisfies the Penrose conditions at any rank"
        (Check.forAll genKnownRank showKnown (fn x =>
           let val b = knownRank x
               val p = M.pinv b
           in
             within 1E~9 (b, mmm (b, p, b)) andalso within 1E~9 (p, mmm (p, b, p))
             andalso M.isSymmetric 1E~9 (mm (b, p)) andalso M.isSymmetric 1E~9 (mm (p, b))
           end))

      val () = prop "prop: lstsqMinNorm solves the normal equations with x in the row space"
        (Check.forAll (Check.tuple2 (genKnownRank, Check.listOfLen 6 genEntry10))
           (fn (k, _) => showKnown k)
           (fn (x, ys) =>
              let
                val b = knownRank x
                val rhs = List.take (ys, M.rows b)
                val {x = sol, ...} = M.lstsqMinNorm b rhs
                val sv = Vector.fromList sol
                val res = M.Vec.axpy (~1.0, Vector.fromList rhs, M.mulVec (b, sv))
              in
                M.Vec.normInf (M.vecMul (res, b)) <= 1E~8
                andalso List.all (fn z => Real.abs (M.Vec.dot (z, sv)) <= 1E~8) (M.nullSpace b)
              end))

      val () = prop "prop: toString / fromString round-trips every entry exactly"
        (Check.forAll
           (Check.tuple2 (genAny, Check.elements [1.0, 1E~300, 1E~17, 1E~3, 1E7, 1E22, 1E150, 1E300]))
           (fn (a, _) => showM a)
           (fn (a, k) =>
              let val b = M.scale k a
              in
                case M.fromString (M.toString b) of
                  SOME c => M.rows b = M.rows c andalso M.cols b = M.cols c
                            andalso allIdx (M.rows b, M.cols b)
                                      (fn (i, j) => Real.== (M.sub (b, i, j), M.sub (c, i, j)))
                | NONE => false
              end))

      val () = prop "prop: luSolve, solveMany and inv agree exactly with solve"
        (Check.forAll genSquarePair show2 (fn (a, b) =>
           (let
              val f = M.luFactor a
              val x = M.luSolve f b
            in
              within 0.0 (x, M.solveMany (a, b)) andalso within 0.0 (M.inv a, M.luInv f)
              andalso Real.== (M.det a, M.luDet f)
              andalso List.all (fn j => ListPair.allEq Real.==
                                  (M.solve a (vecList (M.col (b, j))), vecList (M.col (x, j))))
                    (upto (M.cols b))
            end)
           handle M.Singular => raisesSingular (fn () => M.inv a)))

      val () = prop "prop: hstack / vstack / submatrix take a matrix apart and back"
        (Check.forAll
           (Check.bind genAny (fn a =>
            Check.bind (Check.choose (0, M.rows a)) (fn i =>
            Check.map (fn j => (a, i, j)) (Check.choose (0, M.cols a)))))
           (fn (a, i, j) => showM a ^ "\nsplit at " ^ Int.toString i ^ ", " ^ Int.toString j)
           (fn (a, i, j) =>
              let
                val r = M.rows a and c = M.cols a
                fun block (r0, c0, nr, nc) =
                  if nr = 0 orelse nc = 0 then NONE
                  else SOME (M.submatrix (a, {row = r0, col = c0, rows = nr, cols = nc}))
                fun hcat bs = case List.mapPartial (fn b => b) bs of [] => NONE | l => SOME (M.hstack l)
                val top = hcat [block (0, 0, i, j), block (0, j, i, c - j)]
                val bottom = hcat [block (i, 0, r - i, j), block (i, j, r - i, c - j)]
              in
                within 0.0 (a, M.vstack (List.mapPartial (fn b => b) [top, bottom]))
              end))
    in
      reviewFixes ()
    end

  fun additions4 () =
    let
      (* ============ row 15: classic matrices with known answers ============ *)
      val () = section "Hilbert matrix"
      (* det H_n = c_n^4 / c_2n with c_n = 1! 2! ... (n-1)! *)
      fun fact k = if k <= 1 then 1.0 else Real.fromInt k * fact (k - 1)
      fun cn n = List.foldl (fn (i, p) => p * fact i) 1.0 (List.tabulate (n - 1, fn i => i + 1))
      fun hilbertDet n = Math.pow (cn n, 4.0) / cn (2 * n)
      val () = check "closed-form inverse really is the inverse (n = 3..6)"
                 (List.all (fn n => within 1E~9 (M.identity n, mm (hilbertInverse n, hilbert n))) [3, 4, 5, 6])
      val () = check "closed-form determinant: 1/2160 for n = 3" (relNear 1E~12 (1.0, hilbertDet 3 * 2160.0))
      val () =
        List.app
          (fn n =>
             let
               val h = hilbert n
               val name = "hilbert " ^ Int.toString n
               val exact = hilbertInverse n
             in
               (* errors grow with the condition number: 5E2, 1.6E4, 4.8E5, 1.5E7 *)
               check (name ^ ": inv against the integer inverse")
                 (within (1E~6 * maxAbs exact) (exact, M.inv h));
               check (name ^ ": det") (relNear 1E~7 (1.0, M.det h / hilbertDet n));
               check (name ^ ": logDet")
                 (nearTol 1E~8 (Math.ln (hilbertDet n), #logAbs (M.logDet h)) andalso Real.== (#sign (M.logDet h), 1.0));
               check (name ^ ": cholesky reconstructs") (closeTo 1E~14 (h, mm (M.cholesky h, t (M.cholesky h))));
               check (name ^ ": solve with a known answer")
                 (ListPair.all (nearTol 1E~7)
                    (List.tabulate (n, fn _ => 1.0),
                     M.solve h (vecList (M.mulVec (h, Vector.tabulate (n, fn _ => 1.0))))));
               checkInt (name ^ ": full rank") (n, M.rank h)
             end)
          [3, 4, 5, 6]

      val () = section "Pascal matrix"
      fun pascal n = M.tabulate (n, n, fn (i, j) => binom (i + j, i))
      fun pascalLower n = M.tabulate (n, n, fn (i, j) => binom (i, j))
      val () =
        List.app
          (fn n =>
             let val name = "pascal " ^ Int.toString n
             in
               check (name ^ ": det = 1") (nearTol 1E~8 (1.0, M.det (pascal n)));
               check (name ^ ": cholesky factor is Pascal's triangle")
                 (within 1E~9 (pascalLower n, M.cholesky (pascal n)));
               check (name ^ ": inverse has integer entries")
                 (allIdx (n, n) (fn (i, j) =>
                    let val x = M.sub (M.inv (pascal n), i, j)
                    in nearTol 1E~4 (Real.realRound x, x) end))
             end)
          [2, 5, 7]

      val () = section "second-difference matrix"
      fun secondDiff n =
        M.tabulate (n, n, fn (i, j) => if i = j then 2.0 else if Int.abs (i - j) = 1 then ~1.0 else 0.0)
      val () =
        List.app
          (fn n =>
             let
               val name = "second difference " ^ Int.toString n
               val a = secondDiff n
               val {values, vectors} = M.eigSym a
               (* 2 - 2 cos (k pi / (n + 1)), k = 1..n, ascending *)
               val exact = List.tabulate (n, fn k =>
                             2.0 - 2.0 * Math.cos (Real.fromInt (k + 1) * Math.pi / Real.fromInt (n + 1)))
             in
               check (name ^ ": eigenvalues") (ListPair.all (nearTol 1E~9) (exact, Array.foldr (op ::) [] values));
               check (name ^ ": eigenvectors are orthonormal") (orthoCols 1E~8 vectors);
               check (name ^ ": A V = V D")
                 (within 1E~8 (mm (a, vectors), mm (vectors, diagMat (n, n, fn i => Array.sub (values, i)))));
               check (name ^ ": det = n + 1") (relNear 1E~10 (Real.fromInt (n + 1), M.det a));
               check (name ^ ": eigvals finds the same values")
                 (sameSpectrum 1E~9 (List.map (fn x => (x, 0.0)) exact, eigS a));
               (* inverse: min (i, j) * (n + 1 - max (i, j)) / (n + 1), 1-based *)
               check (name ^ ": closed-form inverse")
                 (within 1E~10
                    (M.tabulate (n, n, fn (i, j) =>
                       Real.fromInt ((Int.min (i, j) + 1) * (n - Int.max (i, j))) / Real.fromInt (n + 1)),
                     M.inv a))
             end)
          [10, 20]

      val () = section "Wilkinson W21+"
      val w21 = M.tabulate (21, 21, fn (i, j) =>
                  if i = j then Real.fromInt (Int.abs (10 - i))
                  else if Int.abs (i - j) = 1 then 1.0 else 0.0)
      val {values = wv, vectors = wvec} = M.eigSym w21
      val top = Array.sub (wv, 20) and second = Array.sub (wv, 19)
      val () = check "largest eigenvalue is 10.7461941829..." (nearTol 1E~8 (10.7461941829, top))
      val () = check "the largest pair agrees to 1e-9 but is not one eigenvalue"
                 (top - second <= 1E~9 andalso
                  Real.abs (M.Vec.dot (M.col (wvec, 20), M.col (wvec, 19))) <= 1E~8)
      val () = check "A V = V D" (within 1E~8 (mm (w21, wvec), mm (wvec, diagMat (21, 21, fn i => Array.sub (wv, i)))))
      val () = check "trace = sum of eigenvalues" (nearTol 1E~9 (110.0, Array.foldl (op +) 0.0 wv))
      val () = check "eigvals agrees"
                 (sameSpectrum 1E~8 (List.map (fn x => (x, 0.0)) (Array.foldr (op ::) [] wv), eigS w21))

      val () = section "rank-one, zero and permutation matrices"
      val u3 = Vector.fromList [1.0, 2.0, 2.0] and v2 = Vector.fromList [3.0, ~4.0]
      val r1 = M.Vec.outer (u3, v2)
      val {s = r1s, ...} = M.svd r1
      (* |u| = 3, |v| = 5 *)
      val () = check "rank one: singular values (15, 0)"
                 (nearTol 1E~12 (15.0, Array.sub (r1s, 0)) andalso nearTol 1E~12 (0.0, Array.sub (r1s, 1)))
      val () = check "rank one: pinv = v u^T / (|u|^2 |v|^2)"
                 (within 1E~12 (M.scale (1.0 / 225.0) (M.Vec.outer (v2, u3)), M.pinv r1))
      val () = checkInt "rank one: rank" (1, M.rank r1)
      val () = check "rank one: norm2 = normFro" (nearTol 1E~12 (M.normFro r1, M.norm2 r1))
      val z23 = M.zeros (2, 3)
      val () = check "zero: singular values" (Array.all (fn x => Real.== (x, 0.0)) (#s (M.svd z23)))
      val () = check "zero: pinv is the zero matrix of the transposed shape"
                 (within 0.0 (M.zeros (3, 2), M.pinv z23))
      val () = checkInt "zero: rank" (0, M.rank z23)
      val () = check "zero: norm2" (Real.== (0.0, M.norm2 z23))
      fun permMat p = M.tabulate (List.length p, List.length p, fn (i, j) => if List.nth (p, i) = j then 1.0 else 0.0)
      val () =
        List.app
          (fn p =>
             let
               val name = "permutation [" ^ String.concatWith "," (List.map Int.toString p) ^ "]"
               val a = permMat p
               val {l, u, p = lp, sign} = M.lu a
             in
               check (name ^ ": det is the parity") (Real.== (parity p, M.det a));
               check (name ^ ": l = u = identity")
                 (within 0.0 (M.identity (List.length p), l) andalso within 0.0 (M.identity (List.length p), u));
               check (name ^ ": lu sign is the parity") (Real.== (parity p, sign));
               check (name ^ ": inverse is the transpose") (within 0.0 (t a, M.inv a));
               check (name ^ ": lu permutation undoes it")
                 (within 0.0 (M.identity (List.length p),
                              M.tabulate (List.length p, List.length p, fn (i, j) => M.sub (a, Array.sub (lp, i), j))))
             end)
          [[0], [1, 0], [1, 2, 0], [2, 0, 1], [0, 2, 1], [3, 0, 2, 1], [4, 3, 2, 1, 0]]

      (* ============ row 16: text ============ *)
      val () = section "toString"
      val () = checkString "integers and simple fractions"
                 ("1 -2.5\n0.125 1000", M.toString (M.fromRows [[1.0, ~2.5], [0.125, 1000.0]]))
      val () = checkString "a single entry" ("42", M.toString (M.fromRows [[42.0]]))
      val () = checkString "one row" ("1 2 3", M.toString (M.fromRows [[1.0, 2.0, 3.0]]))
      val () = checkString "one column" ("1\n2", M.toString (M.fromRows [[1.0], [2.0]]))
      val () = checkString "shortest digits that round-trip" ("0.1 0.3 1.1", M.toString (M.fromRows [[0.1, 0.3, 1.1]]))
      val () = checkString "0.1 + 0.2 is not 0.3" ("0.30000000000000004", M.toString (M.fromRows [[0.1 + 0.2]]))
      val () = checkString "a third" ("0.3333333333333333", M.toString (M.fromRows [[1.0 / 3.0]]))
      val () = checkString "special values"
                 ("nan inf -inf", M.toString (M.fromRows [[0.0 / 0.0, Real.posInf, Real.negInf]]))
      val () = checkString "large integers stay plain up to 1E20"
                 ("100000000000000000000 1E21 -12300000000", M.toString (M.fromRows [[1E20, 1E21, ~1.23E10]]))
      val () = checkString "small numbers stay plain down to 1E-7"
                 ("0.0000001 1E-8 0.00025 -1.5E-10",
                  M.toString (M.fromRows [[1E~7, 1E~8, 2.5E~4, ~1.5E~10]]))
      val () = checkString "extremes of the double range"
                 ("1.7976931348623157E308 2.2250738585072014E-308 5E-324",
                  M.toString (M.fromRows [[Real.maxFinite, Real.minNormalPos, Real.minPos]]))
      val () = checkString "2^53 and its neighbours"
                 ("9007199254740992 9007199254740991 2251799813685248.5",
                  M.toString (M.fromRows [[pow2 53, pow2 53 - 1.0, pow2 51 + 0.5]]))

      val () = section "fmt"
      val fm = M.fromRows [[1.0, ~2.5], [0.125, ~0.0004]]
      val () = checkString "fmt FIX 2: minus sign, no negative zero"
                 ("1.00 -2.50\n0.13 0.00", M.fmt (StringCvt.FIX (SOME 2)) (M.fromRows [[1.0, ~2.5], [0.13, ~0.0004]]))
      val () = checkString "fmt FIX 0" ("1 -3\n0 0", M.fmt (StringCvt.FIX (SOME 0)) (M.fromRows [[1.0, ~3.0], [0.0, ~0.0]]))
      val () = checkString "fmt SCI 2" ("1.00E0 -2.50E0\n1.25E-1 -4.00E-4", M.fmt (StringCvt.SCI (SOME 2)) fm)
      val () = checkString "fmt special values"
                 ("nan inf -inf", M.fmt (StringCvt.FIX (SOME 3)) (M.fromRows [[0.0 / 0.0, Real.posInf, Real.negInf]]))
      val () = checkString "fmt negative zero" ("0.0", M.fmt (StringCvt.FIX (SOME 1)) (M.fromRows [[~0.0]]))

      val () = section "fromString"
      fun parses (text, rows) =
        case M.fromString text of
          SOME m =>
            let val e = M.fromRows rows
            in
              M.rows e = M.rows m andalso M.cols e = M.cols m andalso
              allIdx (M.rows e, M.cols e) (fn (i, j) => Real.== (M.sub (e, i, j), M.sub (m, i, j)))
            end
        | NONE => false
      fun rejects text = not (Option.isSome (M.fromString text))
      val () = check "two rows" (parses ("1 2\n3 4", [[1.0, 2.0], [3.0, 4.0]]))
      val () = check "one trailing newline is allowed" (parses ("1 2\n3 4\n", [[1.0, 2.0], [3.0, 4.0]]))
      val () = check "tabs, repeated and surrounding blanks" (parses ("  1\t2  \n 3   4", [[1.0, 2.0], [3.0, 4.0]]))
      val () = check "CR LF line ends" (parses ("1 2\r\n3 4\r\n", [[1.0, 2.0], [3.0, 4.0]]))
      val () = check "signs: - ~ +" (parses ("-1.5 ~1.5 +1.5", [[~1.5, ~1.5, 1.5]]))
      val () = check "exponents: E e, signed" (parses ("1E3 1e3 2.5E-1 2.5e~1 1E+2", [[1000.0, 1000.0, 0.25, 0.25, 100.0]]))
      val () = check "leading zeros" (parses ("007 0.50 00.25", [[7.0, 0.5, 0.25]]))
      val () = check "infinities" (parses ("inf -inf +inf ~inf", [[Real.posInf, Real.negInf, Real.posInf, Real.negInf]]))
      val () = check "nan"
                 (case M.fromString "nan 1" of
                    SOME m => Real.isNan (M.sub (m, 0, 0)) andalso Real.== (M.sub (m, 0, 1), 1.0)
                  | NONE => false)
      val () = check "single entry" (parses ("5", [[5.0]]))
      val () = check "empty string" (rejects "")
      val () = check "only a newline" (rejects "\n")
      val () = check "only blanks" (rejects "   ")
      val () = check "ragged rows" (rejects "1 2\n3")
      val () = check "ragged rows, longer" (rejects "1 2\n3 4 5")
      val () = check "blank line in the middle" (rejects "1 2\n\n3 4")
      val () = check "two trailing newlines" (rejects "1 2\n\n")
      val () = check "leading blank line" (rejects "\n1 2")
      val () = check "trailing garbage on a number" (rejects "1.5x 2")
      val () = check "trailing garbage after the matrix" (rejects "1 2\n3 4\nend")
      val () = check "partial prefix: 1e" (rejects "1e")
      val () = check "partial prefix: 1e+" (rejects "1e+")
      val () = check "partial prefix: 1." (rejects "1.")
      val () = check "no leading digit: .5" (rejects ".5")
      val () = check "hexadecimal" (rejects "0x10")
      val () = check "two signs" (rejects "--1")
      val () = check "sign alone" (rejects "-")
      val () = check "two points" (rejects "1.2.3")
      val () = check "comma separator" (rejects "1,2")
      val () = check "infinity spelled out" (rejects "infinity")
      val () = check "signed nan" (rejects "-nan")
      val () = check "upper-case INF" (rejects "INF")
      val () = check "exponent without mantissa" (rejects "E5")
      (* Correct rounding, where a naive conversion goes wrong. *)
      val () = check "2^-52 from 16 digits" (parses ("2.220446049250313E-16", [[macheps]]))
      val () = check "0.1 is the double nearest to 1/10" (parses ("0.1", [[1.0 / 10.0]]))
      val () = check "many digits: 0.1000...0" (parses ("0.10000000000000000000000000000000000", [[1.0 / 10.0]]))
      val () = check "halfway case rounds to even: 2^53 + 1" (parses ("9007199254740993", [[pow2 53]]))
      val () = check "just above halfway rounds up" (parses ("9007199254740993.0000000001", [[pow2 53 + 2.0]]))
      val () = check "halfway to odd rounds up: 2^53 + 3" (parses ("9007199254740995", [[pow2 53 + 4.0]]))
      val () = check "largest finite double" (parses ("1.7976931348623157E308", [[Real.maxFinite]]))
      val () = check "overflow gives inf" (parses ("1E400 -1E400 1E309", [[Real.posInf, Real.negInf, Real.posInf]]))
      val () = check "just below the overflow threshold"
                 (parses ("1.7976931348623158E308", [[Real.maxFinite]]))
      val () = check "at the overflow threshold" (parses ("1.797693134862315808E308", [[Real.posInf]]))
      val () = check "smallest subnormal" (parses ("5E-324 4.9406564584124654E-324", [[Real.minPos, Real.minPos]]))
      val () = check "below half the smallest subnormal is zero" (parses ("2.4703282292062327E-324 1E-400", [[0.0, 0.0]]))
      val () = check "above half the smallest subnormal is not" (parses ("2.4703282292062328E-324", [[Real.minPos]]))
      val () = check "smallest normal" (parses ("2.2250738585072014E-308", [[Real.minNormalPos]]))
      val () = check "huge exponents do not overflow int"
                 (parses ("1E99999999999999999999 1E-99999999999999999999 0E99999999999999999999",
                          [[Real.posInf, 0.0, 0.0]]))
      val () = check "exact powers of ten up to 1E22"
                 (List.all (fn k => parses ("1E" ^ Int.toString k, [[pow10 k]])) (upto 23))
      val () = check "negative powers of ten down to 1E-22"
                 (List.all (fn k => parses ("1E-" ^ Int.toString k, [[1.0 / pow10 k]])) (upto 23))

      val () = section "round trip through text"
      fun roundTrips m =
        case M.fromString (M.toString m) of
          SOME m' => M.rows m = M.rows m' andalso M.cols m = M.cols m'
                     andalso allIdx (M.rows m, M.cols m)
                               (fn (i, j) => Real.== (M.sub (m, i, j), M.sub (m', i, j)))
        | NONE => false
      val () = check "integers" (roundTrips nine)
      val () = check "hilbert 6: exact" (roundTrips (hilbert 6))
      val () = check "inverse of a matrix: exact" (roundTrips (M.inv sa))
      val () = check "tiny and huge scales: exact"
                 (List.all (fn k => roundTrips (M.scale k (hilbert 5)))
                    [1E~300, 1E~200, 1E~100, 1E~20, 1E~5, 1E5, 1E20, 1E100, 1E200, 1E300])
      val () = check "subnormals: exact" (roundTrips (M.scale 1E~310 (hilbert 4)))
      val () = check "infinities" (roundTrips (M.fromRows [[Real.posInf, Real.negInf]]))
      val () = check "SCI 16 text also reads back exactly"
                 (case M.fromString (M.fmt (StringCvt.SCI (SOME 16)) (M.inv (hilbert 5))) of
                    SOME m => within 0.0 (M.inv (hilbert 5), m)
                  | NONE => false)
      val () = check "FIX text reads back to the printed precision"
                 (case M.fromString (M.fmt (StringCvt.FIX (SOME 3)) (hilbert 3)) of
                    SOME m => within 0.0005 (hilbert 3, m)
                  | NONE => false)

      val () = section "scan"
      fun scanStr s = M.scan Substring.getc (Substring.full s)
      val () = check "scan stops in front of a blank line"
                 (case scanStr "1 2\n3 4\n\nrest" of
                    SOME (m, rest) => within 0.0 (M.fromRows [[1.0, 2.0], [3.0, 4.0]], m)
                                      andalso Substring.string rest = "\nrest"
                  | NONE => false)
      val () = check "scan reads to the end of the stream"
                 (case scanStr "1 2" of
                    SOME (m, rest) => M.cols m = 2 andalso Substring.isEmpty rest
                  | NONE => false)
      val () = check "two matrices separated by a blank line"
                 (case scanStr "1 2\n\n5\n6\n" of
                    SOME (m1, rest) =>
                      (case scanStr (Substring.string (Substring.triml 1 rest)) of
                         SOME (m2, rest2) => M.rows m1 = 1 andalso M.rows m2 = 2 andalso Substring.isEmpty rest2
                       | NONE => false)
                  | NONE => false)
      val () = check "scan fails on a malformed row" (not (Option.isSome (scanStr "1 2\n3 x\n")))
      val () = check "scan fails on a ragged row" (not (Option.isSome (scanStr "1 2\n3\n")))
      val () = check "scan fails on an empty stream" (not (Option.isSome (scanStr "")))
      val () = check "scan fails when the first line is blank" (not (Option.isSome (scanStr "\n1 2")))
      val () = check "scan works on a character list reader"
                 (case M.scan List.getItem (String.explode "7 8\n9 10") of
                    SOME (m, []) => within 0.0 (M.fromRows [[7.0, 8.0], [9.0, 10.0]], m)
                  | _ => false)
    in
      additions5 ()
    end

  fun additions3 () =
    let
      (* ============ row 14: non-symmetric eigenvalues ============ *)
      val () = section "balance"
      val bad = M.fromRows [[1.0, 1E6], [1E~6, 1.0]]
      val {b = bb, scale = bs} = M.balance bad
      (* a = D * b * inverse D, exactly, because D holds powers of two *)
      fun unbalance (b, scale) =
        M.mapi (fn (i, j, x) => Vector.sub (scale, i) * x / Vector.sub (scale, j)) b
      fun isPow2 x =
        x > 0.0 andalso
        let val {man, exp = _} = Real.toManExp x in Real.== (man, 0.5) orelse Real.== (man, 1.0) end
      val () = check "balance: D * b * inverse D is exactly a" (within 0.0 (bad, unbalance (bb, bs)))
      val () = check "balance: scale holds powers of two" (Vector.all isPow2 bs)
      val () = check "balance: off-diagonal entries are brought together"
                 (M.sub (bb, 0, 1) / M.sub (bb, 1, 0) < 4.0 andalso M.sub (bb, 1, 0) / M.sub (bb, 0, 1) < 4.0)
      val () = check "balance: diagonal is untouched"
                 (Real.== (M.sub (bb, 0, 0), 1.0) andalso Real.== (M.sub (bb, 1, 1), 1.0))
      val () = check "balance: norm does not grow" (M.normFro bb <= M.normFro bad)
      val () = check "balance: a symmetric matrix is left alone"
                 (let val {b, scale} = M.balance spd
                  in within 0.0 (spd, b) andalso Vector.all (fn x => Real.== (x, 1.0)) scale end)
      val () = check "balance: a triangular matrix is left alone (zero column sums)"
                 (within 0.0 (M.fromRows [[1.0, 1E9], [0.0, 2.0]],
                              #b (M.balance (M.fromRows [[1.0, 1E9], [0.0, 2.0]]))))
      val () = check "balance 1x1" (within 0.0 (M.fromRows [[7.0]], #b (M.balance (M.fromRows [[7.0]]))))
      val () = check "balance does not modify its argument" (Real.== (M.sub (bad, 0, 1), 1E6))
      val () = checkDim "balance non-square" (fn () => M.balance a23)
      val graded = M.tabulate (4, 4, fn (i, j) => Real.fromInt (i + 2 * j + 1) * Math.pow (10.0, Real.fromInt (3 * (i - j))))
      val {b = gb, scale = gs} = M.balance graded
      val () = check "balance 4x4 graded: exact similarity" (closeTo 1E~15 (graded, unbalance (gb, gs)))
      val () = check "balance 4x4 graded: rows and columns within a factor 4"
                 (List.all (fn i =>
                    let
                      val r = M.Vec.norm2 (M.row (gb, i)) and c = M.Vec.norm2 (M.col (gb, i))
                    in r / c < 4.0 andalso c / r < 4.0 end) (upto 4))

      val () = section "hessenberg"
      fun isHessenberg m =
        allIdx (M.rows m, M.cols m) (fn (i, j) => i <= j + 1 orelse Real.== (M.sub (m, i, j), 0.0))
      fun hessChecks name a =
        let val {h, q} = M.hessenberg a
        in
          check (name ^ ": h is upper Hessenberg with exact zeros") (isHessenberg h);
          check (name ^ ": q is orthogonal") (orthoCols 1E~13 q andalso orthoCols 1E~13 (t q));
          check (name ^ ": a = q * h * transpose q") (closeTo 1E~12 (a, mmm (q, h, t q)));
          check (name ^ ": trace is preserved") (relNear 1E~12 (M.trace a, M.trace h))
        end
      val h5 = M.tabulate (5, 5, fn (i, j) => Real.fromInt ((7 * i + 3 * j * j + i * j) mod 11 - 5))
      val () = hessChecks "hessenberg 5x5" h5
      val () = hessChecks "hessenberg 3x3" nine
      val () = hessChecks "hessenberg 3x3 symmetric" (mm (t d43, d43))
      val () = hessChecks "hessenberg 1x1" (M.fromRows [[3.0]])
      val () = hessChecks "hessenberg 2x2" k2
      val () = hessChecks "hessenberg zero" (M.zeros (4, 4))
      val () = hessChecks "hessenberg scale 1e200" (M.scale 1E200 h5)
      val () = check "hessenberg leaves a Hessenberg matrix unchanged"
                 (let val {h, q} = M.hessenberg (frank 5)
                  in within 0.0 (frank 5, h) andalso within 0.0 (M.identity 5, q) end)
      val () = check "hessenberg of a symmetric matrix is tridiagonal"
                 (let val {h, ...} = M.hessenberg (mm (t h5, h5))
                  in allIdx (5, 5) (fn (i, j) => Int.abs (i - j) <= 1
                                                 orelse Real.abs (M.sub (h, i, j)) <= 1E~10) end)
      val () = checkDim "hessenberg non-square" (fn () => M.hessenberg a23)

      val () = section "schur"
      fun schurChecks name a =
        let val {t = tt, z} = schurS a
        in
          check (name ^ ": t is quasi upper-triangular") (quasiTriangular tt);
          check (name ^ ": z is orthogonal") (orthoCols 1E~12 z andalso orthoCols 1E~12 (t z));
          check (name ^ ": a = z * t * transpose z") (closeTo 1E~11 (a, mmm (z, tt, t z)));
          check (name ^ ": trace is preserved") (nearTol (1E~11 * (1.0 + maxAbs a)) (M.trace a, M.trace tt))
        end
      val rot = M.fromRows [[Math.cos 0.7, ~ (Math.sin 0.7)], [Math.sin 0.7, Math.cos 0.7]]
      val () = schurChecks "schur 5x5" h5
      val () = schurChecks "schur rotation" rot
      val () = schurChecks "schur 3x3 singular" nine
      val () = schurChecks "schur symmetric" spd
      val () = schurChecks "schur frank 8" (frank 8)
      val () = schurChecks "schur companion" (companion [~6.0, 11.0, ~6.0])
      val () = schurChecks "schur 1x1" (M.fromRows [[~2.0]])
      val () = schurChecks "schur zero" (M.zeros (3, 3))
      val () = schurChecks "schur identity" (M.identity 4)
      val () = schurChecks "schur block of two rotations" (M.kron (M.identity 2, rot))
      val () = schurChecks "schur scale 1e150" (M.scale 1E150 h5)
      val () = schurChecks "schur scale 1e-150" (M.scale 1E~150 h5)
      val cyc = M.tabulate (6, 6, fn (i, j) => if (i + 1) mod 6 = j then 1.0 else 0.0)
      val () = schurChecks "schur cyclic permutation" cyc
      (* Already Hessenberg and orthogonal: the plain shifts are all zero and a
         QR step maps it to itself, so only an exceptional shift gets through. *)
      val shift = M.tabulate (6, 6, fn (i, j) => if i = (j + 1) mod 6 then 1.0 else 0.0)
      val () = schurChecks "schur cyclic shift in Hessenberg form" shift
      val () = check "schur of a symmetric matrix is diagonal"
                 (let val {t = tt, ...} = schurS spd
                  in allIdx (3, 3) (fn (i, j) => i = j orelse Real.abs (M.sub (tt, i, j)) <= 1E~10) end)
      val () = check "schur of an upper-triangular matrix keeps it"
                 (let val u = M.fromRows [[1.0, 2.0, 3.0], [0.0, 4.0, 5.0], [0.0, 0.0, 6.0]]
                      val {t = tt, z} = schurS u
                  in within 0.0 (u, tt) andalso within 0.0 (M.identity 3, z) end)
      val () = check "schur keeps a complex pair as a 2x2 block"
                 (not (Real.== (M.sub (#t (schurS rot), 1, 0), 0.0)))
      val () = checkDim "schur non-square" (fn () => M.schur a23)

      val () = section "eigvals"
      val () = check "rotation: cos t +/- i sin t"
                 (sameSpectrum 1E~12 ([(Math.cos 0.7, Math.sin 0.7), (Math.cos 0.7, ~ (Math.sin 0.7))],
                                      eigS rot))
      val () = check "conjugate pair: positive imaginary part first"
                 (#2 (Vector.sub (eigS rot, 0)) > 0.0 andalso #2 (Vector.sub (eigS rot, 1)) < 0.0)
      (* x^3 - 6x^2 + 11x - 6 = (x - 1)(x - 2)(x - 3) *)
      val () = check "companion of (x-1)(x-2)(x-3)"
                 (sameSpectrum 1E~10 ([(3.0, 0.0), (2.0, 0.0), (1.0, 0.0)], eigS (companion [~6.0, 11.0, ~6.0])))
      val () = check "ordered by descending modulus"
                 (let val ev = eigS (companion [~6.0, 11.0, ~6.0])
                  in nearTol 1E~10 (3.0, #1 (Vector.sub (ev, 0))) andalso nearTol 1E~10 (2.0, #1 (Vector.sub (ev, 1)))
                     andalso nearTol 1E~10 (1.0, #1 (Vector.sub (ev, 2))) end)
      (* x^2 + 1 *)
      val () = check "companion of x^2 + 1: +/- i"
                 (sameSpectrum 1E~14 ([(0.0, 1.0), (0.0, ~1.0)], eigS (companion [1.0, 0.0])))
      (* (x - 1)(x^2 + 4) = x^3 - x^2 + 4x - 4 *)
      val () = check "companion of (x-1)(x^2+4): 1, +/- 2i"
                 (sameSpectrum 1E~12 ([(1.0, 0.0), (0.0, 2.0), (0.0, ~2.0)], eigS (companion [~4.0, 4.0, ~1.0])))
      (* x^4 - 1: the fourth roots of unity *)
      val () = check "companion of x^4 - 1"
                 (sameSpectrum 1E~12 ([(1.0, 0.0), (~1.0, 0.0), (0.0, 1.0), (0.0, ~1.0)],
                                      eigS (companion [~1.0, 0.0, 0.0, 0.0])))
      (* (x - 1)(x - 2)...(x - 6) *)
      val () = check "companion with roots 1..6"
                 (sameSpectrum 1E~7 (List.map (fn k => (Real.fromInt k, 0.0)) [1, 2, 3, 4, 5, 6],
                                     eigS (companion [720.0, ~1764.0, 1624.0, ~735.0, 175.0, ~21.0])))
      (* sixth roots of unity: the cyclic shift *)
      val () = check "cyclic permutation: the sixth roots of unity"
                 (sameSpectrum 1E~12
                    (List.map (fn k => (Math.cos (Real.fromInt k * Math.pi / 3.0),
                                        Math.sin (Real.fromInt k * Math.pi / 3.0))) (upto 6),
                     eigS cyc)
                  andalso
                  sameSpectrum 1E~12
                    (List.map (fn k => (Math.cos (Real.fromInt k * Math.pi / 3.0),
                                        Math.sin (Real.fromInt k * Math.pi / 3.0))) (upto 6),
                     eigS shift))
      val () = check "triangular: the diagonal"
                 (sameSpectrum 1E~13 ([(6.0, 0.0), (4.0, 0.0), (1.0, 0.0)],
                    eigS (M.fromRows [[1.0, 2.0, 3.0], [0.0, 4.0, 5.0], [0.0, 0.0, 6.0]])))
      val () = check "lower triangular: the diagonal"
                 (sameSpectrum 1E~12 ([(6.0, 0.0), (4.0, 0.0), (1.0, 0.0)],
                    eigS (M.fromRows [[1.0, 0.0, 0.0], [2.0, 4.0, 0.0], [3.0, 5.0, 6.0]])))
      val () = check "1x1" (sameSpectrum 0.0 ([(~2.5, 0.0)], eigS (M.fromRows [[~2.5]])))
      val () = check "zero matrix" (sameSpectrum 0.0 ([(0.0, 0.0), (0.0, 0.0)], eigS (M.zeros (2, 2))))
      val () = check "defective Jordan block: double eigenvalue 2"
                 (sameSpectrum 1E~7 ([(2.0, 0.0), (2.0, 0.0)], eigS (M.fromRows [[2.0, 1.0], [0.0, 2.0]])))
      (* Frank matrix: eigenvalues are real, positive, and come in pairs
         lambda, 1/lambda; their product is det = 1. *)
      fun frankChecks n =
        let
          val ev = vecList (eigS (frank n))
          val res = List.map #1 ev
          val name = "frank " ^ Int.toString n
        in
          check (name ^ ": eigenvalues are real and positive")
            (List.all (fn (re, im) => Real.== (im, 0.0) andalso re > 0.0) ev);
          check (name ^ ": reciprocal pairs")
            (ListPair.all (fn (x, y) => relNear 1E~6 (1.0, x * y)) (res, List.rev res));
          check (name ^ ": sum is the trace")
            (relNear 1E~10 (M.trace (frank n), List.foldl (op +) 0.0 res))
        end
      val () = frankChecks 4
      val () = frankChecks 6
      val () = frankChecks 8
      fun symAgrees name a =
        let val {values, ...} = M.eigSym a
        in
          check (name ^ ": eigvals agrees with eigSym")
            (sameSpectrum (1E~8 * (1.0 + maxAbs a))
               (List.map (fn x => (x, 0.0)) (Array.foldr (op ::) [] values), eigS a))
        end
      val () = symAgrees "spd 3x3" spd
      val () = symAgrees "second difference 6"
                 (M.tabulate (6, 6, fn (i, j) => if i = j then 2.0 else if Int.abs (i - j) = 1 then ~1.0 else 0.0))
      val () = symAgrees "gram 5x5" (mm (t h5, h5))
      val () = symAgrees "hilbert 5" (hilbert 5)
      val () = check "balancing: eigenvalues of a badly scaled matrix (0 and 2)"
                 (sameSpectrum 1E~9 ([(2.0, 0.0), (0.0, 0.0)], eigS bad))
      val () = check "sum and product: trace and determinant"
                 (let val ev = vecList (eigS h5)
                      val (pr, pi) = List.foldl (fn ((a, b), (c, d)) => (a * c - b * d, a * d + b * c)) (1.0, 0.0) ev
                  in relNear 1E~10 (M.trace h5, List.foldl (fn ((re, _), s) => s + re) 0.0 ev)
                     andalso relNear 1E~9 (M.det h5, pr) andalso Real.abs pi <= 1E~9 * (1.0 + Real.abs pr) end)
      val () = check "scaling the matrix scales the eigenvalues"
                 (sameSpectrum 1E~10
                    (vecList (eigS h5),
                     Vector.map (fn (re, im) => (re / 1E100, im / 1E100)) (eigS (M.scale 1E100 h5))))
      val () = checkDim "eigvals non-square" (fn () => M.eigvals a23)
      val () = check "NaN input ends in NoConvergence, not a loop"
                 ((ignore (M.eigvals (M.make (4, 4) (0.0 / 0.0))); false) handle M.NoConvergence => true)
      val () = check "NaN input: schur too"
                 ((ignore (M.schur (M.make (4, 4) (0.0 / 0.0))); false) handle M.NoConvergence => true)
    in
      additions4 ()
    end

  fun additions2 () =
    let
      (* ============ row 9: reusable factorisations ============ *)
      val () = section "luFactor / luSolve / luDet / luInv / solveMany"
      val f = M.luFactor sa
      val rhs = M.fromRows [[8.0, 1.0], [~11.0, 0.0], [~3.0, 2.0]]
      val x = M.luSolve f rhs
      val () = check "luSolve: A * X = B" (closeTo 1E~12 (rhs, mm (sa, x)))
      val () = check "luSolve: each column is exactly what solve returns"
                 (List.all (fn j => ListPair.allEq Real.==
                                      (M.solve sa (vecList (M.col (rhs, j))), vecList (M.col (x, j))))
                    [0, 1])
      val () = check "luSolve can be reused" (within 0.0 (x, M.luSolve f rhs))
      val () = check "luSolve leaves the right-hand side alone" (Real.== (M.sub (rhs, 0, 0), 8.0))
      val () = check "luDet is exactly det" (Real.== (M.det sa, M.luDet f))
      val () = check "luInv is exactly inv" (within 0.0 (M.inv sa, M.luInv f))
      val () = check "solveMany is exactly luSolve" (within 0.0 (x, M.solveMany (sa, rhs)))
      val () = check "solveMany against the identity is inv"
                 (within 0.0 (M.inv sa, M.solveMany (sa, M.identity 3)))
      val () = check "luSolve with one column" (M.cols (M.luSolve f (M.fromCols [Vector.fromList sb])) = 1)
      val fs = M.luFactor nine
      val () = check "luFactor of a singular matrix does not raise; luDet is det"
                 (Real.== (M.det nine, M.luDet fs))
      val () = checkSingular "luSolve singular" (fn () => M.luSolve fs rhs)
      val () = checkSingular "luInv singular" (fn () => M.luInv fs)
      val () = checkSingular "solveMany singular" (fn () => M.solveMany (nine, rhs))
      val () = checkDim "luFactor non-square" (fn () => M.luFactor a23)
      val () = checkDim "luSolve wrong rows" (fn () => M.luSolve f a23)
      val () = checkDim "luSolve wrong rows comes before Singular" (fn () => M.luSolve fs a23)
      val () = checkDim "solveMany wrong rows" (fn () => M.solveMany (sa, a23))
      val () = checkDim "solveMany non-square" (fn () => M.solveMany (a23, a23))
      val f1 = M.luFactor (M.fromRows [[~4.0]])
      val () = check "luFactor 1x1"
                 (Real.== (M.luDet f1, ~4.0) andalso Real.== (M.sub (M.luInv f1, 0, 0), ~0.25))

      val () = section "logDet"
      fun logDetOk (a, sign, logAbs) =
        let val {sign = s, logAbs = l} = M.logDet a
        in Real.== (s, sign) andalso relNear 1E~12 (logAbs, l) end
      val () = check "logDet of a determinant of ~1" (logDetOk (sa, ~1.0, 0.0))
      val () = check "logDet sign matches det"
                 (List.all (fn a => Real.== (#sign (M.logDet a), if M.det a > 0.0 then 1.0 else ~1.0))
                    [sa, k2, two, spd, M.fromRows [[0.0, 1.0], [1.0, 0.0]]])
      val () = check "logDet magnitude matches det"
                 (List.all (fn a => relNear 1E~12 (Math.ln (Real.abs (M.det a)), #logAbs (M.logDet a)))
                    [sa, k2, two, spd])
      val () = check "logDet identity" (logDetOk (M.identity 4, 1.0, 0.0))
      (* det (0.001 * I_200) = 1E~600 underflows to 0, its logarithm does not *)
      val small = M.scale 0.001 (M.identity 200)
      val () = check "det underflows" (Real.== (M.det small, 0.0))
      val () = check "logDet does not" (logDetOk (small, 1.0, 200.0 * Math.ln 0.001))
      val big = M.scale ~1000.0 (M.identity 201)
      val () = check "det overflows" (not (Real.isFinite (M.det big)))
      val () = check "logDet keeps the sign and size" (logDetOk (big, ~1.0, 201.0 * Math.ln 1000.0))
      val () = check "logDet singular"
                 (let val {sign, logAbs} = M.logDet sing2
                  in Real.== (sign, 0.0) andalso Real.== (logAbs, Real.negInf) end)
      val () = checkDim "logDet non-square" (fn () => M.logDet a23)

      val () = section "triangular solves"
      val lo = M.fromRows [[2.0, 0.0, 0.0], [6.0, 1.0, 0.0], [~8.0, 5.0, 3.0]]
      val up = t lo
      val xl = M.solveLower (lo, rhs)
      val xu = M.solveUpper (up, rhs)
      val () = check "solveLower: L * X = B" (closeTo 1E~13 (rhs, mm (lo, xl)))
      val () = check "solveUpper: U * X = B" (closeTo 1E~13 (rhs, mm (up, xu)))
      val full = M.mapi (fn (i, j, x) => if j > i then 777.0 else x) lo
      val () = check "solveLower reads the lower triangle only"
                 (within 0.0 (xl, M.solveLower (full, rhs)))
      val () = check "solveUpper reads the upper triangle only"
                 (within 0.0 (xu, M.solveUpper (t full, rhs)))
      val unitLo = M.mapi (fn (i, j, x) => if i = j then 1.0 else x) lo
      val () = check "solveLowerUnit: diagonal taken as 1"
                 (within 0.0 (M.solveLower (unitLo, rhs), M.solveLowerUnit (full, rhs)))
      val () = check "solveUpperUnit: diagonal taken as 1"
                 (within 0.0 (M.solveUpper (t unitLo, rhs), M.solveUpperUnit (t full, rhs)))
      val zd = M.fromRows [[1.0, 0.0], [5.0, 0.0]]
      val b2 = M.fromRows [[1.0], [2.0]]
      val () = checkSingular "solveLower zero diagonal" (fn () => M.solveLower (zd, b2))
      val () = checkSingular "solveUpper zero diagonal" (fn () => M.solveUpper (t zd, b2))
      val () = check "solveLowerUnit ignores a zero diagonal"
                 (within 0.0 (M.fromRows [[1.0], [~3.0]], M.solveLowerUnit (zd, b2)))
      val () = check "solveUpperUnit ignores a zero diagonal"
                 (within 0.0 (M.fromRows [[~9.0], [2.0]], M.solveUpperUnit (t zd, b2)))
      val () = checkDim "solveLower non-square" (fn () => M.solveLower (a23, b2))
      val () = checkDim "solveUpper wrong rows" (fn () => M.solveUpper (up, b2))
      val () = checkDim "solveLowerUnit wrong rows" (fn () => M.solveLowerUnit (lo, b2))
      val () = checkDim "solveUpperUnit non-square" (fn () => M.solveUpperUnit (a23, b2))
      val () = check "solveLower 1x1"
                 (within 0.0 (M.fromRows [[2.0, 3.0]], M.solveLower (M.fromRows [[2.0]], M.fromRows [[4.0, 6.0]])))
      (* L and U from lu solve the original system: A x = b <=> L U x = P b *)
      val {l = lu_l, u = lu_u, p = lu_p, ...} = M.lu sa
      val pb = M.tabulate (3, 2, fn (i, j) => M.sub (rhs, Array.sub (lu_p, i), j))
      val () = check "solveUpper o solveLowerUnit on the lu factors = luSolve"
                 (closeTo 1E~13 (x, M.solveUpper (lu_u, M.solveLowerUnit (lu_l, pb))))

      val () = section "choleskySolve"
      val cl = M.cholesky spd
      val cx = M.choleskySolve cl rhs
      val () = check "choleskySolve: A * X = B" (closeTo 1E~10 (rhs, mm (spd, cx)))
      val () = check "choleskySolve agrees with solveMany" (closeTo 1E~9 (M.solveMany (spd, rhs), cx))
      val () = check "choleskySolve reads the lower triangle only"
                 (within 0.0 (cx, M.choleskySolve (M.mapi (fn (i, j, x) => if j > i then 5.0 else x) cl) rhs))
      val () = checkDim "choleskySolve wrong rows" (fn () => M.choleskySolve cl b2)
      val () = checkDim "choleskySolve non-square" (fn () => M.choleskySolve a23 b2)
      val () = checkSingular "choleskySolve zero diagonal" (fn () => M.choleskySolve zd b2)

      (* ============ row 7: Householder QR ============ *)
      val () = section "qrThin / qrFull / qrApplyT"
      fun qrChecks name a =
        let
          val m = M.rows a and n = M.cols a
          val p = Int.min (m, n)
          val {q, r} = M.qrThin a
          val {q = qf, r = rf} = M.qrFull a
        in
          check (name ^ ": thin shapes")
            (M.rows q = m andalso M.cols q = p andalso M.rows r = p andalso M.cols r = n);
          check (name ^ ": full shapes")
            (M.rows qf = m andalso M.cols qf = m andalso M.rows rf = m andalso M.cols rf = n);
          check (name ^ ": thin q * r = a") (closeTo 1E~13 (a, mm (q, r)));
          check (name ^ ": full q * r = a") (closeTo 1E~13 (a, mm (qf, rf)));
          check (name ^ ": thin q has orthonormal columns") (orthoCols 1E~13 q);
          check (name ^ ": full q is orthogonal")
            (orthoCols 1E~13 qf andalso orthoCols 1E~13 (t qf));
          check (name ^ ": r is upper-trapezoidal with exact zeros") (isUpper r andalso isUpper rf);
          check (name ^ ": diagonal of r is not negative")
            (List.all (fn i => M.sub (r, i, i) >= 0.0 andalso M.sub (rf, i, i) >= 0.0) (upto p));
          check (name ^ ": thin is the leading part of full")
            (within 0.0 (q, M.submatrix (qf, {row = 0, col = 0, rows = m, cols = p}))
             andalso within 0.0 (r, M.submatrix (rf, {row = 0, col = 0, rows = p, cols = n})));
          check (name ^ ": qrApplyT a a = r") (closeTo 1E~13 (rf, M.qrApplyT a a));
          check (name ^ ": qrApplyT a I = transpose q") (closeTo 1E~13 (t qf, M.qrApplyT a (M.identity m)))
        end
      val qa = M.fromRows [[12.0, ~51.0, 4.0], [6.0, 167.0, ~68.0], [~4.0, 24.0, ~41.0]]
      val () = qrChecks "qr 3x3" qa
      val () = qrChecks "qr tall 4x3" d43
      val () = qrChecks "qr wide 3x4" (t d43)
      val () = qrChecks "qr rank-deficient 3x3" nine
      val () = qrChecks "qr dependent columns 3x2" dep
      val () = qrChecks "qr zero matrix" (M.zeros (3, 2))
      val () = qrChecks "qr 1x1 negative" (M.fromRows [[~4.0]])
      val () = qrChecks "qr 1x3" (M.fromRows [[~1.0, 2.0, 3.0]])
      val () = qrChecks "qr 3x1" (M.fromRows [[~1.0], [2.0], [~2.0]])
      val () = qrChecks "qr at scale 1e200" (M.scale 1E200 qa)
      val () = qrChecks "qr at scale 1e-200" (M.scale 1E~200 qa)
      val () = qrChecks "qr already triangular" (M.fromRows [[1.0, 2.0], [0.0, ~3.0]])
      (* The textbook factor of this matrix: R = [[14 21 -14],[0 175 -70],[0 0 35]]
         once the diagonal is made positive. *)
      val () = check "qrThin of the classic example"
                 (closeTo 1E~12 (M.fromRows [[14.0, 21.0, ~14.0], [0.0, 175.0, ~70.0], [0.0, 0.0, 35.0]],
                                 #r (M.qrThin qa)))
      val () = check "qrThin agrees with qr on full column rank"
                 (List.all (fn a => closeTo 1E~10 (#q (M.qr a), #q (M.qrThin a))
                                    andalso closeTo 1E~10 (#r (M.qr a), #r (M.qrThin a)))
                    [qa, d43, M.fromRows [[1.0, 0.0], [1.0, 1.0], [1.0, 2.0], [1.0, 3.0]]])
      val () = check "qr still raises on dependent columns, qrThin does not"
                 (raisesSingular (fn () => M.qr nine) andalso M.rows (#r (M.qrThin nine)) = 3)
      val () = check "qrThin rank-deficient: zero on the diagonal of r"
                 (nearTol 1E~12 (0.0, M.sub (#r (M.qrThin nine), 2, 2)))
      val () = check "qrApplyT on a right-hand side"
                 (closeTo 1E~12 (mm (t (#q (M.qrFull d43)), M.fromCols [Vector.fromList [1.0, 2.0, 3.0, 4.0]]),
                                 M.qrApplyT d43 (M.fromCols [Vector.fromList [1.0, 2.0, 3.0, 4.0]])))
      val () = checkDim "qrApplyT wrong rows" (fn () => M.qrApplyT d43 (M.identity 3))
      val () = check "orthonormalize is the q of qrThin"
                 (within 0.0 (#q (M.qrThin d43), M.orthonormalize d43)
                  andalso orthoCols 1E~13 (M.orthonormalize nine))
      val () = check "orthonormalize keeps the column space"
                 (closeTo 1E~12 (d43, mm (M.orthonormalize d43, mm (t (M.orthonormalize d43), d43))))

      (* ============ row 8: pivoted QR, minimum-norm least squares ============ *)
      val () = section "qrPivot"
      fun pivotChecks name (a, expectedRank) =
        let
          val m = M.rows a and n = M.cols a
          val p = Int.min (m, n)
          val {q, r, perm, rank} = M.qrPivot a
          val ap = M.tabulate (m, n, fn (i, j) => M.sub (a, i, Vector.sub (perm, j)))
          val d = List.map (fn i => M.sub (r, i, i)) (upto p)
        in
          check (name ^ ": shapes")
            (M.rows q = m andalso M.cols q = p andalso M.rows r = p andalso M.cols r = n
             andalso Vector.length perm = n);
          check (name ^ ": perm is a permutation")
            (List.all (fn j => Vector.exists (fn k => k = j) perm) (upto n));
          check (name ^ ": a * P = q * r") (closeTo 1E~13 (ap, mm (q, r)));
          check (name ^ ": q has orthonormal columns") (orthoCols 1E~13 q);
          check (name ^ ": r is upper-trapezoidal") (isUpper r);
          check (name ^ ": diagonal of r is non-negative and non-increasing")
            (ListPair.all (fn (x, y) => x >= y - 1E~12 * (1.0 + x)) (d, List.tl d @ [0.0]));
          checkInt (name ^ ": rank") (expectedRank, rank);
          checkInt (name ^ ": same rank as the SVD") (M.rank a, rank)
        end
      val twelve = M.fromRows [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0], [10.0, 11.0, 12.0]]
      val () = pivotChecks "qrPivot 3x3 full rank" (qa, 3)
      val () = pivotChecks "qrPivot rank 2 of 3" (nine, 2)
      val () = pivotChecks "qrPivot 4x3 rank 2" (twelve, 2)
      val () = pivotChecks "qrPivot 3x4 rank 2" (t twelve, 2)
      val () = pivotChecks "qrPivot tall full rank" (d43, 3)
      val () = pivotChecks "qrPivot wide full rank" (t d43, 3)
      val () = pivotChecks "qrPivot rank 1" (dep, 1)
      val () = pivotChecks "qrPivot zero matrix" (M.zeros (2, 3), 0)
      val () = pivotChecks "qrPivot 1x1" (M.fromRows [[~2.0]], 1)
      val () = pivotChecks "qrPivot scaled 1e-12" (M.scale 1E~12 nine, 2)
      val () = pivotChecks "qrPivot scaled 1e12" (M.scale 1E12 nine, 2)
      val () = check "qrPivot takes the longest column first"
                 (Vector.sub (#perm (M.qrPivot (M.fromRows [[1.0, 5.0, 2.0], [0.0, 5.0, 1.0]])), 0) = 1)
      val () = check "qrPivot keeps the order of equal columns"
                 (vecList (#perm (M.qrPivot (M.identity 3))) = [0, 1, 2])

      val () = section "lstsqMinNorm"
      val design = M.fromRows [[1.0, 0.0], [1.0, 1.0], [1.0, 2.0], [1.0, 3.0]]
      val yv = [1.0, 1.0, 2.0, 2.0]
      val {x = lx, rank = lr, residual = lres} = M.lstsqMinNorm design yv
      val () = check "full column rank: agrees with lstsq"
                 (ListPair.all (nearTol 1E~12) (M.lstsq design yv, lx) andalso lr = 2)
      (* residual of the fit a = 0.9, b = 0.4: (0.1, -0.3, 0.3, -0.1), norm sqrt 0.2 *)
      val () = check "residual norm" (nearTol 1E~12 (Math.sqrt 0.2, lres))
      (* Residual is orthogonal to the columns, x is orthogonal to the null
         space, and x = pinv a * b: the three marks of the minimum-norm
         least-squares solution. *)
      fun minNormChecks name (a, b) =
        let
          val {x, rank, residual} = M.lstsqMinNorm a b
          val xv = Vector.fromList x and bv = Vector.fromList b
          val res = M.Vec.axpy (~1.0, bv, M.mulVec (a, xv))
          val scale = 1.0 + maxAbs a * (M.Vec.normInf bv + M.Vec.normInf xv)
        in
          checkInt (name ^ ": length of x") (M.cols a, List.length x);
          checkInt (name ^ ": rank") (M.rank a, rank);
          check (name ^ ": normal equations") (M.Vec.normInf (M.vecMul (res, a)) <= 1E~9 * scale * (1.0 + maxAbs a));
          check (name ^ ": x is orthogonal to the null space")
            (List.all (fn z => Real.abs (M.Vec.dot (z, xv)) <= 1E~9 * (1.0 + M.Vec.normInf xv)) (M.nullSpace a));
          check (name ^ ": x = pinv a * b") (vecNear (1E~9 * (1.0 + M.Vec.normInf xv)) (M.mulVec (M.pinv a, bv), xv));
          check (name ^ ": residual is the norm of a x - b") (relNear 1E~12 (M.Vec.norm2 res, residual))
        end
      val () = minNormChecks "overdetermined" (design, yv)
      val () = minNormChecks "rank-deficient square" (nine, [1.0, 0.0, 2.0])
      val () = minNormChecks "rank-deficient tall" (twelve, [1.0, 2.0, 3.0, 5.0])
      val () = minNormChecks "underdetermined" (a23, [1.0, 2.0])
      val () = minNormChecks "underdetermined, rank-deficient" (t twelve, [1.0, 0.0, 1.0])
      val () = minNormChecks "zero matrix" (M.zeros (2, 3), [1.0, 2.0])
      val () = minNormChecks "1x1" (M.fromRows [[~4.0]], [8.0])
      (* x + y + z = 3 has minimum-norm solution (1, 1, 1) *)
      val {x = ux, rank = ur, residual = ures} = M.lstsqMinNorm (M.fromRows [[1.0, 1.0, 1.0]]) [3.0]
      val () = check "underdetermined: the shortest solution"
                 (ListPair.all (nearTol 1E~12) ([1.0, 1.0, 1.0], ux) andalso ur = 1
                  andalso nearTol 1E~12 (0.0, ures))
      val () = check "consistent system: zero residual"
                 (#residual (M.lstsqMinNorm nine [6.0, 15.0, 24.0]) <= 1E~10)
      val () = check "zero matrix: x = 0, residual = norm of b"
                 (let val {x, rank, residual} = M.lstsqMinNorm (M.zeros (2, 3)) [3.0, 4.0]
                  in ListPair.allEq Real.== (x, [0.0, 0.0, 0.0]) andalso rank = 0
                     andalso Real.== (residual, 5.0) end)
      val () = checkDim "lstsqMinNorm rhs length" (fn () => M.lstsqMinNorm design [1.0])

      (* ============ row 12: full SVD and subspaces ============ *)
      val () = section "svdFull"
      fun fullChecks name a =
        let
          val m = M.rows a and n = M.cols a
          val {u, s, vt} = M.svdFull a
          val {u = u0, s = s0, vt = vt0} = M.svd a
          val k = Vector.length s
        in
          check (name ^ ": shapes")
            (M.rows u = m andalso M.cols u = m andalso M.rows vt = n andalso M.cols vt = n
             andalso k = Int.min (m, n));
          check (name ^ ": u is orthogonal") (orthoCols 1E~8 u andalso orthoCols 1E~8 (t u));
          check (name ^ ": vt is orthogonal") (orthoCols 1E~8 vt andalso orthoCols 1E~8 (t vt));
          check (name ^ ": u * S * vt = a")
            (closeTo 1E~12 (a, mmm (u, diagMat (m, n, fn i => Vector.sub (s, i)), vt)));
          check (name ^ ": leading part is svd")
            (within 0.0 (u0, M.submatrix (u, {row = 0, col = 0, rows = m, cols = k}))
             andalso within 0.0 (vt0, M.submatrix (vt, {row = 0, col = 0, rows = k, cols = n}))
             andalso ListPair.allEq Real.== (Array.foldr (op ::) [] s0, vecList s))
        end
      val () = fullChecks "svdFull tall" d43
      val () = fullChecks "svdFull wide" (t d43)
      val () = fullChecks "svdFull square" qa
      val () = fullChecks "svdFull rank-deficient" nine
      val () = fullChecks "svdFull rank-deficient tall" twelve
      val () = fullChecks "svdFull rank-deficient wide" (t twelve)
      val () = fullChecks "svdFull zero tall" (M.zeros (3, 2))
      val () = fullChecks "svdFull zero wide" (M.zeros (2, 3))
      val () = fullChecks "svdFull 1x1" (M.fromRows [[~3.0]])
      val () = fullChecks "svdFull row" (M.fromRows [[3.0, 4.0]])
      val () = fullChecks "svdFull column" (M.fromRows [[3.0], [4.0]])

      val () = section "nullSpace / range / projector"
      fun orthonormalSet tol [] = true
        | orthonormalSet tol vs = orthoCols tol (M.fromCols vs)
      fun subspaceChecks name a =
        let
          val m = M.rows a and n = M.cols a
          val ns = M.nullSpace a and rg = M.range a
          val rk = M.rank a
          val p = M.projector a
          val scale = 1.0 + maxAbs a
        in
          checkInt (name ^ ": nullity = cols - rank") (n - rk, List.length ns);
          checkInt (name ^ ": range has rank vectors") (rk, List.length rg);
          check (name ^ ": a * z = 0 on the null space")
            (List.all (fn z => Vector.length z = n andalso M.Vec.normInf (M.mulVec (a, z)) <= 1E~8 * scale) ns);
          check (name ^ ": null space is orthonormal") (orthonormalSet 1E~8 ns);
          check (name ^ ": range is orthonormal")
            (List.all (fn u => Vector.length u = m) rg andalso orthonormalSet 1E~8 rg);
          check (name ^ ": projector is symmetric and idempotent")
            (M.rows p = m andalso M.cols p = m andalso M.isSymmetric 1E~12 p
             andalso within 1E~8 (p, mm (p, p)));
          check (name ^ ": projector fixes the columns of a") (closeTo 1E~8 (a, mm (p, a)));
          check (name ^ ": trace of the projector is the rank")
            (nearTol 1E~8 (Real.fromInt rk, M.trace p));
          check (name ^ ": projector = a * pinv a") (within 1E~8 (mm (a, M.pinv a), p))
        end
      val () = subspaceChecks "full rank square" qa
      val () = subspaceChecks "rank 2 of 3" nine
      val () = subspaceChecks "wide full rank" a23
      val () = subspaceChecks "wide rank-deficient" (t twelve)
      val () = subspaceChecks "tall full rank" d43
      val () = subspaceChecks "tall rank-deficient" twelve
      val () = subspaceChecks "zero matrix" (M.zeros (2, 3))
      val () = subspaceChecks "1x1" (M.fromRows [[5.0]])
      val () = subspaceChecks "1x1 zero" (M.zeros (1, 1))
      (* The null space of [1 2 3; 4 5 6; 7 8 9] is spanned by (1, -2, 1). *)
      val () = check "null space of the 3x3 counting matrix"
                 (case M.nullSpace nine of
                    [z] => let val s = Vector.sub (z, 0)
                           in vecNear 1E~8 (Vector.fromList [s, ~2.0 * s, s], z)
                              andalso nearTol 1E~8 (1.0 / Math.sqrt 6.0, Real.abs s) end
                  | _ => false)
      val () = check "full column rank: no null space" (List.null (M.nullSpace d43))
      val () = check "zero matrix: empty range, whole space is null"
                 (List.null (M.range (M.zeros (2, 3))) andalso List.length (M.nullSpace (M.zeros (2, 3))) = 3)
      val () = check "projector of an invertible matrix is the identity"
                 (within 1E~8 (M.identity 3, M.projector qa))
      val () = check "projector of the zero matrix is zero"
                 (within 0.0 (M.zeros (2, 2), M.projector (M.zeros (2, 3))))
    in
      additions3 ()
    end

  fun additions () =
    let
      (* ============ row 6: gaps in the original suite ============ *)
      val () = section "lu: shape, sign and singular input"
      (* Needs two row exchanges: perm = [2, 0, 1], an even permutation. *)
      val {l = l2, u = u2, p = p2, sign = s2} = M.lu two
      val () = checkIntList "lu two swaps: permutation" ([2, 0, 1], Array.foldr (op ::) [] p2)
      val () = check "lu two swaps: sign is the parity"
                 (Real.== (s2, parity (Array.foldr (op ::) [] p2)) andalso Real.== (s2, 1.0))
      val () = check "lu: l is unit lower-triangular"
                 (isLower l2 andalso List.all (fn i => Real.== (M.sub (l2, i, i), 1.0)) (upto 3))
      val () = check "lu: multipliers are at most 1"
                 (allIdx (3, 3) (fn (i, j) => Real.abs (M.sub (l2, i, j)) <= 1.0))
      val () = check "lu: u is upper-triangular" (isUpper u2)
      val () = check "lu two swaps: P*A = L*U" (luReconstructs 1E~14 two)
      val () = check "det from the same factors" (nearTol 1E~12 (~3.0, M.det two))
      val one = M.fromRows [[0.0, 1.0], [1.0, 0.0]]
      val {p = p1, sign = s1, ...} = M.lu one
      val () = check "lu one swap: sign ~1"
                 (Real.== (s1, ~1.0) andalso Real.== (s1, parity (Array.foldr (op ::) [] p1)))
      val {u = us, ...} = M.lu sing2
      val () = check "lu singular: zero on the diagonal of u" (Real.== (M.sub (us, 1, 1), 0.0))
      val () = check "lu singular: P*A = L*U" (luReconstructs 1E~14 sing2)
      val () = check "det singular is exactly 0" (Real.== (M.det sing2, 0.0))

      val () = section "errors the original suite never raised"
      val () = checkSingular "qr dependent columns" (fn () => M.qr dep)
      val () = checkSingular "lstsq dependent columns" (fn () => M.lstsq dep [1.0, 2.0, 3.0])
      val () = checkDim "update out of range" (fn () => M.update (M.zeros (2, 2), 2, 0, 1.0))
      val () = checkDim "update negative index" (fn () => M.update (M.zeros (2, 2), 0, ~1, 1.0))
      val () = checkDim "sub negative index" (fn () => M.sub (M.zeros (2, 2), ~1, 0))
      val () = checkDim "make (0, 3)" (fn () => M.make (0, 3) 1.0)
      val () = checkDim "make (3, 0)" (fn () => M.make (3, 0) 1.0)
      val () = checkDim "make negative" (fn () => M.make (~1, 2) 1.0)
      val () = checkDim "zeros (0, 0)" (fn () => M.zeros (0, 0))
      val () = checkDim "identity 0" (fn () => M.identity 0)
      val () = checkDim "fromRows [[]]" (fn () => M.fromRows [[]])
      val () = checkDim "solve non-square" (fn () => M.solve (M.zeros (2, 3)) [1.0, 2.0])
      val () = checkDim "inv non-square" (fn () => M.inv (M.zeros (2, 3)))
      val () = checkDim "lu non-square" (fn () => M.lu (M.zeros (3, 2)))
      val () = checkDim "lstsq with m < n" (fn () => M.lstsq (M.zeros (2, 3)) [1.0, 2.0])
      val () = checkDim "sub' mismatch" (fn () => M.sub' (M.zeros (2, 2), M.zeros (2, 3)))

      val () = section "svd on dense non-square input"
      fun svdChecks name a =
        let
          val {u, s, vt} = M.svd a
          val k = Array.length s
          val sl = Array.foldr (op ::) [] s
        in
          checkInt (name ^ ": k = min (m, n)") (Int.min (M.rows a, M.cols a), k);
          check (name ^ ": u has orthonormal columns") (orthoCols 1E~8 u);
          check (name ^ ": vt has orthonormal rows") (orthoCols 1E~8 (t vt));
          check (name ^ ": s is descending and non-negative")
            (ListPair.all (op >=) (sl, List.tl sl @ [0.0]));
          check (name ^ ": u * diag s * vt = a")
            (closeTo 1E~12 (a, mmm (u, diagMat (k, k, fn i => Array.sub (s, i)), vt)));
          check (name ^ ": svdValues is the same s")
            (ListPair.allEq Real.== (vecList (M.svdValues a), sl))
        end
      val () = svdChecks "svd 4x3" d43
      val () = svdChecks "svd 3x4" (t d43)
      val () = svdChecks "svd 1x1" (M.fromRows [[~7.0]])
      val () = svdChecks "svd 1x4" (M.fromRows [[1.0, 2.0, 3.0, 4.0]])
      val () = svdChecks "svd 4x1" (t (M.fromRows [[1.0, 2.0, 3.0, 4.0]]))

      val () = section "pinv of a rank-deficient matrix: the Penrose conditions"
      fun penrose name a =
        let val p = M.pinv a
        in
          check (name ^ ": A A+ A = A") (closeTo 1E~10 (a, mmm (a, p, a)));
          check (name ^ ": A+ A A+ = A+") (closeTo 1E~10 (p, mmm (p, a, p)));
          check (name ^ ": A A+ symmetric") (M.isSymmetric 1E~10 (mm (a, p)));
          check (name ^ ": A+ A symmetric") (M.isSymmetric 1E~10 (mm (p, a)))
        end
      val () = penrose "rank 2 of 3" nine
      val () = penrose "rank 2, 4x3"
                 (M.fromRows [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0], [10.0, 11.0, 12.0]])
      val () = penrose "rank 1 wide" (M.fromRows [[1.0, 2.0, 3.0], [2.0, 4.0, 6.0]])
      val () = penrose "full rank tall" d43

      val () = section "cond / rank / norm2 on non-square input"
      val ns = M.fromRows [[3.0, 0.0], [0.0, 4.0], [0.0, 0.0]]
      val () = check "norm2 tall" (nearTol 1E~12 (4.0, M.norm2 ns))
      val () = check "norm2 wide" (nearTol 1E~12 (4.0, M.norm2 (t ns)))
      val () = check "cond tall" (nearTol 1E~12 (4.0 / 3.0, M.cond ns))
      val () = check "cond wide" (nearTol 1E~12 (4.0 / 3.0, M.cond (t ns)))
      val () = checkInt "rank tall" (2, M.rank ns)
      val () = checkInt "rank wide" (2, M.rank (t ns))
      val () = checkInt "rank of a rank-1 3x2" (1, M.rank dep)
      val () = check "cond of a rank-1 3x2 is infinite" (not (Real.isFinite (M.cond dep)))

      val () = section "cholesky reads the lower triangle only"
      val junk = M.mapi (fn (i, j, x) => if j > i then 1E6 + x else x) spd
      val () = check "upper triangle ignored"
                 (within 0.0 (M.cholesky spd, M.cholesky junk))

      val () = section "1 x 1 input to every decomposition"
      val m1 = M.fromRows [[~4.0]]
      val p1x = M.fromRows [[9.0]]
      val {l = l1, u = u1, p = pp1, sign = sg1} = M.lu m1
      val () = check "lu 1x1"
                 (Real.== (M.sub (l1, 0, 0), 1.0) andalso Real.== (M.sub (u1, 0, 0), ~4.0)
                  andalso Array.sub (pp1, 0) = 0 andalso Real.== (sg1, 1.0))
      val () = check "det 1x1" (Real.== (M.det m1, ~4.0))
      val () = check "solve 1x1" (ListPair.allEq Real.== (M.solve m1 [8.0], [~2.0]))
      val () = check "inv 1x1" (Real.== (M.sub (M.inv m1, 0, 0), ~0.25))
      val {q = q1, r = r1} = M.qr m1
      val () = check "qr 1x1: r is the absolute value"
                 (Real.== (M.sub (r1, 0, 0), 4.0) andalso Real.== (M.sub (q1, 0, 0), ~1.0))
      val () = check "cholesky 1x1" (Real.== (M.sub (M.cholesky p1x, 0, 0), 3.0))
      val () = checkSingular "cholesky 1x1 negative" (fn () => M.cholesky m1)
      val {values = v1, vectors = vv1} = M.eigSym m1
      val () = check "eigSym 1x1"
                 (Real.== (Array.sub (v1, 0), ~4.0) andalso Real.== (M.sub (vv1, 0, 0), 1.0))
      val () = check "lstsq 1x1" (ListPair.allEq Real.== (M.lstsq m1 [8.0], [~2.0]))
      val () = check "pinv 1x1" (nearTol 1E~15 (~0.25, M.sub (M.pinv m1, 0, 0)))
      val () = checkInt "rank 1x1" (1, M.rank m1)
      val () = checkInt "rank 1x1 zero" (0, M.rank (M.zeros (1, 1)))
      val () = check "norm2 1x1" (Real.== (M.norm2 m1, 4.0))
      val () = check "cond 1x1" (Real.== (M.cond m1, 1.0))
      val () = check "trace 1x1" (Real.== (M.trace m1, ~4.0))

      (* ============ row 5: tolerances made explicit ============ *)
      val () = section "rankWith / pinvWith / svdValues"
      val graded = M.fromRows [[1.0, 0.0, 0.0], [0.0, 1E~5, 0.0], [0.0, 0.0, 1E~11]]
      val () = checkInt "rank (default cut-off) drops 1e-11" (2, M.rank graded)
      val () = checkInt "rankWith 1e-12 keeps it" (3, M.rankWith 1E~12 graded)
      val () = checkInt "rankWith 1e-3" (1, M.rankWith 1E~3 graded)
      val () = checkInt "rankWith 0 counts every non-zero value" (3, M.rankWith 0.0 graded)
      val () = checkInt "rankWith 0 on a singular matrix" (1, M.rankWith 0.0 (M.make (2, 2) 1.0))
      val () = checkInt "rankWith on the zero matrix" (0, M.rankWith 0.0 (M.zeros (2, 3)))
      val () = checkInt "rankWith 2: nothing exceeds twice the largest" (0, M.rankWith 2.0 graded)
      val () = check "rankWith (max (m, n) * eps) = rank"
                 (List.all (fn a => M.rankWith (Real.fromInt (Int.max (M.rows a, M.cols a)) * M.eps) a
                                    = M.rank a)
                    [graded, nine, d43, dep, M.zeros (2, 2)])
      val () = check "pinvWith 1e-12 inverts all three"
                 (closeTo 1E~9 (M.identity 3, mm (graded, M.pinvWith 1E~12 graded)))
      val () = check "pinvWith 1e-3 keeps one direction"
                 (within 1E~12 (diagMat (3, 3, fn i => if i = 0 then 1.0 else 0.0),
                                M.pinvWith 1E~3 graded))
      val () = check "pinvWith (max (m, n) * eps) = pinv"
                 (within 1E~12 (M.pinv nine, M.pinvWith (3.0 * M.eps) nine))
      val () = check "pinvWith 0 of a singular matrix is finite"
                 (closeTo 1E~12 (M.make (2, 2) 0.25, M.pinvWith 0.0 (M.make (2, 2) 1.0)))
      val () = checkInt "pinvWith shape" (3, M.rows (M.pinvWith 1E~9 (M.zeros (2, 3))))
      val () = check "svdValues diag"
                 (vecNear 1E~15 (Vector.fromList [1.0, 1E~5, 1E~11], M.svdValues graded))
      val () = check "svdValues length for a wide matrix" (Vector.length (M.svdValues (t d43)) = 3)
      val () = check "svdValues of zeros" (vecNear 0.0 (Vector.fromList [0.0, 0.0], M.svdValues (M.zeros (3, 2))))
      (* [[1 1],[0 1]] has singular values phi and 1/phi *)
      val phi = (1.0 + Math.sqrt 5.0) / 2.0
      val () = check "svdValues of a shear"
                 (vecNear 1E~12 (Vector.fromList [phi, 1.0 / phi],
                                 M.svdValues (M.fromRows [[1.0, 1.0], [0.0, 1.0]])))

      (* ============ row 10: structure and element-wise ============ *)
      val () = section "tabulate / fromVector / toVector / copy"
      val () = check "tabulate"
                 (within 0.0 (a23, M.tabulate (2, 3, fn (i, j) => Real.fromInt (3 * i + j + 1))))
      val order = ref []
      val _ = M.tabulate (2, 2, fn ij => (order := ij :: !order; 0.0))
      val () = check "tabulate calls f in row-major order"
                 (List.rev (!order) = [(0, 0), (0, 1), (1, 0), (1, 1)])
      val () = checkDim "tabulate (0, 2)" (fn () => M.tabulate (0, 2, fn _ => 0.0))
      val () = checkDim "tabulate (2, ~1)" (fn () => M.tabulate (2, ~1, fn _ => 0.0))
      val v6 = Vector.fromList [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
      val () = check "fromVector" (within 0.0 (a23, M.fromVector (2, 3, v6)))
      val () = check "fromVector 3x2"
                 (within 0.0 (M.fromRows [[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]], M.fromVector (3, 2, v6)))
      val () = checkDim "fromVector wrong length" (fn () => M.fromVector (2, 2, v6))
      val () = checkDim "fromVector zero rows" (fn () => M.fromVector (0, 3, Vector.fromList []))
      val () = check "toVector" (vecNear 0.0 (v6, M.toVector a23))
      val () = check "fromVector o toVector"
                 (within 0.0 (a23, M.fromVector (M.rows a23, M.cols a23, M.toVector a23)))
      val cp = M.copy a23
      val () = M.update (cp, 0, 0, 99.0)
      val () = check "copy is independent of the original"
                 (Real.== (M.sub (a23, 0, 0), 1.0) andalso Real.== (M.sub (cp, 0, 0), 99.0)
                  andalso Real.== (M.sub (cp, 1, 2), 6.0))

      val () = section "row / col / submatrix / stacking / diagonals"
      val () = check "row" (vecNear 0.0 (Vector.fromList [4.0, 5.0, 6.0], M.row (a23, 1)))
      val () = check "col" (vecNear 0.0 (Vector.fromList [3.0, 6.0], M.col (a23, 2)))
      val () = checkDim "row out of range" (fn () => M.row (a23, 2))
      val () = checkDim "row negative" (fn () => M.row (a23, ~1))
      val () = checkDim "col out of range" (fn () => M.col (a23, 3))
      val () = checkDim "col negative" (fn () => M.col (a23, ~1))
      val () = check "submatrix"
                 (within 0.0 (M.fromRows [[2.0, 3.0]], M.submatrix (a23, {row = 0, col = 1, rows = 1, cols = 2})))
      val () = check "submatrix whole"
                 (within 0.0 (a23, M.submatrix (a23, {row = 0, col = 0, rows = 2, cols = 3})))
      val () = check "submatrix bottom-right corner"
                 (within 0.0 (M.fromRows [[6.0]], M.submatrix (a23, {row = 1, col = 2, rows = 1, cols = 1})))
      val () = checkDim "submatrix past the end"
                 (fn () => M.submatrix (a23, {row = 1, col = 0, rows = 2, cols = 1}))
      val () = checkDim "submatrix empty"
                 (fn () => M.submatrix (a23, {row = 0, col = 0, rows = 0, cols = 1}))
      val () = checkDim "submatrix negative origin"
                 (fn () => M.submatrix (a23, {row = ~1, col = 0, rows = 1, cols = 1}))
      val () = checkDim "submatrix huge size does not overflow"
                 (fn () => M.submatrix (a23, {row = 1, col = 1, rows = 1073741823, cols = 1}))
      val () = check "hstack"
                 (within 0.0 (M.fromRows [[1.0, 2.0, 3.0, 7.0], [4.0, 5.0, 6.0, 8.0]],
                              M.hstack [a23, M.fromRows [[7.0], [8.0]]]))
      val () = check "vstack"
                 (within 0.0 (M.fromRows [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]],
                              M.vstack [a23, M.fromRows [[7.0, 8.0, 9.0]]]))
      val () = check "hstack of one" (within 0.0 (a23, M.hstack [a23]))
      val () = check "vstack of three"
                 (M.rows (M.vstack [a23, a23, a23]) = 6 andalso
                  within 0.0 (a23, M.submatrix (M.vstack [a23, a23, a23], {row = 4, col = 0, rows = 2, cols = 3})))
      val () = check "blocks reassemble"
                 (within 0.0 (nine,
                    M.vstack [M.hstack [M.submatrix (nine, {row = 0, col = 0, rows = 1, cols = 2}),
                                        M.submatrix (nine, {row = 0, col = 2, rows = 1, cols = 1})],
                              M.hstack [M.submatrix (nine, {row = 1, col = 0, rows = 2, cols = 2}),
                                        M.submatrix (nine, {row = 1, col = 2, rows = 2, cols = 1})]]))
      val () = checkDim "hstack []" (fn () => M.hstack [])
      val () = checkDim "vstack []" (fn () => M.vstack [])
      val () = checkDim "hstack row mismatch" (fn () => M.hstack [a23, M.zeros (3, 1)])
      val () = checkDim "vstack column mismatch" (fn () => M.vstack [a23, M.zeros (1, 2)])
      val () = check "diag square" (vecNear 0.0 (Vector.fromList [1.0, 5.0, 9.0], M.diag nine))
      val () = check "diag wide" (vecNear 0.0 (Vector.fromList [1.0, 5.0], M.diag a23))
      val () = check "diag tall" (vecNear 0.0 (Vector.fromList [1.0, 5.0], M.diag (t a23)))
      val () = check "fromDiag"
                 (within 0.0 (M.fromRows [[2.0, 0.0], [0.0, ~3.0]], M.fromDiag (Vector.fromList [2.0, ~3.0])))
      val () = check "diag o fromDiag"
                 (vecNear 0.0 (v6, M.diag (M.fromDiag v6)))
      val () = checkDim "fromDiag empty" (fn () => M.fromDiag (Vector.fromList []))
      val () = check "fromCols"
                 (within 0.0 (a23, M.fromCols [Vector.fromList [1.0, 4.0], Vector.fromList [2.0, 5.0],
                                               Vector.fromList [3.0, 6.0]]))
      val () = check "fromCols of the columns"
                 (within 0.0 (nine, M.fromCols (List.map (fn j => M.col (nine, j)) (upto 3))))
      val () = checkDim "fromCols []" (fn () => M.fromCols [])
      val () = checkDim "fromCols empty column" (fn () => M.fromCols [Vector.fromList []])
      val () = checkDim "fromCols ragged"
                 (fn () => M.fromCols [Vector.fromList [1.0], Vector.fromList [1.0, 2.0]])

      val () = section "map / mapi / foldl / app / neg / hadamard"
      val () = check "map" (within 0.0 (M.scale 2.0 a23, M.map (fn x => 2.0 * x) a23))
      val () = check "mapi"
                 (within 0.0 (M.fromRows [[1.0, 12.0, 23.0], [104.0, 115.0, 126.0]],
                              M.mapi (fn (i, j, x) => Real.fromInt (100 * i + 10 * j) + x) a23))
      val () = check "foldl sums" (Real.== (21.0, M.foldl (op +) 0.0 a23))
      val () = check "foldl visits in row-major order"
                 (M.foldl (fn (x, acc) => Real.round x :: acc) [] a23 = [6, 5, 4, 3, 2, 1])
      val seen = ref []
      val () = M.app (fn x => seen := Real.round x :: !seen) a23
      val () = checkIntList "app visits in row-major order" ([1, 2, 3, 4, 5, 6], List.rev (!seen))
      val () = check "neg" (within 0.0 (M.scale ~1.0 a23, M.neg a23))
      val () = check "neg twice" (within 0.0 (a23, M.neg (M.neg a23)))
      val () = check "hadamard"
                 (within 0.0 (M.fromRows [[1.0, 4.0, 9.0], [16.0, 25.0, 36.0]], M.hadamard (a23, a23)))
      val () = checkDim "hadamard mismatch" (fn () => M.hadamard (a23, t a23))
      val () = check "map leaves the argument alone" (Real.== (M.sub (a23, 1, 1), 5.0))

      val () = section "equalWithin / isSymmetric / isSquare"
      val nan = 0.0 / 0.0
      val b23 = M.mapi (fn (i, j, x) => if i = 1 andalso j = 1 then x + 0.5 else x) a23
      val () = check "equalWithin 0 on equal matrices" (M.equalWithin 0.0 (a23, M.copy a23))
      val () = check "equalWithin at the boundary" (M.equalWithin 0.5 (a23, b23))
      val () = check "equalWithin just below the boundary" (not (M.equalWithin 0.4999 (a23, b23)))
      val () = check "equalWithin: different shapes are unequal, not an error"
                 (not (M.equalWithin 1E9 (a23, t a23)))
      val () = check "equalWithin: NaN equals nothing"
                 (not (M.equalWithin 1E9 (M.fromRows [[nan]], M.fromRows [[nan]])))
      val () = check "equalWithin: equal infinities"
                 (M.equalWithin 0.0 (M.fromRows [[Real.posInf]], M.fromRows [[Real.posInf]]))
      val () = check "equalWithin: opposite infinities"
                 (not (M.equalWithin 1E300 (M.fromRows [[Real.posInf]], M.fromRows [[Real.negInf]])))
      val () = check "isSymmetric" (M.isSymmetric 0.0 spd)
      val () = check "isSymmetric no" (not (M.isSymmetric 0.0 nine))
      val () = check "isSymmetric within tolerance" (M.isSymmetric 2.0 (M.fromRows [[1.0, 2.0], [4.0, 1.0]]))
      val () = check "isSymmetric below tolerance" (not (M.isSymmetric 1.9 (M.fromRows [[1.0, 2.0], [4.0, 1.0]])))
      val () = check "isSymmetric non-square" (not (M.isSymmetric 1E9 a23))
      val () = check "isSymmetric 1x1" (M.isSymmetric 0.0 (M.fromRows [[3.0]]))
      val () = check "isSymmetric NaN" (not (M.isSymmetric 1E9 (M.fromRows [[nan]])))
      val () = check "isSquare" (M.isSquare nine andalso not (M.isSquare a23))

      (* ============ row 11: vectors and products ============ *)
      val () = section "Vec"
      val vx = Vector.fromList [1.0, ~2.0, 3.0]
      val vy = Vector.fromList [4.0, 5.0, ~6.0]
      val empty : real vector = Vector.fromList []
      val () = check "dot" (Real.== (~24.0, M.Vec.dot (vx, vy)))
      val () = check "dot empty" (Real.== (0.0, M.Vec.dot (empty, empty)))
      val () = checkDim "dot length mismatch" (fn () => M.Vec.dot (vx, Vector.fromList [1.0]))
      val () = check "norm2 3-4-5" (Real.== (5.0, M.Vec.norm2 (Vector.fromList [3.0, ~4.0])))
      val () = check "norm2 empty" (Real.== (0.0, M.Vec.norm2 empty))
      val () = check "norm2 zero vector" (Real.== (0.0, M.Vec.norm2 (Vector.fromList [0.0, 0.0])))
      val () = check "norm2 does not overflow"
                 (relNear 1E~14 (1.0, M.Vec.norm2 (Vector.fromList [3E200, 4E200]) / 5E200))
      val () = check "norm2 does not underflow"
                 (relNear 1E~14 (1.0, M.Vec.norm2 (Vector.fromList [3E~200, 4E~200]) / 5E~200))
      val () = check "norm2 NaN" (Real.isNan (M.Vec.norm2 (Vector.fromList [1.0, nan])))
      val () = check "norm2 infinity"
                 (Real.== (Real.posInf, M.Vec.norm2 (Vector.fromList [1.0, Real.negInf])))
      val () = check "normInf" (Real.== (3.0, M.Vec.normInf vx))
      val () = check "normInf empty" (Real.== (0.0, M.Vec.normInf empty))
      val () = check "normInf NaN first" (Real.isNan (M.Vec.normInf (Vector.fromList [nan, 1.0])))
      val () = check "normInf NaN last" (Real.isNan (M.Vec.normInf (Vector.fromList [1.0, nan])))
      val () = check "scale" (vecNear 0.0 (Vector.fromList [2.0, ~4.0, 6.0], M.Vec.scale 2.0 vx))
      val () = check "axpy" (vecNear 0.0 (Vector.fromList [6.0, 1.0, 0.0], M.Vec.axpy (2.0, vx, vy)))
      val () = checkDim "axpy length mismatch" (fn () => M.Vec.axpy (1.0, vx, empty))
      val () = check "outer"
                 (within 0.0 (M.fromRows [[4.0, 5.0], [~8.0, ~10.0], [12.0, 15.0]],
                              M.Vec.outer (vx, Vector.fromList [4.0, 5.0])))
      val () = checkDim "outer empty" (fn () => M.Vec.outer (vx, empty))
      val () = checkInt "rank of an outer product" (1, M.rank (M.Vec.outer (vx, vy)))

      val () = section "mulVec / vecMul / solveVec"
      val () = check "mulVec" (vecNear 0.0 (Vector.fromList [6.0, 12.0], M.mulVec (a23, vx)))
      val () = check "vecMul" (vecNear 0.0 (Vector.fromList [9.0, 12.0, 15.0], M.vecMul (Vector.fromList [1.0, 2.0], a23)))
      val () = check "mulVec agrees with mul on a column"
                 (vecNear 0.0 (M.col (mm (nine, M.fromCols [vy]), 0), M.mulVec (nine, vy)))
      val () = check "vecMul is mulVec of the transpose"
                 (vecNear 0.0 (M.mulVec (t nine, vy), M.vecMul (vy, nine)))
      val () = checkDim "mulVec length mismatch" (fn () => M.mulVec (a23, Vector.fromList [1.0, 2.0]))
      val () = checkDim "vecMul length mismatch" (fn () => M.vecMul (vx, a23))
      val () = check "solveVec gives exactly what solve gives"
                 (ListPair.allEq Real.== (M.solve sa sb, vecList (M.solveVec sa (Vector.fromList sb))))
      val () = check "solveVec solves" (vecNear 1E~12 (Vector.fromList [2.0, 3.0, ~1.0], M.solveVec sa (Vector.fromList sb)))
      val () = checkSingular "solveVec singular" (fn () => M.solveVec nine vx)
      val () = checkDim "solveVec length mismatch" (fn () => M.solveVec sa empty)
      val () = checkDim "solveVec non-square" (fn () => M.solveVec a23 vx)

      val () = section "kron / pow"
      val () = check "kron"
                 (within 0.0 (M.fromRows [[0.0, 5.0, 0.0, 10.0], [6.0, 7.0, 12.0, 14.0],
                                          [0.0, 15.0, 0.0, 20.0], [18.0, 21.0, 24.0, 28.0]],
                              M.kron (k2, M.fromRows [[0.0, 5.0], [6.0, 7.0]])))
      val () = check "kron shape" (M.rows (M.kron (a23, t a23)) = 6 andalso M.cols (M.kron (a23, t a23)) = 6)
      val () = check "kron with 1x1 scales"
                 (within 0.0 (M.scale 3.0 a23, M.kron (M.fromRows [[3.0]], a23))
                  andalso within 0.0 (M.scale 3.0 a23, M.kron (a23, M.fromRows [[3.0]])))
      (* (A (x) B) (C (x) D) = AC (x) BD *)
      val () = check "kron mixed-product rule"
                 (within 1E~9 (M.kron (mm (k2, sing2), mm (nine, sa)),
                               mm (M.kron (k2, nine), M.kron (sing2, sa))))
      val () = check "pow 0 is the identity" (within 0.0 (M.identity 3, M.pow (nine, 0)))
      val () = check "pow 1" (within 0.0 (nine, M.pow (nine, 1)))
      val () = check "pow 2" (within 0.0 (mm (nine, nine), M.pow (nine, 2)))
      val () = check "pow 5" (within 0.0 (mm (mm (mm (mm (k2, k2), k2), k2), k2), M.pow (k2, 5)))
      (* Fibonacci: [[1 1],[1 0]]^n = [[F(n+1) F(n)],[F(n) F(n-1)]]; F(30) = 832040 *)
      val () = check "pow 30 of the Fibonacci matrix"
                 (within 0.0 (M.fromRows [[1346269.0, 832040.0], [832040.0, 514229.0]],
                              M.pow (M.fromRows [[1.0, 1.0], [1.0, 0.0]], 30)))
      val () = check "pow ~1 is the inverse" (within 1E~12 (M.inv sa, M.pow (sa, ~1)))
      val () = check "pow ~3 undoes pow 3"
                 (closeTo 1E~10 (M.identity 3, mm (M.pow (sa, 3), M.pow (sa, ~3))))
      val () = checkDim "pow non-square" (fn () => M.pow (a23, 2))
      val () = checkDim "pow 0 non-square" (fn () => M.pow (a23, 0))
      val () = checkSingular "pow ~1 singular" (fn () => M.pow (nine, ~1))
    in
      additions2 ()
    end

  fun run () =
    let
      val () = section "construction and shape"
      val a = M.fromRows [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]
      val () = checkInt "rows" (2, M.rows a)
      val () = checkInt "cols" (3, M.cols a)
      val () = checkNear "sub (0,0)" (1.0, M.sub (a, 0, 0))
      val () = checkNear "sub (1,2)" (6.0, M.sub (a, 1, 2))
      val () = checkMat "toRows roundtrip"
        (a, M.fromRows (M.toRows a))

      val () = checkRaises "fromRows ragged"
        (fn () => M.fromRows [[1.0, 2.0], [3.0]])
      val () = checkRaises "fromRows empty" (fn () => M.fromRows [])
      val () = checkRaises "sub out of range" (fn () => M.sub (a, 2, 0))

      val z = M.zeros (2, 2)
      val () = checkNear "zeros entry" (0.0, M.sub (z, 1, 1))
      val f = M.make (2, 3) 7.0
      val () = checkNear "make entry" (7.0, M.sub (f, 0, 1))
      val i3 = M.identity 3
      val () = checkNear "identity diag" (1.0, M.sub (i3, 1, 1))
      val () = checkNear "identity off-diag" (0.0, M.sub (i3, 0, 2))

      val () = section "update"
      val u = M.zeros (2, 2)
      val () = M.update (u, 0, 1, 9.0)
      val () = checkNear "update sets" (9.0, M.sub (u, 0, 1))

      val () = section "add / sub / scale"
      val b = M.fromRows [[6.0, 5.0, 4.0], [3.0, 2.0, 1.0]]
      val () = checkMat "add"
        (M.fromRows [[7.0, 7.0, 7.0], [7.0, 7.0, 7.0]], M.add (a, b))
      val () = checkMat "sub'"
        (M.fromRows [[~5.0, ~3.0, ~1.0], [1.0, 3.0, 5.0]], M.sub' (a, b))
      val () = checkMat "scale"
        (M.fromRows [[2.0, 4.0, 6.0], [8.0, 10.0, 12.0]], M.scale 2.0 a)
      val () = checkRaises "add mismatch"
        (fn () => M.add (a, M.zeros (3, 2)))

      val () = section "transpose"
      val () = checkMat "transpose shape"
        (M.fromRows [[1.0, 4.0], [2.0, 5.0], [3.0, 6.0]], M.transpose a)
      val () = checkMat "transpose twice = original"
        (a, M.transpose (M.transpose a))

      val () = section "mul"
      (* Hand-computed 2x3 * 3x2 product.
         [[1 2 3],[4 5 6]] * [[7 8],[9 10],[11 12]]
         = [[58 64],[139 154]] *)
      val p23 = M.fromRows [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]
      val q32 = M.fromRows [[7.0, 8.0], [9.0, 10.0], [11.0, 12.0]]
      val () = checkMat "2x3 * 3x2"
        (M.fromRows [[58.0, 64.0], [139.0, 154.0]], M.mul (p23, q32))
      val () = checkRaises "mul dim mismatch"
        (fn () => M.mul (p23, M.zeros (2, 2)))

      val () = section "identity is multiplicative identity"
      val g = M.fromRows [[2.0, ~1.0, 0.0], [3.0, 5.0, 1.0]]
      val () = checkMat "A * I = A" (g, M.mul (g, M.identity 3))
      val () = checkMat "I * A = A" (M.mul (M.identity 2, g), g)

      val () = section "lu / det"
      (* Triangular det = product of diagonal. *)
      val tri = M.fromRows
        [[2.0, 7.0, 1.0], [0.0, 3.0, 5.0], [0.0, 0.0, 4.0]]
      val () = checkNear "det triangular" (24.0, M.det tri)
      (* Known 3x3 det. det = ~306.0 for this classic example. *)
      val d3 = M.fromRows
        [[6.0, 1.0, 1.0], [4.0, ~2.0, 5.0], [2.0, 8.0, 7.0]]
      val () = checkNear "det 3x3" (~306.0, M.det d3)
      val () = checkNear "det identity" (1.0, M.det (M.identity 4))
      (* LU reconstructs: P*A = L*U, i.e. L*U has rows of A permuted by p. *)
      val {l, u, p, sign = _} = M.lu d3
      val lu' = M.mul (l, u)
      val () = checkBool "P*A = L*U"
        (true,
         List.all
           (fn i =>
              List.all
                (fn j => near (M.sub (lu', i, j),
                              M.sub (d3, Array.sub (p, i), j)))
                (List.tabulate (3, fn j => j)))
           (List.tabulate (3, fn i => i)))
      val () = checkRaises "det non-square" (fn () => M.det (M.zeros (2, 3)))

      val () = section "solve / inv"
      (* Hand-checked system: A x = b with
         A = [[2 1 ~1],[~3 ~1 2],[~2 1 2]], b = [8 ~11 ~3]
         solution x = [2 3 ~1]. *)
      val sa = M.fromRows
        [[2.0, 1.0, ~1.0], [~3.0, ~1.0, 2.0], [~2.0, 1.0, 2.0]]
      val sx = M.solve sa [8.0, ~11.0, ~3.0]
      val () = checkBool "solve 3x3"
        (true,
         ListPair.all near (sx, [2.0, 3.0, ~1.0])
         andalso List.length sx = 3)
      (* A * inv(A) ~= I. *)
      val inva = M.inv sa
      val () = checkMat "A * inv(A) = I" (M.identity 3, M.mul (sa, inva))
      val () = checkMat "inv(A) * A = I" (M.identity 3, M.mul (inva, sa))
      (* Singular matrix raises. *)
      val singular = M.fromRows
        [[1.0, 2.0, 3.0], [2.0, 4.0, 6.0], [1.0, 1.0, 1.0]]
      val () = checkRaises "solve singular"
        (fn () => M.solve singular [1.0, 2.0, 3.0])
      val () = checkRaises "inv singular" (fn () => M.inv singular)
      val () = checkRaises "solve rhs length"
        (fn () => M.solve sa [1.0, 2.0])

      val () = section "qr"
      val qa = M.fromRows
        [[12.0, ~51.0, 4.0], [6.0, 167.0, ~68.0], [~4.0, 24.0, ~41.0]]
      val {q, r} = M.qr qa
      (* Q*R ~= A. *)
      val () = checkMat "Q*R = A" (qa, M.mul (q, r))
      (* R is upper-triangular: below-diagonal entries ~ 0. *)
      val () = checkBool "R upper-triangular"
        (true,
         List.all
           (fn i =>
              List.all
                (fn j => j >= i orelse near (M.sub (r, i, j), 0.0))
                (List.tabulate (3, fn j => j)))
           (List.tabulate (3, fn i => i)))
      (* Q's columns orthonormal: Q^T Q ~= I. *)
      val () = checkMat "Q^T Q = I"
        (M.identity 3, M.mul (M.transpose q, q))
      (* Tall matrix (m > n). *)
      val tall = M.fromRows
        [[1.0, 0.0], [1.0, 1.0], [1.0, 2.0], [1.0, 3.0]]
      val {q = qt, r = rt} = M.qr tall
      val () = checkMat "tall Q*R = A" (tall, M.mul (qt, rt))
      val () = checkMat "tall Q^T Q = I"
        (M.identity 2, M.mul (M.transpose qt, qt))
      val () = checkRaises "qr wide raises" (fn () => M.qr (M.zeros (2, 3)))

      val () = section "trace"
      val () = checkNear "trace 2x2" (5.0, M.trace (M.fromRows [[1.0, 2.0], [3.0, 4.0]]))
      val () = checkNear "trace identity" (4.0, M.trace (M.identity 4))
      val () = checkRaises "trace non-square" (fn () => M.trace (M.zeros (2, 3)))

      val () = section "norms"
      (* [[1 2],[3 4]]: col sums 4,6 -> norm1 = 6; row sums 3,7 -> normInf = 7;
         Frobenius = sqrt(1+4+9+16) = sqrt 30. *)
      val nm = M.fromRows [[1.0, 2.0], [3.0, 4.0]]
      val () = checkNear "norm1" (6.0, M.norm1 nm)
      val () = checkNear "normInf" (7.0, M.normInf nm)
      val () = checkNear "normFro" (Math.sqrt 30.0, M.normFro nm)
      (* Spectral norm of a diagonal matrix is its largest |entry|. *)
      val () = checkNear "norm2 diagonal" (4.0, M.norm2 (M.fromRows [[3.0, 0.0], [0.0, 4.0]]))
      (* [[2 1],[1 2]] has eigenvalues 1 and 3, so spectral norm 3. *)
      val () = checkNear "norm2 symmetric" (3.0, M.norm2 (M.fromRows [[2.0, 1.0], [1.0, 2.0]]))

      val () = section "cond"
      val () = checkNear "cond identity" (1.0, M.cond (M.identity 3))
      (* Diagonal singular values {8, 2} -> condition number 4. *)
      val () = checkNear "cond diagonal" (4.0, M.cond (M.fromRows [[2.0, 0.0], [0.0, 8.0]]))
      (* Rank-deficient -> infinite condition number. *)
      val condSing = M.cond (M.fromRows [[1.0, 2.0], [2.0, 4.0]])
      val () = checkBool "cond singular infinite" (false, Real.isFinite condSing)

      val () = section "cholesky"
      (* Classic SPD example with exact integer factor
         L = [[2 0 0],[6 1 0],[~8 5 3]]. *)
      val spd = M.fromRows
        [[4.0, 12.0, ~16.0], [12.0, 37.0, ~43.0], [~16.0, ~43.0, 98.0]]
      val L = M.cholesky spd
      val () = checkMat "cholesky factor"
        (M.fromRows [[2.0, 0.0, 0.0], [6.0, 1.0, 0.0], [~8.0, 5.0, 3.0]], L)
      val () = checkMat "cholesky reconstructs A = L L^T"
        (spd, M.mul (L, M.transpose L))
      (* L is lower-triangular: above-diagonal entries are zero. *)
      val () = checkBool "cholesky lower-triangular"
        (true,
         List.all
           (fn i =>
              List.all
                (fn j => j <= i orelse near (M.sub (L, i, j), 0.0))
                (List.tabulate (3, fn j => j)))
           (List.tabulate (3, fn i => i)))
      val () = checkRaises "cholesky non-SPD"
        (fn () => M.cholesky (M.fromRows [[1.0, 2.0], [2.0, 1.0]]))
      val () = checkRaises "cholesky non-square"
        (fn () => M.cholesky (M.zeros (2, 3)))

      val () = section "svd"
      (* Build A from {u, s, vt} as u * diag(s) * vt and compare to A. *)
      fun recon (a : M.t) =
        let
          val {u, s, vt} = M.svd a
          val k = Array.length s
          val sm = M.zeros (k, k)
          val () = List.app (fn i => M.update (sm, i, i, Array.sub (s, i)))
                     (List.tabulate (k, fn i => i))
        in
          M.mul (M.mul (u, sm), vt)
        end
      (* Singular values of diag(2,3) are {3, 2} in descending order. *)
      val {u = _, s = sd, vt = _} = M.svd (M.fromRows [[2.0, 0.0], [0.0, 3.0]])
      val () = checkNear "svd values [0]" (3.0, Array.sub (sd, 0))
      val () = checkNear "svd values [1]" (2.0, Array.sub (sd, 1))
      val () = checkMat "svd reconstructs square"
        (M.fromRows [[2.0, 0.0], [0.0, 3.0]],
         recon (M.fromRows [[2.0, 0.0], [0.0, 3.0]]))
      (* Tall (3x2) reconstruction. *)
      val tallS = M.fromRows [[1.0, 0.0], [0.0, 1.0], [0.0, 0.0]]
      val () = checkMat "svd reconstructs tall" (tallS, recon tallS)
      (* Wide (2x3) reconstruction. *)
      val wideS = M.fromRows [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
      val () = checkMat "svd reconstructs wide" (wideS, recon wideS)
      (* General dense matrix reconstruction (the QR example). *)
      val () = checkMat "svd reconstructs general" (qa, recon qa)

      val () = section "rank"
      val () = checkInt "rank identity" (3, M.rank (M.identity 3))
      val () = checkInt "rank full 2x2" (2, M.rank nm)
      (* Row 2 = 2 * row 1, so rank 2 (rows 1 and 3 independent). *)
      val () = checkInt "rank deficient"
        (2, M.rank (M.fromRows [[1.0, 2.0, 3.0], [2.0, 4.0, 6.0], [1.0, 1.0, 1.0]]))
      val () = checkInt "rank zero" (0, M.rank (M.zeros (2, 2)))

      val () = section "eigSym"
      (* [[2 1],[1 2]]: eigenvalues 1 and 3 (ascending). *)
      val sym2 = M.fromRows [[2.0, 1.0], [1.0, 2.0]]
      val {values = ev2, vectors = vec2} = M.eigSym sym2
      val () = checkNear "eigSym values[0]" (1.0, Array.sub (ev2, 0))
      val () = checkNear "eigSym values[1]" (3.0, Array.sub (ev2, 1))
      (* A * V = V * diag(values). *)
      val diag2 = M.zeros (2, 2)
      val () = M.update (diag2, 0, 0, Array.sub (ev2, 0))
      val () = M.update (diag2, 1, 1, Array.sub (ev2, 1))
      val () = checkMat "eigSym A V = V D"
        (M.mul (sym2, vec2), M.mul (vec2, diag2))
      (* Eigenvectors orthonormal: Vᵀ V = I. *)
      val () = checkMat "eigSym V^T V = I"
        (M.identity 2, M.mul (M.transpose vec2, vec2))
      (* Reconstruct A = V D Vᵀ. *)
      val () = checkMat "eigSym reconstructs A"
        (sym2, M.mul (M.mul (vec2, diag2), M.transpose vec2))
      (* Tridiagonal [2,-1] of size 3: eigenvalues 2-sqrt2, 2, 2+sqrt2. *)
      val tri3 = M.fromRows
        [[2.0, ~1.0, 0.0], [~1.0, 2.0, ~1.0], [0.0, ~1.0, 2.0]]
      val {values = ev3, vectors = vec3} = M.eigSym tri3
      val () = checkNear "eigSym tri values[0]" (2.0 - Math.sqrt 2.0, Array.sub (ev3, 0))
      val () = checkNear "eigSym tri values[1]" (2.0, Array.sub (ev3, 1))
      val () = checkNear "eigSym tri values[2]" (2.0 + Math.sqrt 2.0, Array.sub (ev3, 2))
      (* Each eigenpair: A v = lambda v on column j. *)
      val () = checkBool "eigSym tri A v = lambda v"
        (true,
         List.all
           (fn j =>
              let
                val v = M.fromRows (List.map (fn i => [M.sub (vec3, i, j)])
                                      (List.tabulate (3, fn i => i)))
                val av = M.mul (tri3, v)
                val lam = Array.sub (ev3, j)
              in
                List.all
                  (fn i => near (M.sub (av, i, 0), lam * M.sub (vec3, i, j)))
                  (List.tabulate (3, fn i => i))
              end)
           (List.tabulate (3, fn j => j)))
      val () = checkRaises "eigSym non-symmetric"
        (fn () => M.eigSym (M.fromRows [[1.0, 2.0], [3.0, 4.0]]))
      val () = checkRaises "eigSym non-square"
        (fn () => M.eigSym (M.zeros (2, 3)))

      val () = section "lstsq"
      (* Overdetermined fit of y = a + b x to (0,1),(1,1),(2,2),(3,2).
         Normal equations give a = 0.9, b = 0.4. *)
      val designA = M.fromRows
        [[1.0, 0.0], [1.0, 1.0], [1.0, 2.0], [1.0, 3.0]]
      val ls = M.lstsq designA [1.0, 1.0, 2.0, 2.0]
      val () = checkBool "lstsq overdetermined"
        (true,
         List.length ls = 2
         andalso ListPair.all near (ls, [0.9, 0.4]))
      (* Exactly-determined consistent system matches `solve`. *)
      val sq = M.fromRows [[2.0, 1.0], [1.0, 3.0]]
      val () = checkBool "lstsq square = solve"
        (true, ListPair.all near (M.lstsq sq [3.0, 5.0], M.solve sq [3.0, 5.0]))
      val () = checkRaises "lstsq rhs length"
        (fn () => M.lstsq designA [1.0, 2.0])

      val () = section "pinv"
      (* 3x2 full-column-rank matrix: Moore-Penrose identities. *)
      val pA = M.fromRows [[1.0, 0.0], [0.0, 1.0], [1.0, 1.0]]
      val pP = M.pinv pA
      val () = checkInt "pinv shape rows" (2, M.rows pP)
      val () = checkInt "pinv shape cols" (3, M.cols pP)
      val () = checkMat "pinv A A+ A = A" (pA, M.mul (M.mul (pA, pP), pA))
      val () = checkMat "pinv A+ A A+ = A+" (pP, M.mul (M.mul (pP, pA), pP))
      (* For a square invertible matrix, pinv = inv. *)
      val () = checkMat "pinv = inv (square)" (M.inv sa, M.pinv sa)

      val () = section "scale independence and rank deficiency"
      (* The entries below are far from 1, so compare after dividing by the
         expected magnitude. *)
      fun checkScaled name k (expected, actual) =
        check name (near (expected / k, actual / k))
      fun raisesSingular th = (ignore (th ()); false) handle M.Singular => true
      fun solves a b x =
        (List.length x = List.length b andalso ListPair.all near (M.solve a b, x))
        handle M.Singular => false

      (* A small but non-zero pivot must still be eliminated. *)
      val tiny = M.fromRows [[1E~10, 1.0], [1E~10, 2.0]]
      val () = checkScaled "det with tiny pivot" 1E~10 (1E~10, M.det tiny)
      val {l = lT, u = uT, p = pT, sign = _} = M.lu tiny
      val () = checkScaled "tiny pivot: L is normalised" 1E~10
        (M.sub (tiny, Array.sub (pT, 1), 0), M.sub (M.mul (lT, uT), 1, 0))
      val () = checkNear "det with zero column" (0.0,
        M.det (M.fromRows [[0.0, 1.0], [0.0, 2.0]]))

      (* Singularity does not depend on the scale of the matrix. *)
      val nine = M.fromRows [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]]
      val twelve = M.fromRows
        [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0], [10.0, 11.0, 12.0]]
      val () = checkBool "solve 1x1 small" (true, solves (M.fromRows [[1E~10]]) [1E~10] [1.0])
      val () = checkBool "solve keeps differently scaled unknowns"
        (true, solves (M.fromRows [[1E10, 0.0], [0.0, 1E~7]]) [1E10, 1E~7] [1.0, 1.0])
      (* Nor does it depend on the scale of single rows. *)
      val () = checkBool "solve keeps differently scaled equations"
        (true, solves (M.fromRows [[1E20, 2E20], [3.0, 4.0]]) [5E20, 11.0] [1.0, 2.0])
      val () = checkBool "inv keeps differently scaled equations"
        (true, near (1.0, M.sub (M.inv (M.fromRows [[1E20, 2E20], [3.0, 4.0]]), 0, 1))
               handle M.Singular => false)
      (* Singular matrices whose last pivot is well above n * epsilon. *)
      val () = checkBool "solve singular 3x3 with a rounded pivot" (true,
        raisesSingular (fn () => M.solve (M.fromRows
          [[3.0, 1.0, 8.0], [21.0, 11.0, ~2.0], [~8.0, ~4.0, ~2.0]]) [1.0, 1.0, 1.0]))
      val () = checkBool "inv singular 4x4 with a rounded pivot" (true,
        raisesSingular (fn () => M.inv (M.fromRows
          [[~13.0, ~13.0, ~10.0, 2.0], [~1.0, ~5.0, ~6.0, ~1.0],
           [5.0, 7.0, 6.0, 5.0], [~7.0, ~1.0, 2.0, 8.0]])))
      (* B^T B for the rank-2 B = [[1 2 5][3 1 5][2 7 16][4 5 14]]: column 3 is
         column 1 plus twice column 2. *)
      val () = checkBool "cholesky semidefinite 3x3" (true,
        raisesSingular (fn () => M.cholesky (M.fromRows
          [[30.0, 39.0, 108.0], [39.0, 79.0, 197.0], [108.0, 197.0, 502.0]])))
      val () = List.app
        (fn (nm, k) =>
           (checkBool ("solve regular, scale " ^ nm)
              (true, solves (M.scale k sa) [8.0 * k, ~11.0 * k, ~3.0 * k] [2.0, 3.0, ~1.0]);
            checkBool ("solve singular, scale " ^ nm)
              (true, raisesSingular (fn () => M.solve (M.scale k nine) [k, k, k]));
            checkBool ("inv singular, scale " ^ nm)
              (true, raisesSingular (fn () => M.inv (M.scale k nine)));
            checkBool ("lstsq full rank, scale " ^ nm)
              (true, ListPair.all near
                       (M.lstsq (M.scale k designA) [k, k, 2.0 * k, 2.0 * k], [0.9, 0.4])
                     handle M.Singular => false);
            checkBool ("lstsq rank-deficient, scale " ^ nm)
              (true, raisesSingular
                       (fn () => M.lstsq (M.scale k twelve) [k, 2.0 * k, 3.0 * k, 4.0 * k]));
            checkBool ("cholesky SPD, scale " ^ nm)
              (true, near (1.0, M.sub (M.cholesky (M.scale k spd), 1, 1) / Math.sqrt k)
                     handle M.Singular => false);
            checkBool ("cholesky semidefinite, scale " ^ nm)
              (true, raisesSingular
                       (fn () => M.cholesky (M.make (2, 2) k)))))
        [("1e-12", 1E~12), ("1", 1.0), ("1e6", 1E6), ("1e9", 1E9)]

      (* [[1 1],[0 1]] has singular values phi and 1/phi. *)
      val phi = (1.0 + Math.sqrt 5.0) / 2.0
      val shear = M.fromRows [[1.0, 1.0], [0.0, 1.0]]
      val () = checkScaled "norm2, scale 1e-100" 1E~100
        (phi * 1E~100, M.norm2 (M.scale 1E~100 shear))
      val () = checkScaled "norm2, scale 1e80" 1E80
        (phi * 1E80, M.norm2 (M.scale 1E80 shear))
      val () = checkNear "cond, scale 1e-100" (phi * phi, M.cond (M.scale 1E~100 shear))

      (* U and V stay orthonormal when singular values are zero. *)
      fun orthonormalSvd a =
        let
          val {u, s, vt} = M.svd a
          val i = M.identity (Array.length s)
        in
          matNear (i, M.mul (M.transpose u, u))
          andalso matNear (i, M.mul (vt, M.transpose vt))
          andalso matNear (a, recon a)
        end
      val () = checkBool "svd rank 1 square" (true, orthonormalSvd (M.make (2, 2) 1.0))
      val () = checkBool "svd rank 1 tall" (true, orthonormalSvd (M.make (4, 3) 1.0))
      val () = checkBool "svd rank 1 wide" (true, orthonormalSvd (M.make (2, 3) 1.0))
      val () = checkBool "svd zero matrix" (true, orthonormalSvd (M.zeros (3, 2)))
      val () = checkBool "svd zero column"
        (true, orthonormalSvd (M.fromRows [[0.0, 3.0], [0.0, 4.0]]))
      val () = checkBool "svd column too small to rotate"
        (true, orthonormalSvd (M.fromRows [[1.0, 1E~160], [0.0, 0.0]]))

      (* NaN entries are not dropped by the norms. *)
      val nan = 0.0 / 0.0
      val () = checkBool "norm1 NaN first" (true, Real.isNan (M.norm1 (M.fromRows [[nan, 1.0]])))
      val () = checkBool "norm1 NaN last" (true, Real.isNan (M.norm1 (M.fromRows [[1.0, nan]])))
      val () = checkBool "normInf NaN first" (true, Real.isNan (M.normInf (M.fromRows [[nan], [1.0]])))
      val () = checkBool "normInf NaN last" (true, Real.isNan (M.normInf (M.fromRows [[1.0], [nan]])))

      val () = section "Matrix: properties (sml-check, seed 0wx1)"

      (* Generator: a 2x2 matrix with entries in [-100, 100], kept small so
         accumulated floating error from a couple of adds/muls stays well
         within the file's eps. *)
      val genEntry = Check.realRange (~100.0, 100.0)
      val gen2x2 : M.t Check.gen =
        Check.map
          (fn (a, b, c, d) => M.fromRows [[a, b], [c, d]])
          (Check.bind genEntry (fn a =>
           Check.bind genEntry (fn b =>
           Check.bind genEntry (fn c =>
           Check.map (fn d => (a, b, c, d)) genEntry))))

      fun fmtR x =
        let val s = Real.fmt (StringCvt.FIX (SOME 6)) x
        in if s = "-0.000000" then "0.000000" else s end

      fun showM m =
        "[" ^ String.concatWith ";"
                (List.map (fn row => String.concatWith "," (List.map fmtR row))
                          (M.toRows m))
        ^ "]"

      (* (A + B) + C = A + (B + C). *)
      val () =
        prop "prop: (A + B) + C = A + (B + C)"
          (Check.forAll
                     (Check.tuple3 (gen2x2, gen2x2, gen2x2))
                     (fn (a, b, c) =>
                        "(" ^ showM a ^ "," ^ showM b ^ "," ^ showM c ^ ")")
                     (fn (a, b, c) =>
                        matNear (M.add (M.add (a, b), c), M.add (a, M.add (b, c)))))

      (* Identity matrix multiplication is a no-op, on either side. *)
      val () =
        prop "prop: identity matrix multiplication is a no-op"
          (Check.forAll gen2x2 showM
                     (fn a =>
                        let val id2 = M.identity 2
                        in
                          matNear (M.mul (id2, a), a)
                          andalso matNear (M.mul (a, id2), a)
                        end))

      (* transpose (transpose A) = A. *)
      val () =
        prop "prop: transpose (transpose A) = A"
          (Check.forAll gen2x2 showM
                     (fn a => matNear (M.transpose (M.transpose a), a)))

      (* Poly/ML 5.9.2 reads 2.220446049250313E~16, once the constant here, as half. *)
      (* the limit for a 2 x 2 matrix is 200 * 2^-52, about 4.4E~14 *)
      val () = checkRaises "cholesky: a pivot of 3E~14 is rounding error"
                 (fn () => M.cholesky (M.fromRows [[1.0, 1.0], [1.0, 1.0 + 3E~14]]))
      val () = Harness.check "cholesky: a pivot of 6E~14 is not"
                 ((ignore (M.cholesky (M.fromRows [[1.0, 1.0], [1.0, 1.0 + 6E~14]])); true)
                  handle M.Singular => false)
    in
      additions ()
    end
end
