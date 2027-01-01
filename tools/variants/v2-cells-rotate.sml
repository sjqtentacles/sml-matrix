  (* Called through refs so that each is compiled on its own. *)
  val francisRoot = ref (fn (p : real, q : real, zero : real) =>
    let val root = Math.sqrt (Real.abs q)
    in if p >= zero then p + root else p - root end)
  val francisRotation = ref (fn (x : real, zz : real) =>
    let
      val s = Real.abs x + Real.abs zz
      val p1 = x / s and q1 = zz / s
      val r = Math.sqrt (p1 * p1 + q1 * q1)
    in
      (p1 / r, q1 / r)
    end)
  val francisRotate = ref (fn (n, h : real array, z : real array option, en, p : real, q : real) =>
    let
      fun columns (a, hi) =
        for (0, hi, fn i =>
          let
            val i0 = i * n + en - 1
            val t = Array.sub (a, i0)
          in
            Array.update (a, i0, q * t + p * Array.sub (a, i0 + 1));
            Array.update (a, i0 + 1, q * Array.sub (a, i0 + 1) - p * t)
          end)
    in
      for (en - 1, n, fn j =>
        let
          val t = Array.sub (h, (en - 1) * n + j)
          val u = Array.sub (h, en * n + j)
        in
          Array.update (h, (en - 1) * n + j, q * t + p * u);
          Array.update (h, en * n + j, q * u - p * t)
        end);
      columns (h, en + 1);
      (case z of SOME za => columns (za, n) | NONE => ())
    end)
  fun francisTwoRoots (n, h : real array, z : real array option, exshift : real ref) en =
    let
      val kZero = Array.sub (francisConsts, 0)
      val kTwo = Array.sub (francisConsts, 1)
      fun H (i, j) = Array.sub (h, i * n + j)
      fun setH (i, j, x) = Array.update (h, i * n + j, x)
      fun eachZ f = case z of SOME za => f za | NONE => ()
      val w = H (en, en - 1) * H (en - 1, en)
      val p0 = (H (en - 1, en - 1) - H (en, en)) / kTwo
      val q0 = p0 * p0 + w
      val () = setH (en, en, H (en, en) + !exshift)
      val () = setH (en - 1, en - 1, H (en - 1, en - 1) + !exshift)
    in
      if q0 >= kZero then
        let
          val zz = !francisRoot (p0, q0, kZero)
          val (p, q) = !francisRotation (H (en, en - 1), zz)
        in
          !francisRotate (n, h, z, en, p, q);
          setH (en, en - 1, kZero)
        end
      else ()
    end

