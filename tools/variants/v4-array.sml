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
          val root = Math.sqrt (Real.abs q0)
          val zz = if p0 >= kZero then p0 + root else p0 - root
          val x = H (en, en - 1)
          val s = Real.abs x + Real.abs zz
          val p1 = x / s and q1 = zz / s
          val r = Math.sqrt (p1 * p1 + q1 * q1)
          val pq = Array.fromList [p1 / r, q1 / r]
          fun columns (a, hi) =
            for (0, hi, fn i =>
              let
                val i0 = i * n + en - 1
                val t = Array.sub (a, i0)
              in
                Array.update (a, i0, Array.sub (pq, 1) * t + Array.sub (pq, 0) * Array.sub (a, i0 + 1));
                Array.update (a, i0 + 1, Array.sub (pq, 1) * Array.sub (a, i0 + 1) - Array.sub (pq, 0) * t)
              end)
        in
          for (en - 1, n, fn j =>
            let val t = H (en - 1, j)
            in
              setH (en - 1, j, Array.sub (pq, 1) * t + Array.sub (pq, 0) * H (en, j));
              setH (en, j, Array.sub (pq, 1) * H (en, j) - Array.sub (pq, 0) * t)
            end);
          columns (h, en + 1);
          eachZ (fn za => columns (za, n));
          setH (en, en - 1, kZero)
        end
      else ()
    end

