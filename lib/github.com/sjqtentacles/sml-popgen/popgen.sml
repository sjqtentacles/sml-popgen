structure Popgen :> POPGEN =
struct
  fun alleleFreq {aa, ab, bb} =
    let
      val total = 2 * (aa + ab + bb)
      val () = if total <= 0 then raise Domain else ()
      val pCount = 2*aa + ab
      val p = Real.fromInt pCount / Real.fromInt total
    in {p=p, q=1.0-p} end

  fun genotypeExpected {p, n} =
    let
      val q = 1.0 - p
      val nr = Real.fromInt n
    in {aa = p*p*nr, ab = 2.0*p*q*nr, bb = q*q*nr} end

  fun hardyWeinbergChiSq {obs=(aa, ab, bb)} =
    let
      val n = aa + ab + bb
      val {p, q=_} = alleleFreq {aa=aa, ab=ab, bb=bb}
      val {aa=eAA, ab=eAB, bb=eBB} = genotypeExpected {p=p, n=n}
      fun chi2term obs e =
        if e < 1e~10 then 0.0
        else let val d = Real.fromInt obs - e in d*d/e end
    in {chiSq = chi2term aa eAA + chi2term ab eAB + chi2term bb eBB, df=1} end

  fun fst {hT, hS} =
    if Real.abs hT < 1e~10 then 0.0
    else (hT - hS) / hT

  (* Lehmer generator s' = 48271 * s mod (2^31 - 1), which has one cycle over
     all of 1 .. 2^31-2. Schrage's decomposition (lcgM = 48271 * 44488 + 3399)
     keeps every intermediate within a 32-bit int. *)
  val lcgM = 2147483647
  fun lcgNext s =
    let val t = 48271 * (s mod 44488) - 3399 * (s div 44488)
    in if t > 0 then t else t + lcgM end

  (* Bring any int into the generator's state space. *)
  fun lcgSeed seed =
    case seed mod lcgM of 0 => 1 | s => s

  fun wrightFisher {p, pop2N, seed} =
    let
      val () = if pop2N <= 0 then raise Domain else ()
      fun loop 0 s acc = (acc, s)
        | loop n s acc =
            let
              val s' = lcgNext s
              val u = Real.fromInt s' / Real.fromInt lcgM
              val hit = if u < p then 1 else 0
            in loop (n-1) s' (acc + hit) end
      val (successes, seed') = loop pop2N (lcgNext (lcgSeed seed)) 0
      val p' = Real.fromInt successes / Real.fromInt pop2N
    in {p'=p', seed'=seed'} end

  fun ld {pAB, pA, pB} =
    let
      val d = pAB - pA * pB
      val dMax =
        if d >= 0.0
        then Real.min (pA*(1.0-pB), (1.0-pA)*pB)
        else Real.min (pA*pB, (1.0-pA)*(1.0-pB))
      val dPrime =
        if Real.abs dMax < 1e~10 then 0.0
        else d / dMax
      val denom = pA * (1.0 - pA) * pB * (1.0 - pB)
      val r2 =
        if denom <= 0.0 then 0.0
        else d*d / denom
    in {d=d, dPrime=dPrime, r2=r2} end
end
