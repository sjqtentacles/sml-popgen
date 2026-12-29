structure Tests =
struct
  open Harness
  fun close name (e, a, eps) = check name (Real.abs (e - a) <= eps)

  fun run () =
  let
    val () = section "allele frequency"
    val {p, q} = Popgen.alleleFreq {aa=25, ab=50, bb=25}
    val () = close "p=0.5" (0.5, p, 1e~12)
    val () = close "q=0.5" (0.5, q, 1e~12)
    val () = close "p+q=1" (1.0, p+q, 1e~12)

    val () = section "Hardy-Weinberg"
    val e = Popgen.genotypeExpected {p=0.5, n=100}
    val () = close "expected AA" (25.0, #aa e, 1e~12)
    val () = close "expected AB" (50.0, #ab e, 1e~12)
    val () = close "expected BB" (25.0, #bb e, 1e~12)
    val {chiSq, df} = Popgen.hardyWeinbergChiSq {obs=(25,50,25)}
    val () = close "chi-sq=0 for HW" (0.0, chiSq, 1e~9)
    val () = checkInt "df=1" (1, df)
    val p2 = 0.5*0.5 + 2.0*0.5*0.5 + 0.5*0.5
    val () = close "HW identity" (1.0, p2, 1e~12)

    val () = section "Fst"
    val () = close "Fst hT=hS" (0.0, Popgen.fst {hT=0.4, hS=0.4}, 1e~12)
    val () = close "Fst" (0.25, Popgen.fst {hT=0.4, hS=0.3}, 1e~9)

    val () = section "Wright-Fisher"
    val {p'=p1, seed'=s1} = Popgen.wrightFisher {p=0.5, pop2N=100, seed=42}
    val {p'=p2, seed'=_} = Popgen.wrightFisher {p=0.5, pop2N=100, seed=42}
    val () = close "WF reproducible" (p1, p2, 1e~12)
    val () = check "WF p' in [0,1]" (p1 >= 0.0 andalso p1 <= 1.0)
    val _ = s1

    (* With seed 1 and pop2N = n the generator takes n+1 steps from state 1.
       The 10000th value of minstd_rand (48271, 2^31-1) from seed 1 is given in
       the C++ standard, [rand.predef]. *)
    fun wf (p, n, seed) = Popgen.wrightFisher {p=p, pop2N=n, seed=seed}
    val () = checkInt "WF generator: 10000th state" (399268537, #seed' (wf (0.5, 9999, 1)))
    fun near name (r : {p':real, seed':int}, lo, hi) =
      check name (#p' r >= lo andalso #p' r <= hi)
    (* seed 27137 was a fixed point of the old generator: p'=0 and p'=1 *)
    val () = near "WF seed 27137, p=0.5" (wf (0.5, 100, 27137), 0.25, 0.75)
    val () = near "WF seed 27137, p=0.9" (wf (0.9, 100, 27137), 0.75, 0.99)
    (* any int is a seed, on both compilers *)
    fun seedAfter s = #seed' (wf (0.5, 1, s)) handle Overflow => ~1
    val () = checkInt "WF seed 1000000" (964528296, seedAfter 1000000)
    fun ranged s = let val s' = seedAfter s in s' > 0 andalso s' < 2147483647 end
    val () = check "WF extreme seeds"
      (List.all ranged [0, ~1, 2147483646, 2147483647, ~2147483647])
    (* 2N beyond the old generator's period of 16374 *)
    val big = List.map (fn s => wf (0.5, 32748, s)) [1, 30000, 42, 12345]
    fun distinct [] = true
      | distinct (x :: xs) = List.all (fn y => y <> x) xs andalso distinct xs
    val () = check "WF large 2N: seeds advance to different states"
      (distinct ([1, 30000, 42, 12345] @ List.map #seed' big))
    val counts = List.tabulate (400, fn i => 20000.0 * #p' (wf (0.5, 20000, 1 + 97 * i)))
    val mean = List.foldl op+ 0.0 counts / 400.0
    val var = List.foldl (fn (x, a) => a + (x - mean) * (x - mean)) 0.0 counts / 399.0
    val () = close "WF count mean over 400 seeds" (10000.0, mean, 20.0)
    val () = close "WF count variance over 400 seeds" (5000.0, var, 1500.0)
    fun domain name f = check name ((ignore (f ()); false) handle Domain => true | _ => false)
    val () = domain "WF pop2N=0 raises Domain" (fn () => wf (0.5, 0, 1))
    val () = domain "WF pop2N<0 raises Domain" (fn () => wf (0.5, ~1, 1))

    val () = section "empty sample"
    val () = domain "alleleFreq raises Domain" (fn () => Popgen.alleleFreq {aa=0, ab=0, bb=0})
    val () = domain "hardyWeinbergChiSq raises Domain"
      (fn () => Popgen.hardyWeinbergChiSq {obs=(0,0,0)})
    val () = close "one individual is enough" (1.0, #p (Popgen.alleleFreq {aa=1, ab=0, bb=0}), 1e~12)

    val () = section "Linkage disequilibrium"
    val {d=d0, dPrime=dp0, r2=r20} = Popgen.ld {pAB=0.25, pA=0.5, pB=0.5}
    val () = close "D=0 at equilibrium" (0.0, d0, 1e~12)
    val () = close "D'=0 at equilibrium" (0.0, dp0, 1e~12)
    val () = close "r2=0 at equilibrium" (0.0, r20, 1e~12)
    val {d=d1, dPrime=dp1, r2=r21} = Popgen.ld {pAB=0.5, pA=0.5, pB=0.5}
    val () = close "D max" (0.25, d1, 1e~12)
    val () = close "D' max LD" (1.0, dp1, 1e~9)
    val () = close "r2 max LD" (1.0, r21, 1e~9)
    val rare = Popgen.ld {pAB=1e~5, pA=1e~5, pB=1e~5}
    val () = close "D' rare alleles" (1.0, #dPrime rare, 1e~9)
    val () = close "r2 rare alleles" (1.0, #r2 rare, 1e~9)
    val () = close "r2=0 at a monomorphic site" (0.0, #r2 (Popgen.ld {pAB=0.5, pA=1.0, pB=0.5}), 1e~12)

  in Harness.run () end
end
