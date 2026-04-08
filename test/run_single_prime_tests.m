/*
 * run_single_prime_tests.m
 *
 * Tests ComputeHasseWittMatrix (single-prime) against random hyperelliptic
 * curves from test/hyperell_suite/cases_v2/random_p17_to_50.json.
 *
 * For each case, calls ComputeHasseWittMatrix(f, p, g) and checks that
 *   det(I - T * W_p) ≡ L_p(T)  (mod p)
 *
 * Usage:
 *   python3 test/gen_single_prime_cases.py   # regenerate test data if needed
 *   magma test/run_single_prime_tests.m
 */

// Load implementation (RemainderForest not needed for single-prime version)
load "src/HasseWitt.m";

// Load generated test cases (produced by test/gen_single_prime_cases.py)
load "test/single_prime_cases.m";

// -----------------------------------------------------------------------
// Test helpers (same as run_tests.m)
// -----------------------------------------------------------------------

// Build det(I - T*Wp) over GF(p)[T]
function CharPolyHasseWitt(Wp, g, p)
    Fp := GF(p);
    PT<TT> := PolynomialRing(Fp);
    M := ZeroMatrix(PT, g, g);
    for i := 1 to g do
        for j := 1 to g do
            entry := -(PT ! (Fp ! Wp[i,j])) * TT;
            if i eq j then
                entry +:= PT ! 1;
            end if;
            M[i,j] := entry;
        end for;
    end for;
    return Determinant(M);
end function;

// Build expected L-poly from coefficient list, reduced mod p
function LPolyMod(lpoly_coeffs, p)
    Fp := GF(p);
    PT<TT> := PolynomialRing(Fp);
    return &+[PT ! (Fp ! lpoly_coeffs[i]) * TT^(i-1) : i in [1..#lpoly_coeffs]];
end function;

// -----------------------------------------------------------------------
// Run tests
// -----------------------------------------------------------------------

n_pass := 0;
n_fail := 0;

for tc in single_prime_cases do
    case_id    := tc[1];
    g          := tc[2];
    f_coeffs   := tc[3];
    p          := tc[4];
    lpoly_coeffs := tc[5];

    // Build f over Z
    Pz<xz> := PolynomialRing(Integers());
    f := &+[Pz ! f_coeffs[i] * xz^(i-1) : i in [1..#f_coeffs]];

    try
        Wp := ComputeHasseWittMatrix(f, p, g);
    catch e
        printf "FAIL %o p=%o: ComputeHasseWittMatrix raised error: %o\n", case_id, p, e;
        n_fail +:= 1;
        continue;
    end try;

    actual   := CharPolyHasseWitt(Wp, g, p);
    expected := LPolyMod(lpoly_coeffs, p);

    if actual eq expected then
        n_pass +:= 1;
    else
        printf "FAIL %o p=%o:\n  got      %o\n  expected %o\n",
               case_id, p, actual, expected;
        n_fail +:= 1;
    end if;
end for;

printf "\n%o passed, %o failed\n", n_pass, n_fail;
if n_fail gt 0 then
    quit 1;
end if;
quit 0;
