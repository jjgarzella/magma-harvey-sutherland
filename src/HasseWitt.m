/*
 * HasseWitt.m
 *
 * Implements algorithms from Harvey & Sutherland (arXiv:1410.5222):
 * "Computing Hasse-Witt matrices of hyperelliptic curves in average
 * polynomial time, II"
 *
 * For a hyperelliptic curve y^2 = f(x) over Q, computes the Hasse-Witt
 * matrix W_p for primes p of good reduction.
 *
 * The Hasse-Witt matrix satisfies: L_p(T) ≡ det(I - T*W_p) (mod p)
 * where L_p is the numerator of the zeta function of the curve.
 */

// -----------------------------------------------------------------------
// Internal helpers
// -----------------------------------------------------------------------

// Extract h coefficients, c, r, e from a polynomial f.
// f must be nonzero. Returns:
//   h   : sequence [h_0,...,h_r] (paper notation), 1-indexed in MAGMA
//   c   : least integer with f_c != 0 (so c in {0,1} for valid curves)
//   r   : d - c where d = Degree(f)
//   e   : 2 - c
function HFromF(f)
    d := Degree(f);
    c := 0;
    while c le d and IsZero(Coefficient(f, c)) do
        c +:= 1;
    end while;
    r := d - c;
    e := 2 - c;
    // h[i] corresponds to h_{i-1} in paper notation: h_{j} = Coefficient(f, c+j)
    h := [Coefficient(f, c + (i-1)) : i in [1..r+1]];
    return h, c, r, e;
end function;

// Compute the r x r matrix M_k from equation (7) of the paper,
// over ring R. h is a sequence [h_0,...,h_r] (1-indexed).
// M_k[i, i-1] = 2*k*h_0  for i = 2..r
// M_k[i, r]   = (r-i+1-2k)*h_{r-i+1}  for i = 1..r
function MatrixMk(h, k, R)
    r := #h - 1;
    M := ZeroMatrix(R, r, r);
    two_k_h0 := (R ! 2) * (R ! k) * (R ! h[1]);
    for i := 2 to r do
        M[i, i-1] := two_k_h0;
    end for;
    for i := 1 to r do
        // h_{r-i+1} = h[r-i+2] in 1-indexed MAGMA
        coeff := R ! h[r - i + 2];
        M[i, r] := (R ! (r - i + 1 - 2*k)) * coeff;
    end for;
    return M;
end function;

// Compute M_k as a matrix of polynomials over Pt = Z[t], where t represents k.
// Used to build the polynomial matrix for RemainderForest.
function MatrixMkPoly(h_Z, Pt)
    r := #h_Z - 1;
    t := Pt.1;
    M := ZeroMatrix(Pt, r, r);
    two_t_h0 := Pt ! (2 * h_Z[1]) * t;
    for i := 2 to r do
        M[i, i-1] := two_t_h0;
    end for;
    for i := 1 to r do
        coeff := Pt ! h_Z[r - i + 2];
        M[i, r] := (Pt ! (r - i + 1)) * coeff - (Pt ! 2) * coeff * t;
    end for;
    return M;
end function;

// Compute M'_k (equation before eq (8)) as a polynomial matrix.
// e=1: M'_k = M_k (linear entries)
// e=2: M'_k = M_{2k-1} * M_{2k} (quadratic entries)
function MatrixMPrimePoly(h_Z, e, Pt)
    t := Pt.1;
    Mk := MatrixMkPoly(h_Z, Pt);
    if e eq 1 then
        return Mk;
    else
        // Substitute t -> 2t-1 for M_{2k-1}
        r := #h_Z - 1;
        M2km1 := ZeroMatrix(Pt, r, r);
        for i := 1 to r do
            for j := 1 to r do
                M2km1[i, j] := Evaluate(Mk[i, j], 2*t - 1);
            end for;
        end for;
        // Substitute t -> 2t for M_{2k}
        M2k := ZeroMatrix(Pt, r, r);
        for i := 1 to r do
            for j := 1 to r do
                M2k[i, j] := Evaluate(Mk[i, j], 2*t);
            end for;
        end for;
        return M2km1 * M2k;
    end if;
end function;

// Legendre symbol (a/p) as an element of GF(p).
function LegendreGFp(a, p, Fp)
    return Fp ! LegendreSymbol(Integers() ! a, p);
end function;

// Check if prime p has good reduction for f (over Z): disc(f) not divisible by p.
function HasGoodReduction(f, p)
    disc := Discriminant(f);
    return not IsZero(disc) and not IsDivisibleBy(disc, p);
end function;

// Reconstruct W_p from its first rows at g translated curves.
// first_rows : sequence of g vectors, each a sequence of g elements of GF(p)
//              first_rows[i] = W_p^1(a_i) = first row of W_p for curve y^2=f(x+a_i)
// a_vals     : sequence of g elements of GF(p), the translation values
// Returns    : g x g matrix over GF(p)
function LemmaWpFromFirstRows(first_rows, a_vals, g, Fp)
    // Vandermonde matrix V where V[i,k] = a_i^{k-1}
    V := ZeroMatrix(Fp, g, g);
    for i := 1 to g do
        ai := Fp ! a_vals[i];
        pw := Fp ! 1;
        for k := 1 to g do
            V[i, k] := pw;
            pw *:= ai;
        end for;
    end for;
    Vinv := V^(-1);

    Wp := ZeroMatrix(Fp, g, g);

    // For each column j = 1..g, solve for [w_{1j},...,w_{gj}]
    for j := 1 to g do
        // Build RHS as a mutable sequence, then subtract w_j(a_i)
        // w_j(a) = sum_{k=1}^g sum_{l=1}^{j-1} C(j-1,l-1)*(-a)^{j-l} * beta_l(a)
        // beta_l(a) = sum_{k=1}^g a^{k-1} * Wp[k,l]
        RHS := [Fp ! first_rows[i][j] : i in [1..g]];

        for i := 1 to g do
            ai := Fp ! a_vals[i];
            wj_ai := Fp ! 0;
            for l := 1 to j-1 do
                // beta_l(a_i) = sum_{k=1}^g a_i^{k-1} * Wp[k,l]
                beta_l := Fp ! 0;
                ai_pow := Fp ! 1;
                for k := 1 to g do
                    beta_l +:= ai_pow * Wp[k, l];
                    ai_pow *:= ai;
                end for;
                // Contribution: C(j-1,l-1) * (-a_i)^{j-l} * beta_l
                binom := Fp ! Binomial(j-1, l-1);
                neg_ai_pow := (Fp ! (-1))^(j - l) * ai^(j - l);
                wj_ai +:= binom * neg_ai_pow * beta_l;
            end for;
            RHS[i] -:= wj_ai;
        end for;

        // col_j = Vinv * RHS (as column vector)
        col_j := Vinv * Matrix(Fp, g, 1, RHS);
        for k := 1 to g do
            Wp[k, j] := col_j[k, 1];
        end for;
    end for;

    return Wp;
end function;

// -----------------------------------------------------------------------
// Algorithm: ComputeHasseWittFirstRow (§4.2 of paper)
// -----------------------------------------------------------------------
// Compute the first row of the Hasse-Witt matrix W_p for a single prime p.
// fbar : polynomial over GF(p) defining y^2 = fbar(x)
// p    : the prime
// g    : genus of the curve
// Returns a sequence of g elements of GF(p): [w_{11},...,w_{1g}]
intrinsic ComputeHasseWittFirstRow(fbar::RngUPolElt, p::RngIntElt, g::RngIntElt)
        -> SeqEnum
    {Compute the first row of the Hasse-Witt matrix for y^2 = fbar(x) over GF(p),
    using the naive single-prime algorithm (O(g*p*M(log p))). Returns a sequence
    of g elements of GF(p).}

    Fp := GF(p);
    n := (p - 1) div 2;

    // Derive h_bar, r_bar, c_bar, e_bar from fbar
    h, c, r, e := HFromF(fbar);

    // Initialize u = [0,...,0,1] ∈ GF(p)^r, delta = 1
    u := [Fp ! 0 : _ in [1..r]];
    u[r] := Fp ! 1;
    delta := Fp ! 1;

    // Iterate: u := u * M_k,  delta := delta * k,  for k = 1..e*n
    for k := 1 to e * n do
        Mk := MatrixMk(h, k, Fp);
        u_vec := Vector(Fp, u) * Mk;
        u := Eltseq(u_vec);
        delta *:= Fp ! k;
    end for;

    // Scalar = (2/p)^e / ((h_0/p)^{e-1} * delta)
    leg2 := LegendreGFp(2, p, Fp);
    legh0 := LegendreGFp(h[1], p, Fp);
    scalar := leg2^e / (legh0^(e-1) * delta);

    // W_p^1 = last g entries of scalar*u, in reverse order
    // u[r-g+1..r] reversed → [u[r], u[r-1], ..., u[r-g+1]]
    result := [scalar * u[r - j + 1] : j in [1..g]];
    return result;
end intrinsic;

// -----------------------------------------------------------------------
// Algorithm: ComputeHasseWittMatrix (§6 of paper)
// -----------------------------------------------------------------------
// Compute the full Hasse-Witt matrix W_p for a single prime p >= g.
// f : polynomial over Z
// p : prime with good reduction, p >= g
// g : genus
intrinsic ComputeHasseWittMatrix(f::RngUPolElt, p::RngIntElt, g::RngIntElt)
        -> AlgMatElt
    {Compute the Hasse-Witt matrix W_p for the hyperelliptic curve y^2 = f(x)
    at a single prime p >= g, using g translated curves. O(g^2*p*M(log p)).}

    Fp := GF(p);
    Pfp<xfp> := PolynomialRing(Fp);
    fbar := Pfp ! f;

    // Translations a_1,...,a_g = 0,1,...,g-1
    a_vals := [i - 1 : i in [1..g]];

    // Compute first row of W_p(a_i) for each translation a_i
    first_rows := [];
    for i := 1 to g do
        ai := a_vals[i];
        // Translate: f(x + a_i) mod p
        translated := Evaluate(fbar, xfp + (Fp ! ai));
        row := ComputeHasseWittFirstRow(translated, p, g);
        Append(~first_rows, row);
    end for;

    // Reconstruct W_p from the g first rows
    return LemmaWpFromFirstRows(first_rows, a_vals, g, Fp);
end intrinsic;

// -----------------------------------------------------------------------
// Algorithm: ComputeHasseWittFirstRows (§4.1 of paper)
// -----------------------------------------------------------------------
// Compute the first rows W_p^1(a) simultaneously for all admissible primes
// p <= N, for a fixed translation a. Uses RemainderForest.
// f     : polynomial over Z
// a_val : the translation integer
// N     : prime bound
// g     : genus
// Returns: Assoc  p -> SeqEnum of g GF(p)-elements
intrinsic ComputeHasseWittFirstRows(f::RngUPolElt, a_val::RngIntElt,
        N::RngIntElt, g::RngIntElt) -> Assoc
    {Compute the first row of W_p for the curve y^2 = f(x + a_val), for all
    admissible primes p <= N, using a remainder forest. O(g^2*M(N log N)*log N).}

    // Translate f by a_val over Z
    Z := Integers();
    Pz<xz> := PolynomialRing(Z);
    fz := Pz ! f;
    fa := Evaluate(fz, xz + (Z ! a_val));
    h_Z, c, r, e := HFromF(fa);

    // Build polynomial matrix M'_k over Z[t]
    Pt<t> := PolynomialRing(Z);
    Mprime := MatrixMPrimePoly(h_Z, e, Pt);

    // Enumerate primes and build moduli/cutoff sequences
    // An admissible prime p=2n+1 satisfies: p prime, good reduction, p nmid h_0
    h0 := h_Z[1];
    disc := Discriminant(fa);

    primes_list := [];  // list of admissible primes
    n_vals := [];       // corresponding n = (p-1)/2
    moduli := [];       // m[i] = p for admissible, need monotone k

    p := 3;
    while p le N do
        if IsPrime(p) then  // p is odd since we start at 3 and step by 2
            n := (p - 1) div 2;
            good := not IsZero(disc) and not IsDivisibleBy(disc, p);
            admissible := good and not IsDivisibleBy(Z ! h0, p);
            if admissible then
                Append(~primes_list, p);
                Append(~n_vals, n);
                Append(~moduli, p);
            end if;
        end if;
        p +:= 2;
    end while;

    // Cutoff sequence: for prime p=2n+1, we want V_0 * M'_1 * ... * M'_n
    // RemainderForest with kbase=1 computes V*M(1)*...*M(k[i]-1), so k[i] = n+1
    cutoffs := [n + 1 : n in n_vals];

    // Initial vector V_0 = [0,...,0,1]
    V0 := Matrix(Z, 1, r, [i eq r select 1 else 0 : i in [1..r]]);

    // Call RemainderForest for the matrix product
    u_forest := RemainderForest(Mprime, moduli, cutoffs : V := V0, kbase := 1);

    // For e=1: compute delta = (e*n)! mod p using RemainderForest on scalar [t]
    // For e=2: delta = -1 mod p (Wilson's theorem)
    delta_forest := AssociativeArray();
    if e eq 1 then
        M_delta := Matrix(Pt, 1, 1, [t]);
        V_delta := Matrix(Z, 1, 1, [1]);
        cutoffs_delta := [e * n + 1 : n in n_vals];
        delta_raw := RemainderForest(M_delta, moduli, cutoffs_delta :
                                     V := V_delta, kbase := 1);
        for i := 1 to #primes_list do
            p := primes_list[i];
            delta_forest[p] := delta_raw[i][1, 1];
        end for;
    else
        for p in primes_list do
            delta_forest[p] := -1;
        end for;
    end if;

    // Extract first rows
    result := AssociativeArray();
    for i := 1 to #primes_list do
        p := primes_list[i];
        Fp := GF(p);
        // u_forest is indexed 1..#primes_list (MAGMA 1-based convention)
        u := u_forest[i];  // 1 x r matrix over Z

        // Scalar = (2/p)^e / ((h0/p)^{e-1} * delta)
        leg2 := LegendreGFp(2, p, Fp);
        legh0 := LegendreGFp(h0, p, Fp);
        delta := Fp ! delta_forest[p];
        scalar := leg2^e / (legh0^(e-1) * delta);

        // W_p^1 = last g entries of scalar*u, in reverse order
        u_seq := [Fp ! u[1, j] : j in [1..r]];
        result[p] := [scalar * u_seq[r - j + 1] : j in [1..g]];
    end for;

    return result;
end intrinsic;

// -----------------------------------------------------------------------
// Algorithm: ComputeHasseWittMatrices (§6 of paper)
// -----------------------------------------------------------------------
// Compute W_p for all primes p <= N of good reduction.
// f : polynomial over Z
// N : prime bound
// Returns: Assoc  p -> g x g matrix over GF(p)
intrinsic ComputeHasseWittMatrices(f::RngUPolElt, N::RngIntElt) -> Assoc
    {Compute the Hasse-Witt matrix W_p for all primes p <= N of good reduction
    for the hyperelliptic curve y^2 = f(x). Returns an associative array
    mapping each such prime p to a g x g matrix over GF(p).}

    Z := Integers();
    Pz<xz> := PolynomialRing(Z);
    fz := Pz ! f;

    d := Degree(fz);
    g := (d - 1) div 2;

    result := AssociativeArray();

    // Step 1: Small odd primes p < g (direct computation from definition)
    // W_p[i,j] = coefficient of x^{p*i-j} in f(x)^{(p-1)/2} mod p
    for p in PrimesUpTo(g - 1) do
        if p eq 2 then continue; end if;  // paper specifies odd primes
        if not HasGoodReduction(fz, p) then continue; end if;
        Fp := GF(p);
        Pfp<xfp> := PolynomialRing(Fp);
        fbar := Pfp ! fz;
        n := (p - 1) div 2;
        fpow := fbar ^ n;
        Wp := ZeroMatrix(Fp, g, g);
        for i := 1 to g do
            for j := 1 to g do
                idx := p * i - j;
                if idx ge 0 then
                    Wp[i, j] := Coefficient(fpow, idx);
                end if;
            end for;
        end for;
        result[p] := Wp;
    end for;

    if g le 1 and N lt 2 then
        return result;
    end if;

    // Step 2: Choose a_1,...,a_g = 0,...,g-1
    a_vals := [i - 1 : i in [1..g]];

    // Step 3: Determine bad prime set S = primes in [g,N] of good reduction
    // dividing f(a_i) for some a_i (since a_i in [0,g-1] and p >= g, no prime
    // p >= g can divide a_i - a_j, so only f(a_i) matters)
    S := {};
    for a in a_vals do
        fa_val := Evaluate(fz, Z ! a);
        if not IsZero(fa_val) then
            for fac in Factorization(fa_val) do
                pp := fac[1];
                if pp ge g and pp le N and IsPrime(pp)
                   and HasGoodReduction(fz, pp) then
                    Include(~S, pp);
                end if;
            end for;
        end if;
    end for;

    // Step 4: For p in S, use single-prime algorithm
    for p in S do
        if p ge 2 then
            result[p] := ComputeHasseWittMatrix(fz, p, g);
        end if;
    end for;

    // Step 5: For remaining primes in [max(g,2), N], use ComputeHasseWittFirstRows
    // Compute first rows W_p^1(a_i) for each translation, then reconstruct W_p

    // Collect first rows for each translation
    // first_rows_by_prime[p] will accumulate first_rows[i] = W_p^1(a_i)
    first_rows_by_prime := AssociativeArray();

    for i := 1 to g do
        a := a_vals[i];
        rows_for_a := ComputeHasseWittFirstRows(fz, a, N, g);
        for p in Keys(rows_for_a) do
            if p in S then continue; end if;
            if not IsDefined(first_rows_by_prime, p) then
                first_rows_by_prime[p] := [];
            end if;
            Append(~first_rows_by_prime[p], rows_for_a[p]);
        end for;
    end for;

    // Reconstruct W_p for each prime with all g first rows available
    for p in Keys(first_rows_by_prime) do
        frs := first_rows_by_prime[p];
        if #frs eq g then
            Fp := GF(p);
            result[p] := LemmaWpFromFirstRows(frs, a_vals, g, Fp);
        end if;
    end for;

    return result;
end intrinsic;
