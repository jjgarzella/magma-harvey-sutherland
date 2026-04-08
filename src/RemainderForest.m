/*
 * RemainderForest.m
 *
 * Stub for the accumulating remainder forest algorithm.
 * Interface mirrors pyrforest (github.com/edgarcosta/pyrforest) and
 * RForest.jl (github.com/jjgarzella/RForest.jl).
 *
 * See: Harvey-Sutherland, arXiv:1410.5222, §3 (RemainderForest algorithm).
 */

/*
 * RemainderForest(M, m, k) -> Assoc
 *
 * INPUT:
 *   M      - r x r matrix whose entries are univariate polynomials over Z,
 *             with polynomial variable representing the index.
 *             M evaluated at integer j gives the j-th matrix in the product.
 *   m      - SeqEnum[RngIntElt]: sequence of n positive integer moduli
 *   k      - SeqEnum[RngIntElt]: strictly increasing sequence of n integers,
 *             each >= kbase, giving the cutoff indices
 *   V      - (optional) 1 x r integer row vector; default is e_r = [0,...,0,1]
 *   kbase  - (optional) integer offset; the product starts at index kbase
 *
 * OUTPUT:
 *   Associative array (indexed 1..n) where entry i is the 1 x r matrix
 *
 *     V * M(kbase) * M(kbase+1) * ... * M(k[i]-1)  mod m[i]
 *
 * COMPLEXITY: O(r^2 * M(B + b*H) * log(b))  where b = #k, B = bit-size of
 * product of moduli, H = bit-size of max modulus / matrix entry.
 */
intrinsic RemainderForest(M::Mtrx, m::SeqEnum, k::SeqEnum :
        V := 0, kbase := 0) -> Assoc
    {Compute V * M(kbase) * ... * M(k[i]-1) mod m[i] for each i, using an
    accumulating remainder forest. STUB: not yet implemented.}
    error "RemainderForest: not yet implemented";
end intrinsic;
