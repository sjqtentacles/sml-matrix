# sml-matrix

[![CI](https://github.com/sjqtentacles/sml-matrix/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-matrix/actions/workflows/ci.yml)

Dense real linear algebra for general `m x n` matrices in Standard ML. Where a
graphics library fixes matrices at 2/3/4 dimensions, `sml-matrix` works with
arbitrary shapes: construction, arithmetic, LU decomposition with partial
pivoting, determinant, linear solves, inverse, QR decomposition, Cholesky,
SVD, symmetric eigendecomposition, least squares, pseudoinverse, numerical
rank, matrix norms, and condition number. On top of that core: reusable LU
factors with matrix right-hand sides, triangular and Cholesky solves, `logDet`,
Householder QR for any shape and rank (thin, full, column-pivoted),
minimum-norm least squares, the full SVD with null space / range / projector,
eigenvalues of non-symmetric matrices (balancing, Hessenberg reduction, real
Schur form), a vector substructure, slicing and stacking, and an exact,
compiler-independent text form.

## Storage

A matrix is a dense `real array` in **row-major** order (entry `(i, j)` at flat
index `i * cols + j`) carried alongside its row and column counts. The type is
opaque; build values with `fromRows`, `make`, `zeros`, `identity`, `tabulate`,
`fromVector`, `fromCols`, `fromDiag`, or `fromString`. A matrix always has at
least one row and one column, and no result shares storage with an argument.

## Portability

Pure Standard ML using only the Basis library -- no FFI, no threads. Verified
on **MLton** and **Poly/ML**.

## Building and testing

```sh
make test        # build + run the suite under MLton (default)
make test-poly   # run the suite under Poly/ML
make all-tests   # run under both, and check the outputs are byte-identical
make example     # build + run the demo
make clean
```

The suite has 1259 checks: unit tests for every function (including shape and
error cases), classic matrices with closed-form answers (Hilbert, Pascal,
second-difference, Wilkinson, Frank, companion), and property tests on random
matrices of every shape from 1 x 1 to 6 x 6.

## Installing with smlpkg

```sh
smlpkg add github.com/sjqtentacles/sml-matrix
smlpkg sync
```

Then reference the library basis from your own `.mlb`:

```
lib/github.com/sjqtentacles/sml-matrix/sml-matrix.mlb
```

For Poly/ML, `use` the `matrix.sig` and `matrix.sml` sources in order.

## Usage

```sml
val a = Matrix.fromRows [[1.0, 2.0], [3.0, 4.0]]
val b = Matrix.fromRows [[5.0, 6.0], [7.0, 8.0]]

val c   = Matrix.mul (a, b)            (* matrix product            *)
val d   = Matrix.det a                 (* ~2.0                      *)
val x   = Matrix.solve a [5.0, 11.0]   (* solve A x = b             *)
val ai  = Matrix.inv a                 (* inverse                   *)
val {q, r} = Matrix.qr a               (* Q orthonormal, R upper    *)

(* SPD Cholesky, A = L * L^T *)
val spd = Matrix.fromRows [[4.0, 12.0, ~16.0], [12.0, 37.0, ~43.0], [~16.0, ~43.0, 98.0]]
val l   = Matrix.cholesky spd

(* Singular value decomposition: A = u * diag(s) * vt *)
val {u, s, vt} = Matrix.svd a

(* Symmetric eigenvalues (ascending) and orthonormal eigenvectors *)
val {values, vectors} = Matrix.eigSym (Matrix.fromRows [[2.0, 1.0], [1.0, 2.0]])

(* Least squares for an overdetermined system, and the pseudoinverse *)
val coeffs = Matrix.lstsq design b      (* min ||A x - b||_2 via QR *)
val ap     = Matrix.pinv a              (* Moore-Penrose pseudoinverse *)

(* Norms, condition number, rank, trace *)
val n2 = Matrix.norm2 a                 (* spectral norm *)
val k  = Matrix.cond a                  (* 2-norm condition number *)
val rk = Matrix.rank a                  (* numerical rank *)
val tr = Matrix.trace a                 (* sum of the diagonal *)
```

Dimension errors raise `Matrix.Dim`; singular/non-SPD systems raise
`Matrix.Singular`.

### Solving many systems, any rank

```sml
(* Factor once, solve for every column of an n x k right-hand side *)
val f  = Matrix.luFactor a
val xs = Matrix.luSolve f b            (* same columns as Matrix.solve *)
val {sign, logAbs} = Matrix.logDet a   (* det a = sign * exp logAbs    *)

(* With the Cholesky factor, or any triangular matrix *)
val y  = Matrix.choleskySolve l rhs    (* (L * L^T) y = rhs *)
val z  = Matrix.solveUpper (r, rhs)

(* QR that never raises: wide, rank-deficient, anything *)
val {q, r} = Matrix.qrThin a           (* q: m x min(m,n), r: min(m,n) x n *)
val {q, r, perm, rank} = Matrix.qrPivot a   (* a * P = q * r *)

(* Minimum-norm least squares for rank-deficient or underdetermined systems *)
val {x, rank, residual} = Matrix.lstsqMinNorm design ys

(* Subspaces from the SVD, as lists of orthonormal vectors *)
val kernel = Matrix.nullSpace a
val image  = Matrix.range a
val p      = Matrix.projector a        (* onto the column space *)
```

### Eigenvalues of a general matrix

```sml
val rot = Matrix.fromRows [[0.0, ~1.0], [1.0, 0.0]]
val ev  = Matrix.eigvals rot           (* #[(0.0, 1.0), (0.0, ~1.0)] as (re, im) *)
val {t, z} = Matrix.schur a            (* a = z * t * transpose z, t quasi-triangular *)
val {h, q} = Matrix.hessenberg a       (* a = q * h * transpose q *)
```

Eigenvalues come back as `(re, im)` pairs sorted by descending modulus, so a
companion matrix turns `eigvals` into a polynomial root finder.

### Vectors, blocks, text

```sml
val v  = Matrix.mulVec (a, Vector.fromList [1.0, 2.0])     (* a * v *)
val n  = Matrix.Vec.norm2 v                                 (* no overflow *)
val o  = Matrix.Vec.outer (v, v)
val m4 = Matrix.vstack [Matrix.hstack [a, b], Matrix.hstack [b, a]]
val bl = Matrix.submatrix (m4, {row = 1, col = 1, rows = 2, cols = 2})
val k  = Matrix.kron (a, b)
val a5 = Matrix.pow (a, 5)

val s  = Matrix.toString a             (* "1 2\n3 4" *)
val a' = Matrix.fromString s           (* SOME a, entry for entry *)
val pretty = Matrix.fmt (StringCvt.FIX (SOME 3)) (Matrix.inv a)
```

`toString` writes the fewest digits for which `fromString` returns exactly the
same reals (negative zero included), and both do their own decimal conversion in integer arithmetic, so
the text is byte-identical on MLton and Poly/ML (whose `Real.toString` and
`Real.fromString` differ). `fromString` is strict: ragged rows, blank lines,
trailing garbage and partial numbers such as `1.` or `1e` give `NONE`.

### Tolerances

`Matrix.eps` (1E~9) is the relative convergence tolerance of the Jacobi
routines (`svd`, `eigSym`) and sets the rank cut-off
`max (rows, cols) * eps * largest singular value` used by `rank`, `cond`,
`pinv`, `lstsqMinNorm`, `nullSpace`, `range` and `projector`.
`rankWith` and `pinvWith` take the relative cut-off as an argument. `qrPivot`
applies the same factor to the diagonal of `r` instead, so its rank can differ
from `rank` when a singular value lies near the cut-off. `solve`,
`inv`, `cholesky`, `qr` and `lstsq` judge singularity relative to the size of
the matrix, so rescaling a system does not change the verdict.

### Scale

The routines added on top of the core that go through the SVD (`svdValues`,
`svdFull`, `rankWith`, `pinvWith`, `nullSpace`, `range`, `projector`,
`lstsqMinNorm`) and the eigenvalue routines (`schur`, `eigvals`) accept entries
of any magnitude: outside 1E-90 .. 1E90 they first divide the matrix by a
power of two, which is exact. The original `svd`, `rank`, `cond`, `pinv`,
`norm2` and `eigSym` square the entries and need them between about 1E-150
and 1E150.

## Example

[`examples/demo.sml`](examples/demo.sml) starts with two small integer
matrices (product, transpose, determinant, trace), then shows the text form, a
reused LU factorisation, a least-squares line, symmetric and non-symmetric
eigenvalues, and a null space. Values that are exact print in full; computed
ones are printed to a fixed number of decimals, so the output is identical on
every run and on both compilers. Run it with:

```
$ make example
A (2x2):
  [ 1 2 ]
  [ 3 4 ]
B (2x2):
  [ 5 6 ]
  [ 7 8 ]
A * B (2x2):
  [ 19 22 ]
  [ 43 50 ]
transpose A (2x2):
  [ 1 3 ]
  [ 2 4 ]
det A   = ~2
trace A = 5
kron (A, B) as text:
5 6 10 12
7 8 14 16
15 18 20 24
21 24 28 32
A to the 5th power:
1069 1558
2337 3406
inverse of A:
-2.00 1.00
1.50 -0.50
solutions of A X = B:
-3.00 -4.00
4.00 5.00
least-squares line (rank 2):
0.900 0.400
eigenvalues of [[2 1] [1 2]]:
1.000 3.000
eigenvalues of a quarter turn (re im):
0.000 1.000
0.000 -1.000
rank of the counting matrix = 2
null vector:
1.000 -2.000 1.000
text round trip is exact: true
```

## API summary

| Function | Description |
| --- | --- |
| `fromRows : real list list -> t` | Build from rows (equal lengths). |
| `make : int * int -> real -> t` | `r x c` filled with a constant. |
| `zeros : int * int -> t` | `r x c` of zeros. |
| `identity : int -> t` | `n x n` identity. |
| `rows`/`cols : t -> int` | Dimensions. |
| `sub : t * int * int -> real` | Element `(i, j)` (zero-indexed). |
| `update : t * int * int * real -> unit` | Set element in place. |
| `toRows : t -> real list list` | Rows as lists. |
| `add`/`sub' : t * t -> t` | Elementwise sum / difference. |
| `scale : real -> t -> t` | Scalar multiply. |
| `mul : t * t -> t` | Matrix product (dimension-checked). |
| `transpose : t -> t` | Transpose. |
| `lu : t -> {l, u, p, sign}` | LU with partial pivoting (`P*A = L*U`). |
| `det : t -> real` | Determinant via LU. |
| `solve : t -> real list -> real list` | Solve `A x = b`. |
| `inv : t -> t` | Inverse. |
| `qr : t -> {q, r}` | QR (Gram-Schmidt), `Q*R = A`. |
| `cholesky : t -> t` | Lower factor `L` of SPD `A = L*L^T`. |
| `svd : t -> {u, s, vt}` | Singular values/vectors, `A = u*diag(s)*vt`. |
| `eigSym : t -> {values, vectors}` | Symmetric eigenpairs (ascending values). |
| `lstsq : t -> real list -> real list` | Least-squares solution via QR. |
| `pinv : t -> t` | Moore-Penrose pseudoinverse via SVD. |
| `rank : t -> int` | Numerical rank from the SVD. |
| `trace : t -> real` | Sum of the diagonal. |
| `norm1`/`normInf`/`normFro`/`norm2 : t -> real` | 1-, inf-, Frobenius, spectral norms. |
| `cond : t -> real` | 2-norm condition number. |

Building, slicing, element-wise:

| Function | Description |
| --- | --- |
| `tabulate : int * int * (int * int -> real) -> t` | Entry `(i, j)` is `f (i, j)`. |
| `fromVector : int * int * real vector -> t` / `toVector : t -> real vector` | Row-major entries. |
| `fromCols : real vector list -> t` | Columns to matrix. |
| `fromDiag : real vector -> t` / `diag : t -> real vector` | Diagonal matrix / main diagonal. |
| `copy : t -> t` | Fresh copy. |
| `row`/`col : t * int -> real vector` | One row / column. |
| `submatrix : t * {row, col, rows, cols} -> t` | A block. |
| `hstack`/`vstack : t list -> t` | Side by side / one above the other. |
| `map : (real -> real) -> t -> t` | Apply to every entry. |
| `mapi : (int * int * real -> real) -> t -> t` | Same, with the indices. |
| `foldl : (real * 'a -> 'a) -> 'a -> t -> 'a` / `app : (real -> unit) -> t -> unit` | Row-major fold / iteration. |
| `neg : t -> t` / `hadamard : t * t -> t` | Negation / entry-wise product. |
| `equalWithin : real -> t * t -> bool` | Same shape, entries within a tolerance. |
| `isSymmetric : real -> t -> bool` / `isSquare : t -> bool` | Shape predicates. |
| `kron : t * t -> t` | Kronecker product. |
| `pow : t * int -> t` | Integer power (negative through `inv`). |

Vectors:

| Function | Description |
| --- | --- |
| `mulVec : t * real vector -> real vector` | `A * x`. |
| `vecMul : real vector * t -> real vector` | `x^T * A`. |
| `solveVec : t -> real vector -> real vector` | `solve` on vectors. |
| `Vec.dot`, `Vec.norm2`, `Vec.normInf` | Inner product, overflow-safe length, largest entry. |
| `Vec.scale : real -> real vector -> real vector` | Scalar multiple. |
| `Vec.axpy : real * real vector * real vector -> real vector` | `s * x + y`. |
| `Vec.outer : real vector * real vector -> t` | Outer product. |

Solving:

| Function | Description |
| --- | --- |
| `luFactor : t -> luFact` | Factor once (`P*A = L*U`), reuse. |
| `luSolve : luFact -> t -> t` | Solve for an `n x k` right-hand side. |
| `luDet : luFact -> real` / `luInv : luFact -> t` | Determinant / inverse from the factors. |
| `solveMany : t * t -> t` | `luSolve (luFactor a) b`. |
| `logDet : t -> {sign, logAbs}` | Determinant without overflow or underflow. |
| `solveLower`/`solveUpper : t * t -> t` | Triangular solves. |
| `solveLowerUnit`/`solveUpperUnit : t * t -> t` | Same, diagonal taken as 1. |
| `choleskySolve : t -> t -> t` | Solve with the Cholesky factor. |
| `lstsqMinNorm : t -> real list -> {x, rank, residual}` | Minimum-norm least squares, any shape and rank. |

Factorisations and subspaces:

| Function | Description |
| --- | --- |
| `qrThin`/`qrFull : t -> {q, r}` | Householder QR, any shape and rank; diagonal of `r` >= 0. |
| `qrApplyT : t -> t -> t` | `transpose q * b` without forming `q`. |
| `qrPivot : t -> {q, r, perm, rank}` | Column-pivoted QR, `A*P = Q*R`. |
| `orthonormalize : t -> t` | The `q` of `qrThin`. |
| `svdValues : t -> real vector` | Singular values only. |
| `svdFull : t -> {u, s, vt}` | Square `u` (`m x m`) and `vt` (`n x n`). |
| `rankWith`/`pinvWith : real -> t -> ...` | `rank` / `pinv` with an explicit relative cut-off. |
| `nullSpace`/`range : t -> real vector list` | Orthonormal bases (possibly empty). |
| `projector : t -> t` | Orthogonal projector onto the column space. |

General eigenvalues:

| Function | Description |
| --- | --- |
| `balance : t -> {b, scale}` | Diagonal similarity by powers of two. |
| `hessenberg : t -> {h, q}` | `A = Q*H*Q^T`, `H` upper Hessenberg. |
| `schur : t -> {t, z}` | Real Schur form, `A = Z*T*Z^T`. |
| `eigvals : t -> (real * real) vector` | All eigenvalues as `(re, im)`. |
| `exception NoConvergence` | QR iteration gave up after `30 * n` steps. |

Text:

| Function | Description |
| --- | --- |
| `toString : t -> string` | Exact, shortest-round-trip text, one row per line. |
| `fmt : StringCvt.realfmt -> t -> string` | `Real.fmt` per entry, `-` sign, no negative zero. |
| `fromString : string -> t option` | Strict parse of the same form, correctly rounded. |
| `scan : (char, 'a) StringCvt.reader -> (t, 'a) StringCvt.reader` | Read rows up to a blank line or the end. |

## License

MIT. See [LICENSE](LICENSE).
