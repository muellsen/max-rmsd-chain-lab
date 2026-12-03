# Fourier geometry and symmetry of polygonal chains

Educational research notes, 2026-12-03. These supplement, rather than replace, the manuscript. The central idea is orthogonality in vertex-index configuration space, not physical space.

## Fourier directions as regression

For a centered N-vertex polygon X in R^{N x d}, take the orthonormal real Fourier matrix Phi. Then B=Phi^T X and X=Phi B. This is multivariate regression on a fixed orthogonal design. Each frequency k has cosine and sine directions c_k(j)=cos(2 pi k j/N), s_k(j)=sin(2 pi k j/N). Normalize these by sqrt(2/N), except the constant and even-N Nyquist cosine, which use 1/sqrt(N). The constant coefficient vanishes after centering. The frequency is the pattern; the coefficient is its magnitude and direction in physical space. Coefficients are global projections, not distances of individual vertices from the origin. Truncation recovers ordered positions, not just an outline or unordered point cloud. Traversal multiplicity matters.

With unnormalized sine/cosine functions, write X_k(j)=a_k c_k(j)+b_k s_k(j). Each harmonic lies in span(a_k,b_k), at most a plane even in high ambient dimension. Its energy E_k=(||a_k||²+||b_k||²)/2, except Nyquist, where E_k=||a_k||². Parseval gives sum E_k=||X||_F²/N, the squared radius of gyration. The omitted energy equals squared RMS reconstruction error.

## Cycle Laplacian and cyclic invariance

Let D be the cyclic difference matrix and L=D^T D. The equilateral constraint implies ||DX||_F²/N=b², hence sum lambda_k E_k=b² with lambda_k=4 sin²(pi k/N). This energy identity alone is a relaxation of the individual bond constraints. Low frequencies are cheap; for small k relative to N, their relative costs are approximately 1,4,9,...

A cyclic shift rotates the cosine/sine coefficient pair through phase 2 pi k s/N, without changing its frequency. Thus cyclic symmetry both diagonalizes the Laplacian and permits averaging correlations over shifts and coordinated spatial rotations.

For the centered cyclic Procrustes metric, H=max_{R,s} <X,R Y_shift>/N, d²=||X||_F²/N+||Y||_F²/N-2H. Distinct harmonic supports imply H=0 for all shifts and rotations (also reversal). The first-harmonic alignment lemma in the 3D proof gives H >= sqrt(E F)/2, where E,F are first-harmonic energies. The proof uses proper spatial frames and averaging a phase-matched planar rotation over cyclic shifts. Set r_k²=b²/lambda_k, alpha=1-lambda_1/lambda_2. The spectral budget implies ||X||_F²/N <= r_2²+alpha E, and analogously for Y. Since E,F<=r_1², E+F-r_1²<=EF/r_1²<=sqrt(EF). Therefore d²<=r_1²+r_2²-(lambda_1/lambda_2)sqrt(EF). Equality requires one pure first harmonic and one pure second harmonic.

For N>=4 the diameter is b/2 sqrt(csc²(pi/N)+csc²(2pi/N)); N=3 is zero in 3D. Attainment: regular polygon versus frequency-two star (odd N) or double traversal (even N). Exceptional equality families: N=4 first harmonic rhombi and second alternating segment; N=8 second harmonic twice-traversed rhombi. Unit contour length limit sqrt(5)/(4 pi). The extension to all d>=2 needs explicit treatment of signed planar harmonics and proper rotations; do not assume the 3D proof automatically covers d=2. In particular oriented triangles in 2D with no reversal are a separate case.

## Open rod–foldback: why rotation does not matter

Seven vertices, unit bonds. Centered scalar sequences u=(-3,-2,-1,0,1,2,3) and v=(-9,-2,5,12,5,-2,-9)/7. The rod is antisymmetric and foldback symmetric under reversal J: Ju=-u, Jv=v. Orthogonality follows from u^T v=(Ju)^T(Jv)=-u^T v. For spatial unit vectors a,b, X=u a^T, Y=v b^T, hence X^T Y=0. For every relative rotation the squared RMSD is (||u||²+||v||²)/7=248/49. Individual distances vary but their squares compensate exactly. This is a property of the symmetric construction, not a proof of global optimality. For the geometry draw the rod with vertices 1,...,7 equally spaced and foldback with coincident pairs (1,7),(2,6),(3,5) and turning vertex 4. Offset the return path only for visibility.

## Unified symmetry interpretation

Open chains: reversal group Z_2, even/odd invariant subspaces. Closed chains: cyclic group Z_N, harmonic invariant subspaces. In both cases vanishing cross-covariance comes from orthogonality of vertex-index signals, not perpendicular spatial axes. Open-chain Laplacian has discrete cosine eigenvectors; the richer cyclic alignment averaging is unavailable. This motivates general graph automorphism representations, but no general graph theorem is asserted here.

## Fixed versus cyclic correspondence

For a closed unit-length foldback, the centered triangular wave f(t)=t-1/4 on [0,1/2], 3/4-t on [1/2,1], periodically extended, has integral f²=1/48. Its quarter-period shift has zero cross-correlation with f, so fixed-index RMSD is 1/sqrt(24). Under cyclic alignment they are the same curve and distance is zero. This is not a counterexample to the cyclic theorem.

## Companion website visualization requirements

Preserve ordered coordinates, edge lengths, centering, Fourier normalization, mode energies, reconstruction error, vertex labels, and alignment convention. Interactive views: (1) N=12 cosine/sine directions k=1,...,6, Nyquist cosine only; (2) add a selectable sine/cosine displacement to one coordinate of a regular polygon, with coefficient slider; note bond lengths are not preserved; (3) original and truncated reconstruction for regular, double traversal, rectangle, foldback, retraced zigzag, random planar and spatial polygons; (4) cyclic phase slider, demonstrating unchanged frequency; (5) seven-vertex rod–foldback relative rotation slider with correspondence lines and constant RMSD; (6) harmonic plane and coefficient vectors. Use deterministic random seeds and record that paired opposite edges produce closed equilateral samples but not uniform random polygons. Keep these materials in the same repository and integrate educational exposition into the unified manuscript appendices after mathematical review.
