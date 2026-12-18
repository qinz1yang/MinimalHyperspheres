# Prescribed smoothings at oscillatory cones and infinitely many minimal hyperspheres

**Theorem A.** Let $\Sigma$ be a minimal hypersurface in a fixed Riemannian metric with an isolated singular point whose tangent cone $C(L)$ is unstable, and let $H$ be a Euclidean minimal hypersurface asymptotic to $C(L)$. The oscillatory coefficients of the Jacobi fields of $\Sigma$ vanishing on its boundary and of those of $H$ form Lagrangian subspaces $E$ and $D$ of a finite-dimensional symplectic space, and dilating $H$ by $t$ rotates the end coefficient $a$ of $H$ and the subspace $D$ by $R(t)=\mathrm{diag}(t^{-i\beta_j})$. If $R(t)a$ approaches $E$ while $E$ and $R(t)D$ stay uniformly transverse, then the singular point can be replaced by $tH$, in the same metric and with the same boundary. Conversely, for such smoothings with the same boundary that are uniformly graphical along the neck, $R(t)a$ approaches $E$. Their area and Morse index have explicit asymptotics.

**Theorem C.** For every $N\ge4$ the round sphere $S^N$ contains infinitely many pairwise non-congruent smooth embedded minimal hypersurfaces diffeomorphic to $S^{N-1}$.

This is the round-sphere case of a question of W.-T. Hsiang, W.-Y. Hsiang and P. Tomter (1988). Infinitely many examples were known for $N=4,5,6,7,8,10,12,14$ by the work of W.-Y. Hsiang. Theorem C follows from Theorem A, applied to spherical joins $K*S^{q-1}\subset S^{q+5}$ (Theorem B), with a minimal hypersurface $K\subset S^5$ and a filling of the cone over $K$ diffeomorphic to $\mathbb R^5$, constructed by a computer-assisted proof.

## Files

- `main.tex`, `main.pdf`: the paper, with the statements and outlines of the proofs.
- `A-matching/matching.pdf`: the complete proof of Theorem A.
- `B-joins/joins.pdf`: the complete proof of Theorem B.
- `C-hyperspheres/hyperspheres.pdf`: the complete proof of Theorem C, including the statements of the computer-assisted lemmas.
- `C-hyperspheres/scripts/`: the programs and the input data for the computer-assisted lemmas; `C-hyperspheres/reproduction.md` gives the commands, the requirements and the SHA-256 hashes.

Each PDF is compiled from the `.tex` file next to it.

## Acknowledgements

We thank the [humanfia](https://humanfia.ai) team at NVIDIA for their support of this work, including the resources they generously provided, and for the RLAR actor–reviewer flow of their Humanize framework, with which the proof was developed.

## Version

Preprint, version of 17 December 2026. Corrections will be posted here.
