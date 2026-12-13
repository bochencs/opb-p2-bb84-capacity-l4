# Positive coherent information on 64 channel uses

Each JSON file specifies two unnormalized vectors in the normalized computational Dicke basis. Interpret each real and imaginary component as its exact binary64 value. With $T=\sum_i\langle v_i|v_i\rangle$, the purification and input are

$$
|\Psi\rangle=T^{-1/2}\sum_{i=0}^1 |i\rangle_R |v_i\rangle,
\qquad \rho=T^{-1}\sum_{i=0}^1 |v_i\rangle\langle v_i|.
$$

The vectors are permutation symmetric by construction. The reference has dimension two.

## Search coordinates

Use the single-qubit change of basis

$$
V=\frac{1}{\sqrt{2}}\begin{pmatrix}1&-i\\1&i\end{pmatrix}.
$$

In these coordinates the search restricts row $i$ to real amplitudes at weights $k\equiv i\pmod 3$. This leaves 22 coefficients per row. The inverse rotation in `export.py` uses the integer coefficient of $z^k$ in $(1-z)^j(1+z)^{64-j}$, multiplied by $i^k 2^{-32}\sqrt{\binom{64}{j}/\binom{64}{k}}$, to map rotated weight $j$ to computational weight $k$ (here $i$ in $i^k$ is the imaginary unit).

Write $\beta=2q(1-q)$ for BB84 and $\beta=2q$ for 2-Pauli, with $\alpha=1-\beta$ and $\gamma=1-2q$. Applying the rotated channel to the generating matrix with entries $1,y,x,xy$ in row order gives

$$
A=\begin{pmatrix}\alpha+\beta xy&\gamma y\\\gamma x&\beta+\alpha xy\end{pmatrix}.
$$

For $0\le m\le32$, put $d=64-2m$. Schur–Weyl decomposition of the tensor power gives the block $(\det A)^m\operatorname{Sym}^d(A)$ with multiplicity $b_m=\binom{64}{m}-\binom{64}{m-1}$, taking the second term as zero for $m=0$. Extracting $x^k y^l$ and dividing by $\sqrt{\binom{64}{k}\binom{64}{l}}$ gives the image of the corresponding Dicke matrix unit. The search builds the symmetric powers recursively by adjoining a qubit: the two branching amplitudes at weight $r$ are $\sqrt{(d-r)/d}$ and $\sqrt{r/d}$.

The entry at output weights $r,c$ requires $k-l=r-c$, since only the off-diagonal entries of $A$ change the exponent difference. Thus a joint entry between reference indices $i,j$ requires $r-i\equiv c-j\pmod 3$. Tracing out the reference leaves $r\equiv c\pmod 3$. These smaller sectors accelerate the search. Multiplying each block by $b_m$ before computing entropies adds the same trace-dependent correction to both entropies, which cancels in their difference.

## Certification and consequence

The official checker takes the exported vectors, not the reduced search coordinates. It constructs the full Schur blocks with rational arithmetic and bounded square-root errors. For each approximate eigenbasis it bounds the Gram matrix defect and the off-diagonal residual after congruence. The resulting eigenvalue intervals include the block construction error. Directed logarithm bounds then give a lower bound on output entropy minus an upper bound on joint entropy. In particular, the certificate does not require the rounded vectors to retain exact residue-class support.

For each channel the strictly positive lower endpoint $L$ in `check_output.txt` implies $Q(\mathcal N_q)\ge L/64$ qubits per use by coherent-information achievability. For BB84, a channel at $0\le q'\le q$ followed by independent flips at rate $(q-q')/(1-2q')$ realizes the certified channel. Therefore the same lower bound holds throughout that interval. For 2-Pauli the conclusion is at the specified rational noise value only.
