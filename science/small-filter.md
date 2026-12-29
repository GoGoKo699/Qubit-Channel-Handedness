# A uniform bound near plain storage

Use the convention that the two averaged states differ by $`t^3 D/40`$. Let $`q`$ denote the first filter's Bloch length. At the crossing visibility $`0.8706\lt\lambda\lt0.8708`$, the branch operator $`Y`$ satisfies

```math
\lVert Y\rVert_1\le\lambda\lVert D\rVert_1
\quad\text{if}\quad
0\le q\le0.025,\qquad
\kappa=\frac{\max |\mathrm{eig}(D)|}{\min |\mathrm{eig}(D)|}\le 11.7.
```

This comparison holds for every filter direction. Write $`Z=(n\cdot\sigma)\otimes I_4`$, $`T=(D+ZDZ)/2`$, $`V=D-T`$ and $`S=(DZ+ZD)/2`$. The branch, with its scalar weight removed, is

```math
Y=\lambda D+q S-\lambda r V,\qquad r=1-\sqrt{1-q^2}.
```

Spin reversal on all three outputs is antiunitary and negates $`D,Z,V`$ while fixing $`S`$. Write $`D=\mathrm{diag}(A,-B)`$ in its sign decomposition, with positive diagonal entries $`a_i,b_j`$ in $`A,B`$. Set $`W=\sum_{ij}(a_i+b_j)|(Z_{+-})_{ij}|^2`$. Then $`\mathrm{Tr}(\mathrm{sign}(D)S)=0`$ by spin reversal and reality of the trace. Multiplying out $`V=(D-ZDZ)/2`$ and using $`Z^2=I`$ gives $`\mathrm{Tr}(\mathrm{sign}(D)V)=W`$.

Write the diagonal blocks of $`Y`$ as $`P,-N`$, and let $`E=Y_{+-}`$. We have

```math
P\ge\beta A,\qquad N\ge\beta B,\qquad
\beta=\lambda-q\frac{\kappa+1}{2\sqrt\kappa}
             -\lambda r\frac{1+\kappa}{2}.
```

For example, $`|u^\dagger S_{++}u|\le\lVert Au\rVert\lVert u\rVert\le (\kappa+1)u^\dagger Au/(2\sqrt\kappa)`$. Indeed, for the extreme absolute eigenvalues $`m,M`$, the inequality $`A^2+mM I\le(m+M)A`$ gives this by the arithmetic–geometric mean inequality. Also $`2V_{++}\le A+MI`$. The negative block uses the same estimates with reversed signs.

For $`\beta\gt0`$, trace norm duality gives

```math
\lVert Y\rVert_1\le \mathrm{Tr}(P+N)+\frac{2}{\beta}
 \sum_{ij}\frac{|E_{ij}|^2}{a_i+b_j}.
```

To see this, take any Hermitian contraction $`H`$ and put $`L=H_{+-}`$. The bound $`H^2\le I`$ gives $`2(I-H_{++})\ge LL^\dagger`$ and $`2(I+H_{--})\ge L^\dagger L`$. Thus in $`\mathrm{Tr}(HY)`$ each off-diagonal entry contributes at most $`2|L_{ij}||E_{ij}|-\beta(a_i+b_j)|L_{ij}|^2/2`$ above the diagonal baseline. Maximize these quadratics separately.

In this weighted sum the real cross term of $`S_{+-}`$ and $`V_{+-}`$ vanishes. Group the sum by eigenvalues $`a,-b`$ and write their spectral projections as $`\Pi_a,\Pi_{-b}`$. Spin reversal sends $`\mathrm{Re}\,\mathrm{Tr}(\Pi_a S\Pi_{-b} V)`$ to $`-\mathrm{Re}\,\mathrm{Tr}(\Pi_{-a} S\Pi_b V)`$. Taking adjoints and cycling the trace pairs this with the negative of the term at $`b,-a`$ with the same denominator. For $`\theta=(\kappa-1)/(\kappa+1)`$, the relation $`2(S_{+-})_{ij}=(a_i-b_j)(Z_{+-})_{ij}`$ bounds the weighted square of $`S_{+-}`$ by $`\theta^2 W/4`$. For the other term use

```math
2V_{+-}=-Z_{++} A Z_{+-}+Z_{+-} B Z_{--}.
```

Bound the squared modulus of this sum divided by $`a_i+b_j`$ by the first squared modulus over $`a_i`$ plus the second over $`b_j`$. Summing gives at most $`\kappa W`$, since $`\lVert A^{-1/2} Z_{++} A^{1/2}\rVert\le\sqrt\kappa`$ and likewise for $`B`$. Altogether,

```math
\lVert Y\rVert_1\le \lambda\lVert D\rVert_1+
\frac{r W}{2\beta}
\big[(2-r)\theta^2+\lambda^2r\kappa-2\lambda\beta\big].
```

In the stated region $`r\lt0.000313`$, $`\theta\lt0.843`$, $`(\kappa+1)/(2\sqrt\kappa)\lt1.858`$ and $`\beta\gt0.822`$. The first two terms inside the brackets sum to less than 1.425 and $`2\lambda\beta\gt1.431`$. This proves the comparison.

## An explicit box of probes

Use the angular parametrization

```math
x=(\sin b,\cos b\sin c,\cos b\cos c),\qquad
y,z=(\pm\sin a,0,\cos a).
```

Let $`g`$ be the common pairwise inner product at the ideal optimum. The center is $`a_0=\tfrac12\arccos g`$, $`b_0=0`$, $`c_0=\arccos(g/\cos a_0)`$. Each angle may deviate by at most 0.01 radians. The proof also works for any center with $`0.21211\le g\le0.21213`$, and for its reflected choices of orientation.

Indeed, each of the three pair contributions $`J(u,v)`$ to $`D`$ has operator norm at most $`5\lVert u\rVert\lVert v\rVert`$. By homogeneity, rotations and slot permutations, take $`u=e_1`$, $`v=h e_1+k e_2`$ with $`h^2+k^2=1`$. Substituting these two vectors and a zero third probe in the averaged tensor and multiplying the Pauli matrices gives

```math
J^4-\frac{32h^2+224k^2}{9}J^2+\frac{1600k^2}{81}I=0.
```

The squared eigenvalues are at most $`224/9\lt25`$. The speeds of the three probes along straight interpolation of their angles are bounded by $`0.01\sqrt2,0.01,0.01`$, respectively. Bilinearity therefore bounds the total change in operator norm by $`0.1(2+\sqrt2)\lt0.342`$. At the center, the equal-angle spectrum puts the absolute eigenvalues between 1.347 and 11.337. Eigenvalue perturbation gives $`\kappa\le(11.337+0.342)/(1.347-0.342)\lt11.7`$ throughout the box.
