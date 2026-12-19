# An unstable analytic elliptic equilibrium in two degrees of freedom

**Theorem.** For some irrational $-1/32<\alpha<0$ there is a real-analytic autonomous Hamiltonian on a neighborhood of $0$ in canonical four-space of the form
$$
 H=8\alpha I_1+I_2+O(\|x\|^4),\qquad
 I_j=(q_j^2+p_j^2)/2 .
$$
The origin is Lyapunov unstable in positive time. The escaping orbit segments can all be taken on $H=0$.

We use $\iota_{X_H}\Omega=dH$ for $\Omega=\sum_j dq_j\wedge dp_j$. Thus with $z=(q-ip)/\sqrt 2=\sqrt I\,e^{i\theta}$ the form is $d\theta\wedge dI$ and $\dot\theta=H_I$. Angles are in radians.

We first construct an unstable analytic plane map with a prescribed finite rotation symmetry. This part follows the deformation of complex structure in P. Berger, *Analytic pseudo-rotations II: a principle for spheres, disks and annuli* (arXiv:2402.15303v2), §§5–6. We give the special construction explicitly to keep track of the symmetry. Its suspension comes with a periodic time variable. The two essential steps for turning that variable into an oscillator angle are an analytic elimination of high time harmonics and a finite angular quotient. Together they supply enough powers of the radius to remove the apparent singularities at both oscillator axes.

## 1. A deformation of a cylinder

Write $\mathbb T=\mathbb R/(2\pi\mathbb Z)$, $A=\mathbb T\times[0,1]$, and $A_{\mathbb C}=(\mathbb C/2\pi\mathbb Z)\times\mathbb C$, with coordinates $(\theta,y)$, standard complex structure $J_*$ and form $\omega_*=d\theta\wedge dy$. Let $R_b$ translate the angle by $2\pi b$.

**Cylinder lemma.** Fix an integer $Q\ge1$ and $0<\delta<1/4$. Put $\tau=1/2-\delta$ and choose $\theta_\pm$ with $\sin(Q\theta_\pm)=\pm1$. On a neighborhood of any prescribed compact subset of $A_{\mathbb C}$ together with $A$, there exists a smooth local diffeomorphism $h$ with the following properties, with the domain enlarged as needed to include conjugates and $R_{1/Q}$-translates.

* It commutes with complex conjugation and $R_{1/Q}$. It is the identity where $\Re y\le\delta/8$ or $\Re y\ge1-\delta/8$.
* On $A$ it is an area preserving diffeomorphism onto $A$.
* The two inverse images $h^{-1}(\theta_\pm,1/2)$ on $A$ are arbitrarily close to $(\theta_\pm,1/2\mp\tau)$, respectively.
* $h^*J_*$ and $h^*\omega_*$ are arbitrarily close to $J_*$ and $\omega_*$ on the prescribed compact set in any specified finite number of derivatives.

**Proof.** Enclose the compact set and $A$ in a box bounded in $|\Im\theta|,|\Re y|,|\Im y|$ with room to spare. Work with three disjoint closed rectangles in the $y$-plane. The first two contain in their interiors the portions of this box with
$$
 \delta/8\le\Re y\le\delta/2
 \quad\text{or}\quad
 1-\delta/2\le\Re y\le1-\delta/8,
$$
respectively. The third contains $[\delta,1-\delta]$ in its interior. Use rectangles symmetric under conjugation. Their union has connected complement. By Runge approximation and conjugate averaging, there are real polynomials $g_j$ converging uniformly to zero on the first two rectangles and to $\pi/Q$ on the third.

For a positive integer $N$ use the entire cylinder automorphisms
$$
 A_j(\theta,y)=(\theta+g_j(y),y),\qquad
 B(\theta,y)=(\theta,y+\tfrac{\tau}{2N}\sin(Q\theta)),\qquad
 C_j=(A_j^{-1}B^{-1}A_jB)^N.
$$
Composition acts from right to left. Both shears commute with $R_{1/Q}$ and conjugation and preserve $\omega_*$. They are exact for $y\,d\theta$, since the changes are $y g_j'(y)dy$ and a constant times $\sin(Q\theta)d\theta$, both with single-valued primitives.

Take $N$ sufficiently large that the single vertical step on the complex collars stays strictly inside the corresponding rectangle, also for a small enlargement of those collars in the box. For the limiting horizontal shear there, which is the identity, the vertical steps cancel in pairs. On the middle rectangle the limiting horizontal translation by $\pi/Q$ reverses the sine. Consequently each commutator adds $\tau\sin(Q\theta)/N$ to $y$ whenever all its intermediate actions are in this rectangle. Starting at $(\theta_\pm,1/2\mp\tau)$ these intermediate actions all stay in $[\delta,1-\delta]$ and the final action is $1/2$. For each of these finitely many steps, the intermediate actions of points in sufficiently small complex neighborhoods of the two initial points stay in the interior of the third rectangle. With $N$ now fixed, finite composition therefore gives convergence on the collars to the identity, and near the two points to $(\theta,y+\tau\sin(Q\theta))$. This convergence holds with all derivatives on slightly smaller sets by Cauchy's estimates. The same computation in reverse applies near the two final points.

We describe the gluing on either collar. Write $C_j(\theta,y)=(\Theta,Y)$ using the small lift of $\Theta-\theta$. On a slightly reduced product collar the variables $(\theta,Y)$ are coordinates for its graph by uniform closeness to the identity. More explicitly, inversion for $y$ at fixed $\theta$ is a contraction on a small closed disk around $Y$, using the margin of the larger collar. The form
$$
 (y-Y)d\theta+(\Theta-\theta)dY
   = y\,d\theta-Y\,d\Theta+d\big(Y(\Theta-\theta)\big)
$$
is exact there. Its periodic holomorphic primitive $S_j$ can be normalized to tend to zero with all derivatives on smaller collars, by integration over paths of bounded length from a real base point. It is real on the real locus and invariant under $R_{1/Q}$, since any additive constant for the rotation vanishes upon iteration.

Choose a smooth real cutoff $\chi(\Re Y)$ equal to zero near the outer edge and one near the inner edge, transitioning strictly inside the specified collar. Define the glued map there by
$$
 y=Y+\chi(\Re Y)\partial_\theta S_j,\qquad
 \Theta=\theta+\chi(\Re Y)\partial_Y S_j+\chi'(\Re Y)S_j .
$$
These smooth equations determine a map close to the identity with all derivatives for large $j$, by the real implicit function theorem or the same contraction argument. They agree on overlaps with the identity on the outside and $C_j$ on the inside, because $Y-y$ tends uniformly to zero there. On the real locus they use the generating function $\theta Y+\chi(Y)S_j$ and hence are symplectic. Use $C_j$ between the collars and the identity beyond them. This defines $h$ with the symmetries stated. It is locally invertible everywhere, and its tensor pullbacks converge to the desired tensors, since away from the gluing regions they agree exactly. On the entire real cylinder the glued map is a proper local diffeomorphism equal to the identity off a compact set. It is a covering of degree one, as can be seen at sufficiently large $y$, and restricts to a diffeomorphism of $A$. The inverse images in the lemma have the asserted limits by the reverse computation, since their limiting locations are strictly between the collars. This proves the lemma.

## 2. An unstable plane map with eightfold symmetry

Let $D$ be the open real unit disk in coordinates $(x,p)$ and write $x-ip=\sqrt y\,e^{i\theta}$. The polar map $\pi$ to the open cylinder satisfies $\pi^*\omega_*=2dx\wedge dp$. Complexify $(x,p)$ independently. On
$$
 U=\{0<\Re y<1\},\qquad y=x^2+p^2,
$$
the formula $e^{i\theta}=(x-ip)/\sqrt y$ using the right half-plane square root gives a holomorphic local diffeomorphism into $A_{\mathbb C}$. Indeed $(x-ip)(x+ip)=y$ gives $e^{-i\theta}=(x+ip)/\sqrt y$, so conjugation of the two original coordinates sends $\theta$ to $\bar\theta$ modulo $2\pi$. The map also intertwines rotations, and the form identity continues holomorphically. Denote the linear rotation of $x-ip$ by $e^{2\pi i b}$ also by $R_b$.

Choose concentric closed complex Euclidean balls $B'\subset\operatorname{int}B$ of radii $2,3$. We construct, on neighborhoods of the relevant sets at each finite step, the following data.

1. A smooth local diffeomorphism $P_n$ on $B\cap U$ into the complex cylinder, equal to $\pi$ near both edges $\Re y=0,1$ within $B$ and commuting with conjugation and $R_{1/8}$. On the real punctured disk, $p_n=\pi^{-1}P_n$ is an area preserving diffeomorphism extending by the identity at the center and near the boundary.
2. Tensors $J_n=P_n^*J_*$ and $\Omega_n=P_n^*\omega_*/2$ on that set, extended by the standard structure and $dx\wedge dp$ on the rest of $B$.
3. A rational $\alpha_n\in(-1/32,0)$ with reduced denominator divisible by eight, and a smooth map $f_n$ on $B'$ into the interior of $B$, commuting with conjugation and $R_{1/8}$. It is $R_{\alpha_n}$ outside $U$ and near both edges, takes $B'\cap U$ into $U$, and satisfies
$$
 P_n f_n=R_{\alpha_n}P_n\quad\text{on } B'\cap U.
$$
On the real punctured disk, $P_n$ is one-to-one with image $\mathbb T\times(0,1)$, and conjugation equivariance keeps real points real. Thus $f_n=p_n^{-1}R_{\alpha_n}p_n$ on $D$. The complex relation gives $Df_n J_n=(J_n\circ f_n)Df_n$ by pulling back the standard complex structure locally. This also holds in the regions where the map is a rotation.

Initially take $P_0=\pi$, $\alpha_0=-1/64$, $f_0=R_{\alpha_0}$. At step $n$, put $Q$ equal to the denominator of $\alpha_n$. Choose $\delta$ so small that both $P_n$ and $f_n$ use their unmodified formulas throughout the edge regions of width $2\delta$ and $\sqrt{2\delta}<1/(n+2)$. Apply the cylinder lemma with a compact set containing
$$
 P_n\big(B\cap\{\delta/16\le\Re y\le1-\delta/16\}\big)
$$
in its interior. Set $P_{n+1}=hP_n$ on this band, and $\pi$ elsewhere in $B\cap U$. The definitions glue since $h$ is the identity near the cuts. In particular $P_{n+1}$ has the required symmetries. By the lemma and continuity of pullback on this fixed compact band we can take the changes in both tensors arbitrarily small in any prescribed finite smooth norm.

The identity $P_{n+1} f_n=R_{\alpha_n}P_{n+1}$ still holds. Indeed, wherever both arguments are in the band this is commutation of $h$ with the rational rotation. Outside the band the old map is rotation. If a point in the band has image outside it, the identity for $P_n$ shows that the cylinder action coordinate of $P_n$ at this point equals that of the image, in the region where $h$ is the identity. This covers the possible crossing as well.

On $B\cap U$ pull back the constant vector field $2\pi\partial_\theta$ by the local diffeomorphism $P_{n+1}$ using its inverse differential. Extend by the linear rotation field elsewhere. This is a smooth real vector field on the underlying real manifold of the complex ball and is equivariant under conjugation and $R_{1/8}$. Its small-time flow $G_t$ exists uniformly on the compact $f_n(B')$ and stays inside $B$. It preserves membership in $U$ there since it is rotation in the edge regions. On $U$ it satisfies $P_{n+1}G_t=R_tP_{n+1}$. Thus for $\alpha_{n+1}$ sufficiently close to $\alpha_n$ we can set
$$
 f_{n+1}=G_{\alpha_{n+1}-\alpha_n} f_n .
$$
The change in $f_n$ is arbitrarily small in any given finite smooth norm. This argument only uses local invertibility on complex points.

We specify the choices guaranteeing instability. The curve
$$
 \theta\longmapsto p_{n+1}^{-1}\pi^{-1}(\theta,1/2)
$$
meets $\{\|(x,p)\|<1/(n+2)\}$ and $\{\|(x,p)\|>1/2\}$, by the inverse image condition in the lemma and the identity of $p_n$ near both ends. The approximations are chosen sufficiently accurate for these strict inequalities. Each holds on an open arc. For a rational rotation of sufficiently large reduced denominator, a point in the first arc has some positive iterate in the second, since its orbit is a uniform grid. Hence $f_{n+1}$ has such a finite orbit segment. Rationals with arbitrarily large denominator divisible by eight are dense, for instance by taking odd numerators over powers of two.

For clarity, take the tensor changes and map changes in the norms through order $n+1$ less than $2^{-n-5}$, with any additional reductions needed to keep the images of $B'$ uniformly inside $B$. For example, impose the same summable bounds on the uniform displacements, whose sum is less than the initial margin of one. Each specified finite segment property is open in the uniform topology on maps of the closed real disk into itself, by continuity of fixed finite iterates. Once a segment has been obtained at stage $m$, choose a uniform ball of radius $a_m>0$ about $f_m$ preserving it. At every later change $f_j\mapsto f_{j+1}$ with $j\ge m$ also impose a bound $2^{m-j-2}a_m$. To obtain an irrational limit, keep the angles in nested closed subintervals of $(-1/32,0)$ with diameters tending to zero, each new angle in the interior of its interval. Choose the next rational in the preceding interior, distinct from the next rational on an enumeration of the rationals, then shrink the new interval to exclude that enumerated rational. These requirements are all compatible with the arbitrarily small angle changes.

The maps and tensors converge smoothly on their respective balls to $f,J,\Omega'$. The resulting $J$ is integrable on the interior of $B$. Indeed $J^2=-1$ and its Nijenhuis tensor vanishes by smooth convergence, so the smooth Newlander–Nirenberg theorem applies. The closed form $\Omega'$ has type $(2,0)$ by passage to the limit, hence is holomorphic. Complex conjugation is antiholomorphic and $R_{1/8}$ is holomorphic for $J$. The identity $Df\,J=(J\circ f)Df$ shows $f$ is holomorphic there on the smaller open ball.

The real locus thus has a real-analytic atlas compatible with its smooth structure. At a fixed point of conjugation choose holomorphic coordinates whose differentials take a real basis of the fixed tangent space to the standard basis. Averaging these coordinates with the complex conjugates of their compositions with the involution preserves the differential and gives the asserted real charts. The restriction of $\Omega'$ is $dx\wedge dp$ because this was true at every step. Both the finite rotation and $f$ preserve it on $D$. On the closed real disk $f$ is a diffeomorphism. Indeed each finite map is conjugate to a rotation by a map equal to the identity near the boundary. The limit is a rotation on the boundary, has Jacobian one everywhere, and maps the disk into itself. The interior maps into the interior by local openness and its restriction is proper, hence is a covering of the simply connected open disk by a connected disk.

We have obtained a real-analytic area preserving map $F=f|_D$ in this atlas. It fixes $0$, has derivative $R_\alpha$ there for irrational $-1/32<\alpha<0$, and commutes with the analytic order-eight rotation $R_{1/8}$. Its positive iterates take points arbitrarily near zero outside the disk of radius $1/2$ in the original smooth coordinates, by the retained orbit segments. In particular its fixed point is unstable in any local chart.

## 3. An equivariant periodic Hamiltonian

We need a suspension in which the finite symmetry acts linearly for all times. Form the real-analytic mapping torus
$$
 (D\times\mathbb R)/\big((x,s+2\pi)\sim(Fx,s)\big)
$$
where $x$ here denotes a point of $D$. The vertical area form is analytic and is preserved by the flow given upstairs by translation in $s$. The finite group generated by $R_{1/8}$ acts on the fibers. Use a real-analytic Riemannian metric on the mapping torus, which exists by the real-analytic embedding theorem of Grauert, and average it over that group. Restrict it to each fiber.

Identify the tangent plane at the central point upstairs with canonical $(q,p)$ using the original real tangent basis. Denote rotation through $t$ radians in $q-ip$ by $U_t$. Use the exponential maps for the fiber metrics at their central points, with initial tangent vector $U_{-\alpha s}(q,p)$. These charts descend over the time circle because $DF(0)=U_{2\pi\alpha}$ and the gluing map is an isometry between the corresponding fiber metrics. The charts are analytic by analytic dependence of the geodesic equation and exist on a uniform neighborhood by compactness of the central circle. They intertwine the order-eight action with $U_{\pi/4}$, and in these coordinates the vertical linearized flow from time $s$ to $s+t$ is $U_{\alpha t}$.

If the pulled-back fiber form is $b(v,s)dq\wedge dp$, $v=(q,p)$, then $b(0,s)=1$ and $b$ is invariant under $U_{\pi/4}$. Replace the coordinates by
$$
 v\longmapsto v\left(2\int_0^1 t\,b(tv,s)\,dt\right)^{1/2}.
$$
Indeed, writing $a(v,s)=2\int_0^1 t b(tv,s)\,dt$, the determinant of the new coordinate map is $a+\tfrac12 v\cdot\partial_v a=\int_0^1\partial_t(t^2 b(tv,s))\,dt=b(v,s)$. This change is analytic and equivariant and has derivative the identity at zero. In the new coordinates the vertical motion with $s$ as time preserves the standard area between time slices. Its time-dependent vector field $X_s$ is Hamiltonian near the origin, since $\iota_{X_s}(dq\wedge dp)$ is closed and one can integrate it along radial segments, setting the value at zero to zero. This gives a real-analytic $2\pi$-periodic invariant Hamiltonian
$$
 K(u,\bar u,s)=\alpha u\bar u+O(|u|^4),\qquad u=(q-ip)/\sqrt2.
$$
Odd terms vanish by the half-turn symmetry. Its time-$2\pi$ map from $s=0$ is locally conjugate to $F$ and is unstable. The whole time interval defining this map is available on some neighborhood of zero by continuous dependence on initial conditions along the central orbit. Here and below instability passes to a conjugate germ because stability would give an invariant forward orbit bound inside arbitrarily small neighborhoods on which the conjugacy holds, contradicting escape for the original map.

## 4. A convergent restriction on time harmonics

Regard $u$ and $w=\bar u$ as independent complex variables. We prove that after a periodic analytic canonical change tangent to the identity the expansion
$$
 K=\alpha uw + \sum_{a+b=n\ge4,\ \ell\in\mathbb Z}
 A_{ab\ell} u^a w^b e^{i\ell s}
$$
has only terms satisfying
$$
 a-b\in 8\mathbb Z,\qquad 8|\ell|\le n .
 \tag{1}
$$
The first condition already follows from symmetry. The second will be imposed by solving a projected equation for the full linearization at every step.

Introduce $E$ conjugate to $s$ with additional form $ds\wedge dE$. Write $H_0=E+\alpha uw$ and denote the current extended Hamiltonian by $H_0+U$. The Poisson bracket is defined by $\{A,S\}=dA(X_S)$, so $\{u,w\}=i$ and $\{E,S\}=-S_s$. Let $P$ retain just the terms $8|\ell|>n$ in functions independent of $E$. All unknowns and perturbations below are of spatial order at least four and invariant under the order-eight rotation.

Fix a small positive strip width $\sigma$. For $1\le r\le2$ let
$$
 \|A\|_r=\sum |A_{ab\ell}|r^{a+b}e^{\sigma|\ell|}.
$$
Write $\|A\|_{r,*}$ and $\|A\|_{r,+}$ for this sum with extra weights $n$ and $n+|\ell|$, respectively. In particular these are complete weighted sequence norms on the indicated positive orders. The unweighted norm is submultiplicative and projection has norm at most one. We may start with
$$
 \|U_0\|_{2,*}\le 1/96,\qquad 4\|PU_0\|_2\le 1/4800 .
 \tag{2}
$$
Indeed replace $K$ temporarily by $\lambda^{-2}K(\lambda u,\lambda w,s)$ for a sufficiently small $\lambda>0$. In extended coordinates let $L_\lambda(u,w,s,E)=(\lambda u,\lambda w,s,\lambda^2E)$. It multiplies the symplectic form by $\lambda^2$, so the new extended Hamiltonian is $\lambda^{-2}(E+K)\circ L_\lambda$. This preserves the quadratic part. A canonical transformation $T$ of the rescaled system gives the canonical transformation $L_\lambda T L_\lambda^{-1}$ of the original system. Joint analyticity on a neighborhood of the compact time circle gives absolute convergence with the indicated weights for small $\sigma$ and small $\lambda$, and the higher order terms tend to zero in both norms.

For functions independent of $E$ the bracket satisfies
$$
 \|\{A,S\}\|_r\le2\|A\|_{r,*}\|S\|_{r,+}.
$$
Each spatial derivative has norm at most $r^{-1}\|A\|_{r,*}$, and $r\ge1$. For $r-d\ge1$ either spatial derivative also has norm at radius $r-d$ bounded by $\|A\|_r/d$, by the geometric sum inequality $n(r-d)^{n-1}d\le r^n$. In particular $\|A\|_{r-d,*}\le2\|A\|_r/d$.

Suppose $\|U\|_{r,*}\le1/48$ and put $e=\|PU\|_r$. Seek a generator $S=PS$ such that
$$
 P\{H_0+U,S\}=-PU.
 \tag{3}
$$
The operator $D S=\{H_0,S\}$ multiplies each monomial by $-i(\ell+\alpha(a-b))$. On the projected subspace,
$$
 |\ell+\alpha(a-b)|\ge |\ell|-n/32\ge(n+|\ell|)/12 .
$$
Thus $D^{-1}$ takes the unweighted norm to the plus norm with bound $12$. The operator $S\mapsto D^{-1}P\{U,S\}$ on the plus norm has bound $24/48=1/2$. The Neumann series solves (3) with
$$
 \|S\|_{r,+}\le24e.
$$
This inverse respects reality, order and symmetry. For $V=\{H_0+U,S\}$ the projected part is $-PU$, while the complementary part comes only from $\{U,S\}$. Hence $\|V\|_r\le2e$.

Take $d>0$ with $r-2d\ge1$ and $\rho=e/d\le1/4800$. Pull back $H_0+U$ by the time-one flow of $S$ in the extended space. This fixes $s$ and changes $E$ by an additive function of the other variables. The resulting perturbation is
$$
 U'=U+V+R,\qquad
 R=\sum_{j\ge1}\frac{\operatorname{ad}_S^j V}{(j+1)!},
 \qquad \operatorname{ad}_S A=\{A,S\}.
$$
Indeed the displacement speed of either spatial coordinate is at most $24e$ and the same bound holds for $E$. The analytic flow from the spatial polydisk of radius $r-d$ exists for complex flow parameter of modulus less than two by the displacement bound and analytic local existence, keeping $s$ fixed. Equivalently Picard iteration on this parameter disk contracts on displacements at most $d/2$, since Cauchy's estimate on the remaining spatial margin bounds the spatial Lipschitz constant for the two spatial components by $96e/d$. The energy component is then given by quadrature. Differentiation in the flow parameter gives the displayed Taylor series.

Splitting $d$ into $j$ equal losses in the spatial derivative estimate gives
$$
 \|\operatorname{ad}_S^j V\|_{r-d}
 \le (2j\|S\|_{r,+}/d)^j\|V\|_r .
$$
Using $j!\ge(j/\exp(1))^j$ and summing the geometric majorant with ratio $48\exp(1)\rho<1/2$ yields
$$
 \|R\|_{r-d}\le600 e^2/d,\quad
 \|PU'\|_{r-2d}\le600 e^2/d,\quad
 \|U'-U\|_{r-2d,*}\le6e/d.
 \tag{4}
$$
For the last estimate use $\|V+R\|_{r-d}\le3e$ and the additional loss $d$. Only spatial derivatives are needed for the iterated brackets because $V$ and $S$ are independent of $E$.

Start at $r_0=2$, take $d_j=2^{-j-2}$ and $r_{j+1}=r_j-2d_j$, so the limiting radius is one. With $e_j=\|PU_j\|_{r_j}$ and $\rho_j=e_j/d_j$, (2) and (4) inductively give
$$
 \rho_{j+1}\le1200\rho_j^2\le\rho_j/4,\qquad
 \|U_{j+1}\|_{r_{j+1},*}
 \le 1/96+6\sum_{i=0}^j\rho_i\le1/96+8/4800<1/48.
$$
Consequently $U_j$ converges in the spatially weighted norm at radius one to an analytic perturbation with $PU=0$.

The canonical maps also converge. Let $\Phi_j$ be the time-one map used at step $j$ and $T_j=\Phi_0\circ\cdots\circ\Phi_{j-1}$. The spatial and additive energy displacements of $\Phi_j$ are bounded by $24e_j$ on the polydisk of radius $r_{j+1}$ and the time strip, and $\Phi_j$ sends spatial points there inside radius $r_j$. Thus $T_j$ has uniformly bounded spatial components on radius one and uniformly bounded additive energy displacement by summability. On radius $3/4$ the derivatives of these components with respect to spatial variables are uniformly bounded by Cauchy's estimates. On radius $1/2$ we get $T_{j+1}-T_j=O(e_j)$ uniformly since $s$ is unchanged, $E$ enters by translation and $24e_j<1/4$. Local uniform convergence and convergence of derivatives on smaller domains follow. The limit preserves the symplectic form, is periodic in its changes, and has identity differential at the central orbit because each generator has spatial order at least four. It is locally invertible along that orbit. Passing to the limit in the pullback identity gives the claimed analytic change, and undoing the constant spatial rescaling preserves (1).

In particular, denoting the normalized time-dependent Hamiltonian again by $K$, its time-$2\pi$ map at $s=0$ is still unstable. The transformations fix time and conjugate the motions, and are defined uniformly near the central orbit for a full period.

## 5. Replacing time by the second oscillator

Use two canonical oscillators $z_j=(q_j-ip_j)/\sqrt2=\sqrt{I_j}e^{i\theta_j}$. Initially work away from the axes. For $u=\sqrt J e^{i\phi}$ make the covering substitution
$$
 J=4I_1,\qquad \theta_1=4\phi,\qquad s=2\theta_2 .
$$
The first two relations preserve $d\phi\wedge dJ=d\theta_1\wedge dI_1$ locally. The Hamiltonian for the projected motion in time $\theta_2$ is
$$
 B(I_1,\theta_1,\theta_2)
   =2 K\big(2\sqrt{I_1}e^{i\theta_1/4},
            2\sqrt{I_1}e^{-i\theta_1/4},2\theta_2\big).
$$
Indeed its derivatives give $dI_1/d\theta_2=-(1/2)K_\phi$ and $d\theta_1/d\theta_2=8K_J$. This expression is single-valued by (1). Put $c=-8\alpha>0$. Write $-B=c I_1(1+g)$, where a term of $g$ indexed by $(a,b,\ell)$ in (1) has the form
$$
 b_{ab\ell} I_1^{(n-2)/2} e^{im\theta_1+2i\ell\theta_2},
 \qquad b_{ab\ell}=-2^{n+1} A_{ab\ell}/c,\qquad m=(a-b)/4.
$$
Both $m$ and $n$ are even, and
$$
 |m|+2|\ell|\le n/4+n/4=n/2\le n-2 .
 \tag{5}
$$
The loss of two degrees on dividing by $I_1$ is precisely why a margin in this inequality is useful.

For an integer $k$ put $Z_j(k)=z_j^k$ if $k\ge0$ and $Z_j(k)=\bar z_j^{-k}$ otherwise. For a scalar $h$ near one, replace the term above by
$$
 b_{ab\ell}
 I_1^{(n-2-|m|-2|\ell|)/2}
 Z_1(m) Z_2(2\ell) (c h)^{-|\ell|}.
 \tag{6}
$$
By (5) the exponent of $I_1$ is a nonnegative integer. The replacement is a polynomial of spatial degree $n-2$ times an analytic scalar factor. On the relation $I_2=c I_1 h$ it is exactly the original term. Denote the sum of (6) by $G(z,\bar z,h)$. It is real analytic near $(0,1)$. Indeed, complexify the variables $z_j,\bar z_j$ independently. For $|h-1|<1/2$ and variables of modulus at most $r$, the absolute value of each term is bounded by
$$
 \frac{2^{n+1}}{c}|A_{ab\ell}|\,r^{n-2}
 \max(1,2/c)^{n/8}.
$$
This is summable for sufficiently small positive $r$ by analytic convergence of $K$. Conjugate terms pair on real arguments. In particular $G(0,h)=0$.

By the analytic implicit function theorem there is a unique analytic germ $h=h(z,\bar z)$ near one satisfying
$$
 h=1+G(z,\bar z,h).
$$
It is real on real arguments and equals $1+O(\|z\|^2)$. Define the autonomous Hamiltonian
$$
 H=I_2-c I_1 h(z,\bar z).
 \tag{7}
$$
This is analytic in the four real canonical coordinates, with the required quadratic term.

We verify the zero-energy dynamics in both directions. For small $I_1>0$, $g=O(I_1)$ uniformly in angles. On $H=0$ with $I_1>0$, $h$ is positive and (6) gives $h=1+g$, so $I_2=-B$. Conversely, on the graph $I_2=-B=c I_1(1+g)$ the number $1+g$ satisfies the implicit equation at the actual oscillator coordinates, by (6). Uniqueness gives $h=1+g$ and $H=0$. All assertions are uniform in angles after reducing the neighborhood. On the graph, $I_2$ is comparable to $I_1$, and
$$
 H_{I_2}=1-cI_1 h_{I_2}=1+O(I_1).
$$
Here the spatial gradient of $h$ is $O(\|z\|)$ and differentiation of the second oscillator at fixed angle costs $O(I_2^{-1/2})$. Hence $1/2<H_{I_2}<2$ on a sufficiently small punctured graph.

Differentiating $H(I_1,-B,\theta_1,\theta_2)=0$ in the first action and angle gives $H_{I_1}=H_{I_2}B_{I_1}$ and $H_{\theta_1}=H_{I_2}B_{\theta_1}$. Hamilton's equations in the strictly increasing variable $\theta_2$ are therefore exactly those of $B$. Conversely each segment for $B$ on this graph lifts to one for $H$ after integrating $dt/d\theta_2=1/H_{I_2}$. The second action equation also follows by differentiating $I_2=-B$ along the segment, since the first action and angle terms cancel and $H_{\theta_2}=H_{I_2}B_{\theta_2}$.

## 6. Escape and nonresonance

Choose a small closed ball around zero inside the domain of (7). Take $\eta>0$ so small that every lifted point with $0<J\le\eta$ lies inside this ball, that the preceding graph estimates hold there, and that $J\le\eta$ is inside the neighborhood where the periodic dynamics and its return map are defined. The unstable return germ supplies nonzero initial points at $s=0$ with $J\to0$ whose trajectories reach $J=\eta$ at finite positive times. To see the quantifier explicitly, if all sufficiently small initial points stayed in $J<\eta$ at all forward returns, choosing $\eta$ inside the conjugacy chart with image contained in the original radius-$1/2$ disk would contradict the retained segments of §2. If a trajectory leaves the local chart during a period, it must first reach $J=\eta$ by continuity. Existence up to first hitting follows by compact containment, and a nonzero solution cannot meet zero by uniqueness.

Stop each trajectory at its first such hit. Use $\theta_2=s/2$ on this interval and the covering substitution of §5. All lifted segments lie on $H=0$ and have finite positive elapsed Hamiltonian time by the bounds on $H_{I_2}$. In fact $dt/ds=1/(2H_{I_2})$ lies between $1/4$ and $1$. Their initial points tend to zero since $I_2$ is comparable to $I_1=J/4$. At the final point the squared canonical Euclidean norm is
$$
 2(I_1+I_2)\ge\eta/2 .
$$
Thus a single open ball of radius $\sqrt{\eta/4}$, decreasing $\eta$ beforehand if necessary for compact containment, is exited in positive time from arbitrarily close initial points.

Finally the linearization of (7) consists of the two rotations of signed frequencies $8\alpha$ and $1$. An integer relation $8k_1\alpha+k_2=0$ forces $k_1=0$ by irrationality, then $k_2=0$. This proves all assertions.
