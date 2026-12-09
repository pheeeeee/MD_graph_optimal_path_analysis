# Methods

Every quantity is computed separately in the graph of each time window. Notation: window graph
$G_w=(V,E_w)$ with nodes $V=\{0,\dots,N-1\}$ and edges $E_w$; edge $e=\{u,v\}$ carries a generalized correlation
$0<r_e<1$. Sources $\mathcal S\subset V$ and targets $\mathcal T\subset V$ are disjoint. A run has $K$ windows.

## 1. Optimal paths — `optimal_paths`

Edge length $\ell_e=-\ln r_e$ (`length="neg_ln_gc"`) or $\ell_e=1$ (`length="unit"`, the *hop* graph: contacts only).
A path $p=(v_0,\dots,v_n)$ from $s=v_0$ to $t=v_n$ uses edges $\{v_{i-1},v_i\}\in E_w$ and distinct nodes; its length is

$$L_w(p)=\sum_{i=1}^{n}\ell_{v_{i-1}v_i}=-\ln\prod_{i=1}^{n}r_{v_{i-1}v_i}.$$

The distance is $d_w(s,t)=\min_p L_w(p)$ (Dijkstra) and the optimal paths are those with $L_w(p)=d_w(s,t)$; with
$\ell=-\ln r$ an optimal path maximizes the product of correlations along it. Pairs without a path
($d_w=\infty$) are reported with a reason (source without edges, target without edges, different component) and
excluded from averages. The reachable pairs are $P_w=\{(s,t)\in\mathcal S\times\mathcal T: d_w(s,t)<\infty\}$.

## 2. Equally short paths

Two lengths in a window graph are equal if they differ by at most $\tau\max(1,D)$, where $D$ is the largest
source–target distance of that graph (`tol` $=\tau$, default $10^{-9}$, at most $10^{-6}$). The tolerance only absorbs
floating-point rounding of equal lengths, and this one value is used for every comparison in the graph (counting
from a source or from a target, the on-path test below, knockouts), so a near-tie is decided the same way wherever it
is met. An edge no longer than the tolerance (GC within about $\tau$ of 1) makes equally short paths undefined, and
the analyses stop with an error; as a further check, the counts from the two ends of every pair must agree. The
number of optimal paths from $s$ is counted exactly (Python integers), in order of increasing $d(s,\cdot)$:

$$\sigma(s,s)=1,\qquad \sigma(s,v)=\sum_{u:\ \{u,v\}\in E_w,\ d(s,u)+\ell_{uv}=d(s,v)}\sigma(s,u).$$

The fraction of optimal $s$–$t$ paths through node $v$ is

$$f_w(v;s,t)=\begin{cases}\sigma(s,v)\,\sigma(v,t)/\sigma(s,t) & \text{if } d(s,v)+d(v,t)=d(s,t),\\ 0 & \text{otherwise.}\end{cases}$$

A *representative path* per pair is drawn uniformly among the $\sigma(s,t)$ optimal paths (walking back from $t$,
predecessor $u$ of $v$ is chosen with probability $\sigma(s,u)/\sigma(s,v)$) with
`random.Random(f"{seed}:{length}:{window}:{s}:{t}")`. Statistics use $f_w$, never the representative path, except
route strings (Section 6).

## 3. Source–target betweenness — `source_target_betweenness`

$$B_w(v)=\frac{1}{|P_w(v)|}\sum_{(s,t)\in P_w(v)}f_w(v;s,t),\qquad P_w(v)=\{(s,t)\in P_w: v\notin\{s,t\}\}.$$

Over a run, $B(v)=\frac1K\sum_w B_w(v)$; it is undefined (NaN) if $P_w(v)$ is empty in some window.

## 4. Shuffle tests — `shuffle_test`

For window $w$ and shuffle $m=1,\dots,M$, a permutation $\pi^{(m)}_w$ of $E_w$ assigns the lengths anew,
$\ell^{(m)}_e=\ell_{\pi^{(m)}_w(e)}$: the contacts and the set of lengths are kept, which contact carries which
length is random. *Plain*: $\pi$ is uniform over all permutations of $E_w$. *Stratified* (`edge_classes`): $\pi$ is
uniform within each class of edges, e.g. $E_w^{\mathrm{inter}}$ (nodes in different parts) and
$E_w^{\mathrm{intra}}$ (same part). The generator is
`numpy.random.Generator(PCG64(SeedSequence([seed, crc32(key), w, m])))`, with `key` the name of the run; plain:
`permutation(|E_w|)`; stratified: `permutation` of each class in sorted class order. A shuffled graph in which every
shortest path from a source is unique is counted along those paths; other shuffled graphs, and the observed graphs,
are counted exactly (Section 2).

With $B^{(m)}(v)=\frac1K\sum_w B^{(m)}_w(v)$:

$$\bar B(v)=\frac1M\sum_m B^{(m)}(v),\quad \mathrm{SD}(v)=\Big[\tfrac{1}{M-1}\sum_m\big(B^{(m)}(v)-\bar B(v)\big)^2\Big]^{1/2},\quad z(v)=\frac{B^{\mathrm{obs}}(v)-\bar B(v)}{\mathrm{SD}(v)},$$

$$p_{\mathrm{high}}(v)=\frac{1+\#\{m: B^{(m)}(v)\ge B^{\mathrm{obs}}(v)\}}{M+1},\qquad
p_{\mathrm{low}}(v)=\frac{1+\#\{m: B^{(m)}(v)\le B^{\mathrm{obs}}(v)\}}{M+1},$$

values within `eps` ($10^{-12}$) counting as equal; $z$ is undefined when $\mathrm{SD}=0$. The same statistics are
given per window. For every pair, the observed $d_w(s,t)$ is compared with $d^{(m)}_w(s,t)$ (equal within the tie
tolerance of the observed graph; every shuffled graph uses its own tolerance for its paths):

$$p_{\mathrm{shorter}}=\frac{1+\#\{m: d^{(m)}_w\le d_w\}}{M+1},\qquad p_{\mathrm{longer}}=\frac{1+\#\{m: d^{(m)}_w\ge d_w\}}{M+1}.$$

$p$-values are per node or pair and not corrected for multiple testing.

## 5. Router knockout — `router_knockout`

For a node $x\notin\mathcal S\cup\mathcal T$, $G^{(-x)}_w$ is the graph without $x$ and its edges, and

$$\Delta_w(x;s,t)=d^{(-x)}_w(s,t)-d_w(s,t)\ \ge 0,$$

set to 0 when within the tie tolerance (Section 2); $\Delta_w>0$ exactly when every optimal $s$–$t$ path passes through $x$
($f_w(x;s,t)=1$), and the product of correlations along the best route drops by $e^{-\Delta_w}$. Pairs with
$d^{(-x)}_w=\infty$ are counted as disconnected: $N^{\mathrm{disc}}_w(x;g)$ pairs of target group $g$. For group $g$,

$$\bar\Delta_w(x;g)=\frac{1}{|P^g_w(x)|}\sum_{(s,t)\in P^g_w(x)}\Delta_w(x;s,t),\qquad
P^g_w(x)=\{(s,t)\in P_w(x): t\in\mathcal T_g,\ d^{(-x)}_w(s,t)<\infty\}.$$

Only nodes on at least one optimal path of a window are removed (one at a time); for the others $\Delta_w=0$ and
$N^{\mathrm{disc}}_w=0$. Run values are means over the $K$ windows: $N^{\mathrm{disc}}$ over all of them, and
$\bar\Delta$ over the windows in which at least one pair of the group keeps a path (a window is left out when the
group has no pair with a path, or when $x$ disconnects all of them; the number of windows used is reported).

## 6. Domain-level routes — `domain_routes`

With a domain map $\lambda:V\to\mathcal D$, the route of a path is its domain sequence with consecutive repeats
merged, $R(p)=(D_1,\dots,D_k)$, $D_j\ne D_{j+1}$; route shares use the representative path of each pair:

$$F_w(R)=\frac{1}{|P_w|}\sum_{(s,t)\in P_w}\mathbf 1[R(p_w(s,t))=R].$$

The domain occupancy counts every optimal path exactly: $U_w(D;s,t)=\sum_{v:\lambda(v)=D}f_w(v;s,t)$.

Entry modules: nodes of a region carry module labels (e.g. the CD3 dimers); sources lie outside the region and
targets inside it.
$\tilde\sigma(s,v)$ counts the optimal $s$–$v$ paths whose nodes before $v$ lie outside the region (the recursion of
Section 2 restricted to predecessors outside the region). The share of optimal $s$–$t$ paths that first enter the
region through module $M_j$ is

$$Q_w(M_j;s,t)=\sum_{v\in M_j,\ d(s,v)+d(v,t)=d(s,t)}\frac{\tilde\sigma(s,v)\,\sigma(v,t)}{\sigma(s,t)};$$

since $t$ lies in the region, the integer numerators sum to $\sigma(s,t)$ (checked). Shares and occupancies are
averaged over the reachable pairs of each target group and then over windows (windows without such pairs are left
out).
