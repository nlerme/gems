# Cut construction and guarantees

## Binary encoding

A bit is 1 on the sink side. An arc from p to q therefore costs
$w(1-x_p)x_q$. Terminal links encode linear terms after subtraction of a constant.
For a pair of labels at each endpoint, let $A,B,C,D$ be the costs in order 00, 01, 10, 11.
The coefficient of $xy$ is $A+D-B-C$. It must be nonpositive for an exact cut in that ordering.
Let $c=A+D-B-C$. The asymmetric identity
$$
cxy=cx+(-c)x(1-y)
$$
places a single forward capacity $-c$ on the arc $q\to p$ when $c<0$.
Its reverse residual capacity starts at zero. The complete pair contributes
$A+(C-A+c)x+(B-A)y+(-c)x(1-y)$. The solver aggregates the two linear
coefficients with the unaries and omits the constant. When $c=0$ the two
sites need no connecting arc. Evaluate the original terms to recover the full energy.
The same identity applies to mixed threshold products and links to auxiliary bits.

A binary triple expands uniquely into constant, linear, pair and cubic terms.
For $x,y,z,h$ in $\{0,1\}$ the two identities used for cubic terms are

$$
-xyz=\min_h h(2-x-y-z),
$$

$$
xyz=xy+xz+yz+\min_h h(1-x-y-z).
$$

Each nonzero cubic coefficient creates one auxiliary bit. After positive cubic contributions have been added to the three pair coefficients, all remaining pair coefficients must be nonpositive. This is equivalent to regularity on all six binary slices of a binary triple. A fixed endpoint reduces the arity automatically.

## Ordered restrictions

At site p, enumerate the allowed labels in their chosen order. For an index j in that list, the threshold bits are $x_i=[j\ge i]$ for $i=1,\ldots,m_p-1$. The hard arc from i to i+1 forbids a zero followed by a one. The all-zero and all-one chains are feasible. Their cheaper normalized cut cost is an upper bound B. Integer chains use B+1, floating chains use 2B+1. If this exceeds the chosen capacity range, select a wider type.

A discrete telescoping sum gives all first, pairwise and third mixed differences. For a pair table the second differences must be nonpositive (Monge property). For an ordered triple GEMS applies the cubic construction to each threshold triple. This is a sufficient test for the implemented encoding. Some multi-label triples need other encodings. Each factor is checked separately, so a cancellation between different nonregular factors is outside this interface.

The graph needs at most one threshold vertex per additional choice, one auxiliary per nonzero cubic coefficient, and a linear number of ordering links. The grid backend reserves at least N slots to preserve spatial indexing. For a maximum domain size m, arbitrary dense pair and triple tables require up to order $m^2$ and $m^3$ work per factor respectively. Prefer short ranges or binary moves for large alphabets.

## Range surrogates

Range swap always uses the exact restriction. In range expansion and extended range, first try the true pair potentials unless an explicit extended-range majorant is supplied. When a positive mixed difference c occurs, bound $cxy$ by $cx$ if the current x is zero or the current y is one. Otherwise bound it by $cy$. Both linear bounds dominate $cxy$ and the selected one is tight at the current state. The resulting move minimizes a submodular upper bound. This rule depends on the ordering of the factor endpoints.

With a supplied extended-range majorant, the code checks domination, equality at the current pair and the Monge condition on the proposed domains of active pairs. It evaluates edges to fixed neighbors using their true cost. The checks concern the current restriction. Ternary terms always follow the exact construction. The returned energy is computed from the original factors, including constants, before strict acceptance. The last cycle can be stationary for the surrogate while a better solution exists in the exact neighborhood.

## Engines and parallel execution

BK, MBK and MBK-R share the tree growth, augmentation and orphan adoption implementation. They use pointer-linked, index-linked and packed residual arcs respectively. An arc pair in the indexed layout has consecutive indices. The packed layout has a separate reverse index. The excess BFS backend uses alternating search levels and repairs trees as it discharges excesses. Its balance-based push policy is a GEMS implementation variant.

Liu–Sun starts with disjoint intervals of vertex indices. Each block solves the induced problem with external edges temporarily disabled. The resulting flows together are feasible for their union. In each round, adjacent blocks with more tree disagreements get priority. Workers process disjoint merges, reuse residual capacities and rebuild search trees. The final block contains every vertex and edge. The grid engine uses the same merge strategy when multiple workers are requested. Its slots store residual capacities for linear neighbor offsets, with occupancy bits and an indexed overflow list. It does not impose a new neighborhood on the supplied pair list.

After solving, a search from vertices with positive residual balances identifies the source side. The code checks that no deficit remains reachable and compares the original cut cost to the residual bound. Floating checks use a scale-dependent tolerance. Equal optima can have different labelings. An accepted multi-label move must strictly improve the original objective.

## Grid directions

Both the MATLAB pair generator and the native grid storage use `GridShape`.
Level 0 contains the unit axes. At level c >= 1 the maximum absolute coordinate
is at most c and the greatest common divisor of the coordinates is 1. Only
offsets whose highest nonzero component is positive are enumerated. The source
box is clipped before translation, so every valid pair appears once. Singleton
axes can be skipped without changing column-major indices.

The grid engine uses at most 32 directed slots per site. It stores all additional
arcs in an indexed overflow list, including long links, parallel edges and
auxiliary arcs. The same list can hold the full network when the dense slots
would waste space or exceed the index limit. The limit on fast slots does not
limit the number of neighbors.

## Numerical and operational limits

- Use finite, deterministic terms. In the C++ API, return the declared scalar type. MATLAB numeric values are checked at conversion. Fractional costs are rejected for integer capacities.
- Graph and arc indices are signed 32-bit integers. Each paired residual capacity sum, terminal imbalance and hard-link capacity must fit the scalar type. The most negative signed integer is excluded from capacity conversion. Arithmetic uses long double intermediates. Keep integer intermediates and totals inside the exact integer range of that type and signed 64-bit totals. Some platforms implement long double with 53 bits of precision.
- Floating-point regularity tests are strict. Roundoff near zero can lead to rejection. Prefer well-scaled integer costs for exact comparisons. No automatic quantization is performed.
- All graphs fit in RAM. The energy builder materializes a network before converting it to the selected residual layout. Parallel subproblems share this allocation. Every move starts a fresh network.
- Advancing through a finite deterministic move schedule with strict descent terminates. A custom generator must use a stable schedule if convergence is to have this interpretation.
