# GEMS — Graph-cut Energy Minimization Suite

![Version](https://img.shields.io/badge/version-0.1.3-00695c)
![C++14](https://img.shields.io/badge/C%2B%2B-14-00599C?logo=cplusplus)
![MATLAB](https://img.shields.io/badge/MATLAB-R2018b%2B-d66b16)
![GNU Octave](https://img.shields.io/badge/Octave-MEX-087da1?logo=octave)
![CMake](https://img.shields.io/badge/CMake-3.16%2B-064f8c?logo=cmake)
![CTest](https://img.shields.io/badge/tests-CTest-136b54)
![GitHub Actions](https://img.shields.io/badge/CI-GitHub_Actions-2088FF?logo=githubactions)
[![License](https://img.shields.io/badge/license-MIT-00695c)](LICENSE)

GEMS minimizes discrete energies by solving a sequence of minimum-cut problems.
The C++14 core is header-only. MATLAB calls it through a single MEX entry point.

**Implementation and licensing.** GEMS independently reimplements the published algorithms to keep the source distributable under the MIT license. No third-party solver source code, in whole or in part, is copied, adapted or bundled here. The papers below describe the underlying methods. Implementation choices and limitations are documented separately.

## Contents

- [Features](#features)
- [MATLAB wrapper](#matlab-wrapper)
- [Requirements and tested versions](#requirements-and-tested-versions)
- [MATLAB quick start](#matlab-quick-start)
- [Potts segmentation on an irregular graph](#potts-segmentation-on-an-irregular-graph)
- [Gaussian denoising on a four-connected grid](#gaussian-denoising-on-a-four-connected-grid)
- [Grid connectivity](#grid-connectivity)
- [Energy terms](#energy-terms)
- [Moves](#moves)
- [Max-flow / min-cut algorithms](#cut-algorithms)
- [Options and diagnostics](#options-and-diagnostics)
- [Custom moves](#custom-moves)
- [C++ quick start](#c-quick-start)
- [Tests and benchmarks](#tests-and-benchmarks)
- [License](#license)
- [References](#references)

## Features

- Signed unary, pairwise and ternary costs from user tables, MATLAB handles or compiled function pointers.
- Binary cuts for submodular terms and ordered threshold graphs for compatible multi-label moves.
- Six CPU algorithms with a common typed network interface and four runtime capacity types.
- Arbitrary site graphs and column-major grids in two or more dimensions.
- Asymmetric pair construction with one initially positive inter-site arc per strictly submodular binary pair.
- Strict energy descent, deterministic default ordering, optional shuffling and cycle diagnostics.
- Cost and partition checks after each cut. Unsupported restrictions raise an error.

## MATLAB wrapper

All public functions and methods use capitalized words. Model fields and option keys are case-sensitive.
The model is a MATLAB handle object. No native handle needs manual deletion.

| File | Role and arguments |
|---|---|
| [GEMS_BuildLib.m](matlab/GEMS_BuildLib.m) | Compile the MEX file for all capacity types. Optional scalar struct with logical field `Debug` (default `false`). |
| [GEMS_Model.m](matlab/GEMS_Model.m) | `GEMS_Model(N,L)` creates a model. `SetUnary`, `SetPairwise` and `SetTernary` replace their respective terms. `Solve(opts)` returns labels, energy and diagnostics. |
| [GEMS.m](matlab/GEMS.m) | Functional interface `GEMS(model,opts)`. Accepts a model object or its `terms` struct. See [options](#options-and-diagnostics). |
| [GEMS_Grid.m](matlab/GEMS_Grid.m) | `GEMS_Grid(shape,c)` returns an M × 2 int32 matrix of pairs. Connectivity level `c` defaults to 0. |
| [GEMS_Mex.cpp](matlab/GEMS_Mex.cpp) | Internal gateway. Validates inputs, builds grid pairs, dispatches the selected numeric type and converts labels to and from MATLAB indexing. |
| [native_costs.hpp](matlab/native_costs.hpp) | Empty registration functions for user-defined C++ callbacks. Recompile after adding a function pointer. |
| [GEMS_Demo.m](matlab/GEMS_Demo.m) | No arguments. Returns a small restored image, its energy and the solver diagnostics. |
| [GEMS_UnitTest.m](matlab/GEMS_UnitTest.m) | No arguments or outputs. Runs model, solver, grid and error-handling checks. |

## Requirements and tested versions

| Component | Minimum target | Tested for this release | Recommended |
|---|---|---|---|
| Native compiler | C++14 with threads | GCC 6.3.0 and 14.2.0, strict C++14 on Linux x86-64 | GCC 14.2 or a recent compatible compiler |
| MATLAB | R2018b (9.5), 64-bit, with a compatible C++14 MEX compiler | MATLAB itself was unavailable locally | R2023a or later with a compiler [supported for that release](https://www.mathworks.com/support/requirements/previous-releases.html) |
| GNU Octave (optional alternative) | No earlier minimum verified. Requires `mkoctfile` and development headers | 9.4.0 with GCC 6.3.0 and 14.2.0, Linux x86-64 | 9.4.0 with matching development files |
| CMake and CTest (native build only) | 3.16 | 3.31.6 | 3.31.6 |

The MATLAB version is a compatibility target. GCC 6.3.x appears in the [R2018b Linux compiler list](https://www.mathworks.com/content/dam/mathworks/mathworks-dot-com/support/sysreq/files/system-requirements-release-2018b-supported-compilers.pdf#page=7). Both compilers passed the native and Octave tests. The MATLAB CI job checks its own installed release. The build flag `-R2018a` selects the [C Matrix API](https://www.mathworks.com/help/matlab/ref/mex.html) used by MATLAB R2018b and later.

## MATLAB quick start

In MATLAB, run `mex -setup C++` if no compiler is configured. From the repository root run

```matlab
addpath(fullfile(pwd,'matlab'))
GEMS_BuildLib()
GEMS_UnitTest()
[u,E,info] = GEMS_Demo();
```

The first call to `GEMS` or `GEMS_Grid` builds a missing MEX file. Rebuild after changing sources, compiler or release.
For debugging use `GEMS_BuildLib(struct('Debug',true))`. When upgrading from 0.1.0, replace the previous MATLAB sources and rebuild. On case-sensitive systems, remove the obsolete files `matlab/gems.m` and `matlab/gems_mex.cpp` if they remain. The two examples below are independent once the MATLAB folder is on the path.

## Potts segmentation on an irregular graph

Two triangles are connected by one edge. Each site has a class $u_p\in\{1,2\}$.
Column $p$ of the matrix $D$ gives its two data costs. The Potts penalty charges $\beta=2$ once for each edge whose endpoints disagree.

$$
E(u)=\sum_{p=1}^{6} D(u_p,p)
+\beta\sum_{(p,q)\in\mathcal N}\mathbf{1}[u_p\ne u_q].
$$

![The seven pairs connect two triangles via sites 3 and 4. The solution assigns sites 1 to 3 to class 1 and sites 4 to 6 to class 2.](docs/images/potts.svg)

```matlab
% One row per undirected edge. The two triangles meet through (3,4).
pairs = [1 2; 1 3; 2 3; 3 4; 4 5; 4 6; 5 6];
D = [0 0 1 5 5 5; 5 5 0 0 0 0];
beta = 2;

% The first and second rows of D correspond to classes 1 and 2.
m = GEMS_Model(6,2);
m.SetUnary(D);
m.SetPairwise(pairs,@(e,a,b) beta*double(a~=b));

% The binary Potts term is submodular, so one cut is sufficient.
[u,E,info] = m.Solve(struct('move','binary','engine','mbk'));
assert(isequal(u,[1;1;1;2;2;2]) && E==3)
```

Site 3 alone prefers class 2. Assigning it to class 1 costs one data unit and leaves just one disagreement, on edge $(3,4)$. The minimum energy is $1+2=3$.

## Gaussian denoising on a four-connected grid

Assume $y_p=u_p+\varepsilon_p$ with independent $\varepsilon_p\sim\mathcal N(0,\sigma^2)$ and gray levels $u_p\in\{1,2,3,4\}$.
The Gaussian negative log-likelihood gives the squared error up to a constant. Anisotropic total variation penalizes jumps across horizontal and vertical pairs.

$$
E(u)=\frac{1}{2\sigma^2}\sum_{p=1}^{12}(u_p-y_p)^2
+\beta\sum_{(p,q)\in\mathcal N_4}|u_p-u_q|.
$$

![Column-major labels on a 3 by 4 grid with 17 edges. The restored image has two columns of ones and two columns of fours.](docs/images/denoising.svg)

```matlab
% One fixed Gaussian noise realization, rounded to two decimals.
% For a new draw use y = repmat([1 1 4 4],3,1) + sigma*randn(3,4).
sigma = 0.6;
beta = 1;
y = [1.00 1.63 4.44 4.43; 1.97 0.28 3.62 3.21; 0.94 1.60 3.99 4.30];
levels = (1:4)';
pairs = GEMS_Grid(size(y),0);             % Four-connected, no wraparound.
m = GEMS_Model(numel(y),numel(levels));
m.SetUnary((levels - y(:)').^2/(2*sigma^2));
m.SetPairwise(pairs,beta*abs(levels - levels'));

% Convex differences on ordered labels admit one exact threshold cut.
opts = struct('move','ordered','engine','grid-cut','shape',size(y), ...
              'connectivity',0,'capacity','double');
[u,E,info] = m.Solve(opts);
restored = reshape(u,size(y));            % Undo the column-major flattening.
assert(isequal(restored,repmat([1 1 4 4],3,1)))
assert(abs(E - 13.80125) < 1e-9)          % For this fixed observation only.
```

There are 8 vertical and 9 horizontal pairs. Only three horizontal pairs cross the restored step, each with a gray-level difference of 3. The data term is 4.80125 and the TV term is 9.

## Grid connectivity

Pass a vector of positive sizes $[n_1,\ldots,n_d]$ with $d\ge2$. The first axis varies fastest. The product must equal the number of sites. Singleton axes are allowed. Each legal pair occurs once with the smaller linear index first. There are no wraparound edges.

| Level `c` | Integer offsets $h$ included | Interior degree in 2D | 3D | 4D |
|---|---|---:|---:|---:|
| 0 | One coordinate changes by one | 4 | 6 | 8 |
| 1 | Every nonzero offset with coordinates −1, 0 or 1 | 8 | 26 | 80 |
| 2 | Primitive offsets up to radius 2 | 16 | 98 | 544 |

For any integer $c\ge1$, use all nonzero directions with $\max_i |h_i|\le c$ and $\gcd(|h_1|,\ldots,|h_d|)=1$.
This convention excludes a longer link along a direction already represented. In 2D, level 2 adds the eight signed permutations of $(1,2)$ and omits $(2,0)$ and $(2,2)$. Counts are smaller near boundaries. At level 1 the interior degree is $3^d-1$, so memory can grow quickly with dimension.

```matlab
% A 4D spatial and temporal domain. Each axis is treated as a grid axis.
shape = [3 4 2 5];
pairs = GEMS_Grid(shape,0);
assert(size(pairs,1)==326)
```

The pair list defines the interactions for every algorithm. For `grid-cut`, set `opts.shape` and use the same level in `opts.connectivity` to configure storage. Changing that option alone cannot add terms. The core uses signed 32-bit site and arc indices and keeps all graphs in memory.

## Energy terms

For sites $\mathcal P$, ordered pairs $\mathcal N$ and triples $\mathcal T$, include any weights directly in the corresponding factors.

$$
E(u)=\sum_{p\in\mathcal P} E_p(u_p)
+\sum_{(p,q)\in\mathcal N} E_{p,q}(u_p,u_q)
+\sum_{(p,q,r)\in\mathcal T} E_{p,q,r}(u_p,u_q,u_r).
$$

MATLAB sites, labels and factor rows start at **1**. The C++ API starts at **0**.
For a struct use `model.n = N` and `model.labels = L`. Each setter replaces one family of factors.

| Factor | Field | Shared table | Per-factor table | MATLAB callback |
|---|---|---|---|---|
| $E_p$ | `unary` | L × 1 | L × N | `@(p,a) D(a,p)` |
| $E_{p,q}$ | `pairwise` | L × L | L × L × M | `@(e,a,b) w(e)*abs(a-b)` |
| $E_{p,q,r}$ | `ternary` | L × L × L | L × L × L × K | `@(f,a,b,c) double(a~=b \|\| b~=c)` |
| Upper bound | `majorant` | L × L | L × L × M | `@(e,a,b) h(e,a,b)` |

- Supply `pairs` as M × 2 and `triples` as K × 3. Site order determines label argument order. Sites within each row must be distinct.
- Omit both sites and costs for an unused family. Missing unaries contribute zero. Use full, real arrays with finite values.
- Function handles return one scalar per query and must be deterministic. For large graphs, dense tables or compiled functions avoid repeated MATLAB calls.
- All costs are user-defined. To register a C++ callback, implement the corresponding signature in [native_costs.hpp](matlab/native_costs.hpp), return its address for a chosen name, rebuild and pass that name as the cost. The registry ships empty. Native functions receive zero-based indices.

**Submodularity.** On a binary restriction write $A,B,C,D$ for the pair costs in order $00,01,10,11$. An exact pair cut requires $A+D\le B+C$. With bit 1 on the sink side, GEMS places $B+C-A-D$ on the single arc $q\to p$ and adjusts the unaries. A zero capacity omits the arc. Reverse residual capacity starts at zero.

For a **ternary** term, fix one bit, for example $r=z$. The two remaining bits must satisfy

$$
E_{p,q,r}(0,0,z)+E_{p,q,r}(1,1,z)
\le E_{p,q,r}(0,1,z)+E_{p,q,r}(1,0,z)
\quad (z=0,1).
$$

Repeat for fixed $p$ and fixed $q$. All six inequalities must hold. An equivalent test in the implementation uses mixed differences. A nonzero cubic term may introduce an auxiliary vertex. For larger domains the threshold construction uses a sufficient test that may reject some representable models. See [cut construction](docs/algorithm.md).

```matlab
% The triple costs one unit unless all three labels agree.
m = GEMS_Model(4,2);
m.SetUnary([0 5 1 4; 4 0 4 0]);
m.SetPairwise([1 2; 2 3; 3 4],@(e,a,b) double(a~=b));
m.SetTernary([1 2 3; 2 3 4],@(f,a,b,c) double(a~=b || b~=c));
[u,E,info] = GEMS(m.terms,struct('move','binary'));
```

## Moves

Set `opts.move` to a name from this table. A cycle visits every step in the chosen schedule.
The descriptions below use zero-based mathematical labels $0,\ldots,L-1$.

| Name | One step |
|---|---|
| `binary` | All sites choose 0 or 1. Requires L = 2. |
| `expansion` | Keep the current label or switch to α. |
| `swap` | Sites currently labeled α or β choose between those two labels. |
| `jump` | Choose $u_p$ or $u_p+k$ when the latter is valid. Both signs are scanned without wrapping. |
| `reverse-jump` | Choose $u_p$ or $k-u_p$ if valid. Scan $k=1,\ldots,2L-3$. |
| `shrink` | α-expansion β-shrink. Current α sites choose α or β. Other sites choose their label or α. All ordered pairs are scanned, including plain expansions. |
| `range-swap` | Sites with current labels in window I may choose any label in I. |
| `range-expansion` | Each site may choose its current label or any label in I. |
| `extended-range` | Sites in I may choose from the padded, clipped window I′. An optional majorant applies to pairs of active sites. |
| `ordered` | All labels at all sites, with one ordered threshold graph. |
| `fusion` | Fuse the current labeling with `opts.proposal` using sorted binary choices. |
| `initial` | Fuse with the unary winner-take-all labeling. Supply a different initial state for a nontrivial step. |
| `custom` | Supply per-site proposals or ordered domains. |

For pairwise absolute differences, the ordered move gives a global minimizer. Potts models usually use expansion or swap. A generic fusion may fail regularity. Invalid restrictions raise an error.

**Range guarantees.** Range expansion and extended range use an exact cut when the restricted factors admit it. For non-Monge pair tables GEMS can use a tight upper bound built from threshold products. This is a GEMS variant of the range neighborhoods. It does not claim the approximation guarantees of a specific paper. A user-supplied extended-range majorant must be Monge, dominate every queried value and touch at the current pair. The original energy decides acceptance. The counter `info.bounded` records affected steps.

```matlab
m = GEMS_Model(4,4);
m.SetUnary(((1:4)'-[1 4 3 1]).^2);
V = min(1,abs((1:4)'-(1:4)));
m.SetPairwise([1 2; 2 3; 3 4],V,abs((1:4)'-(1:4)));
[u,E,info] = m.Solve(struct('move','extended-range','width',2,'padding',1));
```

<a id="cut-algorithms"></a>

## Max-flow / min-cut algorithms

| `opts.engine` | What the implementation does | Paper |
|---|---|---|
| `bk` | Boykov–Kolmogorov grows two search trees with pointer-linked residual arcs. | [Boykov and Kolmogorov, 2004](https://doi.org/10.1109/TPAMI.2004.60) |
| `mbk` | Runs the same tree search with compact indices and consecutive reverse arcs. | [Jensen et al., 2023, MBK](https://doi.org/10.1109/TPAMI.2022.3170096) |
| `mbk-r` | Packs outgoing arcs by vertex and stores their reverse indices. | [Jensen et al., 2023, MBK-R](https://doi.org/10.1109/TPAMI.2022.3170096) |
| `liu-sun` | Solves indexed blocks and merges adjacent regions in parallel, reusing residual capacities. | [Liu and Sun, 2010](https://doi.org/10.1109/CVPR.2010.5539898) |
| `eibfs-i-nr` | Uses incremental breadth-first search with excess discharge and indexed arcs without reordering. | [Goldberg et al., 2015](https://renatowerneck.wordpress.com/wp-content/uploads/2016/06/ghkktw15-eibfs.pdf) and [Jensen et al., 2023](https://doi.org/10.1109/TPAMI.2022.3170096) |
| `grid-cut` | Uses implicit grid offsets and sparse overflow arcs. Multiple workers enable parallel merging. | [Jamriška et al., 2012](https://dcgi.felk.cvut.cz/home/sykorad/Jamriska12-CVPR.pdf) and [Liu and Sun, 2010](https://doi.org/10.1109/CVPR.2010.5539898) |

All six run on the CPU. Names identify algorithm families and storage layouts. GEMS uses its own implementation choices, including the excess discharge policy and the N-dimensional grid layout. The grid implementation is independent of the GridCut product. No external solver or license key is required.

## Options and diagnostics

Pass a scalar struct to `m.Solve(opts)` or `GEMS(model,opts)`. Omitted fields use their defaults. Choose the **move** to define the allowed label changes and the **engine** to compute the resulting cut.

| Field | Default | Effect and admissible values |
|---|---|---|
| `move` | `'expansion'` | Select one [move schedule](#moves). Use `'binary'` when each site has two labels, or `'ordered'` for compatible ordered costs. |
| `engine` | `'mbk'` | Select a [cut algorithm](#cut-algorithms). Different algorithms can return different labels in a tie. |
| `capacity` | `'double'` | Store capacities as `'double'`, `'single'`, `'int32'` or `'int64'`. Integer modes require integral costs. Choose a type large enough for accumulated capacities. |
| `initial` | Unary minimizers | Supply N labels in 1:L to start from a given labeling. By default the smallest minimizing label wins each tie, including 1 when no unary is supplied. |
| `order` | `'forward'` | Visit steps in their defined order, in reverse (`'backward'`) or in a fresh permutation each cycle (`'shuffle'`). |
| `seed` | 120 | Initialize the shuffle generator with an integer from 0 to 2147483647. Reuse it to repeat an order on the same build. |
| `maxCycles` | 0 | Stop after a complete cycle without strict improvement. A positive integer also stops after that many cycles. |
| `threads` | 1 | Upper limit on concurrent workers, 1–1024. Applies to `liu-sun` and `grid-cut`. One worker executes serially. |
| `blocks` | 16 | Split the network into at most this many initial regions for merging. Range 1–65536. Applies to `liu-sun` and multithreaded `grid-cut`. |
| `shape` | Empty | Required by `grid-cut`. Provide at least two positive integer extents with product N in MATLAB axis order. |
| `connectivity` | 0 | Set the nonnegative [grid level](#grid-connectivity) used for implicit offsets. Build the actual interactions with `GEMS_Grid(shape,c)` and pass them to `SetPairwise`. |
| `jump` | 0 | For `jump`, try both signs of every magnitude from 1 to L−1. Set a single magnitude in that interval to restrict the search. Out-of-range proposals leave the site fixed. |
| `width` | 2 | For the three range moves, use windows of this many consecutive labels, from 2 to L. |
| `padding` | 1 | For `extended-range`, allow sites in the window to choose up to this many extra labels on each side. A nonnegative integer, clipped to the alphabet. |
| `proposal` | Empty | Required by `fusion`. Supply N labels in 1:L. Each site can keep its own label or use its proposed label. |
| `custom` | Empty | Required for `move='custom'`. Provide a MATLAB function handle returning proposals or admissible label lists, as described below. |
| `steps` | 1 | Number of custom callback steps per cycle. A positive integer. The step index ranges from 1 to this value. |

The result `u` is an N × 1 double column of one-based labels. `E` is the original objective, returned as int64 for integer capacities and double otherwise. Equal-energy candidates leave the labeling unchanged.

| Field of `info` | Interpretation |
|---|---|
| `version` | Version string of the loaded MEX binary. Rebuild if it differs from the sources. |
| `cycles` | Number of complete visits to the schedule. |
| `attempts` | Total number of candidate moves computed across all cycles. |
| `accepted` | Number of candidates that strictly lowered the original energy. |
| `bounded` | Number of steps that actually used a modified upper bound for at least one pair. |
| `history` | Row vector containing the initial energy followed by the energy after each cycle. |
| `converged` | Logical true after a stationary cycle or a completed binary solve. False if a cycle cap stopped the search while it was improving. |

For a local move schedule, convergence concerns the proposals just tested. It gives no general global optimality guarantee.

## Custom moves

A custom move specifies **which labels each site may take together in the next optimization**.
Given current labels $u$ and a step index $k$, choose an ordered list $S_p(u,k)$ at each site. Each list must contain $u_p$. GEMS solves the restriction

$$
v^\star\in\underset{v\in\prod_{p\in\mathcal P} S_p(u,k)}{\arg\min}\ E(v).
$$

This is one joint optimization across sites. A singleton list fixes a site. Two choices give a binary decision. Longer ordered lists use threshold variables. GEMS accepts the candidate only if $E(v^\star)<E(u)$.

**Example — an expansion inside a mask.** Consider a five-site chain, three labels and observations $y=(1,2,3,2,1)$. Start at $u=(1,1,1,1,1)$. Only sites 2, 3 and 4 may switch to 2. Thus $S_1=S_5=\{1\}$ and $S_2=S_3=S_4=\{1,2\}$ on the first step. The energy is

$$
E(v)=\sum_{p=1}^5(v_p-y_p)^2+\sum_{p=1}^4 |v_{p+1}-v_p|.
$$

![The outer sites stay fixed at 1. The three inner sites choose between 1 and 2, then all switch to 2.](docs/images/custom.svg)

```matlab
% A chain with fixed endpoints and arbitrary alternatives inside the mask.
y = [1 2 3 2 1];
m = GEMS_Model(5,3);
m.SetUnary(((1:3)' - y).^2);
m.SetPairwise([1 2; 2 3; 3 4; 4 5],abs((1:3)' - (1:3)));

% Returning u(p) fixes that site. Other sites are offered label 2.
o = struct('move','custom','initial',ones(5,1),'steps',1);
o.custom = @(u,k) [u(1); 2; 2; 2; u(5)];
[v,E,info] = m.Solve(o);
assert(isequal(v,[1;2;2;2;1]) && E==3)
assert(isequal(info.history,[6 3 3]))
```

The first cut considers all eight combinations of the three interior bits. The optimum pays 1 for the central data mismatch and 2 for the two boundary jumps. The next cycle makes no change.

The callback receives a double column `u` and the one-based step index `k`. It can return either of the following.

- **Numeric vector** of N proposals $z_p$. The ordered choices are $(u_p,z_p)$, collapsed to one choice when equal. With `steps=L`, returning `k*ones(size(u))` reproduces an expansion schedule.
- **Cell array** of N nonempty lists of labels in 1:L. Include the current label in each list. The order controls the threshold encoding. The following code allows all three labels inside the same mask.

```matlab
% Continue with the model and initial labels above.
o.custom = @(u,k) {u(1); 1:3; 1:3; 1:3; u(5)};
[v,E,info] = m.Solve(o);
assert(E==3)
```

Every restricted pair and triple must pass the representability checks in [Energy terms](#energy-terms). In particular, reversing the choice order at only one endpoint can break submodularity. Incompatible custom domains raise an error.

## C++ quick start

Configure the native tests, demo and optional benchmark from the repository root.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=14 -DGEMS_BENCHMARK=ON
cmake --build build --config Release --parallel 2
(cd build && ctest -C Release --output-on-failure)
```

To use GEMS in a parent project, add `add_subdirectory(GEMS)` and link your target with `target_link_libraries(app PRIVATE GEMS::gems)`.

**What the program solves.** Three binary sites form a chain $(0,1),(1,2)$. The two outer sites prefer label 0. The middle site prefers label 1. Each disagreeing edge costs one unit and the triple costs one more if its labels are not all equal. The binary objective is

$$
E(u)=4u_0+2(1-u_1)+4u_2+[u_0\ne u_1]+[u_1\ne u_2]+[u_0,u_1,u_2\text{ are not all equal}].
$$

```cpp
#include <gems/gems.hpp>
#include <iostream>

int main() {
    gems::Energy<int> e(3, 2);                   // Three sites, labels 0 and 1.
    e.set_unary({0, 4, 2, 0, 0, 4});            // Two costs per site.
    e.set_pairs({{0, 1}, {1, 2}}, {0, 1, 1, 0}); // Shared disagreement table.
    e.set_triples({{0, 1, 2}}, {0, 1, 1, 1, 1, 1, 1, 0});

    gems::Options options;
    options.move = gems::Move::Binary;           // Solve the full binary model.
    options.flow.engine = gems::Engine::MBK;
    const auto r = gems::minimize(e, options);
    for (int label : r.labels)
        std::cout << label << ' ';
    std::cout << "energy = " << r.energy << '\n';
    return r.converged && r.labels == gems::Labels{0, 0, 0} && r.energy == 2 ? 0 : 1;
}
```

The unary minimizers give $(0,1,0)$ with total cost 3. The cut selects $(0,0,0)$ with cost 2, paid entirely at the middle site. Either outer site switching to 1 would already cost 4.

C++ table setters own their values. The first label index varies fastest, then the remaining labels, then the factor index. C++ callbacks take zero-based indices. Assign a function pointer or lambda to `unary`, `pairwise` or `ternary`.
For a custom schedule set `options.move = gems::Move::Custom` and supply `options.custom` with signature `gems::Domains(const gems::Labels&, int)`.
For direct max-flow, create a `gems::Network<C>`, add `terminals(p,source,sink)` and `edge(p,q,forward,backward)`, then call `gems::maxflow(network,flowOptions)` to get the cut value and sink-side mask.

## Tests and benchmarks

[Native tests](tests/test.cpp) compare cut and energy values with exhaustive enumeration. [Wrapper tests](matlab/GEMS_UnitTest.m) cover cost tables, handles, all six algorithms, the four capacity types, grids, moves and invalid inputs. See the [validation record](docs/validation.md).

On a single-configuration CMake build run the following from the repository root.

```sh
./build/gems_demo
./build/gems_bench 128 1 1
./build/gems_bench 24 24 1
```

Benchmark arguments are side length, depth and connectivity **level**. The first run uses eight neighbors in 2D and the second uses 26 in 3D. Each row reports the median of five runs after a warm-up. Input generation is excluded. The benchmark checks the energy across algorithms.
See [CONTRIBUTING.md](CONTRIBUTING.md) for version increments and [CHANGELOG.md](CHANGELOG.md) for release history.

## License

[MIT](LICENSE). You may use, modify, distribute and sell copies while retaining the copyright and permission notice. The software is provided without warranty. The license covers the code in this repository.

## References

1. Y. Boykov and V. Kolmogorov. *An Experimental Comparison of Min-Cut/Max-Flow Algorithms for Energy Minimization in Vision*. IEEE TPAMI, 2004.
2. J. Liu and J. Sun. [Parallel Graph-Cuts by Adaptive Bottom-Up Merging](https://doi.org/10.1109/CVPR.2010.5539898). CVPR, 2010.
3. O. Jamriška, D. Sýkora and A. Hornung. [Cache-efficient Graph Cuts on Structured Grids](https://dcgi.felk.cvut.cz/home/sykorad/Jamriska12-CVPR.pdf). CVPR, 2012.
4. A. V. Goldberg, S. Hed, H. Kaplan, P. Kohli, R. E. Tarjan and R. F. Werneck. [Faster and More Dynamic Maximum Flow by Incremental Breadth-First Search](https://renatowerneck.wordpress.com/wp-content/uploads/2016/06/ghkktw15-eibfs.pdf). ESA, 2015.
5. P. M. Jensen, N. Jeppesen, A. B. Dahl and V. A. Dahl. [Review of Serial and Parallel Min-Cut/Max-Flow Algorithms for Computer Vision](https://doi.org/10.1109/TPAMI.2022.3170096). IEEE TPAMI, 2023.
6. V. Kolmogorov and R. Zabih. *What Energy Functions Can Be Minimized via Graph Cuts?* IEEE TPAMI, 2004.
7. Y. Boykov, O. Veksler and R. Zabih. *Fast Approximate Energy Minimization via Graph Cuts*. IEEE TPAMI, 2001.
8. O. Veksler. *Efficient Graph-Based Energy Minimization Methods in Computer Vision*. PhD thesis, Cornell University, 1999.
9. M. Schmidt and K. Alahari. *Generalized Fast Approximate Energy Minimization via Graph Cuts: Alpha-Expansion Beta-Shrink Moves*. UAI, 2011.
10. H. Ishikawa. *Exact Optimization for Markov Random Fields with Convex Priors*. IEEE TPAMI, 2003.
11. M. P. Kumar, O. Veksler and P. H. S. Torr. *Improved Moves for Truncated Convex Models*. JMLR, 2011.
12. O. Veksler. *Multi-label Moves for MRFs with Truncated Convex Priors*. IJCV, 2012.
13. R. Hartley and T. Ajanthan. [Generalized Range Moves](https://arxiv.org/abs/1811.09171), 2018.
14. V. Lempitsky, C. Rother, S. Roth and A. Blake. *Fusion Moves for Markov Random Field Optimization*. IEEE TPAMI, 2010.

---

Made with love - Copyright 2026 ❤️
