# GEMS — Graph-cut Energy Minimization Suite

![Version](https://img.shields.io/badge/version-0.1.0-00695c)
![C++17](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus)
![MATLAB](https://img.shields.io/badge/MATLAB-MEX-d66b16)
![GNU Octave](https://img.shields.io/badge/Octave-MEX-087da1?logo=octave)
![CMake](https://img.shields.io/badge/CMake-3.16%2B-064f8c?logo=cmake)
![CTest](https://img.shields.io/badge/tests-CTest-136b54)
![GitHub Actions](https://img.shields.io/badge/CI-GitHub_Actions-2088FF?logo=githubactions)
[![License](https://img.shields.io/badge/license-MIT-00695c)](LICENSE)

GEMS minimizes discrete energies by solving a sequence of minimum-cut problems.
Choose the move, residual network layout and capacity type independently.
The C++17 core is header-only. MATLAB calls it through a single MEX entry point.

## Contents

- [Features](#features)
- [MATLAB quick start](#matlab-quick-start)
- [Energy terms](#energy-terms)
- [Moves](#moves)
- [Flow engines](#flow-engines)
- [Options and diagnostics](#options-and-diagnostics)
- [Custom moves](#custom-moves)
- [C++ quick start](#c-quick-start)
- [Tests and benchmarks](#tests-and-benchmarks)
- [License](#license)
- [References](#references)

## Features

- Signed unary, pairwise and ternary costs from dense tables, compiled function pointers or MATLAB function handles.
- Exact binary cuts on regular terms. Ordered threshold cuts for compatible multi-label restrictions.
- Six CPU backends with the same typed network interface, including parallel block merging.
- Four capacity types selectable at run time in MATLAB.
- Arbitrary site graphs and helpers for 2D and 3D grids.
- Strict energy descent, deterministic default ordering, optional shuffling and cycle diagnostics.
- Cost and partition checks after each cut. A failed representability check raises an error.

## MATLAB quick start

From the repository root, configure a C++17 compiler using `mex -setup C++` if needed.

```matlab
addpath(fullfile(pwd,'matlab'))
GEMS_BuildLib
GEMS_UnitTest
[u,E,info] = GEMS_Demo();
```

The first call to `gems` builds a missing MEX file automatically. Run
`GEMS_BuildLib` again after editing C++ sources or switching compilers.
For a debug build use `GEMS_BuildLib(struct('Debug',true))`.
GNU Octave uses the same commands with its development package and `mkoctfile`.

A complete four-label denoising example follows. The label index is the pixel value in this example.

```matlab
y = [1 1 4 4; 1 2 4 4; 2 2 3 4];
m = GEMS_Model(numel(y),4);
m.setUnary(2*((1:4)' - y(:)').^2);
m.setPairwise(GEMS_Grid(size(y),4),'tv');

opts = struct('move','ordered','engine','mbk','capacity','int32');
[u,E,info] = m.solve(opts);
image = reshape(u,size(y));
assert(E == 11)
```

The handle object owns a MATLAB struct. No persistent C++ object needs manual deletion.
The equivalent functional API is `[u,E,info] = gems(m.terms,opts)`.
These are GEMS calls. Existing GCO scripts need their call names and data layouts adapted.

## Energy terms

For site labels $u_p$, GEMS evaluates

$$
E(u)=\sum_p D_p(u_p)+\sum_{e=(p,q)}V_e(u_p,u_q)+\sum_{f=(p,q,r)}T_f(u_p,u_q,u_r).
$$

MATLAB sites, labels and factor rows start at **1**. The C++ API starts at **0**.
Use `model.n = N` and `model.labels = L` with these optional fields.

| Field | Shared table | Per-factor table | MATLAB callback |
|---|---|---|---|
| `unary` | L × 1 | L × N | `@(p,a) D(a,p)` |
| `pairwise` | L × L | L × L × M | `@(e,a,b) w(e)*abs(a-b)` |
| `ternary` | L × L × L | L × L × L × K | `@(f,a,b,c) double(a~=b || b~=c)` |
| `majorant` | L × L | L × L × M | `@(e,a,b) h(e,a,b)` |

- Supply `pairs` as M × 2 and `triples` as K × 3. The order of the sites determines the order of the label arguments. Distinct factors may share sites. Each row must contain distinct sites.
- Omitted unary terms contribute zero. Omit both the sites and the cost for an unused factor family. Use full, real arrays. Only queried callback or table entries are evaluated.
- For a regular grid, `GEMS_Grid([rows cols],8)` or `GEMS_Grid([rows cols depth],26)` enumerates each pair once in MATLAB linear indexing order. Supported connectivities are 4, 8, 6, 18 and 26.
- Function handles are evaluated on demand on the calling thread. They must be deterministic and side-effect free. Scalar MATLAB callbacks can dominate large runs. Tables and compiled callbacks avoid crossing the MATLAB boundary for each cost.
- Select a compiled function pointer by its registered name. The built-ins are `'zero'` for unary terms, `'tv'` and `'potts'` for pairs, and `'disagreement'` for triples. Add a function and its name to [native_costs.hpp](matlab/native_costs.hpp), then rebuild. Compiled functions take zero-based indices. No raw address is passed through a MATLAB number.

A mixed model can use all three representations together.

```matlab
m = GEMS_Model(4,2);
m.setUnary([0 5 1 4; 4 0 4 0]);
m.setPairwise([1 2; 2 3; 3 4],@(e,a,b) double(a~=b));
m.setTernary([1 2 3; 2 3 4],'disagreement');
opts = struct('move','binary','engine','grid-cut','shape',[2 2], ...
              'neighbors',8,'threads',2,'capacity','double');
[u,E,info] = m.solve(opts);
```

A binary pair is regular if $V_{00}+V_{11}\le V_{01}+V_{10}$.
For a binary triple this test must hold on every two-variable slice obtained by fixing one variable.
The checks apply to the **restricted factors of each move**. For larger domains the mixed-difference construction imposes a sufficient test that can reject some representable models.
See [Cut construction](docs/algorithm.md) for formulas, memory costs and limitations.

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
m.setUnary(((1:4)'-[1 4 3 1]).^2);
V = min(1,abs((1:4)'-(1:4)));
m.setPairwise([1 2; 2 3; 3 4],V,'tv');
[u,E,info] = m.solve(struct('move','extended-range','width',2,'padding',1));
```

## Flow engines

| `opts.engine` | Implementation in GEMS |
|---|---|
| `bk` | Boykov–Kolmogorov search trees and pointer-linked residual arcs |
| `mbk` | The same tree algorithm with compact indices and paired reverse arcs |
| `mbk-r` | Contiguous outgoing arcs with explicit reverse indices |
| `liu-sun` | Indexed local cuts followed by adaptive parallel bottom-up merging |
| `eibfs-i-nr` | Excesses incremental breadth-first search, indexed arcs without packing |
| `grid-cut` | Implicit neighbor offsets, occupancy masks, sparse extra arcs and optional parallel merging |

These are independent implementations. The names identify algorithm families and layouts.
In particular, `grid-cut` is GEMS code, independent of the GridCut product.
No external solver library or license key is required.
The grid backend needs `opts.shape`. Pair lists still define the energy. The shape and connectivity control storage.
Long-range, duplicate and auxiliary arcs can use additional storage. All engines run on the CPU.

## Options and diagnostics

| Option | Default | Meaning |
|---|---|---|
| `engine`, `move` | `'mbk'`, `'expansion'` | Backend and neighborhood |
| `capacity` | `'double'` | `'int32'`, `'int64'`, `'single'` or `'double'`, without recompilation |
| `initial` | unary minimum | N labels, smallest index wins unary ties |
| `order`, `seed` | `'forward'`, 120 | Forward, `'backward'` or `'shuffle'` per cycle |
| `maxCycles` | 0 | Run until no strict improvement. A positive integer caps the cycles. |
| `threads`, `blocks` | 1, 16 | Worker limit and initial block count for merging |
| `shape`, `neighbors` | empty, 0 | Grid dimensions and connectivity, default 4 in 2D and 6 in 3D |
| `jump` | 0 | All jump amplitudes, or one positive amplitude below L |
| `width`, `padding` | 2, 1 | Number of labels in I, then extra labels on each side for I′ |
| `proposal` | empty | N labels for fusion |
| `custom`, `steps` | empty, 1 | User callback and number of custom steps per cycle |

The returned vector `u` has N rows. Integer capacities return an `int64` energy, floating capacities return a double.
`info` contains `version`, `cycles`, `attempts`, `accepted`, `bounded`, `history` and `converged`.
History includes the initial energy and one value per cycle. A capped run may return `converged=false`.
For a heuristic schedule, convergence refers to the tested proposals. It does not establish a global optimum.
Equal-cost updates keep the current labeling.

## Custom moves

The callback receives a column of current MATLAB labels and a one-based step index.
Return either a vector of alternative labels or a cell array of ordered per-site domains containing the current label.
This example reproduces an expansion schedule.

```matlab
m = GEMS_Model(4,3);
m.setUnary(((1:3)'-[1 3 2 1]).^2);
m.setPairwise([1 2; 2 3; 3 4],'tv');
o = struct('move','custom','steps',3);
o.custom = @(u,k) k*ones(size(u));
[u,E,info] = m.solve(o);
o.steps = 1;
o.custom = @(u,k) repmat({1:3},size(u));
[uExact,EExact] = m.solve(o);
```

## C++ quick start

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DGEMS_BENCHMARK=ON
cmake --build build --config Release --parallel 2
ctest --test-dir build -C Release --output-on-failure
```

Use `add_subdirectory(GEMS)` followed by `target_link_libraries(app PRIVATE GEMS::gems)` in a parent project.
The header [gems.hpp](include/gems/gems.hpp) exposes the complete API.

```cpp
#include <gems/gems.hpp>

int main() {
    gems::Energy<int> e(3, 2);
    e.set_unary({0, 4, 3, 0, 0, 2});
    e.set_pairs({{0, 1}, {1, 2}}, {0, 1, 1, 0});
    e.set_triples({{0, 1, 2}}, {0, 1, 1, 1, 1, 1, 1, 0});
    gems::Options options;
    options.move = gems::Move::Binary;
    options.flow.engine = gems::Engine::MBK;
    auto r = gems::minimize(e, options);
    return r.converged ? 0 : 1;
}
```

C++ table setters own their values. The first label index varies fastest, followed by the other labels and finally the factor index. Assign function pointers or lambdas directly to `unary`, `pairwise` and `ternary`.
For custom moves, set `options.move = gems::Move::Custom` and return a `gems::Domains` from `options.custom` with signature `(const gems::Labels&, int)`.
For direct max-flow, build a `gems::Network<C>`, add `terminals(p,source,sink)` and `edge(p,q,forward,backward)`, then call `gems::maxflow(network,flowOptions)`.
The result contains the cut value and a sink-side mask.

## Tests and benchmarks

[Native tests](tests/test.cpp) enumerate small directed cuts and restricted energy minima, exercise ternary terms, TV, Potts, truncated TV, grid connectivity, capacity types and invalid inputs.
[Wrapper tests](matlab/GEMS_UnitTest.m) cover numeric tables, MATLAB handles, compiled callbacks and custom proposals.
[Validation notes](docs/validation.md) describe the checks run for this release.

On a single-configuration CMake build run the following from the repository root.

```sh
./build/gems_demo
./build/gems_bench 128 1 8
./build/gems_bench 24 24 26
```

Benchmark arguments are side length, depth and connectivity. Each row reports the median of five runs after a warm-up. Input generation is excluded. The benchmark checks the energy across backends.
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

The reverse-jump reflection and the WTA fusion are project conventions. [GCO 3.0](https://github.com/nsubtil/gco-v3.0) informed the factor and MATLAB interfaces. GEMS contains independent source code.

---

Made with love - Copyright 2026 ❤️
