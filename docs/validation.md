# Validation record

The initial source release was exercised under Linux x86-64 with GCC 14.2, C++17 and CMake. The MEX interface was compiled and run with GNU Octave 9.4.0. MATLAB itself was unavailable locally. The repository includes a MATLAB CI job for that separate check. Windows and macOS builds were not exercised locally.

## Included tests

- The native suite completed 4,998 checks. It compares all six engines with exhaustive enumeration on small directed graphs, checks nonzero cubic coefficients of both signs, exact restrictions of TV and Potts models, surrogate conditions, grid connectivity, invalid domains, overflow and reproducibility.
- CTest ran the unit suite and the small denoising example. The example returned energy 4.
- The wrapper suite exercised all six engines, all four capacity types, cost arrays, compiled callbacks, MATLAB function handles, custom moves and invalid inputs. The ordered TV example returned energy 11.
- AddressSanitizer and UndefinedBehaviorSanitizer completed the native suite. Leak detection was disabled because the host does not support LeakSanitizer under tracing.

## Additional checks during development

A cross-engine comparison on 30,000 random integer networks and another on 2,000 double-precision networks found matching cut values. These are development observations, not formal proofs. A separate stereo check used the Middlebury Tsukuba grayscale pair, 16 disparities, absolute pixel differences, cost 255 for out-of-bounds samples and pairwise absolute disparity differences with weight 3. Starting from the smallest minimizing unary label at each pixel, one expansion to disparity 5 returned 587,068 for every engine. The stereo images are not distributed.

The optional benchmark produced the following equal cut values on all six engines on the test host. The benchmark uses its own seeded synthetic model. It is independent of the earlier experiments with external solver implementations.

| Shape | Neighbors | Pairs | Cut value |
|---|---:|---:|---:|
| 128 × 128 | 4 | 32,512 | 25,388 |
| 128 × 128 | 8 | 64,770 | 38,057 |
| 24 × 24 × 24 | 6 | 39,744 | 22,501 |
| 24 × 24 × 24 | 26 | 164,588 | 38,410 |

These smoke tests establish agreement on the listed inputs. Use representative data, memory measurements and repeated end-to-end timings before choosing a production backend.
