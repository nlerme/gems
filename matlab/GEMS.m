function [u, E, info] = GEMS(model, options)
%GEMS Minimize a discrete energy with one-based site and label indices.
%   [u,E,info] = GEMS(model,options) builds the MEX file if missing.
%   model: GEMS_Model or scalar struct with positive integers n (N sites)
%   and labels (L labels). Optional full real numeric fields:
%     unary     L-by-1 or L-by-N
%     pairs     M-by-2 distinct site indices per row in 1:N
%     pairwise  L-by-L, shared or stacked over M along axis 3
%     majorant  optional pairwise upper bound for extended-range
%     triples   K-by-3 distinct site indices per row in 1:N
%     ternary   L-by-L-by-L, shared or stacked over K along axis 4
%   Costs also accept scalar handles @(p,a), @(e,a,b), @(f,a,b,c)
%   or user-registered names. Supply sites and costs together.
%   options: optional scalar struct. Use text scalars for names and
%   integers for counts. Defaults are listed first.
%     engine       mbk, bk, mbk-r, liu-sun, eibfs-i-nr, grid-cut
%     move         expansion, binary (L=2), swap, jump, reverse-jump,
%                  shrink, range-swap, range-expansion, extended-range,
%                  ordered, fusion, initial, custom
%     capacity     double, single, int32, int64 (integers need integral costs)
%     initial      N labels in 1:L, default smallest unary minimizers
%     maxCycles    0 for convergence, or a positive cycle cap
%     order        forward, backward, shuffle
%     seed         shuffle seed, 120 by default, in 0:(2^31-1)
%     shape        positive integer sizes with product N, >=2 axes for grid-cut
%     connectivity 0 or higher, as in GEMS_Grid. Does not create pairs.
%     threads      worker limit 1..1024, default 1 for parallel algorithms
%     blocks       initial partition count 1..65536, default 16
%     jump         0 scans all offsets, or one magnitude in 1:(L-1)
%     width        range size 2:L, default 2
%     padding      extra labels on either side, >=0, default 1
%     proposal     N labels in 1:L, required for fusion
%     custom       @(u,k) returning N labels or N ordered cells of labels
%                  containing the respective current label, for move custom
%     steps        positive number of custom steps per cycle, default 1
%   Outputs: u is an N-by-1 double column in 1:L. E is the original scalar
%   energy (int64 for integer capacities, double otherwise). info is a
%   scalar struct with double counters cycles, attempts, accepted, bounded,
%   logical converged, character version and row history of type class(E).
%   history starts at initialization and includes each completed cycle.
%   See also GEMS_Model, GEMS_Grid, GEMS_BuildLib, GEMS_Demo.
    if nargin < 2, options = struct(); end
    if isa(model, 'GEMS_Model'), model = model.terms; end
    if exist('GEMS_Mex','file') ~= 3
        GEMS_BuildLib();
    end
    for name = {'move','engine','order','capacity'}
        key = name{1};
        if isfield(options,key) && isstring(options.(key))
            options.(key) = char(options.(key));
        end
    end
    for name = {'unary','pairwise','ternary','majorant'}
        key = name{1};
        if isfield(model,key) && isstring(model.(key))
            model.(key) = char(model.(key));
        end
    end
    if nargout < 2
        u = GEMS_Mex(model,options);
    elseif nargout == 2
        [u,E] = GEMS_Mex(model,options);
    else
        [u,E,info] = GEMS_Mex(model,options);
    end
end
