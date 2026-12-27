classdef GEMS_Model < handle
%GEMS_MODEL Reusable discrete energy. Sites and labels start at one.
%   Each setter replaces that entire family of terms. Tables must be full,
%   real and finite. Handles return one such scalar per call. An optional
%   registered native name may replace a table or handle (see README).
%   The read-only terms struct also works as input to GEMS.
    properties (SetAccess = private)
        terms
    end
    methods
        function obj = GEMS_Model(n,labels)
        %GEMS_MODEL Create and return a handle to an empty model.
        %   n: integer site count N in 1:(2^31-2).
        %   labels: integer label count L in 1:(2^30-1).
            validateattributes(n,{'numeric'},{'scalar','real','integer','positive','<',2^31-1});
            validateattributes(labels,{'numeric'},{'scalar','real','integer','positive','<',2^30});
            obj.terms = struct('n',n,'labels',labels);
        end
        function SetUnary(obj,cost)
        %SETUNARY Replace the data term in place. No output.
        %   cost: L-by-1 shared or L-by-N numeric table, @(p,a) handle
        %   or registered name. Column p gives the costs at site p in 1:N.
        %   a is in 1:L. Use [] to remove the unary terms.
            obj.terms.unary = cost;
        end
        function SetPairwise(obj,pairs,cost,majorant)
        %SETPAIRWISE Replace all interactions between two sites. No output.
        %   pairs: M-by-2 integer indices in 1:N, distinct within each row.
        %   cost: L-by-L or L-by-L-by-M numeric table, @(e,a,b) handle
        %   or registered name. e in 1:M indexes pairs. a,b in 1:L follow
        %   the two columns in that order. Use [] for both inputs to clear.
        %   majorant: optional pair cost in the same format (default []).
        %   For extended-range only, it must be Monge on active domains,
        %   dominate the cost and equal it at the current pair.
            if nargin < 4, majorant = []; end
            obj.terms.pairs = pairs;
            obj.terms.pairwise = cost;
            obj.terms.majorant = majorant;
        end
        function SetTernary(obj,triples,cost)
        %SETTERNARY Replace all three-site factors in place. No output.
        %   triples: K-by-3 integer indices in 1:N, distinct within each row.
        %   cost: L-by-L-by-L or L-by-L-by-L-by-K numeric table, registered
        %   name or @(f,a,b,c) handle. f in 1:K indexes triples. a,b,c in
        %   1:L follow the column order. Each binary restriction must pass
        %   all six submodularity tests. Use [] for both inputs to clear.
            obj.terms.triples = triples;
            obj.terms.ternary = cost;
        end
        function [u,E,info] = Solve(obj,options)
        %SOLVE Minimize this model without modifying its terms.
        %   options: optional scalar struct. See help GEMS for all fields.
        %   u: N-by-1 double labels in 1:L. E: original scalar objective
        %   (int64 for integer capacities, double otherwise). info: scalar
        %   struct with cycle counts, energy history and convergence status.
            if nargin < 2, options = struct(); end
            [u,E,info] = GEMS(obj.terms,options);
        end
    end
end
