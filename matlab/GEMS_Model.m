classdef GEMS_Model < handle
%GEMS_MODEL Reusable MATLAB model. No native pointer survives a call.
    properties (SetAccess = private)
        terms
    end
    methods
        function obj = GEMS_Model(n,labels)
            obj.terms = struct('n',n,'labels',labels);
        end
        function setUnary(obj,cost)
            obj.terms.unary = cost;
        end
        function setPairwise(obj,pairs,cost,majorant)
            if nargin < 4, majorant = []; end
            obj.terms.pairs = pairs;
            obj.terms.pairwise = cost;
            obj.terms.majorant = majorant;
        end
        function setTernary(obj,triples,cost)
            obj.terms.triples = triples;
            obj.terms.ternary = cost;
        end
        function [u,E,info] = solve(obj,options)
            if nargin < 2, options = struct(); end
            [u,E,info] = gems(obj.terms,options);
        end
    end
end
