function [u, E, info] = gems(model, options)
%GEMS Minimize a discrete energy with a selected move and flow engine.
%   [u,E,info] = gems(model,options) uses one-based sites and labels.
%   See GEMS_Demo and the MATLAB section of README.md.
    if nargin < 2, options = struct(); end
    if isa(model, 'GEMS_Model'), model = model.terms; end
    if exist('gems_mex','file') ~= 3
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
        u = gems_mex(model,options);
    elseif nargout == 2
        [u,E] = gems_mex(model,options);
    else
        [u,E,info] = gems_mex(model,options);
    end
end
