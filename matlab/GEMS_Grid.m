function pairs = GEMS_Grid(shape, connectivity)
%GEMS_GRID Enumerate undirected pairs in a finite column-major image grid.
%   pairs = GEMS_Grid(shape,connectivity) uses D >= 2 axes.
%   shape: numeric vector of positive integer sizes with product < 2^31-1.
%   connectivity: nonnegative integer scalar (default 0). Level 0 changes
%   one coordinate by one. Level c >= 1 uses integer offsets with maximum
%   absolute coordinate <= c and greatest common divisor 1. Interior sites
%   have 4/8/16 neighbors in 2D and 6/26/98 in 3D at levels 0/1/2.
%   Output: M-by-2 int32 indices in 1:prod(shape), smaller endpoint first.
%   Each pair occurs once. No wraparound or self-loops. Singleton axes work.
%   Example: pairs = GEMS_Grid([3 4 2 5],0);
    if nargin < 2, connectivity = 0; end
    validateattributes(shape,{'numeric'},{'vector','real','finite','positive','integer'});
    validateattributes(connectivity,{'numeric'},{'scalar','real','finite','integer','nonnegative'});
    if exist('GEMS_Mex','file') ~= 3, GEMS_BuildLib(); end
    pairs = GEMS_Mex('grid',shape,connectivity);
end
