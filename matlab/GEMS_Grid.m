function pairs = GEMS_Grid(shape, neighbors)
%GEMS_GRID Enumerate each undirected neighbor pair once in MATLAB order.
%   P = GEMS_Grid([height width],8) returns an M-by-2 int32 matrix.
    validateattributes(shape,{'numeric'},{'vector','positive','finite','integer'});
    shape = double(shape(:)');
    assert(ismember(numel(shape),[2 3]) && prod(shape)<2^31, 'Invalid grid size');
    if numel(shape)==2, shape(3) = 1; end
    if shape(3)==1
        allowed = [4 8];
    else
        allowed = [6 18 26];
    end
    if nargin<2, neighbors = allowed(1); end
    assert(isscalar(neighbors) && ismember(neighbors,allowed),'Invalid connectivity');
    radius = 1 + ismember(neighbors,[8 18 26]) + (neighbors==26);
    [a,b,c] = ndgrid(-1:1);
    steps = [a(:) b(:) c(:)];
    delta = [1 shape(1) prod(shape(1:2))]';
    steps = steps(sum(abs(steps),2)<=radius & steps*delta>0,:);
    lengths = prod(shape-abs(steps),2);
    pairs = zeros(sum(lengths),2,'int32');
    ids = reshape(int32(1:prod(shape)),shape);
    start = 0;
    for i = 1:size(steps,1)
        if lengths(i)==0, continue; end
        d = steps(i,:);
        lo = 1+max(0,-d);
        hi = shape-max(0,d);
        p = ids(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3));
        idx = start+(1:numel(p));
        pairs(idx,1) = p(:);
        pairs(idx,2) = p(:)+int32(d*delta);
        start = start+numel(p);
    end
end

