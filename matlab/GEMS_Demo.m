function [u, E, info] = GEMS_Demo()
%GEMS_DEMO Four-label TV denoising with an exact ordered cut.
    y = [1 1 4 4; 1 2 4 4; 2 2 3 4];
    edges = GEMS_Grid(size(y),4);
    model = GEMS_Model(numel(y),4);
    model.setUnary(2*((1:4)' - y(:)').^2);
    model.setPairwise(edges,'tv');
    options = struct('capacity','int32','engine','mbk','move','ordered');
    [labels,E,info] = model.solve(options);
    u = reshape(labels,size(y));
    disp(u)
    fprintf('Energy = %g, cuts attempted = %d\n',double(E),info.attempts);
end
