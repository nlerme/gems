function [u, E, info] = GEMS_Demo()
%GEMS_DEMO Denoise a 3-by-4 image with four levels and an exact TV cut.
%   No inputs. u is a 3-by-4 double matrix of labels in 1:4. E is the
%   minimized int64 energy. info is the diagnostics struct described by GEMS.
%   The printed values are the restored image, energy and number of cuts.
    y = [1 1 4 4; 1 2 4 4; 2 2 3 4];
    edges = GEMS_Grid(size(y),0);
    model = GEMS_Model(numel(y),4);
    model.SetUnary(2*((1:4)' - y(:)').^2);
    model.SetPairwise(edges,abs((1:4)' - (1:4)));
    options = struct('capacity','int32','engine','mbk','move','ordered');
    [labels,E,info] = model.Solve(options);
    u = reshape(labels,size(y));
    disp(u)
    fprintf('Energy = %g, cuts attempted = %d\n',double(E),info.attempts);
end
