function GEMS_UnitTest()
%GEMS_UNITTEST Compare exact cuts with enumeration and exercise all move names.
%   No inputs or outputs. Raises an assertion on a mismatch. Requires a
%   working MEX compiler on first use. Success prints a summary.
    CheckGrids();
    m = GEMS_Model(4,2);
    D = [0 5 1 4; 4 0 4 0];
    pairs = [1 2; 2 3; 3 4; 4 1];
    triples = [1 2 3; 2 3 4];
    m.SetUnary(D);
    m.SetPairwise(pairs,[0 1;1 0]);
    T = ones(2,2,2);
    T(1,1,1) = 0; T(2,2,2) = 0;
    m.SetTernary(triples,T);
    best = inf;
    for mask = 0:15
        u = 1+double(bitget(uint16(mask),1:4));
        best = min(best,Score(u));
    end
    engines = {'bk','mbk','mbk-r','liu-sun','eibfs-i-nr','grid-cut'};
    types = {'int32','int64','single','double'};
    opt = struct('move','binary','shape',[2 2],'connectivity',1,'threads',2);
    for i = 1:numel(engines)
        opt.engine = engines{i};
        for j = 1:numel(types)
            opt.capacity = types{j};
            [u,E,info] = m.Solve(opt);
            assert(double(E)==best && Score(u)==best && info.converged);
            assert(isequal(size(u),[4 1]));
        end
    end
    m.SetUnary(@(p,a) D(a,p));
    m.SetPairwise(pairs,@(i,a,b) double(a~=b));
    m.SetTernary(triples,@(i,a,b,c) double(a~=b || b~=c));
    [u,E] = GEMS(m,opt);
    assert(E==best && Score(u)==best);
    m.SetPairwise(pairs,repmat([0 1;1 0],1,1,4));
    m.SetTernary(triples,cat(4,T,T));
    [~,E] = m.Solve(opt);
    assert(E==best);

    q = struct('n',4,'labels',4,'unary',((1:4)'-[1 4 3 1]).^2,...
               'pairs',pairs,'pairwise',abs((1:4)'-(1:4)));
    names = {'expansion','swap','jump','reverse-jump','shrink',...
             'range-swap','range-expansion','extended-range','ordered','fusion','initial'};
    for j = 1:numel(names)
        o = struct('move',names{j},'initial',[4 3 2 1],'proposal',[1 2 3 4]);
        [u,E,info] = GEMS(q,o);
        assert(all(diff(info.history)<=0) && info.converged);
        assert(E==sum((u(:)'-[1 4 3 1]).^2)+sum(abs(u(pairs(:,1))-u(pairs(:,2)))));
    end
    o = struct('move','custom','steps',4,'custom',@(u,k) k*ones(size(u)));
    [u,E] = GEMS(q,o);
    [a,F] = GEMS(q,struct('move','expansion'));
    assert(isequal(u,a) && E==F);
    o.steps = 1;
    o.custom = @(u,k) repmat({1:4},size(u));
    [~,E] = GEMS(q,o);
    [~,F] = GEMS(q,struct('move','ordered'));
    assert(E==F);

    q.pairwise = min(1,abs((1:4)'-(1:4)));
    q.majorant = abs((1:4)'-(1:4));
    [~,~,s] = GEMS(q,struct('move','extended-range','width',2));
    assert(s.bounded>0);
    invalid = struct('n',2,'labels',2,'pairs',[1 2],'pairwise',[0 0;0 2]);
    MustFail(@() GEMS(invalid,struct('move','binary')));
    MustFail(@() GEMS(q,struct('engine','unknown')));
    MustFail(@() GEMS(q,struct('capacity','int32','initial',[1 2 0 4])));
    MustFail(@() GEMS(q,struct('move','custom','custom',@(u,i) [])));
    MustFail(@() GEMS(q,struct('capacity','int32','maxCycles',-1)));
    q.unary = 0.1+q.unary;
    MustFail(@() GEMS(q,struct('capacity','int32')));
    fprintf('GEMS MEX tests passed. Six engines, four capacity types and all moves.\n');

    function v = Score(x)
    %SCORE Evaluate the explicit test model for four labels in 1:2. Return a scalar.
        x = x(:);
        v = sum(D(sub2ind(size(D),x',(1:4)))) ...
            + sum(x(pairs(:,1))~=x(pairs(:,2))) ...
            + sum(x(triples(:,1))~=x(triples(:,2)) | x(triples(:,2))~=x(triples(:,3)));
    end
end

function MustFail(fn)
%MUSTFAIL Run a no-argument function handle with one output. Assert failure.
    failed = false;
    try
        unused = fn(); %#ok<NASGU>
    catch
        failed = true;
    end
    assert(failed,'Expected invalid input to be rejected');
end


function CheckGrids()
%CHECKGRIDS Compare N-D pair lists with distances and verify cuts. No inputs or outputs.
    for shape = {[3 4],[3 4 2],[2 3 2 2],[2 1 2 2 2],[1 1]}
        dims = shape{1};
        n = prod(dims);
        idx = 0:n-1;
        radius = zeros(n);
        distance = zeros(n);
        for s = dims
            coord = mod(idx,s);
            delta = abs(coord'-coord);
            radius = max(radius,delta);
            distance = distance + delta;
            idx = floor(idx/s);
        end
        for c = 0:1
            pairs = GEMS_Grid(dims,c);
            if c == 0
                expected = distance == 1;
            else
                expected = radius == 1;
            end
            [p,q] = find(triu(expected,1));
            assert(isa(pairs,'int32') && isequal(sortrows(double(pairs)),sortrows([p(:) q(:)])));
            m = GEMS_Model(n,2);
            m.SetUnary([mod(1:n,5); mod(1:n,3)]);
            if ~isempty(pairs), m.SetPairwise(pairs,[0 2; 1 0]); end
            [~,ref] = m.Solve(struct('move','binary'));
            [~,v] = m.Solve(struct('move','binary','engine','grid-cut',...
                                   'shape',dims,'connectivity',c,'threads',2));
            assert(ref == v);
        end
    end
    for d = 2:4
        dims = 5*ones(1,d);
        center = (prod(dims)+1)/2;
        for c = 0:2
            pairs = GEMS_Grid(dims,c);
            degree = [2*d,3^d-1,5^d-3^d];
            assert(nnz(pairs==center)==degree(c+1));
        end
    end
    assert(isequal(GEMS_Grid([3 4]),GEMS_Grid([3 4],0)));
    MustFail(@() GEMS_Grid(3,0));
    MustFail(@() GEMS_Grid([3 4],-1));
    MustFail(@() GEMS_Grid([3 4],1.5));
    MustFail(@() GEMS_Grid([2 0],1));
    MustFail(@() GEMS_Grid([2^20 2^20],0));
end
