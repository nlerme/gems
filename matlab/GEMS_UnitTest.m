function GEMS_UnitTest()
%GEMS_UNITTEST Compare exact cuts with enumeration and exercise all move names.
    assert(size(GEMS_Grid([3 4],4),1)==17);
    assert(size(GEMS_Grid([3 4],8),1)==29);
    for k = [6 18 26]
        edges = GEMS_Grid([3 4 2],k);
        [x,y,z] = ind2sub([3 4 2],1:24);
        distance = abs(x-x')+abs(y-y')+abs(z-z');
        mask = max(max(abs(x-x'),abs(y-y')),abs(z-z'))==1;
        assert(size(edges,1)==nnz(mask & distance<=1+(k>=18)+(k==26))/2);
        assert(size(unique(edges,'rows'),1)==size(edges,1));
    end
    m = GEMS_Model(4,2);
    D = [0 5 1 4; 4 0 4 0];
    pairs = [1 2; 2 3; 3 4; 4 1];
    triples = [1 2 3; 2 3 4];
    m.setUnary(D);
    m.setPairwise(pairs,[0 1;1 0]);
    T = ones(2,2,2);
    T(1,1,1) = 0; T(2,2,2) = 0;
    m.setTernary(triples,T);
    best = inf;
    for mask = 0:15
        u = 1+double(bitget(uint16(mask),1:4));
        best = min(best,score(u));
    end
    engines = {'bk','mbk','mbk-r','liu-sun','eibfs-i-nr','grid-cut'};
    types = {'int32','int64','single','double'};
    opt = struct('move','binary','shape',[2 2],'neighbors',8,'threads',2);
    for i = 1:numel(engines)
        opt.engine = engines{i};
        for j = 1:numel(types)
            opt.capacity = types{j};
            [u,E,info] = m.solve(opt);
            assert(double(E)==best && score(u)==best && info.converged);
            assert(isequal(size(u),[4 1]));
        end
    end
    m.setUnary(@(p,a) D(a,p));
    m.setPairwise(pairs,@(i,a,b) double(a~=b));
    m.setTernary(triples,@(i,a,b,c) double(a~=b || b~=c));
    [u,E] = gems(m,opt);
    assert(E==best && score(u)==best);
    m.setPairwise(pairs,'potts');
    m.setTernary(triples,'disagreement');
    [u,E] = m.solve(opt);
    assert(E==best && score(u)==best);
    m.setPairwise(pairs,repmat([0 1;1 0],1,1,4));
    m.setTernary(triples,cat(4,T,T));
    [~,E] = m.solve(opt);
    assert(E==best);

    q = struct('n',4,'labels',4,'unary',((1:4)'-[1 4 3 1]).^2,...
               'pairs',pairs,'pairwise','tv');
    names = {'expansion','swap','jump','reverse-jump','shrink',...
             'range-swap','range-expansion','extended-range','ordered','fusion','initial'};
    for j = 1:numel(names)
        o = struct('move',names{j},'initial',[4 3 2 1],'proposal',[1 2 3 4]);
        [u,E,info] = gems(q,o);
        assert(all(diff(info.history)<=0) && info.converged);
        assert(E==sum((u(:)'-[1 4 3 1]).^2)+sum(abs(u(pairs(:,1))-u(pairs(:,2)))));
    end
    o = struct('move','custom','steps',4,'custom',@(u,k) k*ones(size(u)));
    [u,E] = gems(q,o);
    [a,F] = gems(q,struct('move','expansion'));
    assert(isequal(u,a) && E==F);
    o.steps = 1;
    o.custom = @(u,k) repmat({1:4},size(u));
    [~,E] = gems(q,o);
    [~,F] = gems(q,struct('move','ordered'));
    assert(E==F);

    q.pairwise = min(1,abs((1:4)'-(1:4)));
    q.majorant = 'tv';
    [~,~,s] = gems(q,struct('move','extended-range','width',2));
    assert(s.bounded>0);
    invalid = struct('n',2,'labels',2,'pairs',[1 2],'pairwise',[0 0;0 2]);
    mustFail(@() gems(invalid,struct('move','binary')));
    mustFail(@() gems(q,struct('engine','unknown')));
    mustFail(@() gems(q,struct('capacity','int32','initial',[1 2 0 4])));
    mustFail(@() gems(q,struct('move','custom','custom',@(u,i) [])));
    mustFail(@() gems(q,struct('capacity','int32','maxCycles',-1)));
    q.unary = 0.1+q.unary;
    mustFail(@() gems(q,struct('capacity','int32')));
    fprintf('GEMS MEX tests passed. Six engines, four capacity types and all moves.\n');

    function v = score(x)
        x = x(:);
        v = sum(D(sub2ind(size(D),x',(1:4)))) ...
            + sum(x(pairs(:,1))~=x(pairs(:,2))) ...
            + sum(x(triples(:,1))~=x(triples(:,2)) | x(triples(:,2))~=x(triples(:,3)));
    end
end

function mustFail(fn)
    failed = false;
    try
        unused = fn(); %#ok<NASGU>
    catch
        failed = true;
    end
    assert(failed,'Expected invalid input to be rejected');
end

