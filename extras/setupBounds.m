function LU = setupBounds(F,options,extendedvariables,used)
nv = yalmip('nvars');
L = -inf(nv,1);
U = inf(nv,1);
yalmip('setbounds',1:nv,L,U);
% This is a hack to avoid bound propagation when this function is
% called from optimizer.m
if isfield(options,'avoidequalitybounds')
    LU = getbounds(lmi(F),0);
else
    LU = getbounds(lmi(F),[],[L U]);
end
% In models with nonconvex terms including x, but where bounds only are
% set on abs(x), we have to use the bound on abs(x) to improve the
% bound on x. Sort of ugly...The problem is that we only get operator
% knowledge when we model the operator, nor before we start the whole
% algorithm
% This should be generalized, operator.derivebounds
extstruct = yalmip('extstruct');
active = 1:numel(extstruct);
if numel(extstruct)>1 && numel(extendedvariables)==numel(extstruct)
    if nargin<4
        used = depends(F);
    end
    active = activeOperators(extstruct,extendedvariables,used,nv);
end
for i = active
    switch extstruct(i).fcn
        case 'milpsubsref'
            LU = extract_bounds_from_milpsubsref_operator(LU,extstruct,extendedvariables,i);
        case 'abs'
            LU = extract_bounds_from_abs_operator(LU,extstruct,extendedvariables,i);
        case 'norm'
            LU = extract_bounds_from_norm_operator(LU,extstruct,extendedvariables,i);
        case 'min_internal'
            LU = extract_bounds_from_min_operator(LU,extstruct,extendedvariables,i);
        case 'max_internal'
            LU = extract_bounds_from_max_operator(LU,extstruct,extendedvariables,i);
        case 'sort'
            % Bounds on the first and last order statistics apply to
            % every input. Propagate them before expanding other uses
            % of X, such as a separate indexed max(X).
            X = extstruct(i).arg{1};
            data = extstruct(i).arg{2};
            if ~data.isthisloc && (data.i==1 || data.i==numel(X))
                v = getvariables(extstruct(i).var);
                B = getbase(X);
                if ~nnz(B(:,1)) && all(sum(spones(B),2)==1) && all(nonzeros(B)==1)
                    inputs = getvariables(X);
                    if data.i==1
                        LU(inputs,1) = max(LU(inputs,1),LU(v,1));
                    else
                        LU(inputs,2) = min(LU(inputs,2),LU(v,2));
                    end
                end
            end
        otherwise
    end
end

% propagate bilinear. This is needed when implies etc are used in a
% bilinearly parameterized optimzer object
[mainmonomtable,variabletype] = yalmip('monomtable');
bilin = find(variabletype == 1);
if ~isempty(bilin)
    monomtable = mainmonomtable(bilin,:);
    [i,~] = find(monomtable');
    i = reshape(i,2,[]);
    x = i(1,:)';
    y = i(2,:)';
    lb = LU(:,1);
    ub = LU(:,2);
    corners = [lb(x).*lb(y) ub(x).*lb(y) lb(x).*ub(y) ub(x).*ub(y)];
    
    maxz = max(corners,[],2);
    minz = min(corners,[],2);
    
    LU(bilin,1) = max(LU(bilin,1),minz);
    LU(bilin,2) = min(LU(bilin,2),maxz);
end

% propagate simple quadratic
quadratic = find(variabletype == 2);
if ~isempty(quadratic)
    monomtable = mainmonomtable(quadratic,:);    
    [x,~] = find(monomtable');
    lb = LU(:,1);
    ub = LU(:,2);
    corners = [lb(x).*lb(x) ub(x).*lb(x) lb(x).*ub(x) ub(x).*ub(x)];
    
    maxz = max(corners,[],2);
    minz = max(min(corners,[],2),0);
    
    LU(quadratic,1) = max(LU(quadratic,1),minz);
    LU(quadratic,2) = min(LU(quadratic,2),maxz);
end
b = yalmip('tempbinvariables');
if ~isempty(b)
    LU(b,1) = max(0,LU(b,1));
    LU(b,2) = min(1,LU(b,2));
end
yalmip('setbounds',1:nv,LU(:,1),LU(:,2));

function active = activeOperators(operators,ids,used,nv)
% Only traverse the part of the registry reachable from this model. The
% global dependency matrix can be dense for elementwise vector operators.
seen = false(1,nv);
seen(used) = true;
pending = find(seen(ids));
% Traversal itself costs a pass over every active operator and its inputs.
% Prefer one direct pass when there are fewer operators to skip than visit.
if 2*numel(pending)>=numel(ids)
    active = 1:numel(operators);
    return
end
while ~isempty(pending)
    inputs = cell(1,numel(pending));
    for k = 1:numel(pending)
        op = operators(pending(k));
        args = op.arg(1:end-1);
        if strcmp(op.fcn,'milpsubsref')
            args = [args(1) reshape(args{2}.subs,1,[])];
        end
        for j = 1:numel(args)
            a = args{j};
            if isa(a,'ndsdpvar')
                a = reshape(a,[],1);
            end
            if isa(a,'sdpvar') || isa(a,'lmi') || isa(a,'constraint')
                inputs{k} = [inputs{k} depends(a)];
            end
        end
    end
    inputs = [inputs{:}];
    inputs = inputs(~seen(inputs));
    if isempty(inputs)
        break
    end
    seen(inputs) = true;
    pending = find(ismember(ids,inputs));
end
% Process dependencies before their consumers, in registration order.
active = find(seen(ids));
