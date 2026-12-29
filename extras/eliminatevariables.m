function [model,keptvariablesIndex] = eliminatevariables(model,removedparameters,value,parameters,preserveColumns)
    
keptvariablesIndex = 1:length(model.c);
if isempty(removedparameters) || model.infeasible
    return
end

% Eliminating a column also removes its domain declaration. Check the
% supplied values first, including declarations with no constraint rows.
if ~isempty(model.integer_variables)
    v = value(ismember(removedparameters,model.integer_variables));
    if any(~isfinite(v) | v~=fix(v))
        model.infeasible = 1;
        return
    end
end
if ~isempty(model.binary_variables)
    v = value(ismember(removedparameters,model.binary_variables));
    if any(v~=0 & v~=1)
        model.infeasible = 1;
        return
    end
end
if ~isempty(model.semicont_variables)
    fixed = ismember(removedparameters,model.semicont_variables);
    j = removedparameters(fixed);
    v = value(fixed);
    if any(~isfinite(v) | (v~=0 & (v<model.lb(j) | v>model.ub(j))))
        model.infeasible = 1;
        return
    end
end

% A new objective in reduced coordinates starts a new accumulation.
if isfield(model,'scenarioResidual')
    model = rmfield(model,'scenarioResidual');
end
rmvmonoms = model.rmvmonoms;
newmonomtable = model.newmonomtable;

callbackInputs = [];
if ~isempty(model.evalMap)
    [model,value,callbackInputs] = evaluateParameters(model,removedparameters,value,parameters);
    if model.infeasible
        return
    end
end

% Evaluate fixed monomial terms
aux = model.precalc.aux;
if ~isempty(model.precalc.jj1)
    base = value(model.precalc.jj1);
    exponent = rmvmonoms(model.precalc.index1);
    if any(base==0 & exponent<0)
        % A pole is undefined even when +Inf would relax an LP bound.
        model.infeasible = 1;
        model.invalidParameters = true;
        return
    end
    z = base.^exponent;
    if isfield(model.precalc,'powerRows')
        aux(model.precalc.powerRows) = z;
    else
        % Older saved optimizers used one column per parameter.
        aux(model.precalc.index1) = z;
    end
end
% Assign simple linear terms
if ~isempty(model.precalc.jj2)
    aux(model.precalc.index2) = value(model.precalc.jj2);
end

% A fractional power or a callback outside its real domain can give a
% finite complex factor. Reject this sample before comparing residuals
% (relational operators ignore imaginary parts) or invoking a solver.
if ~isreal(aux)
    if any(imag(aux(:)))
        model.infeasible = 1;
        model.invalidParameters = true;
        return
    end
    aux = real(aux);
end
if isfield(model.precalc,'factorRows') && ~isempty(model.precalc.factorRows)
    monomvalue = accumarray(model.precalc.factorRows,aux,[size(rmvmonoms,1) 1],@prod,1);
else
    monomvalue = prod(aux,2);
end

removethese = model.removethese;
keepingthese = model.keepingthese;

if ~isempty(model.K.sos) && ~isempty(model.K.sos.variables)
    model = substituteSOS(model,monomvalue);
    if model.infeasible
        return
    end
end

if ~isempty(callbackInputs)
    % A callback of both parameters and decisions still needs one input
    % column per argument in its original order. Keep the corresponding
    % parameter columns fixed, while substituting them in all monomials.
    j = unique(callbackInputs);
    v = monomvalue(j);
    if any(~isfinite(v))
        model.infeasible = 1;
        model.invalidParameters = true;
        return
    end
    if any((v<model.lb(j) | v>model.ub(j)) & ~(v==0 & ismember(j,model.semicont_variables)))
        model.infeasible = 1;
        return
    end
    model.lb(j) = v;
    model.ub(j) = v;
    if ~isempty(model.x0)
        model.x0(j) = v;
    end
    model.binary_variables = setdiff(model.binary_variables,j);
    model.integer_variables = setdiff(model.integer_variables,j);
    model.semicont_variables = setdiff(model.semicont_variables,j);
    newmonomtable(j,j) = speye(numel(j));
    monomvalue(j) = 1;
    removethese = setdiff(removethese,j);
    keepingthese = union(keepingthese,j);
end

value = monomvalue(removethese);
monomgain = monomvalue(keepingthese);

% An infinite bound can relax an inequality. Nonfinite objective terms
% and coefficients of remaining variables cannot be sent to a solver.
infinite = isinf(value);
if any(isnan(value)) || any(~isfinite(monomgain)) || ...
        (any(infinite) && (nnz(model.c(removethese(infinite))) || nnz(model.Q(:,removethese(infinite)))))
    model.infeasible = 1;
    model.invalidParameters = true;
    return
end

% A mixed callback may retain an otherwise fixed input column. Merge
% equal monomials before testing which constraints became constant.
newmonomtable = newmonomtable(keepingthese,keepingthese);
if ~isequal(newmonomtable,model.precalc.newmonomtable)
    model.precalc = optimizerMonomialGroups(model.precalc,newmonomtable,model.hashCache);
end
skipped = model.precalc.skipped;
if ~isempty(model.F_struc)
    b = model.F_struc(:,1);
    B = model.F_struc(:,1+removethese);
    if any(infinite)
        % Even a sparse column times scalar Inf produces NaNs at zero
        % entries. Accumulate just the nonzero terms, including opposite
        % infinities that cancel to NaN in the same row.
        [rows,cols,coeffs] = find(B(:,infinite));
        limits = value(infinite);
        value(infinite) = 0;
        delta = sparse(rows,1,coeffs(:).*limits(cols(:)),numel(b),1);
        [shifted,scale] = stableAffineRows(b,B,value);
        shifted = shifted+delta;
    else
        [shifted,scale] = stableAffineRows(b,B,value);
    end
    bad = find(isinf(shifted) | isnan(shifted));
    if ~isempty(bad)
        % Classify the signed shift, including overflow in B*value.
        if any(isnan(shifted(bad))) || any(bad>model.K.f+model.K.l)
            model.infeasible = 1;
            model.invalidParameters = true;
            return
        elseif any(bad<=model.K.f) || any(shifted(bad)<0)
            model.infeasible = 1;
            return
        end
        % All remaining infinite rows are +Inf >= 0. Remove them with
        % the other constant inequalities below.
        model.F_struc(bad,2:end) = 0;
    end
    model.F_struc(:,1) = shifted;
    model.F_struc(:,1+removethese) = [];
    if isempty(skipped)
        model.F_struc = model.F_struc*diag(sparse([1;monomgain]));
    else
        model.F_struc = mergeCoefficients(model.F_struc,[1;monomgain],model.precalc.blkOneS);
    end
else
    % A zero-row constraint matrix still has a constant column and one
    % column per surviving monomial, needed for objective-only QPs.
    model.F_struc = sparse(0,1+numel(keepingthese)-numel(skipped));
    value(infinite) = 0;
end

if model.K.f + model.K.l
    candidates = find(~any(model.F_struc(1:model.K.f+model.K.l,2:end),2));
    if ~isempty(candidates)
        eq = candidates<=model.K.f;
        r = model.F_struc(candidates,1);
        bad = (eq & r~=0) | r<0 | isnan(r);
        if any(bad)
            % Compare residuals with the roundoff of their own dot products.
            rows = candidates(bad);
            tol = (sum(spones(B(rows,:)),2)+1).*eps.*scale(rows);
            if any(~isfinite(r(bad)) | ~isfinite(scale(rows)) | abs(r(bad))>tol)
                model.infeasible = 1;
                return
            end
        end
        model.F_struc(candidates,:) = [];
        model.K.f = model.K.f-nnz(eq);
        model.K.l = model.K.l-nnz(~eq);
    end
end
if any(model.K.q)
    top = startofSOCPCone(model.K)+2*sum(model.K.c);
    F_struc = model.F_struc(top:top+sum(model.K.q)-1,:);   
    top = 1;
    if ~all(any(F_struc(:,2:end),2))
        removeRows = cell(length(model.K.q),1);
        for i = 1:length(model.K.q)
            rows = top:top+model.K.q(i)-1;
            v = F_struc(rows,:);
            if nnz(v(:,2:end))==0
                if norm(v(2:end,1)) > v(1,1)
                    model.infeasible = 1;
                    return
                else
                    removeRows{i} = model.K.f+model.K.l+2*sum(model.K.c)+rows(:);
                end
            end
            top = top + model.K.q(i);
        end
        model.K.q(~cellfun('isempty',removeRows)) = [];
        model.F_struc(vertcat(removeRows{:}),:) = [];
        if isempty(model.K.q)
            model.K.q = 0;
        end
    end
end
if model.K.e || any(model.K.p)
    model = eliminateConstantCones(model);
    if model.infeasible
        return
    end
end
if any(model.K.s)  
    % Nonlinear semidefinite program with parameter
    top = startofSDPCone(model.K)+2*sum(model.K.c)+sum(model.K.r);
    removeRows = cell(length(model.K.s),1);
    for i = 1:length(model.K.s)
        n = model.K.s(i);
        rows = top:top+n^2-1;
        v = model.F_struc(rows,:);
        if nnz(v(:,2:end))==0
            Q = reshape(v(:,1),n,n);
            used = find(any(Q));
            if ~isempty(used)
                Q = Q(used,used);
                [~,p] = chol(Q);
                if p
                    % Singular PSD blocks are feasible. Retry with a
                    % relative perturbation in each diagonal entry.
                    d = diag(Q);
                    nred = length(d);
                    if all(d>0)
                        [~,p] = chol(Q+spdiags((8*nred*eps)*d,0,nred,nred));
                    end
                    if p
                        model.infeasible = 1;
                        return
                    end
                end
            end
            removeRows{i} = rows(:);
        end
        top = top + n^2;
    end
    model.K.s(~cellfun('isempty',removeRows)) = [];
    model.F_struc(vertcat(removeRows{:}),:) = [];
    if isempty(model.K.s)
        model.K.s = 0;
    end
end

model.f = linearObjectiveValue(model.f,model.c(removethese),value);

model.c(removethese)=[];
if nnz(model.Q)>0
    model.c = stableAffineRows(model.c,2*model.Q(keepingthese,removethese),value);
    model.f = model.f + value'*model.Q(removethese,removethese)*value;
end

if nnz(model.Q)==0
    model.Q = spalloc(length(model.c),length(model.c),0);
else
    model.Q(removethese,:) = [];
    model.Q(:,removethese) = [];
end
if isempty(skipped)
    model.c = model.c.*monomgain;
else
    n = numel(model.c);
    S = model.precalc.S*spdiags(model.c,0,n,n);
    model.c = stableAffineRows(zeros(size(S,1),1),S,monomgain);
end
keptvariablesIndex(removethese) = [];

model.lb(removethese)=[];
model.ub(removethese)=[];

if isempty(keptvariablesIndex)
    % Only constant complementarity and rotated cones may remain.
    if ~isempty(model.F_struc)
        if ~constantConesFeasible(model)
            model.infeasible = 1;
            return
        end
        model.F_struc = sparse(0,1);
        model.K.c = 0;
        model.K.r = 0;
    end
    model.c = zeros(0,1);
end

model.lb(skipped) = [];
model.ub(skipped) = [];
newmonomtable(skipped,:) = [];
newmonomtable(:,skipped) = [];


if nnz(model.Q)==0
    model.Q = spalloc(length(model.c),length(model.c),0);
else
    model.Q(:,skipped)=[];
    model.Q(skipped,:)=[];
end

keptvariablesIndex(skipped) = [];

model.monomtable = newmonomtable;
model = compressModel(model);

% Try to reduce to QP
[model,keptvariablesIndex] = setupQuadratics(model,keptvariablesIndex,newmonomtable,nargin>4 && preserveColumns);

% Carry an assigned start through parameter elimination, merging duplicate
% monomials and converting quadratic objective terms to Q.
if ~isempty(model.x0)
    model.x0 = model.x0(keptvariablesIndex);
end

% Remap indicies
if ~isempty(model.integer_variables)
    temp=ismember(keptvariablesIndex,model.integer_variables);
    model.integer_variables = find(temp);  
end
if ~isempty(model.binary_variables)
    temp=ismember(keptvariablesIndex,model.binary_variables);
    model.binary_variables = find(temp);    
end
if ~isempty(model.semicont_variables)
   temp=ismember(keptvariablesIndex,model.semicont_variables);
   model.semicont_variables = find(temp);  
end
if ~isempty(model.aux_variables)
   temp=ismember(keptvariablesIndex,model.aux_variables);
   model.aux_variables = find(temp);  
end
if isfield(model,'extended_variables') && ~isempty(model.extended_variables)
    model.extended_variables = find(ismember(keptvariablesIndex,model.extended_variables));
end
if ~isempty(model.K.sos)
    for i = 1:numel(model.K.sos.variables)
        % Map each member in place so the corresponding weights still match.
        [found,indices] = ismember(model.K.sos.variables{i},keptvariablesIndex);
        if ~all(found)
            error('YALMIP:optimizer:UnsupportedSOSMember','An SOS member must be an individual variable.');
        end
        model.K.sos.variables{i} = indices;
    end
end

model.used_variables = model.used_variables(keptvariablesIndex);
model.evalVariables = [];
for k = 1:numel(model.evalMap)
    map = model.evalMap{k};
    [~,map.computes] = ismember(map.computes,keptvariablesIndex);
    [~,map.variableIndex] = ismember(map.variableIndex,keptvariablesIndex);
    model.evalMap{k} = map;
    model.evalVariables = [model.evalVariables map.computes(:)'];
end
model.evalVariables = sort(model.evalVariables);

% The auxiliary denominator in x/(1+a^2) can be fixed by an equality
% after substituting a (#152). Replace a signomial by an affine equality
% only if the product of its remaining factors is constant or linear.
if ~model.solver.objective.signomial && any(model.variabletype == 4)
    [lb,ub] = find_lp_bounds(model.F_struc,model.K,model.lb,model.ub);
    for i = find(model.variabletype == 4)
        m = model.monomtable(i,:);
        j = find(m);
        fixed = lb(j)==ub(j);
        free = j(~fixed);
        if numel(free)>1 || (~isempty(free) && m(free)~=1)
            continue
        end
        gain = prod(lb(j(fixed)).^full(m(j(fixed)))');
        if ~isreal(gain) || ~isfinite(gain)
            continue
        end
        s = sparse(1,size(model.F_struc,2));
        s(i+1) = 1;
        if isempty(free)
            s(1) = -gain;
        else
            s(1+free) = -gain;
        end
        model.F_struc = [s;model.F_struc];
        model.K.f = model.K.f+1;
        model.variabletype(i) = 0;
        model.monomtable(i,:) = 0;
        model.monomtable(i,i) = 1;
    end
end

function C = mergeCoefficients(A,gain,groups)
% Each source column contributes to one output monomial. Use a sparse
% product normally, then revisit only entries with severe cancellation.
n = numel(gain);
W = spdiags(gain,0,n,n)*groups;
C = A*W;
[rows,cols] = find(abs(C) < sqrt(eps)*(abs(A)*abs(W)));
if isempty(rows)
    return
end
% Pack the original terms of each affected entry into a separate row.
% Keeping the factors separate also recovers roundoff in their products.
entry = sparse(rows,cols,1:numel(rows),size(C,1),size(C,2));
[target,~] = find(groups');
[i,j,a] = find(A);
target = target(:);
k = full(entry(sub2ind(size(C),i(:),target(j(:)))));
keep = k>0;
terms = sparse(k(keep),j(keep),a(keep),numel(rows),n);
C(sub2ind(size(C),rows,cols)) = stableAffineRows(zeros(numel(rows),1),terms,gain);

function model = substituteSOS(model,values)
% Project each set onto its surviving members. Fixed zeros still separate
% their neighbors in the original SOS2 order.
sos = model.K.sos;
removed = false(numel(values),1);
removed(model.removethese) = true;
forceZero = false(numel(values),1);
drop = false(size(sos.type));
for i = 1:numel(sos.variables)
    members = sos.variables{i}(:);
    fixed = removed(members);
    if ~any(fixed)
        continue
    end
    if any(~isfinite(values(members(fixed))))
        model.infeasible = 1;
        model.invalidParameters = true;
        return
    end
    weights = sos.weight{i}(:);
    if sos.type(i)=='2' || sos.type(i)==2
        [weights,order] = sort(weights);
        members = members(order);
        fixed = fixed(order);
        active = find(fixed & values(members)~=0);
        if numel(active)>2 || (numel(active)==2 && diff(active)>1)
            model.infeasible = 1;
            return
        end
        free = find(~fixed);
        for k = active(:)'
            forceZero(members(free(abs(free-k)>1))) = true;
        end
        % Compressing the free list makes the endpoints of each gap
        % adjacent. An SOS1 pair rules out exactly that new support.
        for k = find(diff(free)>1)'
            pair = free(k:k+1);
            if ischar(sos.type)
                sos.type(end+1) = '1';
            else
                sos.type(end+1) = 1;
            end
            sos.variables{end+1} = members(pair);
            sos.weight{end+1} = weights(pair);
            drop(end+1) = false;
        end
        drop(i) = numel(free)<=2;
    else
        active = nnz(values(members(fixed)));
        if active>1
            model.infeasible = 1;
            return
        elseif active==1
            forceZero(members(~fixed)) = true;
        end
        drop(i) = nnz(~fixed)<=1;
    end
    sos.variables{i} = members(~fixed);
    sos.weight{i} = weights(~fixed);
end
sos.type(drop) = [];
sos.variables(drop) = [];
sos.weight(drop) = [];
model.K.sos = sos;

% Mandatory zero rows survive another partial assignment and are distinct
% from the optional nonzero bounds of semicontinuous members.
columns = find(forceZero);
n = numel(columns);
if n
    rows = sparse(1:n,1+columns,1,n,1+numel(values));
    f = model.K.f;
    model.F_struc = [model.F_struc(1:f,:);rows;model.F_struc(f+1:end,:)];
    model.K.f = f+n;
end

function [model,value,callbackInputs] = evaluateParameters(model,removed,value,parameters)
% Callback arguments can span several parameter blocks, in an order
% unrelated to the order in which the user supplies the blocks.
done = false(1,numel(model.evalMap));
callbackInputs = [];
last = numel(value);
value = [value;zeros(numel(model.evalParameters),1)];
for i = 1:numel(model.evalMap)
    map = model.evalMap{i};
    if isfield(map,'parameterPosition')
        loc = map.parameterPosition;
        fixed = loc>0;
    else
        % Optimizers saved before parameter positions were cached.
        [fixed,loc] = ismember(map.variableIndex,removed);
    end
    if any(fixed) && isfield(map,'parameterPowers')
        % Apply only the supplied factors. On a partial call the remaining
        % exponents still refer to live parameters or earlier callbacks.
        powers = map.parameterPowers(:,fixed);
        [r,c,e] = find(powers);
        v = value(loc(fixed));
        base = v(c(:));
        factors = base(:).^e(:);
        if any(base(:)==0 & e(:)<0) || ~isreal(factors) || any(isnan(factors))
            model.infeasible = 1;
            model.invalidParameters = true;
            return
        end
        gain = accumarray(r(:),factors,[size(powers,1) 1],@prod,1);
    end
    if all(fixed)
        if isfield(map,'parameterPowers')
            p = gain;
        else
            p = value(loc(:));
        end
        if isfield(map,'parameterBasis')
            B = map.parameterBasis;
            if isfield(map,'parameterFixed')
                p = [p(:);map.parameterFixed];
            end
            if isreal(B) && isreal(p)
                p = stableAffineRows(B(:,1),B(:,2:end),p);
            else
                p = B*[1;p];
            end
        end
        if isscalar(p) && numel(map.arg)==2
            result = feval(map.fcn,p);
        else
            args = map.arg(1:end-1);
            args{map.argumentIndex} = reshape(p,size(args{map.argumentIndex}));
            result = feval(map.fcn,args{:});
        end
        if any(imag(result(:))) || any(isnan(result(:)))
            model.infeasible = 1;
            model.invalidParameters = true;
            return
        end
        if any(isinf(result(:)))
            % At a pole or domain boundary (log(0), atanh(1), etc.)
            % the expression is undefined. Overflow inside the domain,
            % e.g. exp(1000), still has a useful sign for an LP bound.
            domain = map.properties.domain;
            if ~isempty(map.properties.singularity) || ...
                    (isnumeric(domain) && numel(domain)==2 && ...
                    any(p(:)<=domain(1) | p(:)>=domain(2))) || ...
                    strcmp(map.fcn,'blackbox')
                model.infeasible = 1;
                model.invalidParameters = true;
                return
            end
        end
        value(last+(1:numel(map.computes))) = result(:);
        last = last+numel(map.computes);
        done(i) = true;
    elseif any(fixed) && (isfield(map,'parameterOnly') || all(ismember(map.variableIndex,parameters)))
        % Partial instantiation leaves the other arguments symbolic.
        if isfield(map,'parameterBasis')
            B = map.parameterBasis;
        else
            n = numel(fixed);
            B = [sparse(n,1) speye(n)];
        end
        if isfield(map,'parameterPowers')
            B(:,2:end) = B(:,2:end)*spdiags(gain,0,numel(gain),numel(gain));
            map.parameterPowers(:,fixed) = [];
        else
            % Move fixed columns to the tail. Folding them into a single
            % constant now can lose a residual exposed on a later call.
            cols = 1+find(fixed);
            known = value(loc(fixed));
            if isfield(map,'parameterFixed')
                known = [map.parameterFixed;known(:)];
            end
            map.parameterFixed = known(:);
            assigned = B(:,cols);
            B(:,cols) = [];
            B = [B assigned];
        end
        map.variableIndex(fixed) = [];
        map.parameterBasis = B;
        model.evalMap{i} = map;
    elseif any(fixed)
        j = map.variableIndex(fixed);
        callbackInputs = [callbackInputs;j(:)];
    end
end
model.evalMap(done) = [];
model.evalParameters = [];

function model = eliminateConstantCones(model)
% Check each complete exponential or power cone that became constant,
% even when other cones or decision variables are still present.
K = model.K;
top = startofEXPCone(K)+2*sum(K.c)+sum(K.r);
sizes = [repmat(3,1,K.e) K.p(K.p>0)];
fixed = false(size(sizes));
rows = cell(size(sizes));
for i = 1:numel(sizes)
    block = top:top+sizes(i)-1;
    if ~nnz(model.F_struc(block,2:end))
        fixed(i) = true;
        rows{i} = block;
    end
    top = top+sizes(i);
end
if any(fixed)
    % Use the same cone boundary conventions as the global solvers.
    remove = [rows{:}];
    test.F_struc = model.F_struc(remove,1);
    fixedPower = fixed(K.e+1:end);
    test.K = struct('f',0,'l',0,'q',0,'s',0,'e',nnz(fixed(1:K.e)), ...
        'p',K.p(fixedPower));
    test.lb = [];
    test.ub = [];
    if ~all(constraint_residuals(test,zeros(0,1))>=0)
        model.infeasible = 1;
        return
    end
    model.F_struc(remove,:) = [];
    model.K.e = K.e-test.K.e;
    model.K.p = K.p(~fixedPower);
    if isempty(model.K.p)
        model.K.p = 0;
    end
end

function feasible = constantConesFeasible(model)
feasible = false;
top = 1;
for n = model.K.c(model.K.c>0)
    v = reshape(model.F_struc(top:top+2*n-1,1),n,2);
    if any(v(:)<0) || any(all(v>0,2))
        return
    end
    top = top+2*n;
end
for n = model.K.r(model.K.r>0)
    v = model.F_struc(top:top+n-1,1);
    if any(v(1:2)<0) || norm(v(3:end))>sqrt(2)*sqrt(v(1))*sqrt(v(2))
        return
    end
    top = top+n;
end
feasible = true;

function model = compressModel(model)
model.variabletype = zeros(size(model.monomtable,1),1)';
nonlinear = sum(model.monomtable,2)~=1 | sum(model.monomtable~=0,2)~=1;
if ~isempty(nonlinear)
    model.variabletype(nonlinear) = 3;
    quadratic = sum(model.monomtable,2)==2;
    model.variabletype(quadratic) = 2;
    bilinear = max(model.monomtable,[],2)<=1;
    model.variabletype(bilinear & quadratic) = 1;
    signomial = any(0>model.monomtable,2) | any(model.monomtable-fix(model.monomtable),2);
    model.variabletype(signomial) = 4;
end




function [model,keptvariables] = setupQuadratics(model,keptvariables,newmonomtable,preserveColumns)
if any(model.variabletype)
    % A higher-degree term can disappear for just one sample. It must
    % not prevent conversion of the surviving quadratic objective to Q.
    monomials = find(model.variabletype>0 & model.variabletype<=2);
    if isempty(monomials)
        return
    end
    if nnz(model.F_struc(:,1+monomials))==0
        if all(isinf(model.lb(monomials)))
            if all(isinf(model.ub(monomials)))     
                % OK, the quadratic/bilinear terms only enter in objective,
                % so let us try to construct Q
                if isempty(model.precalc.Qmap)
                ii = [];
                jj = [];
                kk = [];
                for k = monomials(:)'
                    i = find(model.monomtable(k,:));
                    if model.variabletype(k)==1
                        model.Q(i(1),i(2)) = model.Q(i(1),i(2)) + model.c(k)/2;
                        model.Q(i(2),i(1)) = model.Q(i(1),i(2));
                        ii = [ii;i(1)];
                        jj = [jj;i(2)];                        
                        kk = [kk;k];
                    else
                        model.Q(i,i) = model.Q(i,i) + model.c(k);
                        ii = [ii;i];
                        jj = [jj;i];
                        kk = [kk;k];
                    end
                end
                model.precalc.Qmap.M = sparse(sub2ind(size(model.Q),ii,jj),kk,1,prod(size(model.Q)),length(model.c));
                model.precalc.Qmap.monomials = monomials;
                model.precalc.Qmap.monomtable = model.monomtable;
                else
                    m =  model.precalc.Qmap.M*sparse(model.c);
                    m = reshape(m,sqrt(length(m)),[]);
                    model.Q = model.Q+(m+m')/2;
                end
                if preserveColumns
                    % All members must keep the same columns until they
                    % are combined, even when only one loses a quadratic row.
                    model.c(monomials) = 0;
                    return
                end
                model.c(monomials)=[];
                model.F_struc(:,1+monomials) = [];
                model.lb(monomials) = [];
                model.ub(monomials) = [];
                newmonomtable(monomials,:) = [];
                newmonomtable(:,monomials) = [];
                model.monomtable = newmonomtable;
                model.Q(:,monomials) = [];
                model.Q(monomials,:) = [];
                model.variabletype(monomials)=[];
                keptvariables(monomials) = [];
            end
        end
    end
end
