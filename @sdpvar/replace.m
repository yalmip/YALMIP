function [Z,sortCache] = replace(X,Y,W,expand,sortCache)
%REPLACE Substitutes variables
%
%Z = REPLACE(X,Y,W)  Replaces any occurence of the SDPVAR object Y
%                    in the SDPVAR object X with the expression W
%
% Example
%  x = sdpvar(1,1);
%  t = sdpvar(1,1);
%  Y = [1+t;1+x+t];
%  Y = replace(Y,x,2) generates Y=[1+t;3+t]

if nargin<4
    expand = 1;
end
% The internal cache lives only for this substitution, including nested
% arguments and separate clauses of a constraint list.
if nargin<5
    sortCache = [];
end

if ~isa(X,'sdpvar')
    Z = X;
    return
end
if ~isa(Y,'sdpvar')
    error('Second arguments must be an sdpvar object')
end

if prod(size(W)) == 1
    W = repmat(W,size(Y));
end

if ~isequal(size(Y),size(W))
    if isequal(fliplr(size(Y)),size(W))
        W = W.';
    else
        error('Both arguments must have same size')
    end
end

if isnumeric(W)
    % Replace with NaN destroys everything, assume it should be cleared.
    W(isnan(W)) = 0;
elseif ~isa(W,'sdpvar')
    error('Third arguments must be numeric')
elseif ~isreal(Y.basis)
    % A complex variable has separate real and imaginary variable IDs.
    W = [real(reshape(W,[],1));imag(reshape(W,[],1))];
    Y = [real(reshape(Y,[],1));imag(reshape(Y,[],1))];
end

if numel(Y)>1 && ~isequal(Y.basis(:,2:end),speye(numel(Y)))
    if isa(W,'sdpvar') && ~nnz(Y.basis(:,1))
        % Structured variables can contain fixed zeros and signed copies
        % of the same variable, e.g. the imaginary part of a Hermitian Y.
        [rows,~,signs] = find(Y.basis);
        if all(abs(signs)==1) && numel(unique(rows))==numel(rows) && ...
                (numel(rows)<numel(Y) || any(signs==-1))
            fixed = true(numel(Y),1);
            fixed(rows) = false;
            if nnz(W.basis(fixed,:))
                error('YALMIP:replace:InconsistentAssignment','Inconsistent assignment')
            end
            select = sparse(1:numel(rows),rows,signs,numel(rows),numel(Y));
            Y = select*reshape(Y,[],1);
            W = select*reshape(W,[],1);
        end
    end
    % A repeated target (e.g. the off-diagonal of a symmetric matrix)
    % must have the same replacement at every occurrence.
    [base,kept,group] = unique(Y.basis,'rows');
    if numel(kept)<numel(Y)
        if isnumeric(W)
            values = W(:);
        else
            values = W.basis;
        end
        if ~isequal(values,values(kept(group),:))
            error('YALMIP:replace:InconsistentAssignment','Inconsistent assignment')
        end
        Y.basis = base;
        Y.dim = [numel(kept) 1];
        W = extsubsref(W,kept);
    end
end

if isnumeric(W)
    b = W(:)-Y.basis(:,1);
    A = Y.basis(:,2:end);
    if ~isreal(Y.basis)
        % Complex expressions are represented by real decision variables.
        A = [real(A);imag(A)];
        b = [real(b);imag(b)];
    end
    feas_var = A\b;
    % A repeated Hermitian entry can incur roundoff when solving for its
    % real and imaginary parts. Allow for that at each entry's own scale.
    residual = A*feas_var-b;
    residual(abs(residual)<=16*eps*abs(b)) = 0;
    if norm(residual)>sqrt(eps)
        error('Inconsistent assignment')
    end
end

% Replace operator outputs and ordinary variables simultaneously. Walking
% the result instead would also substitute inside the replacement itself.
if expand
    extended = yalmip('extvariables');
    if ~isempty(extended)
        [ids,values,sortCache] = replaceOperators(X,Y,W,extended,sortCache);
        if ~isempty(ids)
            if isnumeric(W)
                Y = recover(Y.lmi_variables);
                W = full(feas_var);
            end
            Z = replace(X,[reshape(Y,[],1);recover(ids)],[reshape(W,[],1);values],0);
            return
        end
    end
end

if isa(W,'sdpvar')
    Z = variable_replace(X,Y,W);
    return
end

y_lmi_variables = Y.lmi_variables;
x_lmi_variables = X.lmi_variables;
n = X.dim(1);
m = X.dim(2);

[monomtable,variabletype] = yalmip('monomtable');
if all(variabletype(x_lmi_variables)==0) % is(X,'linear')
    Z = X.basis(:,1);
    %v = [];
    v1 = [];
    v2 = [];
    i1 = [];
    i2 = [];
    for i = 1:length(x_lmi_variables)
        j = find(x_lmi_variables(i) == y_lmi_variables);        
        if isempty(j)
          %  v = [v ;recover(x_lmi_variables(i))];
            v1 = [v1 x_lmi_variables(i)];
            i1 = [i1 i];
            %Z = Z + recover(x_lmi_variables(i))*X.basis(:,i+1);
        else
          %  v = [v ;feas_var(j)];
            v2 = [v2 j];
            i2 = [i2 i];
            %Z = Z + feas_var(j)*X.basis(:,i+1);
        end
    end
    v = sparse(i1,ones(length(i1),1),recover(v1),length(x_lmi_variables),1);
    v = v + sparse(i2,ones(length(i2),1),feas_var(v2),length(x_lmi_variables),1);
    Z = Z + X.basis(:,2:end)*v;
else
    % A\b gives the underlying variables in Y's basis order, including
    % when the supplied values are for shifted or scaled expressions.
    local_monom = monomtable(x_lmi_variables,y_lmi_variables);
    values = full(feas_var(:).');
    gain = zeros(length(x_lmi_variables),1);
    for i = 1:length(x_lmi_variables)
        % Use dense exponents so that 0^0 evaluates to one.
        gain(i) = prod(values.^full(local_monom(i,:)));
    end

    local_monoms_left = monomtable(x_lmi_variables,:);
    local_monoms_left(:,y_lmi_variables) = 0;
    if any(variabletype(y_lmi_variables))
        % A direct monomial substitution selects its entire basis column.
        % It takes precedence over substitutions of individual factors.
        [direct,where] = ismember(x_lmi_variables,y_lmi_variables);
        gain(direct) = values(where(direct));
        local_monoms_left(direct,:) = 0;
    end
    used_left = find(any(local_monoms_left,1));
    base = recovermonoms(local_monoms_left(:,used_left),recover(used_left));
    base = base.*gain(:);
    Z = X.basis(:,1);
    Z = Z + X.basis(:,2:end)*base;
end

if isa(Z,'sdpvar')
    Z.dim(1) = n;
    Z.dim(2) = m;
    Z.typeflag = X.typeflag;
    Z.extra = X.extra;
    % Reset info about conic terms
    Z.conicinfo = [0 0];
else
    Z = reshape(full(Z),n,m);
end

function [ids,values,sortCache] = replaceOperators(X,Y,W,extended,sortCache)

ids = [];
values = [];
% Operators can be factors in monomials as well as standalone expressions.
used = depends(X);
[active,location] = ismember(used,extended);
if ~any(active)
    return
end
targets = getvariables(Y);
operators = yalmip('extstruct');
pending = active & ~ismember(used,targets);
for i = find(pending)
    if ~pending(i)
        continue
    end
    op = operators(location(i));
    % The final argument is an internal normalization variable. ABS also
    % stores a binary variable for its exact model.
    args = op.arg(1:end-1);
    if strcmp(op.fcn,'abs')
        args = args(1);
    elseif strcmp(op.fcn,'milpsubsref')
        % Replace the data and every symbolic subscript simultaneously.
        ref = args{2};
        args = [args(1) reshape(ref.subs,1,[])];
    end
    changed = false;
    for j = 1:numel(args)
        if isa(args{j},'sdpvar') || isa(args{j},'ndsdpvar')
            original = args{j};
            if isa(original,'ndsdpvar')
                original = reshape(original,[],1);
            end
            vars = depends(original);
            if any(ismember(vars,targets)) || any(ismember(vars,extended)) || ...
                    any(ismember(getvariables(original),targets))
                [arg,sortCache] = replace(original,Y,W,1,sortCache);
                changed = changed || ~isequal(original,arg,1);
                if isa(args{j},'ndsdpvar')
                    arg = reshape(arg,size(args{j}));
                end
                args{j} = arg;
            end
        end
    end
    if changed
        if strcmp(op.fcn,'sort')
            % SORT_INTERNAL uses consecutive IDs for all values followed
            % by all locations, even if only one output was requested.
            % Rebuild the whole model, including its permutation matrix.
            data = args{2};
            n = length(args{1});
            first = used(i)-data.i-n*data.isthisloc+1;
            group = pending & used>=first & used<first+2*n;
            % Tied inputs can have several optimal permutations. Every
            % reference to this original SORT must use the same one.
            key = sprintf('s%d',first);
            if isempty(sortCache)
                sortCache = struct;
            end
            if ~isfield(sortCache,key)
                [ordered,loc] = sort(args{1});
                sortCache.(key) = [reshape(ordered,[],1);reshape(loc,[],1)];
            end
            outputs = sortCache.(key);
            ids = [ids used(group)];
            values = [values;extsubsref(outputs,used(group)-first+1)];
            pending(group) = false;
            continue
        elseif strcmp(op.fcn,'milpsubsref')
            ref.subs = args(2:end);
            if any(cellfun(@(s) isa(s,'sdpvar'),ref.subs))
                out = yalmip('define',op.fcn,args{1},ref);
            else
                out = subsref(args{1},ref);
            end
        elseif strcmp(op.fcn,'geomean') && isnumeric(args{1})
            out = evaluateGeomean(args{1});
        elseif any(strcmp(op.fcn,{'or','and','xor'})) && all(cellfun(@(arg) isnumeric(arg) || islogical(arg),args))
            out = evaluateLogic(op.fcn,args);
        elseif all(cellfun(@(arg) isnumeric(arg) || ischar(arg),args))
            out = feval(op.fcn,args{:});
        elseif numel(op.computes)>1
            out = yalmip('definemulti',op.fcn,args{:},[numel(op.computes) 1]);
        else
            out = yalmip('define',op.fcn,args{:});
        end
        if numel(op.computes)>1
            % One evaluation supplies every requested output of a vector
            % operator. Use overloaded indexing for symbolic replacements.
            [member,pos] = ismember(used,op.computes);
            group = pending & member;
            ids = [ids used(group)];
            values = [values;reshape(extsubsref(out,pos(group)),[],1)];
            pending(group) = false;
        else
            ids(end+1) = used(i);
            values = [values;out];
        end
    end
end
