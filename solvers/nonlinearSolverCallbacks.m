function [obj,con,cl,cu] = nonlinearSolverCallbacks(model)
% BARON and SCIP-NL trace scalar MATLAB operations on their own variables.
% Expand the same expression for the objective and each nonlinear row.
terms = expressionTable(model);
parts = linearTerms(model.c,terms);
if nnz(model.Q)
    [i,j,q] = find(triu(model.Q) + tril(model.Q,-1).');
    quad = cell(1,numel(i));
    for k = 1:numel(i)
        if i(k)==j(k)
            product = ['(' terms{i(k)} ')^2'];
        else
            product = ['(' terms{i(k)} ')*(' terms{j(k)} ')'];
        end
        quad{k} = weightedTerm(q(k),product);
    end
    parts = [parts quad];
end
if model.f ~= 0
    parts{end+1} = literal(model.f);
end
if isempty(parts)
    obj = [];
else
    obj = str2func(['@(x)' strjoin(parts,'+')]);
end

cu = full([model.bnonlinineq;model.bnonlineq]);
cl = full([-inf(numel(model.bnonlinineq),1);model.bnonlineq]);
A = [model.Anonlinineq;model.Anonlineq];
keep = ~(isinf(cl) & isinf(cu));
cl = cl(keep);
cu = cu(keep);
if isempty(cu)
    con = [];
else
    A = A(keep,:).';
    rows = cell(1,numel(cu));
    for k = 1:numel(rows)
        parts = linearTerms(A(:,k),terms);
        if isempty(parts)
            rows{k} = '0';
        else
            rows{k} = strjoin(parts,'+');
        end
    end
    con = str2func(['@(x)[' strjoin(rows,';') ']']);
end
end

function terms = expressionTable(model)
% Follow the dependency order, including multi-output batches of unary
% operators. A single output with several arguments is a vector reduction.
terms = cell(1,numel(model.c));
box = repmat([-inf inf],numel(model.c),1);
if ~isempty(model.lb) && ~isempty(model.ub)
    box(model.linearindicies,:) = [model.lb(:) model.ub(:)];
end
for k = 1:numel(model.linearindicies)
    terms{model.linearindicies(k)} = sprintf('x(%d)',k);
end
powers = model.monomtable.';
for level = 1:numel(model.evaluation_scheme)
    group = model.evaluation_scheme{level};
    for k = group.variables(:)'
        if strcmp(group.group,'monom')
            i = model.monomials(k);
            [j,~,p] = find(powers(:,i));
            factors = terms(j);
            for t = find(p(:)'~=1)
                factors{t} = ['(' factors{t} ')^(' literal(p(t)) ')'];
            end
            terms{i} = ['(' strjoin(factors,'*') ')'];
        else
            map = model.evalMap{k};
            inputs = terms(map.variableIndex);
            if isscalar(map.computes)
                terms{map.computes} = operatorExpression(map,inputs,box(map.variableIndex,:));
            else
                for t = 1:numel(map.computes)
                    terms{map.computes(t)} = operatorExpression(map,inputs(t),box(map.variableIndex(t),:));
                end
            end
        end
    end
end
end

function s = operatorExpression(map,a,box)
switch map.fcn
    case 'complex_elementwise_internal'
        % Packing the two real inputs alone would discard the elementary
        % function and the selected component of its complex result.
        error('YALMIP:nonlinearSolverCallbacks:ComplexOperator', ...
            'The BARON and SCIP-NL interfaces do not support %s with complex arguments.',map.arg{2});
    case {'sum_square','logsumexp','entropy','kullbackleibler','crossentropy_internal'}
        n = numel(a);
        shift = '';
        if strcmp(map.fcn,'logsumexp')
            % Center the possible maximum before exponentiation. A constant
            % shift keeps the traced expression smooth for both solvers.
            lo = max(box(:,1));
            hi = max(box(:,2));
            if (hi>log(realmax/n) || lo<log(realmin)) && isfinite(lo) && isfinite(hi)
                mid = lo/2 + hi/2;
                if hi-mid<log(realmax/n) && lo-mid>log(realmin)
                    shift = ['(' literal(mid) ')'];
                end
            end
        end
        if strcmp(map.fcn,'kullbackleibler') || strcmp(map.fcn,'crossentropy_internal')
            n = n/2;
        end
        pieces = cell(1,n);
        for k = 1:n
            x = a{k};
            switch map.fcn
                case 'sum_square'
                    pieces{k} = ['(' x ')^2'];
                case 'logsumexp'
                    if isempty(shift)
                        pieces{k} = ['exp(' x ')'];
                    else
                        pieces{k} = ['exp(' x '-' shift ')'];
                    end
                case 'entropy'
                    if all(box(k,:)==0)
                        pieces{k} = '0';
                    else
                        pieces{k} = ['-' x '*log(' x ')'];
                    end
                case {'kullbackleibler','crossentropy_internal'}
                    if all(box(k,:)==0) && box(k+n,1)>=0
                        pieces{k} = '0';
                    elseif strcmp(map.fcn,'kullbackleibler')
                        pieces{k} = [x '*(log(' x ')-log(' a{k+n} '))'];
                    else
                        pieces{k} = ['-' x '*log(' a{k+n} ')'];
                    end
            end
        end
        s = ['(' strjoin(pieces,'+') ')'];
        if strcmp(map.fcn,'logsumexp')
            s = ['log' s];
            if ~isempty(shift)
                s = ['(' shift '+' s ')'];
            end
        end
    case 'power_internal1'
        s = ['((' literal(map.arg{2}) ')^(' a{1} '))'];
    case 'power_internal2'
        s = ['((' a{1} ')^(' literal(map.arg{2}) '))'];
    case 'inverse_internal2'
        s = ['(1/' a{1} ')'];
    case 'sqrtm_internal'
        s = ['sqrt(' a{1} ')'];
    case 'cabs'
        s = ['abs(' a{1} ')'];
    case 'slog'
        s = ['log(1+' a{1} ')'];
    case 'slogfrac'
        s = ['log(1+' a{1} '/' a{2} ')'];
    case 'pexp'
        if all(box(1,:)==0) && box(2,2)<=0
            s = '0';
        else
            s = ['(' a{1} '*exp(' a{2} '/' a{1} '))'];
        end
    case 'plog'
        if all(box(1,:)==0) && box(2,1)>=0
            s = '0';
        else
            s = ['(' a{1} '*log(' a{2} '/' a{1} '))'];
        end
    case 'atan2_internal'
        s = ['atan2(' a{1} ',' a{2} ')'];
    otherwise
        if numel(a)>1
            arg = ['[' strjoin(a,';') ']'];
        else
            arg = a{1};
        end
        s = [map.fcn '(' arg ')'];
end
end

function parts = linearTerms(c,terms)
[i,~,v] = find(c(:));
parts = cell(1,numel(i));
for k = 1:numel(i)
    parts{k} = weightedTerm(v(k),terms{i(k)});
end
end

function s = weightedTerm(c,s)
if c==-1
    s = ['-' s];
elseif c~=1
    s = [literal(c) '*' s];
end
end

function s = literal(v)
% Round-trip every double. Even a one-unit change can flip feasibility
% after cancellation in a constraint with large coefficients.
s = sprintf('%.17g',full(v));
end
