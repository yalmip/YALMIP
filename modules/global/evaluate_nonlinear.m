function x = evaluate_nonlinear(p,x,qq)

% FIX: We have to apply computations to make sure we are evaluating
% expressions such as log(1+sin(x.^2).^2) correctly

if ~isempty(p.bilinears) && all(p.variabletype <= 2) && isempty(p.evalMap)
    x(p.bilinears(:,1)) = x(p.bilinears(:,2)).*x(p.bilinears(:,3));
else
    x = x(1:numel(p.c));
    nonlinear = find(p.variabletype);
    if isempty(nonlinear) && isempty(p.evalMap)
        return
    end
    % Reuse the nonzero exponents across dependent evaluation passes.
    [rows,cols,powers] = find(p.monomtable(nonlinear,:));
    x = process_polynomial(x,nonlinear,rows,cols,powers);
    if isempty(p.evalMap) && ~any(p.variabletype(cols))
        return
    end
    oldx = zeros(size(x));
    x = process_evaluations(x,p);
    while norm(x - oldx)>1e-8
        oldx = x;
        x = process_polynomial(x,nonlinear,rows,cols,powers);
        x = process_evaluations(x,p);
    end
end

function x = process_evaluations(x,p)
for i = 1:length(p.evalMap)
    arguments = {p.evalMap{i}.fcn,x(p.evalMap{i}.variableIndex)};
    arguments = {arguments{:},p.evalMap{i}.arg{2:end-1}};
    x(p.evalVariables(i)) = real(feval(arguments{:}));
    if ~isempty(p.bilinears)
        x = process_bilinear(x,p);
    end
end

function x = process_bilinear(x,p)
x(p.bilinears(:,1)) = x(p.bilinears(:,2)).*x(p.bilinears(:,3));

function x = process_polynomial(x,nonlinear,rows,cols,powers)
% Multiply factors in column order. Zero exponents contribute one even
% for a zero base, so no dense monomial-by-variable array is required.
bases = full(x(cols));
factors = bases(:).^powers(:);
products = ones(numel(nonlinear),1);
for k = 1:numel(rows)
    products(rows(k)) = products(rows(k))*factors(k);
end
x(nonlinear) = products;
