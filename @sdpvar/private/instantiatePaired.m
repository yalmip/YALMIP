function y = instantiatePaired(name,x,p)
% One scalar numeric parameter per callback, with scalar expansion in
% either argument. Keep the usual fast path for a shared parameter.
if isscalar(p)
    y = InstantiateElementWise(name,x,p);
    return
end
scalar = numel(x)==1;
if ~scalar && ~isequal(size(x),size(p))
    error('YALMIP:SpecialFunction:SizeMismatch','Arguments must have the same size or be scalar.')
end
if isempty(p)
    y = zeros(size(p));
    return
end
entries = cell(numel(p),1);
for k = 1:numel(p)
    if scalar
        xi = x;
    else
        xi = extsubsref(x,k);
    end
    if isnumeric(xi)
        entries{k} = feval(name,xi,p(k));
    else
        entries{k} = yalmip('define',name,xi,p(k));
    end
end
y = reshape(vertcat(entries{:}),size(p));
