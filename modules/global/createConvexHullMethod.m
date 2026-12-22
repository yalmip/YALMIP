function f = createConvexHullMethod(p,xL,xU)

if ~isscalar(xL) || ~isa(p.properties.derivative,'function_handle')
    f = [];
    return
end

if isa(p.properties.convexity,'char') && ~(isequal(p.properties.convexity,'none'))
    vexity = p.properties.convexity;
elseif isa(p.properties.convexity,'function_handle')
    % User-supplied method to derive convexity in region
    vexity = p.properties.convexity(xL,xU);
elseif ~isempty(p.properties.inflection)
    % Derive convexity by information about inflection
    vexity = DeriveVexityFromInflection(p.properties,xL,xU);   
else
    vexity = 'none';
end

if strcmpi(p.fcn,'blackbox')
    f0 = p.arg{2};
else
    f0 = @(x)feval(p.fcn,x);
end
if isequal(vexity,'convex')
    f = @(xL,xU)createConvexHullMethodConvex(xL,xU,f0,p.properties.derivative);
elseif isequal(vexity,'concave')
    f = @(xL,xU)createConvexHullMethodConcave(xL,xU,f0,p.properties.derivative);
else
    f = [];
end

