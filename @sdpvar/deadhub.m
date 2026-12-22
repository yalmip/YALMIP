function varargout = deadhub(varargin)

switch class(varargin{1})

    case 'sdpvar'
        if nargin ~= 2 || ~isnumeric(varargin{2}) || ~isscalar(varargin{2}) || ...
                ~isreal(varargin{2}) || ~isfinite(varargin{2}) || varargin{2}<0
            error('YALMIP:deadhub:InvalidLambda','Expected a finite nonnegative scalar lambda.');
        end
        varargin{2} = double(varargin{2});
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'

        operator = CreateBasicOperator('convex','callback');
        operator.bounds     = @bounds;
        operator.convexhull = @convexhull;      

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function [L,U] = bounds(xL,xU,lambda)

if lambda == 0
    L = 0;
    U = 0;
    return
end
fL = deadhub(xL,lambda);
fU = deadhub(xU,lambda);
U = max(fL,fU);
L = min(fL,fU);
if xL<0 & xU>0
    L = 0;
end

function [Ax, Ay, b, K] = convexhull(xL,xU,lambda)

K.l = 0;
K.f = 0;
fL = deadhub(xL,lambda);
fU = deadhub(xU,lambda);
if lambda == 0 || (xL>=-lambda && xU<=lambda)
     Ax = 0;Ay = 1;b = 0;K.f = 1;
elseif xU <= -3*lambda
    Ax = lambda;Ay = 1;b = -2*lambda^2;K.f = 1;
elseif xL >= 3*lambda
    Ax = -lambda;Ay = 1;b = -2*lambda^2;K.f = 1;
else
    dfL = derivative(xL,lambda);
    dfU = derivative(xU,lambda);
    [Ax,Ay,b,K] = convexhullConvex(xL,xU,fL,fU,dfL,dfU);
end

function df=derivative(x,lambda)
df = sign(x)*min(lambda,max(0,(abs(x)-lambda)/2));
