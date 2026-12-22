function varargout = invsathub (varargin)
%INVSATHUB (overloaded)

switch class(varargin{1})

    case 'sdpvar'
        if nargin ~= 2 || ~isnumeric(varargin{2}) || ~isscalar(varargin{2}) || ...
                ~isreal(varargin{2}) || ~isfinite(varargin{2}) || varargin{2}<0
            error('YALMIP:invsathub:InvalidLambda','Expected a finite nonnegative scalar lambda.');
        end
        varargin{2} = double(varargin{2});
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'

        operator = CreateBasicOperator('positive','callback');
        operator.bounds     = @bounds;
        operator.convexhull = @convexhull;      

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function [L,U] = bounds(xL,xU,lambda)

fL = invsathub(xL,lambda);
fU = invsathub(xU,lambda);
U = max(fL,fU);
L = min(fL,fU);
if xL<0 & xU>0
    L = 0;
end

function [Ax, Ay, b, K] = convexhull(xL,xU,lambda)

K.l = 0;
K.f = 1;
if lambda == 0 || xU <= -3*lambda || xL >= 3*lambda
    Ax = 0; Ay = 1; b = 2*lambda^2;
elseif xU <= 0 || xL >= 0
    % On either half-line the graph is concave. Use the one-sided
    % derivative at zero and the continuous derivative at both joins.
    side = 2*(xL>=0)-1;
    if max(abs([xL xU])) <= lambda
        Ax = side*lambda; Ay = -1; b = 0;
    else
        df = side*min(lambda,max(0,(3*lambda-abs([xL xU]))/2));
        [Ax,Ay,b,K] = convexhullConcave(xL,xU,invsathub(xL,lambda), ...
            invsathub(xU,lambda),df(1),df(2));
    end
elseif ~isfinite(xL) || ~isfinite(xU)
    Ax = []; Ay = []; b = []; K.f = 0;
else
    % Orient the longer half-interval to the right, so the box is [-v,u].
    side = 2*(xU>=-xL)-1;
    u = max(-xL,xU);
    v = min(-xL,xU);
    fu = invsathub(u,lambda);
    fv = invsathub(v,lambda);
    % The two chords through the origin give the exact convex envelope.
    Ax = side*[fu/u;-fv/v];
    Ay = [-1;-1];
    b = [0;0];

    % For each upper support of slope s in [0,lambda], maximize f(t)-s*t.
    % On [-v,0] the maximum is at -v. On [0,u] it is at the stationary
    % point of the quadratic piece, clipped to u. Include the tangent
    % through (-v,fv) when its contact point lies inside the interval.
    contact = sqrt(v^2 + 6*lambda*v + lambda^2 + 4*fv) - v;
    t = min(u,3*lambda);
    slopes = [(fu-fv)/(u+v); (3*lambda-contact)/2; (3*lambda-t)/2];
    s = unique(max(0,min(lambda,slopes)));
    z = min(u,3*lambda-2*s);
    Ax = [Ax;-side*s];
    Ay = [Ay;ones(size(s))];
    b = [b;max(fv+s*v,invsathub(z,lambda)-s.*z)];
    b = b + 32*eps(max(fu,fv));
    K.f = 0;
    K.l = length(b);
end
