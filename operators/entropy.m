function varargout = entropy(varargin)
%ENTROPY
%
% y = ENTROPY(x)
%
% Computes/declares concave entropy -sum(x(:).*log(x(:)))
%
% Implemented as either evalutation based-nonlinear operator, or
% represented using exponential cones depending on solver. Hence, the
% concavity of this function is exploited to perform convexity analysis and
% rigorous modelling. 
%
% See also CROSSENTROPY, LOGSUMEXP, KULLBACKLEIBLER, PEXP, EXPCONE

switch class(varargin{1})

    case 'double'
        x = varargin{1}(:);
        % Safe version with defined negative values (helps fmincon when
        % outside feasible region)
        if any(x<=0)
            z = abs(x);z(z==0)=1;
            y = z.*log(z);
            y(x==0) = 0;
            y(x<0) = 3*(x(x<0)-1).^2-3;
            varargout{1} = -sum(y);
        else
            varargout{1} = -sum(x.*log(x));
        end

    case {'sdpvar','ndsdpvar'}
 
        varargin{1} = reshape(varargin{1},[],1);
        varargout{1} = yalmip('define',mfilename,varargin{1});        

    case 'char'

        operator = CreateBasicOperator('concave','callback');
        operator.range = [-inf exp(-1)*length(varargin{3})];
        operator.domain = [0 inf];
        operator.bounds = @bounds;
        operator.convexhull = @convexhull;
        operator.derivative = @derivative;
        
        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error([upper(mfilename) ' called with weird argument']);
end

function df = derivative(x)
if isnumeric(x)
    x(x<=0) = eps;
end
df = (-1-log(x));

function y = terms(x)
y = -x.*log(x);
y(x==0) = 0;

function [L, U] = bounds(xL,xU)
xL = max(xL(:),0);
xU = max(xU(:),0);
L = sum(min(terms(xL),terms(xU)));
U = sum(terms(max(xL,min(xU,exp(-1)))));

function [Ax, Ay, b, K] = convexhull(xL,xU)
xL = max(xL(:),0);
xU = max(xU(:),0);
% For every positive t the tangent -x*log(x) <= t-(1+log(t))*x
% is valid even at x=0. Move the entire tangent off zero.
points = [xL xL/2+xU/2 xU];
if length(xL)==2
    points = [points [xU(1);xL(2)] [xL(1);xU(2)]];
end
points = max(points,eps);
Ax = 1+log(points');
Ay = ones(size(Ax,1),1);
b = sum(points,1)';

% Sum the chords of the separable terms, including fixed coordinates.
if all(isfinite(xU))
    width = xU-xL;
    free = width>0;
    fL = terms(xL);
    fU = terms(xU);
    slope = zeros(size(xL));
    slope(free) = (fU(free)-fL(free))./width(free);
    Ax = [Ax;slope'];
    Ay = [Ay;-1];
    b = [b;sum(max(slope.*xL-fL,slope.*xU-fU))];
    % Account for cancellation of large terms in the affine rows.
    scale = sum(max(abs(fL),abs(fU)));
    if isfinite(scale)
        b = b+8*eps(scale);
    end
end
keep = all(isfinite([Ax b]),2);
Ax = Ax(keep,:);
Ay = Ay(keep);
b = b(keep);
K.f = 0;
K.l = length(b);
