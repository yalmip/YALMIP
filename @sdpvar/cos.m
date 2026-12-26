function varargout = cos(varargin)
%COS (overloaded)

switch class(varargin{1})

    case 'sdpvar'
        if isreal(varargin{1})
            varargout{1} = InstantiateElementWiseUnitary(mfilename,varargin{:});
        else
            a = real(varargin{1});
            b = imag(varargin{1});
            varargout{1} = cos(a).*cosh(b) - 1i*(sin(a).*sinh(b));
        end
        
    case 'char'
        
        operator = CreateBasicOperator('callback');
        operator.convexity = @convexity;
        operator.convexhull = @convexhull;
        operator.bounds     = @bounds;
        operator.monotonicity  = @monotonicity;
        operator.stationary = @stationary; 
        operator.inflection = @inflection;
        operator.periodic = 2*pi;         
        operator.derivative = @(x)(-sin(x));
        operator.range = [-1 1];        
 
        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function [L,U] = bounds(xL,xU)
if xU-xL >= 2*pi
    L = -1;
    U = 1;
else
    yL = cos(xL);
    yU = cos(xU);
    L = min([yL yU]);
    U = max([yL yU]);
    if ceil(xL/(2*pi)) <= floor(xU/(2*pi))
        U = 1;
    end
    if ceil((xL-pi)/(2*pi)) <= floor((xU-pi)/(2*pi))
        L = -1;
    end
end

function [Ax,Ay,b,K] = convexhull(xL,xU)
% Bound a*x + cos(x) on the whole interval for each cut direction.
% Derivatives and the secant select directions only, never the bounds.
Ax = [];
Ay = [];
b = [];
K.f = 0;
K.l = 0;
if ~isfinite(xL) || ~isfinite(xU) || xL>=xU || ~isfinite(xU-xL)
    return
end
secant = (cos(xL)-cos(xU))/(xU-xL);
a = unique([sin(linspace(xL,xU,9)) max(-1,min(1,secant))])';

% Extrema occur at the endpoints or where sin(x) = a. Within either
% family of stationary points, successive values differ by 2*pi*a.
% Thus only the first and last members can give an extremum.
t = asin(a);
phase = [t pi-t];
first = phase + 2*pi*ceil((xL-phase)/(2*pi));
last = phase + 2*pi*floor((xU-phase)/(2*pi));
X = [repmat([xL xU],numel(a),1) min(xU,first) max(xL,last)];
values = bsxfun(@times,a,X) + cos(X);
margin = 64*eps*(1+max(abs([xL xU])));
Ax = [a;-a];
Ay = [ones(size(a));-ones(size(a))];
b = [max(values,[],2);-min(values,[],2)] + margin;
K.l = numel(b);

function vexity = convexity(xL,xU)
% Convert to sin
xL = xL + pi/2;
xU = xU + pi/2;
if xU-xL > pi
    vexity = 'none';
else
    n = floor(xU/(2*pi));
    xL = xL - n*2*pi;
    xU = xU - n*2*pi;
	if (xL >= 0 && xU <=pi) || (xL >= -2*pi && xU <=-pi)
        vexity = 'concave';
    elseif (xL >= -pi && xU <= 0) || (xL >= pi && xU <= 2*pi)
        vexity = 'convex';
    else
        vexity = 'none';
    end
end

function mono = monotonicity(xL,xU)
% Convert to sin
xL = xL + pi/2;
xU = xU + pi/2;
if xU-xL > pi
    mono = 'none';
else
    n = floor(xU/(2*pi));
    xL = xL - n*2*pi;
    xU = xU - n*2*pi;
	if (xL >= -pi/2 && xU <=pi/2) || (xL >= 1.5*pi && xU <=2*pi)
        mono = 'increasing';
    elseif (xL >= -1.5*pi && xU <= -pi/2) || (xL >= pi/2 && xU <= 1.5*pi)
        mono = 'decreasing';
    else
        mono = 'none';
    end
end

function inflections = inflection(xL,xU)
% Wide intervals have no single curvature. Leave splitting to bisection
% instead of enumerating all periods of a loosely bounded argument.
if ~isfinite(xL) || ~isfinite(xU) || xU-xL > 32*pi
    inflections = [];
    return
end
r = floor(xU/(pi/2));
t = ceil(xL/(pi/2));
spots = [t:r];
spots = spots(rem(spots,2)~=0);
dir = -double(abs(rem((spots-1)/2,2))==1);
dir(dir==0)=1;
xS = spots*pi/2;
if isempty(xS)
    inflections = [];
else
    xS = [-inf xS];
    dir = [-dir(1) dir];
    inflections = reshape([xS;dir],1,[]);
end

function [xS,fS] = stationary(xL,xU)
if ~isfinite(xL) || ~isfinite(xU) || xU-xL > 32*pi
    xS = [];
    fS = [];
    return
end
r = floor(xU/(pi/2));
t = ceil(xL/(pi/2));
spots = [t:r];
spots = spots(rem(spots,2)==0);
xS = spots*pi/2;
fS = sign(cos(xS));
