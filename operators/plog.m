function varargout = plog(varargin)
%PLOG
%
% y = PLOG(x) or PLOG(x(1),x(2))
%
% Computes x(1)*log(x(2)/x(1)) for positive arguments.
% Its closed extension is zero when x(1)=0 and x(2)>=0.
% Use PLOG explicitly to include this boundary. Automatic conversion
% of a raw logarithmic ratio requires two strictly positive arguments.
%
% Implemented as evalutation based nonlinear operator. Hence, the concavity
% of this function is exploited to perform convexity analysis and rigorous
% modelling.

if ~ischar(varargin{1})
    if nargin==2 && numel(varargin{1})==1 && numel(varargin{2})==1
        varargin{1} = [varargin{1};varargin{2}];
    elseif nargin~=1 || numel(varargin{1})~=2
        error('YALMIP:plog:SizeMismatch','Expected two scalar inputs or one two-element vector.');
    end
end
switch class(varargin{1})
    
    case 'double'
        
        x = varargin{1};
        if x(1)==0 && x(2)>=0
            varargout{1} = 0;
        else
            varargout{1} = x(1)*logratio(x);
        end

    case 'sdpvar'

        varargout{1} = yalmip('define',mfilename,varargin{1});
        

    case 'char'
        % With a fixed zero scale the closed perspective is identically
        % zero on y>=0. Its partial derivative in the scale direction
        % is infinite for y>0, so avoid introducing that direction.
        scale = varargin{3}(1);
        if isnumeric(scale) && scale==0
            varargout{1} = [varargin{3}(2)>=0,varargin{2}==0];
            varargout{2} = CreateBasicOperator('exact');
            varargout{3} = varargin{3};
            return
        end
        operator = CreateBasicOperator('concave','callback');
        operator.range = [-inf inf];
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

function y = logratio(x)
% Subtraction is exact for nearby positive numbers. Form the relative
% difference before division so that the ratio cannot round to one.
if x(1)>0 && isfinite(x(1)) && abs(x(2)-x(1))<=x(1)/2
    y = log1p((x(2)-x(1))/x(1));
    return
end
z = x(2)/x(1);
if isfinite(z) && z>=realmin
    y = log(z);
else
    y = log(x(2))-log(x(1));
end

function dp = derivative(x)
if x(1)==0 && x(2)==0
    % The plane y-x supports the closed perspective at the origin.
    dp = [-1;1];
else
    dp = [logratio(x)-1;x(1)/x(2)];
end

function [L,U] = bounds(xL,xU)
if any(~isfinite([xL(:);xU(:)])) || any(xL<0)
    L = -inf;
    U = inf;
    return
end
% Increasing in x2. On the lower face the minimum is at an endpoint,
% and on the upper face the maximum is closest to x2/e.
L = min(plog(xL),plog([xU(1);xL(2)]));
xmax = max(xL(1),min(xU(1),exp(-1)*xU(2)));
U = plog([xmax;xU(2)]);

function [Ax,Ay,b,K] = convexhull(xL,xU)

xL = max(xL,0);
x1 = [xL(1);xL(2)];
x2 = [xU(1);xL(2)];
x3 = [xL(1);xU(2)];
x4 = [xU(1);xU(2)];
x5 = xL(:)/2+xU(:)/2;

f1 = plog(x1);
f2 = plog(x2);
f3 = plog(x3);
f4 = plog(x4);
f5 = plog(x5);

df1 = derivative(x1);
df2 = derivative(x2);
df3 = derivative(x3);
df4 = derivative(x4);
df5 = derivative(x5);

[Ax,Ay,b,K] = convexhullConcave2D(x1,f1,df1,x2,f2,df2,x3,f3,df3,x4,f4,df4,x5,f5,df5);
