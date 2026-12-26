function varargout = pexp(varargin)
%PEXP
%
% y = PEXP(x)
%
% Defines perspective exp, x(1)*exp(x(2)/x(1)) on x(1)>0
% The closed extension at x(1)=0 is zero for x(2)<=0 and +Inf otherwise.
% Use PEXP explicitly to include this boundary. A raw ratio must have
% a strictly positive scale for automatic conversion.
% 
% Alternatively
%
% y = PEXP(x,y) to define x*exp(y/x) on x>0
%
% Implemented as either evalutation based-nonlinear operator, or
% represented using exponential cones depending on solver. Hence, the
% convexity of this function is exploited to perform convexity analysis and
% rigorous modelling. 
%
% See also ENTROPY, LOGSUMEXP, CROSSENTROPY, KULLBACKLEIBLER, EXPCONE

% Dispatch on the pair so a numeric scale and symbolic exponent use the
% same closed perspective as an explicitly stacked symbolic argument.
if ~ischar(varargin{1})
    if nargin==2 && numel(varargin{1})==1 && numel(varargin{2})==1
        varargin{1} = [varargin{1};varargin{2}];
    elseif nargin~=1 || numel(varargin{1})~=2
        error('YALMIP:pexp:SizeMismatch','Expected two scalar inputs or one two-element vector.');
    end
end
switch class(varargin{1})
    
    case 'double'
        
        x = varargin{1};
        
        if x(1)==0
            if x(2)<=0
                varargout{1} = 0;
            else
                varargout{1} = inf;
            end
        elseif x(1)>0
            varargout{1} = scaledExponential(x(1),x(2)/x(1));
        else
            varargout{1} = x(1)*exp(x(2)/x(1));
        end


    case 'sdpvar'
        
        varargout{1} = yalmip('define',mfilename,varargin{1});

    case 'char'
        
        operator = CreateBasicOperator('convex','positive','callback');
        operator.range = [0 inf];   
        operator.derivative = @derivative;
        operator.convexhull = @convexhull;
        operator.bounds = @bounds;
        
        scale = varargin{3}(1);
        if ~isnumeric(scale)
            varargout{1} = (scale >= 0);
        elseif scale > 0
            % A constant scale needs no constraint. A logical true here
            % cannot be combined with the callback normalization rows.
            varargout{1} = [];
        elseif scale == 0
            varargout{1} = (varargin{3}(2) <= 0);
        else
            error('YALMIP:pexp:NegativeScale','The exponential perspective requires a nonnegative scale.');
        end
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error([upper(mfilename) ' called with weird argument']);
end

function [L,U] = bounds(xL,xU)
if xL(1) <= 0 || any(~isfinite([xL(:);xU(:)]))
    L = 0;
    U = inf;
    return
end
x1 = [xL(1);xL(2)];
x2 = [xU(1);xL(2)];
x3 = [xL(1);xU(2)];
x4 = [xU(1);xU(2)];
% Increasing in x2; on its lower face the minimum is at x1 = x2,
% or at the closest endpoint of the interval for x1.
xmin = max(xL(1),min(xU(1),xL(2)));
L = pexp([xmin;xL(2)]);
U = max([pexp(x1) pexp(x2) pexp(x3) pexp(x4)]);

function dp = derivative(x)
if x(1)==0 && x(2)<=0
    % Both 0 and x(1)+x(2) support the perspective at the origin.
    dp = zeros(2,1);
    if x(2)==0
        dp = [1;1];
    end
else
    z = x(2)/x(1);
    if z==-inf
        dp = [0;0];
    elseif z<log(realmin)
        dp = [scaledExponential(1-z,z);exp(z)];
    else
        dp = [(1-z)*exp(z);exp(z)];
    end
end

function [Ax,Ay,b,K] = convexhull(xL,xU)
xL(1) = max(xL(1),0);
x1 = [xL(1);xL(2)];
x2 = [xU(1);xL(2)];
x3 = [xL(1);xU(2)];
x4 = [xU(1);xU(2)];
x5 = xL(:)/2+xU(:)/2;
f1 = pexp(x1);
f2 = pexp(x2);
f3 = pexp(x3);
f4 = pexp(x4);
f5 = pexp(x5);
df1 = derivative(x1);
df2 = derivative(x2);
df3 = derivative(x3);
df4 = derivative(x4);
df5 = derivative(x5);
[Ax,Ay,b,K] = convexhullConvex2D(x1,f1,df1,x2,f2,df2,x3,f3,df3,x4,f4,df4,x5,f5,df5);
