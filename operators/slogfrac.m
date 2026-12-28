function varargout = slogfrac(varargin)
%logfrac
%
% y = SLOGFRAC(x)
%
% Computes/declares log(1 + x(1)/x(2))

switch class(varargin{1})
    case 'double'
        x = varargin{1};        
        varargout{1} = logfraction(x(1),x(2));
     
    case 'sdpvar'
        if min(size(varargin{1}))>1
            error('SLOGFRAC only defined for vector arguments');
        else
            varargout{1} = yalmip('define',mfilename,varargin{1});
        end

    case 'char'            
                                   
        operator = CreateBasicOperator('callback');
        operator.range = [-inf inf];
        operator.domain = [-inf inf];
        operator.bounds = @bounds;        
        operator.derivative = @derivative;
        
        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function v = logfraction(a,b)
r = a/b;
if r==inf && b~=0
    % A positive ratio can overflow even though its logarithm is finite.
    v = log(abs(a))-log(abs(b));
elseif r<-.5 && r>=-1
    % Near -1 the addition is more accurate before the division.
    v = log((a+b)/b);
else
    v = log1p(r);
end

function df = derivative(x)
if isa(x,'sdpvar')
    df = blackbox(x,@derivative);
    return
end
a = x(1);
b = x(2);
s = a+b;
if isinf(s) && isfinite(a) && isfinite(b)
    h = a/2+b/2;
    df = [.5/h; -((a/2)/h)/b];
else
    df = [1/s; -(a/s)/b];
end

function [L,U] = bounds(xL,xU)

% A denominator interval containing a pole has no finite corner bound.
if xL(2) <= 0 && xU(2) >= 0
    L = -inf;
    U = inf;
    return
end

% Change signs together so the denominator is positive. Take the
% extremal corners before the division, as several ratios may overflow.
if xU(2)<0
    [xL,xU] = deal(-xU,-xL);
end
L = -inf;
U = -inf;
if xL(1)>=0
    L = logfraction(xL(1),xU(2));
elseif xL(1)>-xL(2)
    L = logfraction(xL(1),xL(2));
end
if xU(1)>=0
    U = logfraction(xU(1),xL(2));
elseif xU(1)>-xU(2)
    U = logfraction(xU(1),xU(2));
end


