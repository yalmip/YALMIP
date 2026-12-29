function varargout = sec(varargin)

switch class(varargin{1})

    case 'sdpvar'
        if ~isreal(varargin{1})
            varargout{1} = complex_elementwise_internal(varargin{1},mfilename);
            return
        end
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'

        operator = CreateBasicOperator('callback');
        operator.derivative = @(x)(tan(x).*sec(x));
        operator.bounds = @bounds;
        operator.inversebounds = @inversebounds;
        operator.convexity = @convexity;

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function [L,U] = bounds(xL,xU)
% A span shorter than pi can contain at most one pole. Test cos at
% the actual endpoints instead of rounding poles to multiples of pi/2.
if xU-xL>=pi || sign(cos(xL))~=sign(cos(xU))
    L = -inf;
    U = inf;
else
    values = sec([xL xU]);
    if sign(sin(xL))~=sign(sin(xU))
        values(end+1) = sign(values(1));
    end
    L = min(values);
    U = max(values);
end

function vexity = convexity(xL,xU)
% sec'' = sec*(tan^2 + sec^2) on every continuous branch.
if xU-xL>=pi || sign(cos(xL))~=sign(cos(xU))
    vexity = 'none';
elseif cos(xL)>0
    vexity = 'convex';
else
    vexity = 'concave';
end

function [xL,xU] = inversebounds(fL,fU,xL,xU)
% Near a pole neither branch has an interior stationary point.
if fL>-1 && fU<1
    xL = inf;
    xU = -inf;
elseif xU-xL < pi/2 && sign(cos(xL))~=sign(cos(xU))
    v = sec([xL xU]);
    if fL>min(v) && fU<max(v)
        xL = inf;
        xU = -inf;
    end
end
