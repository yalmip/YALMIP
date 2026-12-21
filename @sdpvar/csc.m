function varargout = csc(varargin)

switch class(varargin{1})

    case 'sdpvar'
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'

        operator = CreateBasicOperator('callback');
        operator.derivative = @(x)(-csc(x).*cot(x));
        operator.bounds = @bounds;
        
        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function [L,U] = bounds(xL,xU)
if ceil(xL/pi) <= floor(xU/pi)
    L = -inf;
    U = inf;
else
    values = csc([xL xU]);
    % A pole-free interval contains at most one stationary point.
    if ceil((xL-pi/2)/pi) <= floor((xU-pi/2)/pi)
        values(end+1) = sign(values(1));
    end
    L = min(values);
    U = max(values);
end
